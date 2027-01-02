// Written for solidcorex. Apache-2.0.
//! By-value edits of a NURBS surface: knot insertion, degree elevation, splitting and
//! continuation past the domain in either direction, reversal of a direction, swapping u
//! and v, and affine transforms.
//!
//! Every edit reads `&self` and returns a new surface; nothing edits a surface in place
//! (research 63 §2.2). Insertion, elevation and splitting edit the lines of the net along the
//! direction (the rows along v, the columns along u) as `scx-nurbs`
//! [`CompatibleCurves`]: the knot work is done once, and each line gets the curve edit's
//! arithmetic bit for bit, so the surface versions share the curves' algorithms, checks and
//! accuracy. The edited lines share one knot vector and are checked as curves, so the edited
//! surface is assembled without checking again.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `srf_tool::p1::insert_knot(&Surface, t, mt, Direction)` | [`NurbsSurface::insert_knot`] |
//! | `srf_tool::p2::elevate_degree(&Surface, t, Direction)` | [`NurbsSurface::elevate`] |
//! | `srf_tool::p1::split(&Surface, t, Direction)` | [`NurbsSurface::split`] |
//! | `srf_nurb::Surface::reversed(&self, Direction)`, `reverse(&mut self, Direction)` | [`NurbsSurface::reversed`] |
//! | `srf_basic::Surface::swap_uv(&mut self)` | [`NurbsSurface::swapped`] |
//! | `srf_nurb::Surface::transform(&mut self, &RealMatrix)` | [`NurbsSurface::transformed`], affine only |
//! | `Direction::UV` (both directions at once) | none: one call per direction |
//! | `Surface::extended_by_distance`, Natural mode (`surface/extend.rs`) | [`NurbsSurface::extended`], to a parameter box (no distance solve) |

use scx_num::certified::gamma;
use scx_num::eft::less_product;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, norm3_upper, round_down, round_up};
use scx_num::math::Affine;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, Coarse, CompatibleCurves, KnotVector, NurbsError, less_point};

use crate::collapse::{near_product, product_and_error, same_product};
use crate::{
    Boundary, Net, NetCause, NurbsSurface, NurbsSurfaceError, ParamAxis, Result, SideOrigin,
};

/// A row of a valid surface was refused as a curve.
const LINE: NurbsSurfaceError = NurbsSurfaceError::Defect {
    why: "a line of a valid surface is not a valid curve",
};

/// [`NurbsSurface::split_paid`] cuts up to this many control points between two askings, or one whole line, whichever is larger.
const SPLIT_BLOCK: usize = 1024;

/// The edited lines do not share a knot vector or a shape.
pub(crate) const PIECES: NurbsSurfaceError = NurbsSurfaceError::Defect {
    why: "the edited lines do not form one net",
};

/// A control point, its stored homogeneous point and its weight.
type Control<const D: usize> = ([f64; D], [f64; D], f64);

/// The one point the control points `cells` of a side are, and whether they are equal: equal, and
/// each stored homogeneous point its rounded product with the weight; or the homogeneous points
/// proportional exactly, and the point their quotient, rounded.
fn one_point<const D: usize>(
    cells: &(impl Iterator<Item = Control<D>> + Clone),
) -> Option<([f64; D], bool)> {
    let (p0, x0, w0) = cells.clone().next()?;
    if cells
        .clone()
        .all(|(p, x, w)| p == p0 && x == p.map(|c| c * w))
    {
        return Some((p0, true));
    }
    let proportional = |(_, x, w): Control<D>| {
        x.iter()
            .zip(x0)
            .all(|(&x, x0)| same_product([x, w0], [x0, w]))
    };
    // correctly rounded, and so one for every control point of the side
    cells
        .clone()
        .all(proportional)
        .then(|| (x0.map(|x| x / w0), false))
}

/// Whether the control points `cells` of a side are one point to the pin's `gamma(32)`
/// (`detect_pole`): the point of a unit weight where there is one, else the first.
fn near_point<const D: usize>(cells: &(impl Iterator<Item = Control<D>> + Clone)) -> bool {
    let mut all = cells.clone();
    let Some((_, x0, w0)) = (cells.clone().find(|&(_, _, w)| w == 1.0)).or_else(|| all.next())
    else {
        return false;
    };
    let a = x0.map(|x| x * (1.0 / w0));
    (cells.clone()).all(|(_, x, w)| {
        let mut near = x.iter().zip(a).map(|(&x, a)| near_product(x, a, w));
        near.all(|miss| miss.is_some())
    })
}

/// The places in a net of `rows` by `cols` on its side `side`.
fn side_cells(
    (rows, cols): (usize, usize),
    side: Boundary,
) -> impl Iterator<Item = (usize, usize)> + Clone {
    let along_v = matches!(side, Boundary::UMin | Boundary::UMax);
    let k = match side {
        Boundary::UMin | Boundary::VMin => 0,
        Boundary::UMax => rows.saturating_sub(1),
        Boundary::VMax => cols.saturating_sub(1),
    };
    (0..if along_v { cols } else { rows }).map(move |l| if along_v { (k, l) } else { (l, k) })
}

/// The control point of weight `w` on a side that is the point `a`: `a`, and its homogeneous point the
/// rounded product.
fn written<const D: usize>(a: &[f64; D], w: f64) -> Control<D> {
    (*a, a.map(|c| c * w), w)
}

/// The point whose coordinates are `f` of `p`'s and `q`'s.
fn mix<const D: usize>(p: &[f64; D], q: &[f64; D], f: impl Fn(f64, f64) -> f64) -> [f64; D] {
    let mut out = [0.0; D];
    for ((o, x), y) in out.iter_mut().zip(p).zip(q) {
        *o = f(*x, *y);
    }
    out
}

impl<const D: usize> NurbsSurface<D> {
    /// The same surface with the knot `t` of `axis` inserted `times` times (the pin's
    /// `srf_tool::insert_knot`; A5.3, Boehm's insertion on each line of the net along
    /// `axis`).
    ///
    /// `t` must lie strictly inside the domain of `axis`, and its multiplicity after the
    /// insertion must not exceed the degree; otherwise this errs with
    /// [`NurbsSurfaceError::Edit`] over the curve's cause
    /// ([`NurbsCurve::insert_knot`]). `times == 0` checks `t` and returns a copy.
    ///
    /// The surface keeps its parameters, so a period goes with it (PF827).
    pub fn insert_knot(&self, axis: ParamAxis, t: f64, times: usize) -> Result<Self> {
        let [s] = self.edit_lines(axis, [[true; 2]], |c| Ok([c.insert_knot(t, times)?]))?;
        Ok(if times == 0 {
            self.clone()
        } else {
            s.with_periods_of(self.periods()).with_poles_of(self)
        })
    }

    /// The same surface with the degree of `axis` raised by `times` (the pin's
    /// `srf_tool::elevate_degree`; A5.10, A5.9 on each line along `axis`): every distinct
    /// knot of `axis` gains `times` in multiplicity, so the continuity at each is kept.
    ///
    /// Errs with [`NurbsSurfaceError::Edit`] over the curve's cause
    /// ([`NurbsCurve::elevate`]): `Exhausted` above [`scx_nurbs::MAX_DEGREE`], `Refused`
    /// for unclamped knots, `Unsupported` where a line's rounding bound would pass
    /// [`scx_num::consts::ELEVATION_ERROR`]. The accuracy is the curve's. `times == 0` checks
    /// and returns a copy.
    ///
    /// The surface keeps its parameters, so a period goes with it (PF827).
    pub fn elevate(&self, axis: ParamAxis, times: usize) -> Result<Self> {
        let [s] = self.edit_lines(axis, [[true; 2]], |c| Ok([c.elevate(times)?]))?;
        Ok(if times == 0 {
            self.clone()
        } else {
            s.with_periods_of(self.periods()).with_poles_of(self)
        })
    }

    /// The two pieces of the surface either side of `t` along `axis`, below and above (the
    /// pin's `srf_tool::split`): `t` is inserted until its multiplicity is the degree, and
    /// each piece gets end knots of multiplicity `degree + 1` at `t`
    /// ([`NurbsCurve::split`] on each line). The other direction is unchanged.
    ///
    /// `t` must lie strictly inside the domain of `axis` ([`NurbsSurfaceError::Edit`]). The
    /// pin first moves a `t` within `1e-6` of the domain length onto a knot; this splits at
    /// `t` as given.
    ///
    /// Each piece keeps the period of the other direction, whose parameters it keeps; along
    /// `axis` it ends at `t` and has none (PF827).
    pub fn split(&self, axis: ParamAxis, t: f64) -> Result<(Self, Self)> {
        let (below, above) = self.split_rounded(axis, t)?;
        Ok((below.with_poles_of(self), above.with_poles_of(self)))
    }

    /// [`NurbsSurface::split`] with a side of one point left as the lines' own rounding has it, a
    /// rounding or so apart (row `PF7215`): for a cut read within its rounding bound. Each line's cut then
    /// reads that line alone, so a cut of the few lines a window meets has the whole net's numbers.
    /// A side known to be a point is then its numbers and no more; a side that is one by an older
    /// record's estimate stays one ([`SideOrigin::Older`]) in each piece, though its points may now be equal.
    ///
    /// # Errors
    ///
    /// Those of [`Self::split`].
    pub fn split_rounded(&self, axis: ParamAxis, t: f64) -> Result<(Self, Self)> {
        self.split_with(axis, t, CompatibleCurves::split)
    }

    /// [`NurbsSurface::split_rounded`] inserting with the direct factors
    /// ([`CompatibleCurves::split_direct`]), for [`NurbsSurface::restrict_direct`].
    pub(crate) fn split_direct(&self, axis: ParamAxis, t: f64) -> Result<(Self, Self)> {
        self.split_with(axis, t, CompatibleCurves::split_direct)
    }

    /// [`NurbsSurface::split`], bit for bit, paid as it goes: the lines are cut in blocks, and `pay`
    /// is asked for a block's control points before any of them is read, then for none before the
    /// pieces are put together. What it answers ends the split and is returned. A block is up
    /// to 1,024 points or one whole line, whichever is larger.
    ///
    /// # Errors
    ///
    /// What `pay` answers; inside, the errors of [`Self::split`].
    pub fn split_paid<E>(
        &self,
        axis: ParamAxis,
        t: f64,
        pay: &mut dyn FnMut(usize) -> core::result::Result<(), E>,
    ) -> core::result::Result<Result<(Self, Self)>, E> {
        self.split_in_blocks(axis, t, SPLIT_BLOCK, pay)
    }

    /// [`NurbsSurface::split_paid`] in blocks of `most` points.
    fn split_in_blocks<E>(
        &self,
        axis: ParamAxis,
        t: f64,
        most: usize,
        pay: &mut dyn FnMut(usize) -> core::result::Result<(), E>,
    ) -> core::result::Result<Result<(Self, Self)>, E> {
        let (count, len) = self.lines_along(axis);
        let block = (most / len.max(1)).max(1);
        let mut pieces: [Option<CompatibleCurves<D>>; 2] = [None, None];
        for first in (0..count).step_by(block) {
            let some = first..(first + block).min(count);
            pay(some.len() * len)?;
            let cut = self.lines_of(axis, some).and_then(|lines| {
                lines
                    .split(t)
                    .map_err(|cause| NurbsSurfaceError::Edit { axis, cause })
            });
            let (l, r) = match cut {
                Ok(cut) => cut,
                Err(e) => return Ok(Err(e)),
            };
            for (piece, next) in pieces.iter_mut().zip([l, r]) {
                let put = match piece {
                    None => {
                        *piece = Some(next);
                        true
                    }
                    Some(lines) => lines.append(next),
                };
                if !put {
                    return Ok(Err(PIECES));
                }
            }
        }
        pay(0)?;
        let [Some(l), Some(r)] = pieces else {
            return Ok(Err(PIECES));
        };
        Ok(self
            .with_split(axis, [l, r])
            .map(|(l, r)| (l.with_poles_of(self), r.with_poles_of(self))))
    }

    /// [`NurbsSurface::split`] with each line split by `split`.
    fn split_with(
        &self,
        axis: ParamAxis,
        t: f64,
        split: impl Fn(
            &CompatibleCurves<D>,
            f64,
        )
            -> core::result::Result<(CompatibleCurves<D>, CompatibleCurves<D>), NurbsError>,
    ) -> Result<(Self, Self)> {
        let (l, r) = split(&self.lines(axis)?, t)
            .map_err(|cause| NurbsSurfaceError::Edit { axis, cause })?;
        self.with_split(axis, [l, r])
    }

    /// The two pieces of this surface along `axis`, of its lines' pieces below and above a cut.
    fn with_split(
        &self,
        axis: ParamAxis,
        [below, above]: [CompatibleCurves<D>; 2],
    ) -> Result<(Self, Self)> {
        let below = self.with_lines(axis, below, [true, false])?;
        let above = self.with_lines(axis, above, [false, true])?;
        let mut kept = self.periods();
        let along = match axis {
            ParamAxis::U => 0,
            ParamAxis::V => 1,
        };
        if let Some(p) = kept.get_mut(along) {
            *p = None;
        }
        Ok((below.with_periods_of(kept), above.with_periods_of(kept)))
    }

    /// The surface on the same net over the box `to`: along each direction, the repeats of an end
    /// knot that is not `to`'s end are moved there, so the end span is stretched or shortened to
    /// it. Not the same points at the same uv: by how much they move is the caller's to bound. A
    /// direction whose ends are `to`'s keeps its knots and its period; one that is changed has
    /// no period.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Edit`] over [`NurbsError::Unclamped`] for a changed direction whose
    /// knots are not clamped, and [`NurbsSurfaceError::BadKnots`] where an end would pass or meet
    /// an inner knot.
    pub fn with_ends(&self, to: Extent2d) -> Result<Self> {
        let mut kept = self.periods();
        let mut moved = |axis: ParamAxis, to: Extent1d| {
            let knots = self.knot_vector(axis);
            let (a, b) = knots.ends();
            if (a, b) == (to.min(), to.max()) {
                return Ok(knots.clone());
            }
            if !knots.is_clamped() {
                let cause = NurbsError::Unclamped;
                return Err(NurbsSurfaceError::Edit { axis, cause });
            }
            if let Some(period) = kept.get_mut(axis_index(axis)) {
                *period = None;
            }
            let ends = knots.knots().iter().map(|&k| {
                if k == a {
                    to.min()
                } else if k == b {
                    to.max()
                } else {
                    k
                }
            });
            KnotVector::new(knots.degree(), ends.collect())
                .map_err(|cause| NurbsSurfaceError::BadKnots { axis, cause })
        };
        let u = moved(ParamAxis::U, to.x_interval())?;
        let v = moved(ParamAxis::V, to.y_interval())?;
        let sides = *self.side_origins();
        let made = match (self.weighted_points(), self.weights()) {
            (Some(p), Some(w)) => Self::remade_homogeneous(u, v, p.clone(), w.clone(), sides),
            _ => Self::remade(u, v, self.points().clone(), None, sides),
        }?;
        Ok(made.with_periods_of(kept))
    }

    /// The same surface over a domain that covers `to`: along each direction, every line of
    /// the net continued past each end `to` reaches beyond, as its own end piece's polynomial
    /// ([`NurbsCurve::extended`](scx_nurbs::NurbsCurve::extended) on each line, on the
    /// homogeneous points for a rational surface). A direction `to` stays inside is kept
    /// as it is; a `to` inside the domain gives the surface, cloned.
    ///
    /// The surface on its own domain is unchanged, its knots and points bit for bit where
    /// the continued ends' knots are clamped; each continued end becomes an interior knot of
    /// multiplicity equal to the degree, across which the surface is smooth to every order.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Edit`] over the curve's cause: `Refused` with
    /// [`NurbsError::Weight`] where a continued weight is not positive (the denominator may
    /// vanish past the domain), [`NurbsError::PointNotFinite`] where a new point overflows.
    pub fn extended(&self, to: Extent2d) -> Result<Self> {
        Ok(self.extended_bounded(to)?.0)
    }

    /// [`Self::extended`] with no joint: each end span an end of `to` lies past is lengthened to
    /// it, its own polynomial over the longer span
    /// ([`NurbsCurve::lengthened`](scx_nurbs::NurbsCurve::lengthened) on each line of the net). The
    /// same surface to rounding, on as many spans as before: none is as thin as what `to` adds, so
    /// the control points tell which way the whole of it faces.
    ///
    /// A direction with a period ([`NurbsSurface::period`]) that is lengthened loses it: past the old end
    /// the result is that polynomial, and does not repeat. A direction `to` stays inside keeps its own.
    ///
    /// # Errors
    ///
    /// Those of [`Self::extended`].
    pub fn lengthened(&self, to: Extent2d) -> Result<Self> {
        let d = self.domain();
        let mut s = self.clone();
        let mut periods = self.periods();
        for (axis, have, want) in [
            (ParamAxis::U, d.x_interval(), to.x_interval()),
            (ParamAxis::V, d.y_interval(), to.y_interval()),
        ] {
            let kept = [want.min() >= have.min(), want.max() <= have.max()];
            if kept != [true, true] {
                let lines = s
                    .lines(axis)?
                    .lengthened(want)
                    .map_err(|cause| NurbsSurfaceError::Edit { axis, cause })?;
                s = s.with_lines(axis, lines, kept)?;
                if let Some(period) = periods.get_mut(axis_index(axis)) {
                    *period = None;
                }
            }
        }
        Ok(if s.domain() == d {
            s
        } else {
            s.with_poles_of(self).with_periods_of(periods)
        })
    }

    /// [`Self::extended`], and a certified bound on how far each control coordinate of the
    /// result (homogeneous on a rational surface, the weights counted) is from the exact
    /// continuation's: [`CompatibleCurves::extended_bounded`](scx_nurbs::CompatibleCurves::extended_bounded)
    /// along u, then along v from that bound. 0 where nothing is continued.
    ///
    /// # Errors
    ///
    /// Those of [`Self::extended`].
    pub fn extended_bounded(&self, to: Extent2d) -> Result<(Self, f64)> {
        let d = self.domain();
        let past =
            |have: Extent1d, want: Extent1d| want.min() < have.min() || want.max() > have.max();
        let mut s = self.clone();
        let mut bound = 0.0;
        for (axis, have, want) in [
            (ParamAxis::U, d.x_interval(), to.x_interval()),
            (ParamAxis::V, d.y_interval(), to.y_interval()),
        ] {
            if past(have, want) {
                let (lines, b) = s
                    .lines(axis)?
                    .extended_bounded(want, bound)
                    .map_err(|cause| NurbsSurfaceError::Edit { axis, cause })?;
                let kept = [want.min() >= have.min(), want.max() <= have.max()];
                s = s.with_lines(axis, lines, kept)?;
                bound = b;
            }
        }
        if s.domain() == d {
            return Ok((s, bound));
        }
        // a side the box does not run past is the point it was, longer or not (row `PF7215`)
        let poled = s.clone().with_poles_of(self);
        let moved = poled.moved_from(&s);
        let bound = if moved > 0.0 {
            round_up(bound + moved)
        } else {
            bound
        };
        Ok((poled, bound))
    }

    /// [`Self::extended`], and a certified bound on how far it is, at any parameter, from the
    /// surface's exact continuation (this surface itself, on its domain):
    /// [`Self::extended_bounded`]'s homogeneous bound carried to the points
    /// ([`Self::moved_by`], `None` where that has none). 0 where nothing is continued. Two
    /// continuations of one surface, to any boxes, are within the sum of their bounds of each
    /// other wherever both are defined (row PF6348).
    ///
    /// # Errors
    ///
    /// Those of [`Self::extended`].
    pub fn extended_within(&self, to: Extent2d) -> Result<(Self, Option<f64>)> {
        let (s, b) = self.extended_bounded(to)?;
        let within = s.moved_by(b);
        Ok((s, within))
    }

    /// [`Self::extended_within`] at the parameters of the box `used` alone (row PF9615): how far
    /// this surface continued to `to` is there from its exact continuation. A box that lies on
    /// the domain in one direction owes nothing for how far the net was run on along it.
    ///
    /// **The bound.** An end whose knots are clamped keeps its points bit for bit, and is
    /// continued by one Bezier piece of degree `p` that starts on the last of them. So on that
    /// piece only the other control points are off, and at the share `s` of its length their
    /// basis functions add up to `1 - (1 - s)^p <= p s`. With `f = min(1, p s)` at the farthest
    /// `used` goes past an end along each direction, and [`Self::extended_bounded`]'s bounds
    /// `U`, `V` and `B` of the continuation along u alone, along v alone and along both, the
    /// homogeneous points are off by at most `f_u U + f_v V + f_u f_v B`: a point of the net
    /// moved along one direction only is the same point in the continuation along that one.
    /// [`Self::extended_within`]'s own bound stands where it is less, where an end is not clamped
    /// or where `used` runs past `to`.
    ///
    /// # Errors
    ///
    /// Those of [`Self::extended`].
    pub fn extended_within_over(&self, to: Extent2d, used: Extent2d) -> Result<Option<f64>> {
        let (s, both) = self.extended_bounded(to)?;
        Ok(s.moved_by(self.off_over(to, used, both)?))
    }

    /// The homogeneous bound of [`Self::extended_within_over`], `both` the one of the whole box
    /// ([`Self::extended_bounded`]'s over `to`).
    fn off_over(&self, to: Extent2d, used: Extent2d, both: f64) -> Result<f64> {
        let d = self.domain();
        let sides = [
            (
                ParamAxis::U,
                d.x_interval(),
                to.x_interval(),
                used.x_interval(),
            ),
            (
                ParamAxis::V,
                d.y_interval(),
                to.y_interval(),
                used.y_interval(),
            ),
        ];
        let mut shares = [0.0_f64; 2];
        for (share, (axis, have, want, on)) in shares.iter_mut().zip(sides) {
            if (want.min() < have.min() || want.max() > have.max())
                && !self.knot_vector(axis).is_clamped()
            {
                return Ok(both);
            }
            for (goes_past, past, held, run) in [
                (
                    on.min() < have.min(),
                    have.min() - on.min(),
                    want.min() <= on.min(),
                    have.min() - want.min(),
                ),
                (
                    on.max() > have.max(),
                    on.max() - have.max(),
                    on.max() <= want.max(),
                    want.max() - have.max(),
                ),
            ] {
                if !goes_past {
                    continue;
                }
                if !held {
                    return Ok(both);
                }
                #[allow(clippy::cast_precision_loss)] // a small degree
                let p = self.degree(axis) as f64;
                let run = round_down(run);
                // a length that is not finite, or is lost in its own rounding, has the whole share
                let part = if run.is_finite() && run > 0.0 {
                    round_up(p * round_up(round_up(past) / run))
                } else {
                    1.0
                };
                *share = share.max(part.min(1.0));
            }
        }
        let [fu, fv] = shares;
        // each step outward, so that no term above zero is lost to underflow; zero of zero alone
        let times = |a: f64, b: f64| {
            if a == 0.0 || b == 0.0 {
                0.0
            } else {
                round_up(a * b)
            }
        };
        let plus = |a: f64, b: f64| {
            if a == 0.0 || b == 0.0 {
                a.max(b)
            } else {
                round_up(a + b)
            }
        };
        // the continuation along one direction, where the box is past the domain along it
        let alone = |share: f64, along: Extent2d| -> Result<f64> {
            Ok(if share > 0.0 {
                times(share, self.extended_bounded(along)?.1)
            } else {
                0.0
            })
        };
        let along_u = Extent2d::from_intervals(to.x_interval(), d.y_interval());
        let along_v = Extent2d::from_intervals(d.x_interval(), to.y_interval());
        let off = plus(
            plus(alone(fu, along_u)?, alone(fv, along_v)?),
            times(times(fu, fv), both),
        );
        Ok(off.min(both))
    }

    /// How far this surface is, at most, from one on its knots each of whose control coordinates
    /// (homogeneous on a rational surface, the weights counted) is within `b` of its own:
    /// [`Self::extended_bounded`]'s bound carried to the points. `None` where `b` is no less
    /// than the least weight, or the distance is past the largest double.
    ///
    /// **The bound.** The numerators are within `sqrt(D) b` of the other's and the weights
    /// within `b`, so with `S` the other surface and `R` the largest control point here (the sum
    /// of its coordinates' sizes), `|S - S'| <= (sqrt(D) b + R b) / (wmin - b)`, as the other's
    /// weights are no less than `wmin - b`. Each step adds what its products lose to underflow,
    /// before the division, which magnifies it by up to the inverse of the least weight.
    #[must_use]
    pub fn moved_by(&self, b: f64) -> Option<f64> {
        const UNDERFLOW: f64 = f64::from_bits(4);
        if b == 0.0 {
            return Some(0.0);
        }
        #[allow(clippy::cast_precision_loss)] // D is a small dimension
        let mut moved = (D as f64).sqrt() * b + UNDERFLOW;
        if let Some(w) = self.weights() {
            let least = w.points().iter().fold(f64::INFINITY, |m, &x| m.min(x));
            let reach = self.points().points().iter().fold(0.0_f64, |m, p| {
                m.max(p.iter().fold(0.0, |s, x| s + x.abs()))
            });
            if !scx_num::certified::above(least, b) {
                return None;
            }
            moved = (moved + reach * b + UNDERFLOW) / (least - b);
        }
        #[allow(clippy::arithmetic_side_effects)] // D is a small dimension
        let moved = moved * (1.0 + gamma(D + 8)) + UNDERFLOW;
        moved.is_finite().then_some(moved)
    }

    /// [`Self::extended_bounded`] keeping a ruled direction ruled (row PF1999): along a
    /// direction of degree 1 with two lines across ([`Self::ruling_pairs`], an extrusion's
    /// sweep), each ruling is continued as itself, the one segment of its two control points
    /// over the grown span, its new ends the segment's points at the span's ends, instead of
    /// a knot at each old end and a line more past it. The other direction is continued by
    /// [`Self::extended_bounded`] first. The net stays two lines across, so an extrusion stays
    /// one that [`Self::extrusion_within`] reads.
    ///
    /// A ruling's new end at `x` is `a P0 + b P1`, `a = (s1 - x) / (s1 - s0)`,
    /// `b = (x - s0) / (s1 - s0)` over the old span `[s0, s1]`: on a rational net's stored
    /// homogeneous points, the ones it is evaluated on, with the pair's weight kept where it is
    /// one value (an extrusion's pairs keep one weight each). So two rows that only divide to one
    /// point stay two, and a coordinate lost under the normal range in the stored product is not
    /// read again from the Cartesian point and carried out with the ruling (row `PF7972`). The bound is
    /// [`Self::extended_bounded`]'s times `|a| + |b|`, plus the interpolation's rounding:
    /// how far each control coordinate is from the exact segment's ends.
    ///
    /// # Errors
    ///
    /// Those of [`Self::extended_bounded`]; [`NurbsSurfaceError::Edit`] with
    /// [`NurbsError::Weight`] where a continued weight is not positive.
    pub fn extended_ruled_bounded(&self, to: Extent2d) -> Result<(Self, f64)> {
        let (s, bound, _) = self.ruled_run_on(to, None)?;
        Ok((s, bound))
    }

    /// [`Self::extended_ruled_bounded`], and a certified bound on how far it is, at any parameter, from
    /// the surface's exact continuation (this surface itself, on its domain, which it keeps to rounding
    /// only): as [`Self::extended_within`]'s, `None` where that has none (row `PF7972`).
    ///
    /// Where nothing is continued across the rulings and each keeps one weight along it, as an
    /// extrusion's do, the weights are the exact continuation's own. Both surfaces are then one
    /// combination, of factors that sum to 1 and none below 0, of control points within the
    /// interpolation's rounding of each other, and so within that at every parameter.
    /// [`Self::moved_by`] would count the weights as moved too, by the size of the points: 6e-6 for a
    /// part standing 4096 out, where this is under 1e-9.
    ///
    /// # Errors
    ///
    /// Those of [`Self::extended_ruled_bounded`].
    pub fn extended_ruled_within(&self, to: Extent2d) -> Result<(Self, Option<f64>)> {
        self.ruled_within(to, None)
    }

    /// [`Self::extended_ruled_within`] at the parameters of the box `used` alone, as
    /// [`Self::extended_within_over`] is [`Self::extended_within`]'s (row PF9615).
    ///
    /// **The bound.** Across the rulings the net is continued first, over the rulings' own span, and
    /// is off there by no more than [`Self::extended_within_over`]'s homogeneous bound. Then each
    /// ruling is run on as itself: at any parameter along it a combination of its two old ends, with
    /// factors whose sizes sum to no more than [`Self::extended_ruled_bounded`]'s. So that much of
    /// the narrower bound is carried out, and the rulings' own rounding is added whole, on the old
    /// domain too.
    ///
    /// # Errors
    ///
    /// Those of [`Self::extended_ruled_bounded`].
    pub fn extended_ruled_within_over(&self, to: Extent2d, used: Extent2d) -> Result<Option<f64>> {
        if self.ruling_pairs().is_none() {
            return self.extended_within_over(to, used);
        }
        Ok(self.ruled_within(to, Some(used))?.1)
    }

    /// [`Self::extended_ruled_within`], over the box `used` alone where one is given.
    fn ruled_within(&self, to: Extent2d, used: Option<Extent2d>) -> Result<(Self, Option<f64>)> {
        let (s, bound, points) = self.ruled_run_on(to, used)?;
        let within = match points {
            #[allow(clippy::cast_precision_loss, clippy::arithmetic_side_effects)]
            // D is a small dimension
            Some(by) => Some((D as f64).sqrt() * by * (1.0 + gamma(D + 8))),
            None => s.moved_by(bound),
        };
        Ok((s, within))
    }

    /// [`Self::extended_ruled_bounded`], and how far each coordinate of its control points is from the
    /// exact continuation's where the weights are exactly that one's; `None` where they may not be.
    /// With `used` both are of the surface over that box alone.
    fn ruled_run_on(
        &self,
        to: Extent2d,
        used: Option<Extent2d>,
    ) -> Result<(Self, f64, Option<f64>)> {
        if self.ruling_pairs().is_none() {
            let (s, bound) = self.extended_bounded(to)?;
            return Ok((s, bound, None));
        }
        let ruled = if self.degree(ParamAxis::U) == 1 && self.points().nrows() == 2 {
            ParamAxis::U
        } else {
            ParamAxis::V
        };
        let d = self.domain();
        let (have, want) = match ruled {
            ParamAxis::U => (d.x_interval(), to.x_interval()),
            ParamAxis::V => (d.y_interval(), to.y_interval()),
        };
        let edit = |cause| NurbsSurfaceError::Edit { axis: ruled, cause };
        // the other direction first, the ruled one kept to its own span
        let other = match ruled {
            ParamAxis::U => Extent2d::from_bounds(have.min(), to.y_min(), have.max(), to.y_max()),
            ParamAxis::V => Extent2d::from_bounds(to.x_min(), have.min(), to.x_max(), have.max()),
        }
        .ok_or_else(|| edit(NurbsError::EmptyDomain { at: want.min() }))?;
        let (s, mut bound) = self.extended_bounded(other)?;
        if let Some(used) = used {
            // along the rulings nothing is continued yet
            let used = match ruled {
                ParamAxis::U => Extent2d::from_intervals(have, used.y_interval()),
                ParamAxis::V => Extent2d::from_intervals(used.x_interval(), have),
            };
            bound = self.off_over(other, used, bound)?;
        }
        let (lo, hi) = (want.min().min(have.min()), want.max().max(have.max()));
        if lo == have.min() && hi == have.max() {
            return Ok((s, bound, None));
        }
        let (s0, s1) = (have.min(), have.max());
        let factors = |x: f64| ((s1 - x) / (s1 - s0), (x - s0) / (s1 - s0));
        let reach = [lo, hi].map(|x| {
            let (a, b) = factors(x);
            a.abs() + b.abs()
        });
        let reach = reach[0].max(reach[1]);
        if !reach.is_finite() {
            return Err(edit(NurbsError::EmptyDomain { at: lo }));
        }
        let pairs = s.ruling_pairs().ok_or(PIECES)?;
        // a rational net's homogeneous points, a polynomial one's own
        let stored = s.weighted_points().unwrap_or_else(|| s.points());
        let mut points = stored.clone();
        let mut weights = s.weights().cloned();
        let (mut largest, mut farthest, mut least) = (0.0f64, 0.0f64, 1.0f64);
        // nothing moved across the rulings, where it is asked: every weight one, or kept along its
        // ruling
        let mut kept = bound == 0.0;
        for [p, q] in pairs {
            let (p0, p1) = (
                *s.points().get(p.0, p.1).ok_or(PIECES)?,
                *s.points().get(q.0, q.1).ok_or(PIECES)?,
            );
            let (w0, w1) = match s.weights() {
                Some(w) => (
                    *w.get(p.0, p.1).ok_or(PIECES)?,
                    *w.get(q.0, q.1).ok_or(PIECES)?,
                ),
                None => (1.0, 1.0),
            };
            kept &= w0 == w1;
            least = least.min(w0).min(w1);
            let (h0, h1) = (
                *stored.get(p.0, p.1).ok_or(PIECES)?,
                *stored.get(q.0, q.1).ok_or(PIECES)?,
            );
            farthest = p0.iter().chain(&p1).fold(farthest, |m, x| m.max(x.abs()));
            let mut ends = [(h0, w0); 2];
            for (end, x) in ends.iter_mut().zip([lo, hi]) {
                let (a, b) = factors(x);
                let w = if w0 == w1 { w0 } else { a * w0 + b * w1 };
                if !(w.is_finite() && w > 0.0) {
                    return Err(edit(NurbsError::Weight {
                        index: p.0.max(p.1),
                        weight: w,
                    }));
                }
                *end = (mix(&h0, &h1, |x, y| a * x + b * y), w);
                largest = largest.max(
                    w0.abs().max(w1.abs())
                        * p0.iter().chain(&p1).fold(1.0f64, |m, x| m.max(x.abs())),
                );
            }
            for ((i, j), (pt, w)) in [p, q].into_iter().zip(ends) {
                if !pt.iter().all(|x| x.is_finite()) {
                    return Err(edit(NurbsError::PointNotFinite { index: i.max(j) }));
                }
                *points.row_mut(i).and_then(|r| r.get_mut(j)).ok_or(PIECES)? = pt;
                if let Some(ws) = weights.as_mut() {
                    *ws.row_mut(i).and_then(|r| r.get_mut(j)).ok_or(PIECES)? = w;
                }
            }
        }
        let knots = KnotVector::new(1, vec![lo, lo, hi, hi]).map_err(edit)?;
        let (u, v) = match ruled {
            ParamAxis::U => (knots, s.knot_vector(ParamAxis::V).clone()),
            ParamAxis::V => (s.knot_vector(ParamAxis::U).clone(), knots),
        };
        let mut periods = s.periods();
        if let Some(p) = periods.get_mut(match ruled {
            ParamAxis::U => 0,
            ParamAxis::V => 1,
        }) {
            *p = None;
        }
        // an end moved out is new points; one that stays is the old points, bit for bit
        let sides = s.kept_sides(ruled, [lo == s0, hi == s1]);
        let run_on = match weights {
            Some(w) => Self::remade_homogeneous(u, v, points, w, sides),
            None => Self::remade(u, v, points, None, sides),
        }?
        .with_periods_of(periods);
        let grown = run_on.clone().with_poles_of(&s);
        let moved = grown.moved_from(&run_on);
        // each new coordinate is a combination of two old ones with factors summing in size
        // to `reach`, rounded in the factors, the products and the sum, and by half the
        // least subnormal in each product under the normal range: the old ones are the net's own,
        // so no loss in them is carried out by `reach`; a side written as its pole moves it by `moved`
        let rounding = 16.0 * f64::EPSILON * reach * largest + f64::from_bits(8) + 2.0 * moved;
        // the same on a point, a product's loss under the normal range and a pole's move divided by
        // its weight
        let points =
            16.0 * f64::EPSILON * reach * farthest + (f64::from_bits(8) + 2.0 * moved) / least;
        Ok((grown, reach * bound + rounding, kept.then_some(points)))
    }

    /// The same surface traversed the other way along `axis`, with that parameter negated:
    /// `S'(-u, v) = S(u, v)` along u, `S'(u, -v) = S(u, v)` along v, on the domain with that
    /// interval negated, as [`NurbsCurve::reversed`](scx_nurbs::NurbsCurve::reversed) does
    /// for a curve (research 63 §3.9). The knots of `axis` are negated in reverse order
    /// ([`KnotVector::negated`](scx_nurbs::KnotVector::negated)) and the net's lines along `axis` reversed. The normal
    /// `∂S/∂u × ∂S/∂v` flips.
    ///
    /// Negation does not round, so the knots, points and weights are kept exactly, the edit is
    /// total, and reversing twice gives the surface back bit for bit. The pin's
    /// `Surface::reversed` reflects about the first and last knots (`U[0] + U[m] - t`), which
    /// rounds each knot and can merge one with a neighbour; this follows the curves instead.
    #[must_use]
    pub fn reversed(&self, axis: ParamAxis) -> Self {
        let knots = self.knot_vector(axis).negated();
        let (u, v) = match axis {
            ParamAxis::U => (knots, self.knot_vector(ParamAxis::V).clone()),
            ParamAxis::V => (self.knot_vector(ParamAxis::U).clone(), knots),
        };
        let rational = self
            .weights()
            .zip(self.weighted_points())
            .map(|(w, wp)| (flip(w, axis), flip(wp, axis)));
        let [u0, u1, v0, v1] = *self.side_origins();
        let sides = match axis {
            ParamAxis::U => [u1, u0, v0, v1],
            ParamAxis::V => [u0, u1, v1, v0],
        };
        Self::from_valid_parts(u, v, flip(self.points(), axis), rational, sides)
            .with_periods_of(self.periods())
    }

    /// This surface on the knot spans of `axis` that `[lo, hi]` meets: those spans' knots and
    /// the lines of the net they read, the other direction whole. On `[lo, hi]` it is the same
    /// surface. An end of `[lo, hi]` strictly inside the domain lies strictly inside the
    /// piece's domain too, and [`Self::split`] there splits the lines the piece keeps bit for
    /// bit as it splits them on the whole surface (Boehm's insertion reads only the knots and
    /// points about the span it inserts in); an end at or past the domain's keeps that end of
    /// the surface as it is. So a small box of a surface of many spans is cut out without
    /// editing every line. `None` where `[lo, hi]` meets every span: the piece is the surface.
    ///
    /// Errs with [`NurbsSurfaceError::Edit`] when an end is not finite or `hi <= lo`.
    pub fn spans(&self, axis: ParamAxis, lo: f64, hi: f64) -> Result<Option<Self>> {
        let mut over = [None, None];
        if let Some(slot) = over.get_mut(axis_index(axis)) {
            *slot = Some((lo, hi));
        }
        self.spans_both(over)
    }

    /// [`Self::spans`] along u and v at once, `over` by axis (`None`: that direction whole),
    /// the net copied once: bit for bit [`Self::spans`] along u then along v. A long surface
    /// cut along its short direction first copied every line of the long one (a swept tube of
    /// 888 spans, row PF3327: 4.3% of its Boolean was that copy). `None` where neither
    /// direction drops a span. A direction that keeps every line keeps its period, as in
    /// [`Self::split`].
    ///
    /// Errs as [`Self::spans`], u's first.
    pub fn spans_both(&self, over: [Option<(f64, f64)>; 2]) -> Result<Option<Self>> {
        let [u, v] = [ParamAxis::U, ParamAxis::V].map(|axis| {
            over.get(axis_index(axis))
                .copied()
                .flatten()
                .map(|(lo, hi)| self.span_lines(axis, lo, hi))
                .transpose()
                .map(Option::flatten)
        });
        let (u, v) = (u?, v?);
        if u.is_none() && v.is_none() {
            return Ok(None);
        }
        let [pu, pv] = self.periods();
        let kept = [pu.filter(|_| u.is_none()), pv.filter(|_| v.is_none())];
        let whole = |axis: ParamAxis| {
            let n = self.knot_vector(axis).point_count();
            (0..n, self.knot_vector(axis).clone())
        };
        let (rows, u) = u.unwrap_or_else(|| whole(ParamAxis::U));
        let (cols, v) = v.unwrap_or_else(|| whole(ParamAxis::V));
        // the sides of this net that are the piece's
        let ends = [
            rows.start == 0,
            rows.end == self.points().nrows(),
            cols.start == 0,
            cols.end == self.points().ncols(),
        ];
        let points = self
            .points()
            .block(rows.clone(), cols.clone())
            .ok_or(PIECES)?;
        let rational = match self.weights().zip(self.weighted_points()) {
            None => None,
            Some((w, wp)) => Some((
                w.block(rows.clone(), cols.clone()).ok_or(PIECES)?,
                wp.block(rows, cols).ok_or(PIECES)?,
            )),
        };
        let mut sides = *self.side_origins();
        for (side, _) in sides.iter_mut().zip(ends).filter(|(_, end)| !end) {
            *side = SideOrigin::Unstated;
        }
        let piece = Self::from_valid_parts(u, v, points, rational, sides);
        Ok(Some(piece.with_periods_of(kept)))
    }

    /// The lines of the net along `axis` (rows for u, columns for v) that the knot spans
    /// `[lo, hi]` meets read, with those spans' knots ([`Self::spans`]); `None` where that is
    /// every line.
    fn span_lines(
        &self,
        axis: ParamAxis,
        lo: f64,
        hi: f64,
    ) -> Result<Option<(core::ops::Range<usize>, KnotVector)>> {
        let knots = self.knot_vector(axis);
        let edit = |cause| NurbsSurfaceError::Edit { axis, cause };
        if !lo.is_finite() || !hi.is_finite() || lo >= hi {
            return Err(edit(NurbsError::EmptyDomain { at: lo }));
        }
        let (low, high) = knots.ends();
        let p = knots.degree();
        let n = knots.point_count();
        // The first point the span of `lo` from below reads, and the last of `hi`'s from above.
        let first = if lo <= low {
            0
        } else {
            knots
                .span(lo, Approach::Below)
                .map_err(edit)?
                .saturating_sub(p)
        };
        let last = if hi >= high {
            n - 1
        } else {
            knots.span(hi, Approach::Above).map_err(edit)?
        };
        if first == 0 && last == n - 1 {
            return Ok(None);
        }
        let kept = knots.knots().get(first..=last + p + 1).ok_or(PIECES)?;
        let cut = KnotVector::new(p, kept.to_vec()).map_err(edit)?;
        Ok(Some((first..last + 1, cut)))
    }

    /// The same surface with u and v exchanged, `S'(v, u) = S(u, v)` exactly (the pin's
    /// `swap_uv`): the knot vectors swap and the net is transposed. The normal flips.
    #[must_use]
    pub fn swapped(&self) -> Self {
        let rational = self
            .weights()
            .zip(self.weighted_points())
            .map(|(w, wp)| (w.transposed(), wp.transposed()));
        let [u0, u1, v0, v1] = *self.side_origins();
        Self::from_valid_parts(
            self.knot_vector(ParamAxis::V).clone(),
            self.knot_vector(ParamAxis::U).clone(),
            self.points().transposed(),
            rational,
            [v0, v1, u0, u1],
        )
        .with_periods_of([self.period(ParamAxis::V), self.period(ParamAxis::U)])
    }

    /// The same surface turned so that its side `side` is the side `u = u_min`, its first
    /// row of control points that side's and the rows counting away from it: `u_max` is
    /// [`Self::reversed`] along u, `v_min` [`Self::swapped`], `v_max` swapped then reversed
    /// along u. Exact: no value rounds. [`Self::unturned`] turns it back bit for bit.
    #[must_use]
    pub fn turned(&self, side: Boundary) -> Self {
        match side {
            Boundary::UMin => self.clone(),
            Boundary::UMax => self.reversed(ParamAxis::U),
            Boundary::VMin => self.swapped(),
            Boundary::VMax => self.swapped().reversed(ParamAxis::U),
        }
    }

    /// [`Self::turned`] undone: the surface a turned one (edited or not) came from.
    #[must_use]
    pub fn unturned(&self, side: Boundary) -> Self {
        match side {
            Boundary::UMin => self.clone(),
            Boundary::UMax => self.reversed(ParamAxis::U),
            Boundary::VMin => self.swapped(),
            Boundary::VMax => self.reversed(ParamAxis::U).swapped(),
        }
    }

    /// The control points of `side`, in order.
    fn side(&self, side: Boundary) -> impl Iterator<Item = Control<D>> + Clone {
        side_cells((self.points().nrows(), self.points().ncols()), side)
            .filter_map(|(i, j)| self.control(i, j))
    }

    /// The control point at `(i, j)`.
    fn control(&self, i: usize, j: usize) -> Option<Control<D>> {
        let p = *self.points().get(i, j)?;
        Some(match self.weights().zip(self.weighted_points()) {
            Some((ws, wp)) => (p, *wp.get(i, j)?, *ws.get(i, j)?),
            None => (p, p, 1.0),
        })
    }

    /// The point each side is, by [`Boundary::ALL`]'s order, where this net shows or carries it (row
    /// `PF7215`): the point carried from the net it was made of ([`Self::with_poles_of`]); or its control
    /// points are equal, and its stored homogeneous points that point times their weights, rounded; or
    /// its stored homogeneous points are proportional exactly, and the point is their quotient, rounded.
    ///
    /// Each side along u shares a corner with each along v. Where one of either is a point all are one,
    /// and have one number: the carried one, else that of equal points, else a quotient, the first by
    /// that order.
    ///
    /// None at all where the net could not be written with these points: a product with a weight between
    /// the side's least and greatest leaves the range its rounding is relative in; or a side that is no
    /// point would become one by its new corner. Both are asked of this net alone, so that the pieces cut
    /// from it are all written with the same points.
    fn known_poles(&self) -> [Option<[f64; D]>; 4] {
        let shape = (self.points().nrows(), self.points().ncols());
        let [on_u, on_v] = [ParamAxis::U, ParamAxis::V].map(|a| self.knot_vector(a).is_clamped());
        let mut found = [None; 4];
        for ((to, side), origin) in found.iter_mut().zip(Boundary::ALL).zip(self.side_origins()) {
            let clamped = match side {
                Boundary::UMin | Boundary::UMax => on_u,
                Boundary::VMin | Boundary::VMax => on_v,
            };
            if !clamped {
                continue;
            }
            *to = match *origin {
                SideOrigin::Point(p) => Some((p, 0_u8)),
                SideOrigin::Unstated => {
                    one_point(&self.side(side)).map(|(p, equal)| (p, 2 - u8::from(equal)))
                }
                // an estimate stays one, whatever its numbers round to
                SideOrigin::Older => None,
            };
        }
        if found == [None; 4] {
            return [None; 4];
        }
        let along_u = |side: Boundary| matches!(side, Boundary::UMin | Boundary::UMax);
        let any = |u: bool| {
            found
                .iter()
                .zip(Boundary::ALL)
                .any(|(p, side)| p.is_some() && along_u(side) == u)
        };
        if any(true) && any(false) {
            let common = found
                .iter()
                .flatten()
                .min_by_key(|(_, kind)| *kind)
                .copied();
            for to in found.iter_mut().filter(|to| to.is_some()) {
                *to = common;
            }
        }
        let points = found.map(|side| side.map(|(p, _)| p));
        let in_range = points.iter().zip(Boundary::ALL).all(|(p, side)| {
            let (Some(p), true) = (p, self.is_rational()) else {
                return true;
            };
            let (lo, hi) = self
                .side(side)
                .fold((f64::INFINITY, 0.0_f64), |(lo, hi), (_, _, w)| {
                    (lo.min(w), hi.max(w))
                });
            // a new weight is a mean of the side's, to a rounding of theirs
            p.iter().all(|&x| {
                product_and_error(x, 0.5 * lo).is_some() && product_and_error(x, 2.0 * hi).is_some()
            })
        });
        let end_at = |side: Boundary, corner: usize| match (along_u(side), corner) {
            (true, 0) => points[2],
            (true, _) => points[3],
            (false, 0) => points[0],
            (false, _) => points[1],
        };
        let closes = Boundary::ALL.into_iter().zip(points).any(|(side, p)| {
            if p.is_some() || one_point(&self.side(side)).is_some() {
                return false;
            }
            let last = side_cells(shape, side).count().saturating_sub(1);
            one_point(&self.side(side).enumerate().map(|(k, (p, x, w))| {
                let corner = (k == 0 || k == last).then(|| end_at(side, k)).flatten();
                corner.map_or((p, x, w), |a| written(&a, w))
            }))
            .is_some()
        });
        if in_range && !closes {
            points
        } else {
            [None; 4]
        }
    }

    /// This net, an edit of `source` on its parameters or a piece of it, with each side of it that is a
    /// side of `source`, or a part of one, kept the point it is there ([`Self::known_poles`], row
    /// `PF7215`). An edit combines the homogeneous points and the weights each with its own rounding, so
    /// such a side came out as points a rounding apart: a very short edge, with a direction of its own and
    /// no pole.
    ///
    /// Every control point of the side becomes `source`'s point `A`, and its homogeneous point the rounded
    /// product of `A` with the weight here. The weights and everything off the side stay as they are: there a
    /// control point is the rounded quotient of its homogeneous point, and a record tells the two apart by
    /// the side's own word ([`SideOrigin::Point`]; row `PF8721`). The net carries `A` itself: a cut of it is
    /// written with the same number, and its pole is read as `A` ([`crate::pole_factor`]).
    ///
    /// Two pieces of `source` have the same numbers along a line both end at, wherever the cuts alone gave
    /// them the same: its control point on such a side, a corner of both, is written from the same `A` and
    /// the same weight in each, whatever else either was cut by. So write the pole last, never between
    /// two cuts.
    ///
    /// **How far a corner moves.** With `u` the unit roundoff, `A w` for the weight here is within `4 u |A| w`
    /// of the homogeneous point written: two roundings, and two more on a side whose own point is another
    /// number for the point it shares. What the cut gave was within its own rounding, so the two differ
    /// by no more than those together: `crate::pole_factor::insertion_gap` holds both.
    #[must_use]
    pub fn with_poles_of(self, source: &Self) -> Self {
        if self == *source {
            return self.with_side_origins(*source.side_origins());
        }
        let mut points = source.known_poles();
        let mut older = source.side_origins().map(SideOrigin::older);
        for ((to, older), side) in points.iter_mut().zip(&mut older).zip(Boundary::ALL) {
            let ends = |s: &Self| match side {
                Boundary::UMin => s.knot_vector(ParamAxis::U).ends().0,
                Boundary::UMax => s.knot_vector(ParamAxis::U).ends().1,
                Boundary::VMin => s.knot_vector(ParamAxis::V).ends().0,
                Boundary::VMax => s.knot_vector(ParamAxis::V).ends().1,
            };
            if ends(&self) != ends(source) {
                (*to, *older) = (None, SideOrigin::Unstated);
            }
        }
        let made = if points == [None; 4] {
            self
        } else {
            self.written_with(points).unwrap_or(self)
        };
        let sides = made.sides_with(older);
        made.with_side_origins(sides)
    }

    /// This net with each side the point `points` states for it, by [`Boundary::ALL`]'s order, as the
    /// writer of a record knew it ([`SideOrigin::Point`], row `PF7215`). It is the writer's word: a net
    /// whose side is a very short edge can have the same numbers. The side's control points become the point,
    /// which their homogeneous points round to; no homogeneous point changes. What the numbers contradict is
    /// dropped, the net unchanged: a side whose direction does not end clamped, a point that is not
    /// finite, a product with a weight of the side that leaves the range its rounding is relative in,
    /// or a stored homogeneous point that is not the point times its weight, rounded. All four are
    /// dropped where two that share a corner are not one point.
    #[must_use]
    pub fn with_stated_points(self, points: [Option<[f64; D]>; 4]) -> Self {
        let mut sides = [SideOrigin::Unstated; 4];
        for ((to, side), point) in sides.iter_mut().zip(Boundary::ALL).zip(points) {
            let Some(a) = point else { continue };
            let holds = self.ends_clamped(side)
                && a.iter().all(|x| x.is_finite())
                && self.side(side).all(|(_, x, w)| {
                    x == a.map(|c| c * w)
                        && (!self.is_rational()
                            || a.iter().all(|&c| product_and_error(c, w).is_some()))
                });
            if holds {
                *to = SideOrigin::Point(a);
            }
        }
        let [u0, u1, v0, v1] = sides.map(SideOrigin::point);
        let apart = [u0, u1].into_iter().flatten().any(|a| {
            let mut across = [v0, v1].into_iter().flatten();
            across.any(|b| a != b)
        });
        if apart {
            sides = [SideOrigin::Unstated; 4];
        }
        let mut net = self;
        let shape = (net.points().nrows(), net.points().ncols());
        for (side, origin) in Boundary::ALL.into_iter().zip(sides) {
            if let SideOrigin::Point(a) = origin {
                for (i, j) in side_cells(shape, side) {
                    net.set_point(i, j, a);
                }
            }
        }
        net.with_side_origins(sides)
    }

    /// [`Self::with_stated_points`] for the sides `stated` to be points, and [`SideOrigin::Older`] kept
    /// where stated: what a record of a net states of its sides, read back.
    #[must_use]
    pub fn with_stated_sides(self, stated: [SideOrigin<D>; 4]) -> Self {
        let net = self.with_stated_points(stated.map(SideOrigin::point));
        let mut sides = net.sides_with(stated);
        for (to, side) in sides.iter_mut().zip(Boundary::ALL) {
            if *to == SideOrigin::Older && !net.ends_clamped(side) {
                *to = SideOrigin::Unstated;
            }
        }
        net.with_side_origins(sides)
    }

    /// What is known of the sides here, and [`SideOrigin::Older`] where nothing is and `other` has it.
    fn sides_with(&self, other: [SideOrigin<D>; 4]) -> [SideOrigin<D>; 4] {
        let mut sides = *self.side_origins();
        for (side, other) in sides.iter_mut().zip(other) {
            if *side == SideOrigin::Unstated {
                *side = other.older();
            }
        }
        sides
    }

    /// This net, read from a file that does not state which sides are points, with each side that is
    /// one point to `gamma(32)`, does not show itself exactly and has no word of its own marked
    /// [`SideOrigin::Older`]: the sides an older kernel read as points (row `PF7215`), and those a net
    /// from another system may have (row `PF8525`). A side wider than that is the edge it is. No number
    /// changes.
    #[must_use]
    pub fn with_older_sides(self) -> Self {
        let mut sides = *self.side_origins();
        for (to, side) in sides.iter_mut().zip(Boundary::ALL) {
            if *to == SideOrigin::Unstated
                && self.ends_clamped(side)
                && one_point(&self.side(side)).is_none()
                && near_point(&self.side(side))
            {
                *to = SideOrigin::Older;
            }
        }
        self.with_side_origins(sides)
    }

    /// The most any homogeneous coordinate of this net, `other` with sides written as points
    /// ([`Self::with_poles_of`]), differs from `other`'s, rounded up.
    fn moved_from(&self, other: &Self) -> f64 {
        let of = |s: &Self| s.weighted_points().unwrap_or_else(|| s.points()).clone();
        let (now, was) = (of(self), of(other));
        let apart = (now.points().iter().flatten()).zip(was.points().iter().flatten());
        apart
            .filter(|(a, b)| a != b)
            .fold(0.0_f64, |m, (a, b)| m.max(round_up((a - b).abs())))
    }

    /// Whether the direction across `side` ends clamped: the net's line there is then the side.
    fn ends_clamped(&self, side: Boundary) -> bool {
        self.knot_vector(side.along().opposite()).is_clamped()
    }

    /// This net with each side the point `points` has for it ([`Self::with_poles_of`]), and carrying it.
    /// `None` only for a number that is not finite.
    fn written_with(&self, points: [Option<[f64; D]>; 4]) -> Option<Self> {
        let (rows, cols) = (self.points().nrows(), self.points().ncols());
        let pole = |i: usize, j: usize| {
            let on = [i == 0, i + 1 == rows, j == 0, j + 1 == cols];
            on.into_iter()
                .zip(points)
                .find_map(|(on, p)| p.filter(|_| on))
        };
        let (mut at, mut stored) = (Vec::new(), Vec::new());
        for i in 0..rows {
            for j in 0..cols {
                let (p, x, w) = self.control(i, j)?;
                let (p, x, _) = pole(i, j).map_or((p, x, w), |a| written(&a, w));
                at.push(p);
                stored.push(x);
            }
        }
        if !at.iter().chain(&stored).flatten().all(|x| x.is_finite()) {
            return None;
        }
        let rational = match self.weights() {
            Some(ws) => Some((ws.clone(), Net::new(rows, cols, stored).ok()?)),
            None => None,
        };
        // a corner of a side of its own may have changed
        let mut sides = self.side_origins().map(SideOrigin::older);
        for (to, p) in sides.iter_mut().zip(points) {
            *to = p.map_or(*to, SideOrigin::Point);
        }
        let knots = |axis| self.knot_vector(axis).clone();
        let to = Self::from_valid_parts(
            knots(ParamAxis::U),
            knots(ParamAxis::V),
            Net::new(rows, cols, at).ok()?,
            rational,
            sides,
        );
        Some(to.with_periods_of(self.periods()))
    }

    /// The surfaces `N` edits of the lines along `axis` give: the lines as
    /// [`CompatibleCurves`], edited together. `ends` is, for each, whether its low and its high end along
    /// `axis` are this surface's ([`Self::kept_sides`]).
    pub(crate) fn edit_lines<const N: usize>(
        &self,
        axis: ParamAxis,
        ends: [[bool; 2]; N],
        edit: impl Fn(
            &CompatibleCurves<D>,
        ) -> core::result::Result<[CompatibleCurves<D>; N], NurbsError>,
    ) -> Result<[Self; N]> {
        let edited =
            edit(&self.lines(axis)?).map_err(|cause| NurbsSurfaceError::Edit { axis, cause })?;
        let mut out = Vec::with_capacity(N);
        for (lines, ends) in edited.into_iter().zip(ends) {
            out.push(self.with_lines(axis, lines, ends)?);
        }
        out.try_into().map_err(|_| PIECES)
    }

    /// The lines of the net along `axis` (the rows along v, the columns along u) as curves.
    pub(crate) fn lines(&self, axis: ParamAxis) -> Result<CompatibleCurves<D>> {
        self.lines_of(axis, 0..self.lines_along(axis).0)
    }

    /// How many lines the net has along `axis`, and the points of each.
    fn lines_along(&self, axis: ParamAxis) -> (usize, usize) {
        let (rows, cols) = (self.points().nrows(), self.points().ncols());
        match axis {
            ParamAxis::U => (cols, rows),
            ParamAxis::V => (rows, cols),
        }
    }

    /// [`Self::lines`], `some` of them.
    fn lines_of(
        &self,
        axis: ParamAxis,
        some: core::ops::Range<usize>,
    ) -> Result<CompatibleCurves<D>> {
        let (knots, count) = (self.knot_vector(axis).clone(), some.len());
        match (self.weighted_points(), self.weights()) {
            (Some(wp), Some(w)) => CompatibleCurves::from_homogeneous(
                knots,
                count,
                line_values(wp, axis, some.clone()),
                line_values(w, axis, some),
            ),
            _ => CompatibleCurves::new(knots, count, line_values(self.points(), axis, some), None),
        }
        .map_err(|_| LINE)
    }

    /// What is left of what is known of the sides where the lines along `axis` are written anew, each
    /// coordinate with its own rounding: [`SideOrigin::Older`] on the sides along `axis`, and on those across
    /// it where `ends` (low, high) says that end is still this surface's. A side known to be a point is
    /// no longer its products; [`Self::with_poles_of`] writes it again.
    pub(crate) fn kept_sides(&self, axis: ParamAxis, ends: [bool; 2]) -> [SideOrigin<D>; 4] {
        let [lo, hi] = ends;
        let kept = match axis {
            ParamAxis::U => [lo, hi, true, true],
            ParamAxis::V => [true, true, lo, hi],
        };
        let mut sides = self.side_origins().map(SideOrigin::older);
        for (side, _) in sides.iter_mut().zip(kept).filter(|(_, kept)| !kept) {
            *side = SideOrigin::Unstated;
        }
        sides
    }

    /// This surface with its lines along `axis` replaced by `lines` (the knots of the other
    /// direction kept), `ends` as [`Self::kept_sides`] has it.
    pub(crate) fn with_lines(
        &self,
        axis: ParamAxis,
        lines: CompatibleCurves<D>,
        ends: [bool; 2],
    ) -> Result<Self> {
        let sides = self.kept_sides(axis, ends);
        let count = lines.count();
        let (knots, points, rational) = lines.into_parts();
        let n = knots.point_count();
        let points = line_net(count, n, points, axis)?;
        let rational = match rational {
            None => None,
            Some(h) => Some((
                line_net(count, n, h.weights, axis)?,
                line_net(count, n, h.weighted, axis)?,
            )),
        };
        let (u, v) = match axis {
            ParamAxis::U => (knots, self.knot_vector(ParamAxis::V).clone()),
            ParamAxis::V => (self.knot_vector(ParamAxis::U).clone(), knots),
        };
        Ok(Self::from_valid_parts(u, v, points, rational, sides))
    }

    /// Whether `points`, a net of this one's shape, has this net's own on `side`.
    pub(crate) fn same_side(&self, points: &Net<[f64; D]>, side: Boundary) -> bool {
        let own = self.points();
        side_cells((own.nrows(), own.ncols()), side).all(|(i, j)| own.get(i, j) == points.get(i, j))
    }
}

impl NurbsSurface<3> {
    /// This net with each side the point `points` has for it, by [`Boundary::ALL`]'s order, and the most any
    /// point of the surface moves by it: a fit whose source is a point along a side, its own control points
    /// there apart by the fit's roundings (row `PF9135`). `None` where no side is written: a side whose
    /// direction does not end clamped is none, nor is a net whose numbers leave their range; and where two
    /// sides that share a corner are to be two points.
    ///
    /// The surface is the numerators, convex combinations of the homogeneous points, over the weights,
    /// which stay: three coordinates each moved by at most `m` move a point by at most `sqrt 3 m` over the
    /// least weight, taken as `2 m`.
    #[must_use]
    pub fn with_sides_written(&self, points: [Option<[f64; 3]>; 4]) -> Option<(Self, f64)> {
        let mut points = points;
        for (to, side) in points.iter_mut().zip(Boundary::ALL) {
            if !self.ends_clamped(side) {
                *to = None;
            }
        }
        let [u0, u1, v0, v1] = points;
        let apart = [u0, u1].into_iter().flatten().any(|a| {
            let mut across = [v0, v1].into_iter().flatten();
            across.any(|b| a != b)
        });
        if points == [None; 4] || apart {
            return None;
        }
        let made = self.written_with(points)?;
        let least = (self.weights()).map_or(1.0, |w| {
            w.points().iter().fold(f64::INFINITY, |m, &w| m.min(w))
        });
        let moved = round_up(2.0 * made.moved_from(self) / least);
        (least > 0.0 && moved.is_finite()).then_some((made, moved))
    }

    /// The surface mapped by the affine map `a`, `S'(u, v) = a(S(u, v))` (the pin's
    /// `Surface::transform`): each control point mapped, the weights and knots kept. A
    /// NURBS surface is an affine combination of its control points, so this is the mapped
    /// surface exactly, up to one rounding of each mapped point; the normal flips when `a`
    /// reverses orientation. The parameters are the same, so a period
    /// ([`NurbsSurface::with_period`]) is kept.
    ///
    /// Affine only: under a projective map the control points do not map the surface (the
    /// homogeneous points must be mapped, and the weights change). The pin takes a 4 × 4
    /// matrix and divides each mapped point by its own projective row, which is wrong for a
    /// projective matrix (21 §N, `bug:perspective-derivatives-wrong`).
    ///
    /// Errs with [`NurbsSurfaceError::AffineNotFinite`] (`Refused`) for a matrix with an
    /// infinite or NaN coefficient, and [`NurbsSurfaceError::Overflow`] (`Unsupported`)
    /// where a mapped point or its homogeneous point overflows.
    pub fn transformed(&self, a: &Affine) -> Result<Self> {
        if !a.is_finite() {
            return Err(NurbsSurfaceError::AffineNotFinite);
        }
        let map = |&[x, y, z]: &[f64; 3]| {
            let q = a.apply(Point3::new(x, y, z));
            [q.x, q.y, q.z]
        };
        let mut points = self.points().map(map);
        // A side known to be a point is that point's image: equal points, as the net shows itself then
        for (side, pole) in Boundary::ALL.into_iter().zip(self.pole_points()) {
            let Some(to) = pole.as_ref().map(map) else {
                continue;
            };
            for (i, j) in side_cells((points.nrows(), points.ncols()), side) {
                if let Some(p) = points.row_mut(i).and_then(|row| row.get_mut(j)) {
                    *p = to;
                }
            }
        }
        let not_finite = |p: &[f64; 3]| p.iter().any(|x| !x.is_finite());
        if let Some((row, col, _)) = points.find(not_finite) {
            return Err(NurbsSurfaceError::Overflow(NetCause::NotFinite {
                row,
                col,
            }));
        }
        let rational = match self.weights() {
            None => None,
            Some(w) => {
                let weighted = points.zip_map(w, |p, &w| p.map(|x| x * w));
                if let Some((row, col, _)) = weighted.find(not_finite) {
                    return Err(NurbsSurfaceError::Overflow(NetCause::WeightedNotFinite {
                        row,
                        col,
                    }));
                }
                Some((w.clone(), weighted))
            }
        };
        Ok(Self::from_valid_parts(
            self.knot_vector(ParamAxis::U).clone(),
            self.knot_vector(ParamAxis::V).clone(),
            points,
            rational,
            self.side_origins().map(SideOrigin::older),
        )
        .with_periods_of(self.periods()))
    }

    /// [`Self::transformed`], and a certified bound on how far it is, at any parameter of the knot
    /// domain, from this surface's exact image under `a`, and of no parameter past it, where a point
    /// is no convex combination of the control points (row `PF7671`): each homogeneous point stored here is
    /// mapped exactly (its vector by the linear part, its weight times the shift added) and
    /// enclosed, and the largest coordinate `b` it lies from the one stored there, the products with
    /// the weights included, moves a point by at most `sqrt(3) b` over the least weight: the two
    /// have the same weights, bit for bit. `None` where that is not finite.
    ///
    /// # Errors
    ///
    /// Those of [`Self::transformed`].
    pub fn transformed_within(&self, a: &Affine) -> Result<(Self, Option<f64>)> {
        let made = self.transformed(a)?;
        let of = |s: &Self| -> Vec<[f64; 3]> {
            let points = s.weighted_points().unwrap_or_else(|| s.points());
            points.points().to_vec()
        };
        let weights = self.weights().map(|w| w.points().to_vec());
        let (x, y, z, d) = (a.x_axis(), a.y_axis(), a.z_axis(), a.translation_part());
        let rows = [
            [x.x, y.x, z.x, d.x],
            [x.y, y.y, z.y, d.y],
            [x.z, y.z, z.z, d.z],
        ];
        let mut apart = 0.0_f64;
        for (i, (p, q)) in of(self).iter().zip(&of(&made)).enumerate() {
            let w = weights.as_ref().map_or(Some(1.0), |w| w.get(i).copied());
            let Some(w) = w else {
                return Ok((made, None));
            };
            for ([l, m, n, t], q) in rows.iter().zip(q) {
                let [px, py, pz] = p.map(Ivl::from);
                let exact = Ivl::from(*l) * px
                    + Ivl::from(*m) * py
                    + Ivl::from(*n) * pz
                    + Ivl::from(*t) * Ivl::from(w);
                let off = (exact - Ivl::from(*q)).mag();
                if !off.is_finite() {
                    return Ok((made, None));
                }
                apart = apart.max(off);
            }
        }
        let least = self.weights().map_or(1.0, |w| {
            w.points().iter().copied().fold(f64::INFINITY, f64::min)
        });
        let within = (Ivl::from(norm3_upper([apart; 3])) / Ivl::from(least)).hi;
        Ok((made, (least > 0.0 && within.is_finite()).then_some(within)))
    }
}

impl NurbsSurface<3> {
    /// The surface moved by `-c` on the same parameters, its stored numerators kept
    /// ([`less_point`]), and how far at most a point of it lies from its exact place: a point is
    /// a mean of the control points, so the most any of them is off. [`Self::transformed`] forms
    /// `w P` again from the moved `P`, which far from the origin is another surface by the
    /// rounding of the stored `w P`.
    ///
    /// # Errors
    ///
    /// The surface's own cause where a moved point is not finite.
    pub fn less(&self, c: [f64; 3]) -> Result<(Self, f64)> {
        let mut off = 0.0_f64;
        let mut less = |h: [f64; 3], w: Option<f64>| {
            let (to, by) = less_point(h, w, c);
            off = off.max(by);
            to
        };
        let knots = |axis| self.knot_vector(axis).clone();
        let (u, v) = (knots(ParamAxis::U), knots(ParamAxis::V));
        let sides = self.side_origins().map(SideOrigin::older);
        let moved = match (self.weights(), self.weighted_points()) {
            (Some(w), Some(h)) => {
                let weighted = h.zip_map(w, |&h, &w| less(h, Some(w)));
                Self::remade_homogeneous(u, v, weighted, w.clone(), sides)?
            }
            _ => Self::remade(u, v, self.points().map(|&p| less(p, None)), None, sides)?,
        };
        Ok((moved.with_periods_of(self.periods()), off))
    }

    /// [`Self::less`], a side written as one point kept one: the side's control points `P` are
    /// one point bit for bit, but their stored `w P` each round, so moved by their numerators
    /// they part by the rounding of the far coordinates (`3e-11` at 229 m) and the surface has
    /// no pole there. Such a side is moved as its point is. The second value bounds from above how
    /// far a point of the moved surface lies from its exact place, as [`Self::less`]'s does: a
    /// point is a mean of the control points, so the most any of them is off, each rounded up.
    /// The third is whether a side was so moved; where none is, the rest is [`Self::less`]'s.
    ///
    /// # Errors
    ///
    /// The surface's own cause where a moved point is not finite.
    pub fn less_with_poles(&self, c: [f64; 3]) -> Result<(Self, f64, bool)> {
        let (moved, mut off) = self.less(c)?;
        let (Some(w), Some(h)) = (self.weights(), self.weighted_points()) else {
            // moved alike, points that are one stay one
            return Ok((moved, off, false));
        };
        let net = self.points();
        let (rows, cols) = (net.nrows(), net.ncols());
        let one = |mut side: Box<dyn Iterator<Item = Option<&[f64; 3]>> + '_>| {
            let first = side.next().flatten();
            first.is_some() && side.all(|p| p == first)
        };
        let row = |i: usize| one(Box::new((0..cols).map(move |j| net.get(i, j))));
        let col = |j: usize| one(Box::new((0..rows).map(move |i| net.get(i, j))));
        let (last_row, last_col) = (rows.saturating_sub(1), cols.saturating_sub(1));
        let carried = self.pole_points();
        let known = carried.map(|side| side.is_some());
        let equal = [row(0), row(last_row), col(0), col(last_col)];
        let sides =
            [0, 1, 2, 3].map(|k| known.get(k) == Some(&true) || equal.get(k) == Some(&true));
        if sides == [false; 4] {
            return Ok((moved, off, false));
        }
        let mut weighted = Vec::with_capacity(rows * cols);
        for i in 0..rows {
            for j in 0..cols {
                let (Some(&p), Some(&h), Some(&w), Some(&to)) = (
                    net.get(i, j),
                    h.get(i, j),
                    w.get(i, j),
                    moved.weighted_points().and_then(|m| m.get(i, j)),
                ) else {
                    return Ok((moved, off, false));
                };
                let on = [i == 0, i == last_row, j == 0, j == last_col];
                if !on.iter().zip(sides).any(|(on, one)| *on && one) {
                    weighted.push(to);
                    continue;
                }
                let p = on
                    .iter()
                    .zip(carried)
                    .find_map(|(on, side)| side.filter(|_| *on))
                    .unwrap_or(p);
                // the one point moved, and how far the stored numerator's exact place is from it
                let (mut to, mut by) = ([0.0; 3], [0.0; 3]);
                for ((((to, by), p), h), c) in to.iter_mut().zip(&mut by).zip(p).zip(h).zip(c) {
                    *to = (p - c) * w;
                    let (exact, err) = less_product(h, c, w);
                    *by = round_up(round_up((exact - *to).abs()) + err);
                }
                off = off.max(round_up(norm3_upper(by) / w));
                weighted.push(to);
            }
        }
        let weighted = Net::new(rows, cols, weighted)?;
        let knots = |axis| self.knot_vector(axis).clone();
        let (u, v) = (knots(ParamAxis::U), knots(ParamAxis::V));
        let sides = self.side_origins().map(|side| match side {
            SideOrigin::Point(p) => SideOrigin::Point(mix(&p, &c, |p, c| p - c)),
            other => other,
        });
        let moved = Self::remade_homogeneous(u, v, weighted, w.clone(), sides)?
            .with_periods_of(self.periods());
        Ok((moved, off, true))
    }
}

/// The values of `net` line after line along `axis`: its rows along v, its columns along u.
fn line_values<P: Clone>(net: &Net<P>, axis: ParamAxis, some: core::ops::Range<usize>) -> Vec<P> {
    match axis {
        ParamAxis::U if some == (0..net.ncols()) => net.transposed().into_points(),
        ParamAxis::U => some
            .flat_map(|j| (0..net.nrows()).filter_map(move |i| net.get(i, j).cloned()))
            .collect(),
        ParamAxis::V => {
            let cols = net.ncols();
            net.points()
                .get(some.start * cols..some.end * cols)
                .unwrap_or_default()
                .to_vec()
        }
    }
}

/// The net of `count` lines of `n` values each along `axis`, given line after line.
fn line_net<P: Clone>(count: usize, n: usize, values: Vec<P>, axis: ParamAxis) -> Result<Net<P>> {
    let lines = Net::new(count, n, values).map_err(|_| PIECES)?;
    Ok(match axis {
        ParamAxis::U => lines.transposed(),
        ParamAxis::V => lines,
    })
}

/// The net with its lines along `axis` reversed.
fn flip<P: Clone>(net: &Net<P>, axis: ParamAxis) -> Net<P> {
    match axis {
        ParamAxis::U => net.rows_reversed(),
        ParamAxis::V => net.columns_reversed(),
    }
}

impl NurbsSurface<3> {
    /// This surface with runs of its cubic spans along `axis` merged, where the merged surface
    /// stays within `tolerance` of this one at every parameter
    /// ([`CompatibleCurves::coarsened`]): `None` where `axis` is not cubic or no two spans merge.
    /// Over the same domain. The merged surface is near this one, not its image, so a period
    /// of this one is kept only where [`NurbsSurface::with_period`] proves it again on the
    /// merged net (PF827). Its [`Coarse::moved`] stretches are along `axis`.
    #[must_use]
    pub fn coarsened(&self, axis: ParamAxis, tolerance: f64) -> Option<Coarse<Self>> {
        let other = match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        if self.degree(axis) != 3 || self.knot_vector(axis).span_count() < 2 {
            return None;
        }
        let lines = self.lines(axis).ok()?;
        let c = lines.coarsened(Some(self.knot_vector(other)), tolerance)?;
        let mut shape = self.with_lines(axis, c.shape, [true; 2]).ok()?;
        for a in [ParamAxis::U, ParamAxis::V] {
            if self.period(a).is_some() {
                shape = shape.clone().with_period(a).unwrap_or(shape);
            }
        }
        Some(Coarse {
            shape,
            gap: c.gap,
            slope: c.slope,
            across: c.across,
            moved: c.moved,
        })
    }
}

/// `axis`'s index in a pair by axis, u first.
const fn axis_index(axis: ParamAxis) -> usize {
    match axis {
        ParamAxis::U => 0,
        ParamAxis::V => 1,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_base::hash::Rng;
    use scx_num::error::ErrorKind;
    use scx_num::fmath;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::KnotVector;
    use scx_testkit::data::SurfaceData;
    use scx_testkit::nurbs::{self as tk, Side};
    use scx_testkit::sample::{self, Knots, Spec, Weights};

    const AXES: [ParamAxis; 2] = [ParamAxis::U, ParamAxis::V];
    const ABOVE: (Side, Side) = (Side::Above, Side::Above);

    /// A side written as a point says how far the surface moves by it, in space, and two sides that
    /// share a corner are not written as two points (row `PF9135`).
    #[test]
    fn a_side_written_as_a_point_says_how_far_it_moves() {
        let kv = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let s = NurbsSurface::new(kv(), kv(), Net::new(2, 2, vec![[0.0; 3]; 4]).unwrap(), None);
        let s = s.unwrap();
        let one = Some([1.0; 3]);
        let (made, moved) = s.with_sides_written([one, None, None, None]).unwrap();
        assert!(
            made.points()
                .points()
                .iter()
                .take(2)
                .all(|p| *p == [1.0; 3])
        );
        assert!(3.0_f64.sqrt() <= moved && moved <= 2.1, "{moved}");
        assert!(s.with_sides_written([one, None, one, None]).is_some());
        let two = Some([2.0, 1.0, 1.0]);
        assert!(s.with_sides_written([one, None, two, None]).is_none());
        assert!(s.with_sides_written([None; 4]).is_none());
    }

    /// The first interior knot repeated `p + 1` times.
    fn has_break_in(p: usize, knots: &[f64]) -> bool {
        knots
            .iter()
            .filter(|&&k| k > 0.0 && k < 1.0)
            .any(|&k| knots.iter().filter(|&&x| x == k).count() > p)
    }

    fn has_break(d: &SurfaceData<3>) -> bool {
        has_break_in(d.degrees.0, &d.knots_u) || has_break_in(d.degrees.1, &d.knots_v)
    }

    /// Random surfaces without breaks, of every knot and weight kind; degrees 1 to 3 and 9.
    fn surfaces(seed: u64) -> Vec<SurfaceData<3>> {
        let mut rng = Rng::new(seed);
        let mut out = Vec::new();
        for (pu, pv) in [(1, 2), (2, 3), (3, 1), (9, 2)] {
            for knots in [Knots::Uniform, Knots::Clustered, Knots::Multiple] {
                for weights in [Weights::Unit, Weights::Moderate, Weights::NearZero] {
                    let spec = |degree| Spec {
                        degree,
                        count: degree + 3,
                        knots,
                    };
                    out.push(sample::surface(&mut rng, (spec(pu), spec(pv)), weights));
                }
            }
        }
        out.retain(|d| !has_break(d));
        out
    }

    fn build(d: &SurfaceData<3>) -> NurbsSurface<3> {
        let u = KnotVector::new(d.degrees.0, d.knots_u.clone()).unwrap();
        let v = KnotVector::new(d.degrees.1, d.knots_v.clone()).unwrap();
        let (rows, cols) = (u.point_count(), v.point_count());
        let points = Net::new(rows, cols, d.points.clone()).unwrap();
        let weights = d.weights.clone().map(|w| Net::new(rows, cols, w).unwrap());
        NurbsSurface::new(u, v, points, weights).unwrap()
    }

    /// The exact surface our stored form denotes: the homogeneous points as stored.
    fn exact(s: &NurbsSurface<3>) -> tk::Surface<3> {
        let degrees = (s.degree(ParamAxis::U), s.degree(ParamAxis::V));
        let (ku, kv) = (s.knots(ParamAxis::U), s.knots(ParamAxis::V));
        match (s.weighted_points(), s.weights()) {
            (Some(wp), Some(w)) => {
                tk::Surface::from_homogeneous(degrees, ku, kv, wp.points(), w.points())
            }
            _ => tk::Surface::new(degrees, ku, kv, s.points().points(), None),
        }
        .unwrap()
    }

    /// `|got - want| <= tol (1 + |want|)` for every coordinate.
    fn close(got: &[f64; 3], want: &[f64; 3], tol: f64) -> bool {
        got.iter()
            .zip(want)
            .all(|(g, w)| (g - w).abs() <= tol * (1.0 + w.abs()))
    }

    /// Our edit has the exact edit's knots, and its points within `tol`: for a rational
    /// surface the homogeneous points `(w P, w)`, relative to the largest weight. (A point
    /// whose weight is many orders below its neighbours' is ill-conditioned, as its share
    /// of the surface is small: `P = w P / w` amplifies the rounding of the combination.)
    fn matches(got: &NurbsSurface<3>, want: &SurfaceData<3>, tol: f64, what: &str) {
        assert_eq!(got.knots(ParamAxis::U), want.knots_u.as_slice(), "{what}");
        assert_eq!(got.knots(ParamAxis::V), want.knots_v.as_slice(), "{what}");
        match (got.weighted_points(), got.weights(), &want.weights) {
            (Some(gwp), Some(gw), Some(w)) => {
                let scale = w.iter().fold(0.0_f64, |m, &x| m.max(x));
                let homogeneous = want.points.iter().zip(w);
                for ((gp, gw), (p, w)) in gwp.points().iter().zip(gw.points()).zip(homogeneous) {
                    let wp = p.map(|x| x * w);
                    let ok = gp
                        .iter()
                        .zip(&wp)
                        .all(|(g, x)| (g - x).abs() <= tol * scale)
                        && (gw - w).abs() <= tol * scale;
                    assert!(ok, "{what}: {gp:?} {gw} vs {wp:?} {w}");
                }
            }
            (None, None, None) => {
                for (g, w) in got.points().points().iter().zip(&want.points) {
                    assert!(close(g, w, tol), "{what}: {g:?} vs {w:?}");
                }
            }
            (_, g, w) => panic!("{what}: weights {g:?} vs {w:?}"),
        }
    }

    /// `edited` is `original` at a few parameters spread over its domain (evaluated exactly
    /// from each stored form).
    fn same_surface(edited: &NurbsSurface<3>, original: &tk::Surface<3>, tol: f64, what: &str) {
        let e = exact(edited);
        let ((u0, u1), (v0, v1)) = e.domain();
        for (fu, fv) in [(0.0, 0.0), (0.3, 1.0), (0.71, 0.45), (1.0, 0.8)] {
            let uv = (u0 + fu * (u1 - u0), v0 + fv * (v1 - v0));
            let got = e.point(uv, ABOVE).unwrap().rounded;
            let want = original.point(uv, ABOVE).unwrap().rounded;
            assert!(
                close(&got, &want, tol),
                "{what} at {uv:?}: {got:?} vs {want:?}"
            );
        }
    }

    /// The parameters `t` of `axis` to edit at: inside the domain, and a knot when there
    /// is an interior one.
    fn parameters(s: &NurbsSurface<3>, axis: ParamAxis) -> Vec<f64> {
        let mut out = vec![0.37];
        out.extend(s.knots(axis).iter().copied().find(|&k| k > 0.0 && k < 1.0));
        out
    }

    fn exact_edit<T>(
        axis: ParamAxis,
        u: impl FnOnce() -> core::result::Result<T, tk::Error>,
        v: impl FnOnce() -> core::result::Result<T, tk::Error>,
    ) -> T {
        match axis {
            ParamAxis::U => u(),
            ParamAxis::V => v(),
        }
        .unwrap()
    }

    /// The pin's `assembly::clamped_lines`: a surface unclamped at both ends of both directions
    /// (a periodic one written with uniform knots, and a quadratic one on knots spread past
    /// its domain), rational or not, is clamped on the same domain and is the same surface
    /// there; a clamped surface comes back as it is.
    #[test]
    fn clamping_keeps_the_surface_on_its_domain() {
        let u = KnotVector::new(3, (-3..8).map(f64::from).collect()).unwrap();
        let v = KnotVector::new(2, vec![-1.0, -0.5, 0.0, 1.0, 1.5, 2.0]).unwrap();
        let (rows, cols) = (u.point_count(), v.point_count());
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for i in 0..rows {
            for j in 0..cols {
                let (x, y) = (i as f64, j as f64);
                points.push([x + 0.3 * y, 0.1 * x * y + y, 0.05 * x * x - 0.2 * y]);
                weights.push(1.0 + 0.25 * ((i + 2 * j) % 3) as f64);
            }
        }
        let net = Net::new(rows, cols, points).unwrap();
        for w in [None, Some(Net::new(rows, cols, weights).unwrap())] {
            let s = NurbsSurface::new(u.clone(), v.clone(), net.clone(), w).unwrap();
            let c = s.clamped().unwrap();
            for axis in AXES {
                assert!(c.knot_vector(axis).is_clamped());
                assert_eq!(c.knot_vector(axis).ends(), s.knot_vector(axis).ends());
            }
            same_surface(&c, &exact(&s), 1e-12, "clamped");
            assert_eq!(c.clamped().unwrap(), c);
        }
    }

    #[test]
    fn insertion_is_the_exact_insertion() {
        let mut edits = 0;
        // Degree 9 is the exact references' slow case; elevation covers it.
        for d in surfaces(1).iter().filter(|d| d.degrees.0 < 9) {
            let (s, truth) = (build(d), d.exact().unwrap());
            for axis in AXES {
                for t in parameters(&s, axis) {
                    let p = s.degree(axis);
                    let times = p - s.knot_vector(axis).multiplicity(t).min(p);
                    if times == 0 {
                        continue;
                    }
                    let i = s.insert_knot(axis, t, times).unwrap();
                    let want = exact_edit(
                        axis,
                        || truth.insert_knot_u(t, times),
                        || truth.insert_knot_v(t, times),
                    );
                    let what = format!("{s} insert {t} ×{times} along {axis}");
                    matches(&i, &want.rounded(), 1e-13, &what);
                    same_surface(&i, &truth, 1e-12, &what);
                    edits += 1;
                }
            }
        }
        assert!(edits > 20, "{edits}");
    }

    #[test]
    fn split_pieces_are_the_exact_pieces() {
        let mut edits = 0;
        for d in surfaces(2).iter().filter(|d| d.degrees.0 < 9).step_by(2) {
            let (s, truth) = (build(d), d.exact().unwrap());
            for axis in AXES {
                for t in parameters(&s, axis) {
                    let (l, r) = s.split(axis, t).unwrap();
                    let (wl, wr) = exact_edit(axis, || truth.split_u(t), || truth.split_v(t));
                    let what = format!("{s} split at {t} along {axis}");
                    matches(&l, &wl.rounded(), 1e-13, &what);
                    matches(&r, &wr.rounded(), 1e-13, &what);
                    same_surface(&l, &truth, 1e-12, &what);
                    same_surface(&r, &truth, 1e-12, &what);
                    edits += 1;
                }
            }
        }
        assert!(edits > 20, "{edits}");
    }

    /// A split paid in blocks, of one line or more, is the split, bit for bit: its points, weights and
    /// homogeneous points, what is known of its sides and its errors. It is paid by the points of
    /// the net, each block before it is cut, and ends where the payment does.
    #[test]
    fn a_split_paid_in_blocks_is_the_split() {
        let bits = |s: &NurbsSurface<3>| {
            let of = |n: &Net<[f64; 3]>| -> Vec<u64> {
                n.points()
                    .as_flattened()
                    .iter()
                    .map(|x| x.to_bits())
                    .collect()
            };
            let weights = s
                .weights()
                .map(|w| w.points().iter().map(|x| x.to_bits()).collect());
            let weights: Option<Vec<u64>> = weights;
            (of(s.points()), s.weighted_points().map(of), weights)
        };
        let mut edits = 0;
        for d in surfaces(3) {
            let s = build(&d);
            let size = s.points().points().len();
            for axis in AXES {
                for t in parameters(&s, axis).into_iter().chain([-1.0, f64::NAN]) {
                    let want = s.split(axis, t);
                    for most in [1, 2 * s.lines_along(axis).1, SPLIT_BLOCK] {
                        let mut asked = Vec::new();
                        let cut = s.split_in_blocks(axis, t, most, &mut |n| {
                            asked.push(n);
                            Ok::<_, ()>(())
                        });
                        let (l, r) = match (cut.unwrap(), &want) {
                            (Ok(cut), Ok(_)) => cut,
                            (cut, want) => {
                                assert_eq!(
                                    format!("{:?}", cut.err()),
                                    format!("{:?}", want.as_ref().err())
                                );
                                continue;
                            }
                        };
                        let (wl, wr) = want.as_ref().unwrap();
                        assert_eq!((&l, &r), (wl, wr));
                        assert_eq!((bits(&l), bits(&r)), (bits(wl), bits(wr)));
                        let sides = |s: &NurbsSurface<3>| format!("{:?}", s.side_origins());
                        assert_eq!((sides(&l), sides(&r)), (sides(wl), sides(wr)));
                        assert_eq!(asked.iter().sum::<usize>(), size);
                        for end in [0, asked.len() / 2, asked.len() - 1] {
                            let mut left = end;
                            let ended = s.split_in_blocks(axis, t, most, &mut |_| {
                                left = left.checked_sub(1).ok_or(end)?;
                                Ok(())
                            });
                            assert_eq!(ended.err(), Some(end));
                        }
                        edits += 1;
                    }
                }
            }
        }
        assert!(edits > 60, "{edits}");
    }

    /// The piece over `[lo, hi]` by splits, on the whole surface or on its spans there.
    fn cut(s: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64) -> NurbsSurface<3> {
        let (low, high) = s.knot_vector(axis).ends();
        let mut c = s.clone();
        if lo > low {
            c = c.split(axis, lo).unwrap().1;
        }
        if hi < high {
            c = c.split(axis, hi).unwrap().0;
        }
        c
    }

    /// Splitting a surface's spans over `[lo, hi]` is splitting the whole surface, bit for
    /// bit: ends at the domain's, at knots (repeated or not) and between them.
    #[test]
    fn spans_split_as_the_whole_surface() {
        let mut edits = 0;
        for d in surfaces(5) {
            let s = build(&d);
            for axis in AXES {
                let (low, high) = s.knot_vector(axis).ends();
                let mut at: Vec<f64> = s.knots(axis).to_vec();
                at.extend([0.37, 0.61, 0.123, 0.999]);
                at.sort_by(f64::total_cmp);
                at.dedup();
                for &lo in &at {
                    for &hi in at.iter().filter(|&&hi| lo < hi && low <= lo && hi <= high) {
                        let piece = s.spans(axis, lo, hi).unwrap().unwrap_or_else(|| s.clone());
                        assert_eq!(
                            cut(&piece, axis, lo, hi),
                            cut(&s, axis, lo, hi),
                            "{s} {axis} [{lo}, {hi}]"
                        );
                        edits += 1;
                    }
                }
            }
            assert!(s.spans(ParamAxis::U, 0.5, 0.5).is_err());
            assert!(s.spans(ParamAxis::V, f64::NAN, 0.5).is_err());
        }
        assert!(edits > 500, "{edits}");
    }

    /// Cutting both ways at once is cutting along u, then along v, bit for bit (row PF3327):
    /// the same knots and the same net, one way or both, with the same errors.
    #[test]
    fn spans_both_as_one_way_then_the_other() {
        let mut both = 0;
        for d in surfaces(5) {
            let s = build(&d);
            let at = |axis: ParamAxis| {
                let (low, high) = s.knot_vector(axis).ends();
                let mut at: Vec<f64> = s.knots(axis).to_vec();
                at.extend([0.37, 0.61, 0.123]);
                at.retain(|&t| low <= t && t <= high);
                at.sort_by(f64::total_cmp);
                at.dedup();
                let mut ranges: Vec<Option<(f64, f64)>> = vec![None];
                for (k, &lo) in at.iter().enumerate() {
                    ranges.extend(at.iter().skip(k + 1).map(|&hi| Some((lo, hi))));
                }
                ranges
            };
            for u in at(ParamAxis::U) {
                for v in at(ParamAxis::V) {
                    let mut one = s.clone();
                    let mut cut_any = false;
                    for (axis, r) in [(ParamAxis::U, u), (ParamAxis::V, v)] {
                        if let Some((lo, hi)) = r
                            && let Some(piece) = one.spans(axis, lo, hi).unwrap()
                        {
                            one = piece;
                            cut_any = true;
                        }
                    }
                    let got = s.spans_both([u, v]).unwrap();
                    assert_eq!(got.is_some(), cut_any, "{s} {u:?} {v:?}");
                    assert_eq!(got.unwrap_or_else(|| s.clone()), one, "{s} {u:?} {v:?}");
                    both += 1;
                }
            }
            assert!(s.spans_both([Some((0.5, 0.5)), None]).is_err());
            assert!(s.spans_both([None, Some((f64::NAN, 0.5))]).is_err());
            assert_eq!(s.spans_both([None, None]).unwrap(), None);
        }
        assert!(both > 500, "{both}");
    }

    type Pieces = (NurbsSurface<3>, NurbsSurface<3>);
    type Split = fn(&NurbsSurface<3>, ParamAxis, f64) -> Result<Pieces>;

    /// A box cut out of the spans it meets is the box cut out of the whole net, bit for bit, with either
    /// factors (row `PF11534`): the knots, the net, the weights, the periods and the sides.
    #[test]
    fn a_box_is_cut_as_the_whole_net_is() {
        let mut boxes = 0;
        for d in surfaces(5) {
            let s = build(&d);
            let ranges = |axis: ParamAxis| {
                let (low, high) = s.knot_vector(axis).ends();
                let mut at: Vec<f64> = s.knots(axis).to_vec();
                at.extend([0.37, 0.61, 0.123]);
                at.retain(|&t| low <= t && t <= high);
                at.sort_by(f64::total_cmp);
                at.dedup();
                let mut ranges = Vec::new();
                for (k, &lo) in at.iter().enumerate() {
                    ranges.extend(at.iter().skip(k + 1).map(|&hi| (lo, hi)));
                }
                ranges
            };
            let whole = |u: (f64, f64), v: (f64, f64), split: Split| {
                let mut c = s.clone();
                for (axis, (lo, hi)) in [(ParamAxis::U, u), (ParamAxis::V, v)] {
                    let (a, b) = s.knot_vector(axis).ends();
                    if a < lo {
                        c = split(&c, axis, lo).unwrap().1;
                    }
                    if hi < b {
                        c = split(&c, axis, hi).unwrap().0;
                    }
                }
                c
            };
            for u in ranges(ParamAxis::U) {
                for v in ranges(ParamAxis::V) {
                    let uv = Extent2d::from_bounds(u.0, v.0, u.1, v.1).unwrap();
                    let rounded = whole(u, v, NurbsSurface::split_rounded);
                    assert_eq!(s.restrict_rounded(&uv).unwrap(), rounded, "{s} {uv:?}");
                    assert_eq!(
                        s.restrict(&uv).unwrap(),
                        rounded.with_poles_of(&s),
                        "{s} {uv:?}"
                    );
                    let direct = whole(u, v, NurbsSurface::split_direct).with_poles_of(&s);
                    assert_eq!(s.restrict_direct(&uv).unwrap(), direct, "{s} {uv:?}");
                    boxes += 1;
                }
            }
        }
        assert!(boxes > 500, "{boxes}");
    }

    /// What a cut reads and copies hangs on its box, not on the net (row `PF11534`): one span each way of a
    /// cubic net of 3 by 600 spans with a knot at each end is cut out of 36 points, from its 3 618.
    #[test]
    fn a_small_box_of_a_long_net_is_cut_from_the_points_it_meets() {
        let knots = |spans: u32| {
            let inner = (0..=spans).map(f64::from);
            let ends = |x: f64| core::iter::repeat_n(x, 3);
            KnotVector::new(
                3,
                ends(0.0)
                    .chain(inner)
                    .chain(ends(f64::from(spans)))
                    .collect(),
            )
            .unwrap()
        };
        let (u, v) = (knots(3), knots(600));
        let (rows, cols) = (u.point_count(), v.point_count());
        let points = (0..rows * cols)
            .map(|k| [(k / cols) as f64, (k % cols) as f64, (k % 7) as f64])
            .collect();
        let s = NurbsSurface::new(u, v, Net::new(rows, cols, points).unwrap(), None).unwrap();
        assert_eq!(s.points().points().len(), 3_618);
        let uv = Extent2d::from_bounds(1.0, 300.0, 2.0, 301.0).unwrap();
        let met = s.met_by(&uv).unwrap().unwrap();
        assert_eq!(met.points().points().len(), 36);
        assert_eq!(s.restrict(&uv).unwrap().points().points().len(), 16);
    }

    /// A unit square tube along u, three spans long, round v once, with its period.
    fn tube() -> NurbsSurface<3> {
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let ring = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
        let points = [0.0, 1.0, 2.0, 3.0]
            .iter()
            .flat_map(|&z| ring.map(|[x, y]| [x, y, z]))
            .collect();
        let s = NurbsSurface::new(u, v, Net::new(4, 5, points).unwrap(), None).unwrap();
        s.with_period(ParamAxis::V).unwrap()
    }

    /// The tube lengthened along itself stays closed round, and is read past its cut as before; round it,
    /// it is open and runs on straight past its end.
    #[test]
    fn lengthening_keeps_the_period_of_the_other_direction() {
        let s = tube();
        let long = |to: [f64; 4]| {
            let to = Extent2d::from_bounds(to[0], to[1], to[2], to[3]).unwrap();
            s.lengthened(to).unwrap()
        };
        let at = |s: &NurbsSurface<3>, uv| s.point(uv, [Approach::Above; 2]).unwrap();
        let along = long([-1.0, 0.0, 4.0, 4.0]);
        assert_eq!(along.periods(), [None, Some(4.0)]);
        assert!(!along.steps_at_cut(ParamAxis::V));
        assert_eq!(at(&along, [4.0, 4.5]), [0.5, 0.0, 4.0]);
        let round = long([0.0, 0.0, 3.0, 5.0]);
        assert_eq!(round.periods(), [None, None]);
        assert_eq!(at(&round, [1.0, 4.5]), [0.0, -0.5, 1.0]);
        assert_eq!(long([-1.0, 0.0, 4.0, 5.0]).periods(), [None, None]);
        assert_eq!(long([1.0, 1.0, 2.0, 2.0]).periods(), s.periods());
    }

    /// Lines dropped along the tube leave it closed round; dropped round it, they open it.
    #[test]
    fn spans_keep_the_period_of_the_other_direction() {
        let s = tube();
        let along = s.spans(ParamAxis::U, 1.0, 1.5).unwrap().unwrap();
        assert_eq!(along.periods(), [None, Some(4.0)]);
        let round = s.spans(ParamAxis::V, 1.0, 1.5).unwrap().unwrap();
        assert_eq!(round.periods(), [None, None]);
        let both = s.spans_both([Some((1.0, 1.5)), Some((1.0, 1.5))]);
        assert_eq!(both.unwrap().unwrap().periods(), [None, None]);
    }

    /// New ends along the tube leave it closed round, new ends round it open it, and an end may
    /// not pass an inner knot or be moved on knots that are not clamped.
    #[test]
    fn with_ends_moves_the_ends_asked_alone() {
        let s = tube();
        let over =
            |u: [f64; 2], v: [f64; 2]| Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap();
        assert_eq!(s.with_ends(s.domain()).unwrap(), s);
        let along = s.with_ends(over([-0.5, 3.0], [0.0, 4.0])).unwrap();
        assert_eq!(along.knots(ParamAxis::U), [-0.5, -0.5, 1.0, 2.0, 3.0, 3.0]);
        assert_eq!(along.knots(ParamAxis::V), s.knots(ParamAxis::V));
        assert_eq!(along.points(), s.points());
        assert_eq!(along.periods(), [None, Some(4.0)]);
        let round = s.with_ends(over([0.0, 3.0], [0.0, 4.5])).unwrap();
        assert_eq!(round.periods(), [None, None]);
        assert!(s.with_ends(over([1.5, 3.0], [0.0, 4.0])).is_err());
        let loose = KnotVector::new(1, vec![-1.0, 0.0, 1.0, 2.0]).unwrap();
        let flat = vec![[0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]];
        let flat = Net::new(2, 2, flat).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = NurbsSurface::new(loose, v, flat, None).unwrap();
        assert_eq!(n.with_ends(n.domain()).unwrap(), n);
        assert_eq!(
            n.with_ends(over([-0.5, 1.0], [0.0, 1.0])),
            Err(NurbsSurfaceError::Edit {
                axis: ParamAxis::U,
                cause: NurbsError::Unclamped
            })
        );
    }

    /// Near-coincident knots among them (the curve elevation's knot removal no longer
    /// loses them).
    #[test]
    fn elevation_is_the_exact_elevation() {
        let mut edits = 0;
        for d in surfaces(3).iter().step_by(4) {
            let (s, truth) = (build(d), d.exact().unwrap());
            for axis in AXES {
                let e = s.elevate(axis, 1).unwrap();
                assert_eq!(e.degree(axis), s.degree(axis) + 1);
                let want = exact_edit(axis, || truth.elevate_u(1), || truth.elevate_v(1));
                let what = format!("{s} elevated along {axis}");
                let tol = 1e-12;
                matches(&e, &want.rounded(), tol, &what);
                same_surface(&e, &truth, tol, &what);
                edits += 1;
            }
        }
        assert!(edits > 8, "{edits}");
    }

    #[test]
    fn zero_edits_are_copies() {
        for d in surfaces(4).iter().step_by(5) {
            let s = build(d);
            for axis in AXES {
                assert_eq!(s.insert_knot(axis, 0.37, 0).unwrap(), s);
                assert_eq!(s.elevate(axis, 0).unwrap(), s);
                // still checked
                assert!(s.insert_knot(axis, 1.5, 0).is_err());
            }
        }
    }

    /// Negation is exact, so the reversed surface is the original exactly:
    /// `S'(-u, v) = S(u, v)` in rationals, from the other side of a break.
    #[test]
    fn reversal_negates_the_parameter_exactly() {
        let mut checked = 0;
        for d in surfaces(5).into_iter().step_by(2) {
            let s = build(&d);
            let truth = exact(&s);
            for axis in AXES {
                let r = s.reversed(axis);
                let d = s.domain();
                let want_domain = match axis {
                    ParamAxis::U => d.with_x_interval(d.x_interval().negated()),
                    ParamAxis::V => d.with_y_interval(d.y_interval().negated()),
                };
                assert!(r.domain().are_same(&want_domain));
                let negated: Vec<f64> = s.knots(axis).iter().rev().map(|k| -k).collect();
                assert_eq!(r.knots(axis), negated);
                assert_eq!(r.reversed(axis), s, "reversed twice");
                let er = exact(&r);
                for (fu, fv) in [(0.0, 0.0), (0.25, 0.5), (0.671_875, 1.0), (1.0, 0.125)] {
                    let (flipped, side) = match axis {
                        ParamAxis::U => ((-fu, fv), (Side::Below, Side::Above)),
                        ParamAxis::V => ((fu, -fv), (Side::Above, Side::Below)),
                    };
                    let got = er.point(flipped, ABOVE).unwrap();
                    let want = truth.point((fu, fv), side).unwrap();
                    assert_eq!(got.exact, want.exact, "{s} reversed along {axis}");
                }
            }
            checked += 1;
        }
        assert!(checked > 8, "{checked}");
    }

    /// The knots that had no reflected double form (a knot an ulp from the end, or
    /// `a + b` past the largest double) negate exactly.
    #[test]
    fn reversal_is_total() {
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        for (knots, n) in [
            (vec![0.0, 0.0, 1e-17, 1.0, 1.0], 3),
            (vec![1e308, 1e308, 1.5e308, 1.5e308], 2),
            (vec![-1.0, -0.5, 0.0, 0.3, 1.0, 1.25, 2.5], 4),
        ] {
            let degree = if n == 4 { 2 } else { 1 };
            let u = KnotVector::new(degree, knots.clone()).unwrap();
            let pts = (0..2 * n)
                .map(|k| [f64::from(k as u8), 0.5, -1.0])
                .collect();
            let s = NurbsSurface::new(u, v.clone(), Net::new(n, 2, pts).unwrap(), None).unwrap();
            let r = s.reversed(ParamAxis::U);
            let want: Vec<f64> = knots.iter().rev().map(|k| -k).collect();
            assert_eq!(r.knots(ParamAxis::U), want);
            assert_eq!(r.domain().x_interval(), s.domain().x_interval().negated());
            assert_eq!(r.reversed(ParamAxis::U), s);
        }
    }

    #[test]
    fn swapping_is_exact() {
        for d in surfaces(6).iter().step_by(4) {
            let s = build(d);
            let w = s.swapped();
            assert_eq!(w.swapped(), s);
            assert_eq!(w.knots(ParamAxis::U), s.knots(ParamAxis::V));
            assert_eq!(w.knots(ParamAxis::V), s.knots(ParamAxis::U));
            let (e, ew) = (exact(&s), exact(&w));
            for uv in [(0.0, 0.0), (0.3, 0.8), (1.0, 0.45)] {
                assert_eq!(
                    ew.point((uv.1, uv.0), ABOVE).unwrap().exact,
                    e.point(uv, ABOVE).unwrap().exact,
                    "{s}"
                );
            }
        }
    }

    #[test]
    fn transform_maps_the_surface() {
        let a =
            Affine::rotation(Point3::new(0.5, -1.0, 2.0), Vec3::new(1.0, 2.0, -0.5), 0.7).unwrap();
        let shear = Affine::from_axes(
            Vec3::new(2.0, 0.0, 0.0),
            Vec3::new(0.5, 1.0, 0.0),
            Vec3::new(0.0, -0.25, 3.0),
            Point3::new(1.0, 2.0, 3.0),
        );
        for d in surfaces(7).iter().step_by(4) {
            let s = build(d);
            assert_eq!(s.transformed(&Affine::IDENTITY).unwrap(), s);
            let e = exact(&s);
            for m in [a, shear] {
                let t = s.transformed(&m).unwrap();
                assert_eq!(t.weights(), s.weights());
                let et = exact(&t);
                for uv in [(0.0, 0.0), (0.3, 0.8), (1.0, 0.45)] {
                    let [x, y, z] = e.point(uv, ABOVE).unwrap().rounded;
                    let q = m.apply(Point3::new(x, y, z));
                    let got = et.point(uv, ABOVE).unwrap().rounded;
                    assert!(close(&got, &[q.x, q.y, q.z], 1e-13), "{s} at {uv:?}");
                }
            }
        }
    }

    #[test]
    fn transform_errors() {
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(2, 2, vec![[1e300, 0.0, 0.0]; 4]).unwrap();
        let w = Some(Net::new(2, 2, vec![1.0, 1.0, 1.0, 4.0]).unwrap());
        let s = NurbsSurface::new(u.clone(), u, net, w).unwrap();
        let nan = Affine::translation(Vec3::new(f64::NAN, 0.0, 0.0));
        assert_eq!(s.transformed(&nan), Err(NurbsSurfaceError::AffineNotFinite));
        let big = Affine::from_axes(
            Vec3::new(1e8, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Point3::new(0.0, 0.0, 0.0),
        );
        assert_eq!(
            s.transformed(&big),
            Err(NurbsSurfaceError::Overflow(NetCause::WeightedNotFinite {
                row: 1,
                col: 1
            }))
        );
        let shifted = Affine::translation(Vec3::new(f64::MAX, 0.0, 0.0));
        let e = s.transformed(&shifted).unwrap_err();
        assert_eq!(
            e,
            NurbsSurfaceError::Overflow(NetCause::NotFinite { row: 0, col: 0 })
        );
        assert_eq!(e.kind(), ErrorKind::Unsupported);
    }

    #[test]
    fn edit_errors_carry_the_curve_cause() {
        let d = &surfaces(8)[0];
        let s = build(d);
        let kinds = |r: Result<NurbsSurface<3>>| r.map(|_| ()).map_err(|e| e.kind());
        for axis in AXES {
            let e = s.insert_knot(axis, 1.5, 1).unwrap_err();
            assert!(
                matches!(e, NurbsSurfaceError::Edit { axis: a, cause: NurbsError::ParameterOutside { .. } } if a == axis),
                "{e:?}"
            );
            assert_eq!(e.kind(), ErrorKind::Refused);
            let p = s.degree(axis);
            assert_eq!(
                kinds(s.insert_knot(axis, 0.37, p + 1)),
                Err(ErrorKind::Refused)
            );
            assert_eq!(kinds(s.elevate(axis, 40)), Err(ErrorKind::Exhausted));
            assert_eq!(
                s.split(axis, 0.0).map(|_| ()).map_err(|e| e.kind()),
                Err(ErrorKind::Refused)
            );
            assert_eq!(
                s.split(axis, f64::NAN).map(|_| ()).map_err(|e| e.kind()),
                Err(ErrorKind::Refused)
            );
        }
        let unclamped = KnotVector::new(1, vec![-1.0, 0.0, 1.0, 2.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let s = NurbsSurface::new(
            unclamped,
            v,
            Net::new(2, 2, vec![[0.0; 3]; 4]).unwrap(),
            None,
        )
        .unwrap();
        assert_eq!(
            s.elevate(ParamAxis::U, 1),
            Err(NurbsSurfaceError::Edit {
                axis: ParamAxis::U,
                cause: NurbsError::Unclamped
            })
        );
        assert!(s.elevate(ParamAxis::V, 1).is_ok());
    }

    /// A net of 40 uneven spans each way with triple knots: in `u` and then in `v` the Hermite
    /// cubics of a smooth homogeneous surface, whose derivative along `u` jumps by `corner` at
    /// the 13th break of `u`.
    fn marched(rational: bool, corner: f64) -> NurbsSurface<3> {
        // The surface's value, and its partials by `u`, `v` and both.
        let at = |u: f64, v: f64, past: bool| -> [[f64; 4]; 4] {
            let (cu, su) = (fmath::cos(u), fmath::sin(u));
            let (cv, sv) = (fmath::cos(v), fmath::sin(v));
            let tilt = if past { corner } else { 0.0 };
            let bend = if rational { 0.2 } else { 0.0 };
            let w = [
                1.0 + bend * su * cv,
                bend * cu * cv,
                -bend * su * sv,
                -bend * cu * sv,
            ];
            let p = [
                [5.0 * cu, 5.0 * su, 3.0 * sv + u],
                [-5.0 * su, 5.0 * cu, 1.0 + tilt],
                [0.0, 0.0, 3.0 * cv],
                [0.0; 3],
            ];
            let by = |k: usize| -> [f64; 4] {
                [
                    p[0][k] * w[0],
                    p[1][k] * w[0] + p[0][k] * w[1],
                    p[2][k] * w[0] + p[0][k] * w[2],
                    p[3][k] * w[0] + p[1][k] * w[2] + p[2][k] * w[1] + p[0][k] * w[3],
                ]
            };
            let xyz = [by(0), by(1), by(2)];
            core::array::from_fn(|d| [xyz[0][d], xyz[1][d], xyz[2][d], w[d]])
        };
        let mut rng = Rng::new(3);
        let mut breaks = || {
            let mut out = vec![0.0];
            for i in 0..40 {
                let step = if i % 11 == 5 {
                    1e-7
                } else {
                    0.3 + rng.next_f64()
                };
                out.push(out[i] + step);
            }
            let end = out[40];
            out.iter().map(|t| 1.5 * t / end).collect::<Vec<f64>>()
        };
        let (us, vs) = (breaks(), breaks());
        let knots = |b: &[f64]| {
            let inner = b.iter().flat_map(|&t| [t; 3]);
            let k: Vec<f64> = [b[0]].into_iter().chain(inner).chain([b[40]]).collect();
            KnotVector::new(3, k).unwrap()
        };
        // Bezier point `i` of the line: its break, and a third of the step to the next or last.
        let place = |b: &[f64], i: usize| -> (usize, f64) {
            let k = (i + 1) / 3;
            match i % 3 {
                0 => (k, 0.0),
                1 => (i / 3, (b[i / 3 + 1] - b[i / 3]) / 3.0),
                _ => (k, (b[k - 1] - b[k]) / 3.0),
            }
        };
        let mut points = Vec::new();
        for i in 0..=120 {
            let (a, h) = place(&us, i);
            for j in 0..=120 {
                let (b, k) = place(&vs, j);
                let d = at(us[a], vs[b], a == 13 && i % 3 == 1);
                points.push(core::array::from_fn::<f64, 4, _>(|c| {
                    d[0][c] + h * d[1][c] + k * d[2][c] + h * k * d[3][c]
                }));
            }
        }
        let xyz = points
            .iter()
            .map(|p| [p[0] / p[3], p[1] / p[3], p[2] / p[3]]);
        let net = Net::new(121, 121, xyz.collect()).unwrap();
        let w =
            rational.then(|| Net::new(121, 121, points.iter().map(|p| p[3]).collect()).unwrap());
        NurbsSurface::new(knots(&us), knots(&vs), net, w).unwrap()
    }

    /// The largest distance between `a` and `b`, and between their first partials along each
    /// axis, at the same parameters: at every pair of breaks of `a` and inside every piece, from
    /// all four sides.
    fn apart(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> [f64; 3] {
        const SIDES: [Approach; 2] = [Approach::Above, Approach::Below];
        let at = |axis| -> Vec<f64> {
            let b: Vec<f64> = a.knot_vector(axis).breakpoints().map(|(k, _)| k).collect();
            let mid = b
                .windows(2)
                .flat_map(|w| [0.21, 0.5].map(|s| w[0] + s * (w[1] - w[0])));
            b.iter().copied().chain(mid).collect()
        };
        let (us, vs) = (at(ParamAxis::U), at(ParamAxis::V));
        let mut most = [0.0_f64; 3];
        for &u in &us {
            for &v in &vs {
                for side in [0, 1, 2, 3].map(|i| [SIDES[i % 2], SIDES[i / 2]]) {
                    let (p, q) = (a.jet::<1>([u, v], side), b.jet::<1>([u, v], side));
                    let (p, q) = (p.unwrap(), q.unwrap());
                    for (m, (i, j)) in most.iter_mut().zip([(0, 0), (1, 0), (0, 1)]) {
                        let (p, q) = (p.get(i, j).unwrap(), q.get(i, j).unwrap());
                        let d: f64 = p.iter().zip(q).map(|(p, q)| (p - q) * (p - q)).sum();
                        *m = m.max(d.sqrt());
                    }
                }
            }
        }
        most
    }

    /// Merged along `u`, along `v` and along both, a surface is as near as the bounds say at
    /// every parameter, on the knot lines of both and where they cross too.
    #[test]
    fn a_merged_surface_is_as_near_as_it_says() {
        for rational in [false, true] {
            let s = marched(rational, 0.0);
            for tolerance in [1e-2, 1e-4] {
                let by_u = s.coarsened(ParamAxis::U, tolerance).unwrap();
                let by_v = s.coarsened(ParamAxis::V, tolerance).unwrap();
                let both = by_u.shape.coarsened(ParamAxis::V, tolerance).unwrap();
                let total = [
                    by_u.gap + both.gap,
                    by_u.slope + both.across,
                    by_u.across + both.slope,
                ];
                for (m, bound) in [
                    (&by_u.shape, [by_u.gap, by_u.slope, by_u.across]),
                    (&by_v.shape, [by_v.gap, by_v.across, by_v.slope]),
                    (&both.shape, total),
                ] {
                    let got = apart(&s, m);
                    assert!(
                        got.iter().zip(bound).all(|(g, b)| *g <= b),
                        "{got:?} {bound:?}"
                    );
                    assert!(bound[0] <= 2.0 * tolerance);
                }
                for axis in AXES {
                    let spans = both.shape.knot_vector(axis).span_count();
                    assert!(spans <= 8, "{spans}");
                }
            }
        }
    }

    /// A crease along a knot line of `u` stays while the lines beside it and across it go.
    #[test]
    fn a_crease_stays_a_knot_line() {
        let s = marched(true, 0.5);
        let crease = s.knot_vector(ParamAxis::U).breakpoints().nth(13).unwrap();
        let m = s.coarsened(ParamAxis::U, 1e-4).unwrap().shape;
        let knots = m.knot_vector(ParamAxis::U);
        assert!(knots.breakpoints().any(|k| k == crease));
        assert!(knots.span_count() <= 12);
    }

    /// Row PF9615: the bound over a part so short beside the continuation that its share of it is
    /// under the normal range stays above zero and holds; it is zero over the domain alone. The
    /// net is `x = 2^500 u / (3 2^78)`, run on to `u = -2^80`: its new control point is
    /// `-4 2^500 / 3`, no double, so the two part by its rounding times the share, 3.74069e-191
    /// at `u = -2^-1000`.
    #[test]
    fn the_bound_over_a_tiny_part_of_a_continuation_is_not_lost_to_underflow() {
        let two = |e: i32| f64::from_bits(u64::try_from(1023 + e).unwrap() << 52);
        let line = |to: f64| KnotVector::new(1, vec![0.0, 0.0, to, to]).unwrap();
        let far = 3.0 * two(78);
        let n = NurbsSurface::<3>::new(
            line(far),
            line(1.0),
            Net::new(
                2,
                2,
                vec![
                    [0.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [two(500), 0.0, 0.0],
                    [two(500), 1.0, 0.0],
                ],
            )
            .unwrap(),
            None,
        )
        .unwrap();
        let to = Extent2d::from_bounds(-two(80), 0.0, far, 1.0).unwrap();
        let used = Extent2d::from_bounds(-two(-1000), 0.0, 0.0, 1.0).unwrap();
        let over = n.extended_within_over(to, used).unwrap().unwrap();
        let whole = n.extended_within(to).unwrap().1.unwrap();
        assert!(over >= 3.7407e-191 && over < whole, "{over:e} {whole:e}");
        assert_eq!(n.extended_within_over(to, n.domain()).unwrap(), Some(0.0));
    }

    /// Row PF1999: an oblique extrusion of a rational cubic, continued past its domain both
    /// ways, stays two rulings across, an extrusion within rounding, and is the polynomial
    /// continuation's surface: the same points over the grown domain.
    #[test]
    fn a_continued_extrusion_keeps_its_two_rulings() {
        let section = scx_nurbs::NurbsCurve::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![
                [10.0, 0.0, 0.0],
                [10.0, 5.5, 0.3],
                [7.0, 9.0, -0.2],
                [5.5, 10.0, 0.1],
                [0.0, 10.0, 0.0],
            ],
            Some(vec![1.0, 0.7, 1.3, 0.9, 1.0]),
        )
        .unwrap();
        let along = scx_nurbs::NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0, 0.0], [0.3, -0.2, 1.7]],
            None,
        )
        .unwrap();
        let n = NurbsSurface::translational(&section, &along).unwrap();
        let to = Extent2d::from_bounds(-0.3, -0.8, 1.25, 1.6).unwrap();
        let (grown, bound) = n.extended_ruled_bounded(to).unwrap();
        let exact = n.extended(to).unwrap();
        assert!(bound < 1e-10, "{bound}");
        // lengthened over it, the same surface on the net it had: no joint
        let long = n.lengthened(to).unwrap();
        let shape = |s: &NurbsSurface<3>| (s.points().nrows(), s.points().ncols());
        assert_eq!((long.domain(), shape(&long)), (exact.domain(), shape(&n)));
        assert_eq!(n.lengthened(n.domain()).unwrap(), n);
        assert_eq!(grown.ruling_pairs().map(|p| p.len()), Some(5 + 2 * 3));
        let axis = grown.extrusion_within(1e-12).expect("still an extrusion");
        let d = Vec3::new(0.3, -0.2, 1.7);
        assert!((axis - d * (1.0 / d.length())).length() < 1e-14, "{axis:?}");
        let dom = grown.domain();
        assert_eq!(dom, exact.domain());
        for i in 0..=12 {
            for j in 0..=12 {
                let uv = [
                    dom.x_min() + (dom.x_max() - dom.x_min()) * f64::from(i) / 12.0,
                    dom.y_min() + (dom.y_max() - dom.y_min()) * f64::from(j) / 12.0,
                ];
                let a = grown.point(uv, [Approach::Above; 2]).unwrap();
                let b = exact.point(uv, [Approach::Above; 2]).unwrap();
                let gap = Point3::from(a).distance(Point3::from(b));
                assert!(gap < 1e-11, "{uv:?}: {gap}");
                let c = long.point(uv, [Approach::Above; 2]).unwrap();
                let gap = Point3::from(c).distance(Point3::from(b));
                assert!(gap < 1e-11, "lengthened, {uv:?}: {gap}");
            }
        }
        // The bound of the continuation (row PF6348), worked out apart from this code: the
        // running error of the blossoms, in exact arithmetic, gives 2.917e-11 on a homogeneous
        // coordinate, the least weight is 0.7 and the largest point 18.68 (1-norm), so
        // (sqrt(3) + 18.68) 2.917e-11 / 0.7 = 8.506e-10 (9.521e-9 to the larger box). A
        // continuation to a larger box is the same surface
        // within the sum of the two bounds, past the old sides too.
        let (one, by) = n.extended_within(to).unwrap();
        let by = by.unwrap();
        assert_eq!(one, exact);
        assert!((by - 8.506e-10).abs() < 1e-13, "{by}");
        let (by_one, d_old) = (by, n.domain());
        let more = Extent2d::from_bounds(-0.5, -1.2, 1.5, 2.0).unwrap();
        let (wide, by_wide) = n.extended_within(more).unwrap();
        let by_wide = by_wide.unwrap();
        assert!((by_wide - 9.521e-9).abs() < 1e-12, "{by_wide}");
        for i in 0..=12 {
            for j in 0..=12 {
                let uv = [
                    dom.x_min() + (dom.x_max() - dom.x_min()) * f64::from(i) / 12.0,
                    dom.y_min() + (dom.y_max() - dom.y_min()) * f64::from(j) / 12.0,
                ];
                let a = one.point(uv, [Approach::Above; 2]).unwrap();
                let b = wide.point(uv, [Approach::Above; 2]).unwrap();
                let gap = Point3::from(a).distance(Point3::from(b));
                assert!(gap <= by + by_wide, "{uv:?}: {gap}");
            }
        }
        // over a part of the boxes (row PF9615) the bound is the smaller the less of the
        // continuation the part reaches into, still no less than what the two differ by there
        let part = |by: f64| {
            let (u, v) = (d_old.x_interval(), d_old.y_interval());
            Extent2d::from_bounds(u.min() - by, v.min(), u.max() + by, v.max() + by).unwrap()
        };
        let over = |box_: Extent2d, by: f64| n.extended_within_over(box_, part(by)).unwrap();
        for by in [0.0, 1e-9, 1e-3, 0.1, 0.25] {
            let bounds = [over(to, by).unwrap(), over(more, by).unwrap()];
            if by <= 1e-3 {
                assert!(bounds[0] < 1e-2 * by_one && bounds[1] < 1e-2 * by_wide);
            }
            let on = part(by);
            for i in 0..=12 {
                for j in 0..=12 {
                    let uv = [
                        on.x_min() + (on.x_max() - on.x_min()) * f64::from(i) / 12.0,
                        on.y_min() + (on.y_max() - on.y_min()) * f64::from(j) / 12.0,
                    ];
                    let a = one.point(uv, [Approach::Above; 2]).unwrap();
                    let b = wide.point(uv, [Approach::Above; 2]).unwrap();
                    let gap = Point3::from(a).distance(Point3::from(b));
                    // the two evaluations' own rounding beside the bounds
                    assert!(gap <= bounds[0] + bounds[1] + 1e-13, "{by} {uv:?}: {gap:e}");
                }
            }
        }
        assert_eq!(over(to, 0.0), Some(0.0));
        // a part past the box is not held by it: the whole bound
        assert_eq!(over(to, 5.0), Some(by_one));
        // inside its own span the ruled direction is not continued
        let inside = Extent2d::from_bounds(-0.3, 0.2, 1.25, 0.6).unwrap();
        let (kept, _) = n.extended_ruled_bounded(inside).unwrap();
        assert_eq!(kept.knot_vector(ParamAxis::V), n.knot_vector(ParamAxis::V));
    }

    /// Row `PF7972`: 7 and the next double above it, over the weight 3, divide to one point. A net
    /// given by such homogeneous points is run on along its rulings on them, so its two end rows
    /// stay two, and the end of a ruling that does not move is the one it had, to the bit.
    #[test]
    fn a_net_given_by_its_homogeneous_points_is_run_on_on_them() {
        let above = 7.0_f64.next_up();
        let rows: Vec<[f64; 3]> = [[0.0, 7.0], [6.0, 9.0], [0.0, above]]
            .into_iter()
            .flat_map(|[x, y]| [[x, y, 0.0], [x, y, 3.0]])
            .collect();
        let n = NurbsSurface::from_homogeneous(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, rows.clone()).unwrap(),
            Net::new(3, 2, vec![3.0; 6]).unwrap(),
        )
        .unwrap();
        assert_eq!(n.points().row(0), n.points().row(2));
        let to = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.5).unwrap();
        let (run, by) = n.extended_ruled_within(to).unwrap();
        assert!(by.unwrap() < 1e-13);
        let h = run.weighted_points().unwrap();
        for (i, row) in rows.iter().step_by(2).enumerate() {
            assert_eq!(h.get(i, 0), Some(row));
        }
        assert_ne!(h.row(0), h.row(2));
    }

    /// Row `PF7972`, the reviewer's net: a square whose far side has `z = 2^-24` and whose weights
    /// are `2^-1052`, so every stored `w z` is 0 and the surface is `z = 0`. Run on 512 spans along
    /// its rulings, either way round, it stays there: read from the points, `z` would be carried
    /// out to 3.05e-5, past the bound given. Every coordinate is within both bounds of the exact.
    #[test]
    fn a_coordinate_lost_in_a_small_weight_is_not_carried_out_along_the_rulings() {
        let (w, e) = (f64::from_bits(1 << 22), fmath::powi(0.5, 24));
        let num = |i: usize| f64::from(u32::try_from(i).unwrap());
        let line = |n: usize| {
            let ends = (0..n).map(|i| num(i) / num(n - 1));
            let knots = core::iter::once(0.0).chain(ends).chain([1.0]);
            KnotVector::new(1, knots.collect()).unwrap()
        };
        // two points along the rulings, two or three across them (a net two both ways runs on in u)
        for (flip, across) in [(false, 2), (false, 3), (true, 3)] {
            let sizes = if flip { (across, 2) } else { (2, across) };
            let mut points = Vec::new();
            for i in 0..sizes.0 {
                for j in 0..sizes.1 {
                    let (r, c) = if flip { (j, i) } else { (i, j) };
                    let c = num(c) / num(across - 1);
                    points.push([num(r), c, if r == 1 { e } else { 0.0 }]);
                }
            }
            let n = NurbsSurface::new(
                line(sizes.0),
                line(sizes.1),
                Net::new(sizes.0, sizes.1, points).unwrap(),
                Some(Net::new(sizes.0, sizes.1, vec![w; 2 * across]).unwrap()),
            )
            .unwrap();
            assert!(
                n.weighted_points()
                    .unwrap()
                    .points()
                    .iter()
                    .all(|p| p[2] == 0.0)
            );
            for far in [32.0, 128.0, 512.0] {
                let (x, y) = if flip { (1.0, far) } else { (far, 1.0) };
                let to = Extent2d::from_bounds(0.0, 0.0, x, y).unwrap();
                let (run, by) = n.extended_ruled_within(to).unwrap();
                let (by, held) = (by.unwrap(), n.extended_ruled_bounded(to).unwrap().1);
                assert_eq!(run.domain(), to);
                let h = run.weighted_points().unwrap();
                for i in 0..sizes.0 {
                    for j in 0..sizes.1 {
                        let (r, c) = if flip { (j, i) } else { (i, j) };
                        let exact = [far * num(r), num(c) / num(across - 1), 0.0];
                        for ((h, p), x) in (h.get(i, j).unwrap().iter())
                            .zip(run.points().get(i, j).unwrap())
                            .zip(exact)
                        {
                            assert!((h - w * x).abs() <= held, "{flip} {far}: {h:e} for {x}");
                            assert!((p - x).abs() <= by, "{flip} {far}: {p:e} for {x}");
                        }
                        assert_eq!(h.get(i, j).unwrap()[2], 0.0, "{flip} {far}");
                    }
                }
            }
        }
    }

    /// The unit square `(u, v, 0)` with four equal weights `w` is the same surface at any `w`.
    /// Continued past `u = 1`, its last points are at the new end exactly; what is certified of
    /// the continuation holds that, down to weights of the least subnormal, where the point is
    /// 1/4 off (a bound of 0 before, in every continuity): there nothing is.
    #[test]
    fn equal_weights_of_any_size_are_never_certified_wrongly() {
        use crate::extend_exact::{ExactContinuity, Growth, SideRows};
        let square = |w: f64| {
            let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
            ];
            let weights = Net::new(2, 2, vec![w; 4]).unwrap();
            let net = Net::new(2, 2, points).unwrap();
            NurbsSurface::<3>::new(knots(), knots(), net, Some(weights)).unwrap()
        };
        let off = |s: &NurbsSurface<3>, end: f64| {
            let n = s.points().nrows() - 1;
            (0..2).fold(0.0_f64, |m, j| {
                m.max((s.points().get(n, j).unwrap()[0] - end).abs())
            })
        };
        for k in [0, 1, 2, 3, 5, 10, 20, 40, 60, 1000] {
            let s = square(f64::from_bits(1) * fmath::powi(2.0, k));
            for end in [1.25, 1.75] {
                let to = Extent2d::from_bounds(0.0, 0.0, end, 1.0).unwrap();
                let (wide, by) = s.extended_within(to).unwrap();
                assert!(
                    by.is_none_or(|by| off(&wide, end) <= by),
                    "2^{k} to {end}: {by:?}"
                );
                assert_eq!(by.is_none(), k < 3, "2^{k} to {end}: {by:?}");
                assert!(k < 60 || by.is_some_and(|by| by < 1e-13), "2^{k}: {by:?}");
                let rows = SideRows::of(&s, Boundary::UMax).unwrap();
                match rows.grown(ExactContinuity::Natural, end - 1.0).unwrap() {
                    Growth::Grown(x) => assert_eq!(Some(x.extension), by, "2^{k} to {end}"),
                    other => assert!(
                        by.is_none() && other == Growth::WeightNotPositive,
                        "{other:?}"
                    ),
                }
                // the straight continuations: the same ends, `5 w / 4` and `7 w / 4` exact
                // from four least subnormals up
                for how in [
                    ExactContinuity::Tangent,
                    ExactContinuity::Curvature,
                    ExactContinuity::Ruled,
                ] {
                    match rows.grown(how, end - 1.0).unwrap() {
                        Growth::Grown(x) => {
                            let off = off(&x.surface, end);
                            assert!(off <= x.extension, "2^{k} {how:?}: {off}");
                            assert!(x.extension > 0.0 && x.extension < 1e-13, "2^{k} {how:?}");
                            assert!(k >= 2, "2^{k} {how:?}");
                        }
                        other => assert!(k < 2 && other == Growth::Unproved, "{k} {other:?}"),
                    }
                }
            }
        }
    }

    /// PF6984: weights 3 at the height `B = 2^36 + 2^-16`, where the stored `3 B` rounds up to
    /// `3 (B + 2^-16 / 3)`. Moved by `-2^36` the surface and a curve so stored stand at
    /// `2^-14 / 3`, as they did over it, with nothing rounded in the numerators; moved by its
    /// points it would stand at `2^-16`. An unweighted one that does not move exactly says how
    /// far off it is.
    #[test]
    fn a_move_keeps_the_stored_numerators() {
        let far = fmath::powi(2.0, 36);
        let up = far + fmath::powi(2.0, -16);
        let at = |x: f64, y: f64| [x, y, up];
        let net = Net::new(
            2,
            2,
            vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)],
        );
        let net = net.unwrap();
        let kv = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let three = Net::new(2, 2, vec![3.0; 4]).unwrap();
        let s = NurbsSurface::new(kv(), kv(), net.clone(), Some(three)).unwrap();
        let (moved, off) = s.less([0.0, 0.0, far]).unwrap();
        let stood = fmath::powi(2.0, -14) / 3.0;
        assert_eq!(off, 0.0);
        assert!(moved.points().points().iter().all(|p| p[2] == stood));
        let line = vec![at(0.0, 0.0), at(1.0, 0.0)];
        let c = scx_nurbs::NurbsCurve::new(kv(), line, Some(vec![3.0; 2])).unwrap();
        let (moved, off) = c.less([0.0, 0.0, far]).unwrap();
        assert_eq!(off, 0.0);
        assert!(moved.points().iter().all(|p| p[2] == stood));

        let plain = NurbsSurface::new(kv(), kv(), net, None).unwrap();
        let (moved, off) = plain.less([0.0, 0.0, far]).unwrap();
        assert_eq!(off, 0.0);
        assert!(moved.points().points().iter().all(|p| p[2] == up - far));
        // the x of the far side, 1, less a third: half a last place at most
        let (_, off) = plain.less([1.0 / 3.0, 0.0, far]).unwrap();
        assert!(off > 0.0 && off <= f64::EPSILON / 2.0, "{off}");
    }

    /// Row `PF7605`: a corner patch's far side written as one point at 229 m, whose stored `w P`
    /// stand for points that part by the rounding there. Moved to the origin by its numerators the
    /// side is no point; kept one, every point of it is the same to the rounding of a unit's
    /// size, and what that moved is stated. A side any distance long is moved as it is stored.
    #[test]
    fn a_side_written_as_one_point_is_moved_as_one() {
        let c = [100_000.0, -200_000.0, 50_000.0];
        let pole = [100_005.3, -199_994.7, 50_024.9];
        let net_of = |last: [[f64; 3]; 3]| {
            let first = [[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
            let first = first.map(|p| core::array::from_fn(|k| p[k] + c[k]));
            let points = Net::new(2, 3, [first, last].concat()).unwrap();
            let half = core::f64::consts::FRAC_1_SQRT_2;
            let weights = Net::new(2, 3, vec![1.0, half, 1.0, 0.9, 0.7 * half, 0.3]).unwrap();
            let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            NurbsSurface::new(u, v, points, Some(weights)).unwrap()
        };
        // how far the second row's points lie from its first
        let spread = |s: &NurbsSurface<3>| {
            let p = |j: usize| *s.points().get(1, j).unwrap();
            (1..3)
                .flat_map(|j| (0..3).map(move |k| (p(j)[k] - p(0)[k]).abs()))
                .fold(0.0_f64, f64::max)
        };
        let s = net_of([pole; 3]);
        let (by_numerators, _) = s.less(c).unwrap();
        let apart = spread(&by_numerators);
        assert!(apart > 1e-12, "{apart}");
        let (kept, off, one) = s.less_with_poles(c).unwrap();
        assert!(one);
        assert!(spread(&kept) <= 64.0 * f64::EPSILON, "{}", spread(&kept));
        assert!(off >= 0.5 * apart && off < 1e-10, "{off} of {apart}");
        for j in 0..3 {
            // the other side as it is stored
            let row = |s: &NurbsSurface<3>| *s.weighted_points().unwrap().get(0, j).unwrap();
            assert_eq!(row(&kept), row(&by_numerators));
        }

        let long = pole.map(|x| x + 1e-10);
        assert_ne!(long, pole);
        let s = net_of([pole, pole, long]);
        let (by_numerators, off) = s.less(c).unwrap();
        assert_eq!(s.less_with_poles(c).unwrap(), (by_numerators, off, false));
    }
}
