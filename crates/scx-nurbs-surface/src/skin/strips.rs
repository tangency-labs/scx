// Written for solidcorex. Apache-2.0.
//! [`skin_strips`]: a skin through sections that leaves the first and reaches the last tangent
//! to a neighbouring surface (a strip), C1 or G1 with it: the pin's boundary-continuity skin.
//!
//! **The strips.** Each [`Strip`] is a surface with one side ([`Strip::side`]) on an end
//! section. Its derivative across that side, in homogeneous space and along its own parameter
//! there, is the skin's derivative across that section: `p / (U[p+1] - U[1]) (P_1 - P_0)` at
//! a min side, `p / (U[n+p] - U[n]) (P_n - P_(n-1))` at a max side, row by row. The pin first
//! turns, or continues past its side (`srf_extend_4d`), a strip built along
//! one side for use along another (`adjust_deriv_srf`); the continuation has the same
//! homogeneous derivatives at the joint, so reading the derivative at the side given is the
//! same data without the copy, and it needs no Bezier strip.
//!
//! **G1.** A [`Continuity::G1`] strip gives only the direction. As in the pin, the derivative
//! curve is compared at its two ends with the chord lengths `la`, `lb` of the polygons through
//! the sections' first and last control points: within [`DPER`] of both it is kept; with
//! `la` and `lb` within [`LPER`] of each other it is scaled by the mean of `la / |D_0|` and
//! `lb / |D_n|`; otherwise it is multiplied by the linear function from `la / |D_0|` to
//! `lb / |D_n|` over its domain, which raises its degree by one, so the sections (and the other
//! end's derivative) are raised too. The pin skips raising the sections when the derivative
//! curve is constant in homogeneous space (its control points within its model tolerance of
//! their centroid), so its product's control points are then read against sections one degree
//! lower; here they are raised every time (one path; the result is G1 either way).
//!
//! **The skin.** Everything is made compatible in homogeneous space (the sections and the
//! derivative curves together, [`CompatibleCurves::from_curves`]); the parameters across are
//! the given ones or the chord lengths of the homogeneous control points
//! ([`grid_parameters`]); the skin is [`interpolate_rows`] (or [`interpolate_rows_on`] on given
//! knots) with the derivatives held ([`Edge::Held`], or [`Edge::Homogeneous`] when anything is
//! rational); knots across are removed within [`StripSkin::removal`] where given
//! ([`NurbsSurface::remove_knots`]).
//!
//! **Rails.** [`StripSkin::rails`] are curves across the sections, on the parameters across:
//! the skin's degree across is theirs, its knots across the merge of its own and theirs (the
//! pin's `merge_knot_vectors`: knots within `PTOL` of the domain are one), and its first and
//! last rows are their control points. As in the pin, a polynomial skin takes the rails as
//! given ([`Skinned::through`] reports how far they miss the sections); a rational one checks
//! each section's ends on its rails within `MODEL_TOL` and gives them its rails' weights
//! exactly, however small the difference (the pin since #24894): with one rail, or two whose
//! weights are one multiple of the section's end weights, by scaling the section's
//! homogeneous points (its curve and parameter kept); with two rails asking different
//! multiples, by a Moebius map that keeps the curve and its domain and moves its knots
//! ([`skin_strips_mapped`] reports them; the sections are then made compatible exactly, as
//! they always are here). Its strips must be tangent to the rails: in homogeneous space with two rails; with
//! one, in space, and the strip's inner line is then moved and reweighted until it is in
//! homogeneous space too (`adjust_weight_scale`, which measures from the origin: where a
//! rail's end tangent passes through the origin everything is first moved by the mean of the
//! skin's corners and moved back at the end). A C1 strip must match its rail's derivative
//! within `MODEL_TOL`. The G1 magnitudes are the rails' end speeds: with one rail the other
//! side's are the sections' end chords scaled by the rail's speed over its chord, and a
//! strip that already matches opposite the rail is scaled by a constant. Removal keeps the
//! rails' knots. The pin's checks, tolerances and order are kept (`rails.rs` names them); a
//! strip given at a side other than the pin's (`Top` for the first section, `Bottom` for the
//! last) is read at its own inner line, where the pin reads the inner line of its turned or
//! continued copy.
//!
//! | solidcore at the pin (`nurbs::srf_adv`) | here |
//! |---|---|
//! | `create_skin_srf_boundary_continuity(cur, opt)`, `dir` U or V | [`skin_strips`]: the sections are the `u` rows ([`NurbsSurface::swapped`] turns it) |
//! | `create_skin_srf_boundary_continuity_mapped` (`skin_boundary_fit` with `SkinInput::Sections`), its `KnotMap`s | [`skin_strips_mapped`], [`StripSkinned::moved_knots`] |
//! | `skin_sweep_stations` (`SkinInput::SweepStations`: weights pruned within `WEIGHT_TOL`, end weights moved only past it) | none here: the pin's `sweep_scale` station skin, which scx's sweeps do not take (they loft the stations) |
//! | the rail weight checked positive and finite | a rail's weights are positive by construction (`NurbsCurve`) |
//! | `opt.der`, `opt.bnd`, `opt.cnt` | [`StripSkin::strips`] |
//! | `adjust_deriv_srf` | the derivative read at [`Strip::side`] |
//! | `prune_rat` (weights equal within `WEIGHT_TOL`) | weights exactly equal are taken as polynomial |
//! | `ts`, `kns`, `deg`, `es` | [`StripSkin::params`], [`StripSkin::knots`], [`StripSkin::degree`], [`StripSkin::removal`] |
//! | `opt.rail`, `ts` | [`StripSkin::rails`] with [`StripSkin::params`] |
//! | `reparam_end_weights`, `adjust_weight_scale`, `adjust_line`, `merge_knot_vectors` | private steps (`rails.rs`) |

use scx_num::certified::gamma;
use scx_nurbs::fit::{self, End, FitError, Param};
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};

use super::rails::{self, euclid};
use super::{RailMismatch, Result, SkinError, Skinned, through};
use crate::fit::{Edge, SurfaceFitError, grid_parameters, interpolate_rows, interpolate_rows_on};
use crate::{Boundary, Net, NurbsSurface, ParamAxis};

/// The pin's `DPER` (upstream `dper`): the relative agreement of an end magnitude of a G1
/// derivative curve with the chord length there, from which it is kept as given.
pub const DPER: f64 = 0.92;

/// The pin's `LPER` (upstream `lper`): the relative agreement of the two chord lengths from
/// which a G1 derivative curve is scaled by a constant rather than a linear function.
pub const LPER: f64 = 0.88;

/// A homogeneous point `(w x, w y, w z, w)`.
pub(super) type H = [f64; 4];

/// How a skin meets a [`Strip`] (the pin's `BoundaryContinuity`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Continuity {
    /// The strip's derivative across its side is the skin's (`NL_C1`).
    C1,
    /// Only its direction is (`NL_G1`): the magnitudes are set from the sections' ends.
    #[default]
    G1,
}

/// A neighbouring surface whose side `side` lies on an end section of the skin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Strip<'a> {
    /// The surface.
    pub surface: &'a NurbsSurface<3>,
    /// Its side on the section; its derivative across that side, along its own parameter, is
    /// the skin's there.
    pub side: Boundary,
    /// C1 or G1.
    pub continuity: Continuity,
}

/// What [`skin_strips`] makes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StripSkin<'a> {
    /// The degree across the sections; with a rail, the rails' instead.
    pub degree: usize,
    /// One parameter per section, increasing; `None` for the chord lengths of the sections'
    /// homogeneous control points. Needed with rails: where each section meets them.
    pub params: Option<&'a [f64]>,
    /// The knots across; `None` for the averaging knots of the parameters with the ends'
    /// derivatives ([`scx_nurbs::fit::averaging`], the pin's `skin_knots`).
    pub knots: Option<&'a KnotVector>,
    /// The strips at the first and at the last section.
    pub strips: [Option<Strip<'a>>; 2],
    /// Rails across the sections (the pin's `opt.rail`): `[0]` through the sections' first
    /// control points, `[1]` through their last, on the parameters across; their control
    /// points become the skin's first and last rows, refined to its knots (module docs).
    pub rails: [Option<&'a NurbsCurve<3>>; 2],
    /// Knots across removed while the surface stays within this distance (the pin's `es`);
    /// `None` removes none. A rail's knots are kept.
    pub removal: Option<f64>,
}

/// What [`skin_strips_mapped`] makes.
#[derive(Debug, Clone, PartialEq)]
pub struct StripSkinned {
    /// The skin and its bound through the sections.
    pub skinned: Skinned<3>,
    /// For each section, its knots after the Moebius map that gave its ends the weights of
    /// its two rails (module docs), knot for knot (the pin's `KnotMap::positional`), where
    /// the map moved them; `None` where the section kept its parameter.
    pub moved_knots: Vec<Option<Vec<f64>>>,
}

/// The homogeneous rows of a strip beside its side: `lo` and `hi` the lines `i0` and `i1`
/// (module docs), the derivative across `fac (hi - lo)`.
#[derive(Debug, Clone)]
struct Rows {
    lo: Vec<H>,
    hi: Vec<H>,
    fac: f64,
    /// Whether the side is a max side: the boundary is `hi`, else `lo`.
    max: bool,
    knots: KnotVector,
    continuity: Continuity,
}

impl Rows {
    fn derivative(&self) -> Vec<H> {
        self.hi
            .iter()
            .zip(&self.lo)
            .map(|(x, y)| {
                let mut d = [0.0; 4];
                for ((d, x), y) in d.iter_mut().zip(x).zip(y) {
                    *d = (x - y) * self.fac;
                }
                d
            })
            .collect()
    }

    /// The boundary line and the inner one.
    fn split(&mut self) -> (&mut Vec<H>, &mut Vec<H>) {
        if self.max {
            (&mut self.hi, &mut self.lo)
        } else {
            (&mut self.lo, &mut self.hi)
        }
    }
}

/// The skin through `sections` (the `u` rows, at the parameters across `v`) that meets the
/// strips at the first and last section as asked and runs along the rails (module docs),
/// with the certified bound of how far it misses the sections (plus the removal's bound).
///
/// The work is one compatibility pass over the sections and the derivative curves, at most two
/// interpolations of one derivative curve, one banded solve per control column, the bound of
/// [`super::skin`], and the knot removal where asked; with rails, a point of each rail per
/// section and the knot insertions that give skin and rails one knot vector.
///
/// # Errors
///
/// [`SkinError::Compatible`] when the sections and derivative curves cannot be made one knot
/// vector; [`SkinError::FlatStrip`] for a G1 strip whose derivative is zero at an end of the
/// section; [`SkinError::Fit`] with the fit's cause (too few sections for the degree and the
/// derivatives, parameters or knots that do not match); [`SkinError::Removal`] for a removal
/// tolerance that is negative or not finite; [`SkinError::Through`] and
/// [`SkinError::WeightsLost`] when the bound cannot be formed. With rails:
/// [`SkinError::RailsNeedParams`], [`SkinError::RailKnots`], [`SkinError::Rail`], and for a
/// rational skin [`SkinError::SectionOffRail`], [`SkinError::EndWeights`],
/// [`SkinError::StripNotTangent`] and [`SkinError::WeightScale`];
/// [`SkinError::StripRailC1`] for a C1 strip that does not match a rail.
pub fn skin_strips(sections: &[NurbsCurve<3>], how: &StripSkin<'_>) -> Result<Skinned<3>> {
    skin_strips_mapped(sections, how).map(|s| s.skinned)
}

/// [`skin_strips`], with the knots of each section a rational skin reparametrised to meet
/// its two rails (the pin's `create_skin_srf_boundary_continuity_mapped` and its `KnotMap`s).
///
/// # Errors
///
/// Those of [`skin_strips`].
pub fn skin_strips_mapped(sections: &[NurbsCurve<3>], how: &StripSkin<'_>) -> Result<StripSkinned> {
    let count = sections.len();
    let last_section = count.saturating_sub(1);
    let has_rail = how.rails.iter().any(Option::is_some);
    if has_rail && how.params.is_none() {
        return Err(SkinError::RailsNeedParams);
    }
    if let [Some(a), Some(b)] = how.rails
        && a.knot_vector() != b.knot_vector()
    {
        return Err(SkinError::RailKnots(RailMismatch::Rails));
    }
    let rational = sections.iter().any(|c| weighted(c.weights()))
        || how
            .strips
            .iter()
            .flatten()
            .any(|s| weighted(s.surface.weights().map(Net::points)))
        || how.rails.iter().flatten().any(|r| weighted(r.weights()));

    // Everything homogeneous: the sections, the rails, the strips' rows.
    let mut secs = sections
        .iter()
        .map(homogeneous)
        .collect::<core::result::Result<Vec<_>, _>>()
        .map_err(SkinError::Compatible)?;
    let mut rails: [Option<NurbsCurve<4>>; 2] = [None, None];
    for (slot, r) in rails.iter_mut().zip(how.rails) {
        if let Some(r) = r {
            *slot = Some(homogeneous(r).map_err(SkinError::Rail)?);
        }
    }
    let mut strips: [Option<Rows>; 2] = [None, None];
    for (slot, s) in strips.iter_mut().zip(&how.strips) {
        if let Some(s) = s {
            *slot = Some(strip_rows(s).map_err(SkinError::Compatible)?);
        }
    }

    // A rational skin with rails: the sections on the rails, translated off the origin
    // where a rail's end tangent passes through it, the strips G1 with the rails.
    let mut shift: Option<[f64; 3]> = None;
    let mut moved_knots: Vec<Option<Vec<f64>>> = vec![None; count];
    if rational && has_rail {
        let ts = params_of(how, count)?;
        for ((i, sec), &t) in secs.iter_mut().enumerate().zip(ts) {
            let pts = sec.points();
            let (Some(&first), Some(&last)) = (pts.first(), pts.last()) else {
                return Err(super::defect("the first section"));
            };
            // The weight of each rail where the section meets it. The section must meet its
            // rails in homogeneous space: a Euclidean coincidence alone lets the rail's row
            // change the section (pin #24894).
            let mut on_rail: [Option<f64>; 2] = [None, None];
            for ((rail, (r, end)), slot) in rails
                .iter()
                .zip([first, last])
                .enumerate()
                .zip(&mut on_rail)
            {
                let Some(r) = r else { continue };
                let on = r.point(t, Approach::Below).map_err(SkinError::Rail)?;
                let distance = rails::distance(euclid(end), euclid(on));
                if distance.is_nan() || distance > rails::MODEL_TOL {
                    return Err(SkinError::SectionOffRail {
                        section: i,
                        rail,
                        distance,
                    });
                }
                *slot = Some(on[3]);
            }
            let scale = match on_rail {
                [None, None] => continue,
                [Some(w), None] => w / first[3],
                [None, Some(w)] => w / last[3],
                [Some(wa), Some(wb)] => {
                    if wa / first[3] != wb / last[3] {
                        let moved = rails::end_weights(sec, wa, wb)
                            .ok_or(SkinError::EndWeights { section: i })?;
                        if moved.knots() != sec.knots()
                            && let Some(slot) = moved_knots.get_mut(i)
                        {
                            *slot = Some(moved.knots().to_vec());
                        }
                        *sec = moved;
                        continue;
                    }
                    wa / first[3]
                }
            };
            // One scale of the homogeneous points keeps the curve and its parameter.
            if scale != 1.0 {
                let scaled = sec.points().iter().map(|h| h.map(|x| x * scale)).collect();
                *sec = NurbsCurve::new(sec.knot_vector().clone(), scaled, None)
                    .map_err(SkinError::Compatible)?;
            }
        }

        let origin = [0.0, 0.0, 0.0, 1.0];
        let through_origin = rails.iter().flatten().any(|r| match r.points() {
            [a, b, ..] if rails::colinear_3d(origin, *a, *b) => true,
            [.., a, b] => rails::colinear_3d(*a, *b, origin),
            _ => false,
        });
        if through_origin {
            let corners = [secs.first(), secs.last()]
                .into_iter()
                .flatten()
                .flat_map(|c| [c.points().first(), c.points().last()])
                .flatten();
            let mut t = [0.0; 3];
            for c in corners {
                for (x, y) in t.iter_mut().zip(euclid(*c)) {
                    *x += y;
                }
            }
            let mut t = t.map(|x| x * 0.25);
            if rails::length(t) <= rails::MODEL_TOL
                && let Some(p) = rails.iter().flatten().next().and_then(rails::longest)
            {
                t = p;
            }
            let move_all =
                |pts: &[H]| -> Vec<H> { pts.iter().map(|&h| rails::translated(h, t)).collect() };
            for r in rails.iter_mut().flatten() {
                *r = NurbsCurve::new(r.knot_vector().clone(), move_all(r.points()), None)
                    .map_err(SkinError::Rail)?;
            }
            for sec in &mut secs {
                *sec = NurbsCurve::new(sec.knot_vector().clone(), move_all(sec.points()), None)
                    .map_err(SkinError::Compatible)?;
            }
            for s in strips.iter_mut().flatten() {
                s.lo = move_all(&s.lo);
                s.hi = move_all(&s.hi);
            }
            shift = Some(t);
        }

        let r0 = rails[0].as_ref().map(NurbsCurve::points);
        let r1 = rails[1].as_ref().map(NurbsCurve::points);
        for (end, slot) in strips.iter_mut().enumerate() {
            let Some(s) = slot else { continue };
            let section = if end == 0 { 0 } else { last_section };
            let c1 = s.continuity == Continuity::C1;
            let (b, i) = s.split();
            let (Some(&b0), Some(&i0), Some(&bn), Some(&i_n)) =
                (b.first(), i.first(), b.last(), i.last())
            else {
                return Err(super::defect("the first section"));
            };
            let near = |r: &[H]| -> Option<H> {
                if end == 0 {
                    r.get(1).copied()
                } else {
                    r.len().checked_sub(2).and_then(|k| r.get(k)).copied()
                }
            };
            let bad = SkinError::StripNotTangent { section };
            match (r0, r1) {
                (Some(r0), Some(r1)) => {
                    let (Some(a), Some(z)) = (near(r0), near(r1)) else {
                        return Err(bad);
                    };
                    let ok = if end == 0 {
                        rails::colinear_4d(i0, b0, a) && rails::colinear_4d(i_n, bn, z)
                    } else {
                        rails::colinear_4d(a, b0, i0) && rails::colinear_4d(z, bn, i_n)
                    };
                    if !ok {
                        return Err(bad);
                    }
                }
                (Some(r), None) | (None, Some(r)) if !c1 => {
                    let first = r0.is_some();
                    let e = if first { 0 } else { b.len().saturating_sub(1) };
                    let (Some(rc), Some(&be), Some(&ie)) = (near(r), b.get(e), i.get(e)) else {
                        return Err(bad);
                    };
                    if !rails::colinear_3d(rc, be, ie) {
                        return Err(bad);
                    }
                    if !rails::colinear_4d(rc, be, ie) {
                        rails::adjust_line(rc, be, ie, b, i, e)
                            .ok_or(SkinError::WeightScale { section })?;
                    }
                }
                _ => {}
            }
        }
    }

    // A C1 strip meets a rail with the rail's own derivative there.
    for (ri, r) in rails.iter().enumerate() {
        let Some(r) = r else { continue };
        for (di, s) in strips.iter().enumerate() {
            let Some(s) = s.as_ref().filter(|s| s.continuity == Continuity::C1) else {
                continue;
            };
            let (a, b) = r.knot_vector().ends();
            let (u, side) = if di == 0 {
                (a, Approach::Above)
            } else {
                (b, Approach::Below)
            };
            let [_, rd] = r.derivs::<2>(u, side).map_err(SkinError::Rail)?;
            let d = s.derivative();
            let e = if ri == 0 { d.first() } else { d.last() };
            let section = if di == 0 { 0 } else { last_section };
            let off = e.map_or(f64::INFINITY, |e| {
                norm(&[e[0] - rd[0], e[1] - rd[1], e[2] - rd[2], e[3] - rd[3]])
            });
            if off.partial_cmp(&rails::MODEL_TOL) != Some(core::cmp::Ordering::Less) {
                return Err(SkinError::StripRailC1 { section, rail: ri });
            }
        }
    }

    // The sections and the derivative curves, compatible.
    let mut curves = secs;
    for s in strips.iter().flatten() {
        curves.push(
            NurbsCurve::new(s.knots.clone(), s.derivative(), None)
                .map_err(SkinError::Compatible)?,
        );
    }
    let mut all = CompatibleCurves::from_curves(&curves).map_err(SkinError::Compatible)?;

    // The derivatives at the ends: the strips' as given, scaled where G1 asks.
    let ends_of = |all: &CompatibleCurves<4>, row: usize| -> Option<(H, H)> {
        let n = all.knot_vector().point_count();
        all.points()
            .chunks_exact(n)
            .map(|line| (line.first().copied(), line.last().copied()))
            .nth(row)
            .and_then(|(a, b)| a.zip(b))
    };
    let chord = |pick: fn((H, H)) -> H| {
        polygon(
            (0..count)
                .filter_map(|i| ends_of(&all, i))
                .map(|ends| euclid(pick(ends))),
        )
    };
    let rail_speed = |r: &NurbsCurve<4>, at_end: bool| -> Result<f64> {
        let (a, b) = r.knot_vector().ends();
        let (u, side) = if at_end {
            (b, Approach::Below)
        } else {
            (a, Approach::Above)
        };
        let [_, d] = r.derivs::<2>(u, side).map_err(SkinError::Rail)?;
        Ok(norm(&d))
    };
    let rail_chord = |r: &NurbsCurve<4>| -> Result<f64> {
        let ts = params_of(how, count)?;
        let pts = ts
            .iter()
            .map(|&t| r.point(t, Approach::Below).map(euclid))
            .collect::<core::result::Result<Vec<_>, _>>()
            .map_err(SkinError::Rail)?;
        Ok(polygon(pts.into_iter()))
    };
    // The lengths to meet: `starts[k]` at the sections' starts across section `k` (0 the
    // first, 1 the last), `ends[k]` at their ends (the pin's `l00 l01`, `l10 l11`).
    let lane = |e: usize, r: &Option<NurbsCurve<4>>| -> Result<([f64; 2], f64)> {
        if let Some(r) = r {
            return Ok((
                [rail_speed(r, false)?, rail_speed(r, true)?],
                rail_chord(r)?,
            ));
        }
        let c = if e == 0 {
            chord(|e| e.0)
        } else {
            chord(|e| e.1)
        };
        Ok(([c, c], 0.0))
    };
    let [r0, r1] = &rails;
    let (mut starts, c0) = lane(0, r0)?;
    let (mut ends, c1) = lane(1, r1)?;
    match (r0, r1) {
        (Some(_), None) => {
            for (l, s) in ends.iter_mut().zip(starts) {
                *l = (*l / c0) * s;
            }
        }
        (None, Some(_)) => {
            for (l, e) in starts.iter_mut().zip(ends) {
                *l = (*l / c1) * e;
            }
        }
        _ => {}
    }
    let mut row = count;
    let mut scale: [Option<Scale>; 2] = [None, None];
    for ((end, strip), slot) in strips.iter().enumerate().zip(scale.iter_mut()) {
        let Some(strip) = strip else { continue };
        let at = row;
        row += 1;
        if strip.continuity == Continuity::C1 {
            continue;
        }
        let pick = |l: [f64; 2]| if end == 0 { l[0] } else { l[1] };
        let (la, lb) = (pick(starts), pick(ends));
        let (d0, dn) = ends_of(&all, at).ok_or(super::defect("the first section"))?;
        let (m0, mn) = (norm(&d0), norm(&dn));
        if m0 == 0.0 || mn == 0.0 {
            let section = if end == 0 { 0 } else { last_section };
            return Err(SkinError::FlatStrip { section });
        }
        let agree = |m: f64, l: f64| (if m < l { m / l } else { l / m }) >= DPER;
        *slot = match &rails {
            [None, None] => {
                if agree(m0, la) && agree(mn, lb) {
                    continue;
                }
                let same = (if la < lb { la / lb } else { lb / la }) >= LPER;
                Some(if same {
                    Scale::By(0.5 * (la / m0 + lb / mn))
                } else {
                    Scale::Line(la / m0, lb / mn)
                })
            }
            [Some(_), None] if agree(mn, lb) => Some(Scale::By(la / m0)),
            [None, Some(_)] if agree(m0, la) => Some(Scale::By(lb / mn)),
            _ => Some(Scale::Line(la / m0, lb / mn)),
        };
    }
    let before = all.clone();
    if scale.iter().flatten().any(|s| matches!(s, Scale::Line(..))) {
        all = all.elevate(1).map_err(SkinError::Compatible)?;
    }
    let n = all.knot_vector().point_count();
    let mut held: [Option<Vec<H>>; 2] = [None, None];
    let mut at = count;
    for ((slot, sc), strip) in held.iter_mut().zip(scale).zip(&strips) {
        if strip.is_none() {
            continue;
        }
        let line = |c: &CompatibleCurves<4>| -> Result<Vec<H>> {
            let n = c.knot_vector().point_count();
            c.points()
                .chunks_exact(n)
                .nth(at)
                .map(<[H]>::to_vec)
                .ok_or(super::defect("the first section"))
        };
        *slot = Some(match sc {
            None => line(&all)?,
            Some(Scale::By(alpha)) => line(&all)?.iter().map(|d| d.map(|x| x * alpha)).collect(),
            Some(Scale::Line(f0, f1)) => {
                let d = NurbsCurve::new(before.knot_vector().clone(), line(&before)?, None)
                    .map_err(SkinError::Compatible)?;
                times_line(&d, f0, f1, all.knot_vector())?
            }
        });
        at += 1;
    }

    // The rows, back in three dimensions.
    let (knots, _, _) = all.clone().into_parts();
    let rows_h: Vec<H> = all.points().get(..count * n).unwrap_or_default().to_vec();
    let rows = rows_of(&knots, count, &rows_h, rational)?;

    // The parameters across, the edges, the skin.
    let v = if let Some(t) = how.params {
        t.to_vec()
    } else {
        let net = Net::new(count, n, rows_h.clone())
            .map_err(|e| SkinError::Fit(SurfaceFitError::Surface(e)))?;
        grid_parameters(&net, Param::ChordLength)
            .map_err(SkinError::Fit)?
            .0
    };
    let edge = |d: &Option<Vec<H>>| -> Edge<3> {
        match d {
            None => Edge::Point,
            Some(d) if rational => Edge::Homogeneous {
                points: d
                    .iter()
                    .map(|h| End::Tangent {
                        d1: [h[0], h[1], h[2]],
                    })
                    .collect(),
                weights: d.iter().map(|h| End::Tangent { d1: [h[3]] }).collect(),
            },
            Some(d) => Edge::Held(
                d.iter()
                    .map(|h| End::Tangent {
                        d1: [h[0], h[1], h[2]],
                    })
                    .collect(),
            ),
        }
    };
    let [first, last] = &held;
    let (start, end) = (edge(first), edge(last));
    let rail_knots = rails
        .iter()
        .flatten()
        .next()
        .map(|r| r.knot_vector().clone());
    let degree = rail_knots.as_ref().map_or(how.degree, KnotVector::degree);
    let mut surface = match how.knots {
        Some(kv) => {
            if rail_knots.is_some() && kv.degree() != degree {
                return Err(SkinError::RailKnots(RailMismatch::Degree));
            }
            interpolate_rows_on(&rows, kv, &v, &start, &end)
        }
        None => interpolate_rows(&rows, &v, degree, &start, &end),
    }
    .map_err(SkinError::Fit)?;
    if let Some(rk) = &rail_knots {
        surface = with_rails(&surface, &rails, rk, rational)?;
    }
    let (surface, rows) = match shift {
        None => (surface, rows),
        Some(t) => {
            let back = t.map(|x| -x);
            let rows_back: Vec<H> = rows_h.iter().map(|&h| rails::translated(h, back)).collect();
            (
                translate(&surface, back, rational)?,
                rows_of(&knots, count, &rows_back, rational)?,
            )
        }
    };
    let bound = through(&surface, &rows, &v)?;
    let Some(tolerance) = how.removal else {
        return Ok(StripSkinned {
            skinned: Skinned {
                surface,
                through: bound,
            },
            moved_knots,
        });
    };
    let keep: &[f64] = rail_knots.as_ref().map_or(&[], KnotVector::knots);
    let removed = surface
        .remove_knots(&[ParamAxis::V], [&[], keep], tolerance)
        .map_err(SkinError::Removal)?;
    Ok(StripSkinned {
        skinned: Skinned {
            surface: removed.surface,
            through: (bound + removed.bound) * (1.0 + gamma(1)),
        },
        moved_knots,
    })
}

/// The parameters across, one per section (the fit's own refusal where they are not).
fn params_of<'a>(how: &StripSkin<'a>, count: usize) -> Result<&'a [f64]> {
    let ts = how.params.ok_or(SkinError::RailsNeedParams)?;
    if ts.len() == count {
        Ok(ts)
    } else {
        Err(SkinError::Fit(SurfaceFitError::Fit {
            axis: ParamAxis::V,
            cause: FitError::ParameterCount {
                count: ts.len(),
                points: count,
            },
        }))
    }
}

/// The rows from their homogeneous points, rational or not.
fn rows_of(
    knots: &KnotVector,
    count: usize,
    rows_h: &[H],
    rational: bool,
) -> Result<CompatibleCurves<3>> {
    let xyz: Vec<[f64; 3]> = rows_h.iter().map(|h| [h[0], h[1], h[2]]).collect();
    if rational {
        let w: Vec<f64> = rows_h.iter().map(|h| h[3]).collect();
        CompatibleCurves::from_homogeneous(knots.clone(), count, xyz, w)
    } else {
        CompatibleCurves::new(knots.clone(), count, xyz, None)
    }
    .map_err(SkinError::Compatible)
}

/// The homogeneous net of `s`, row by row.
fn net_of(s: &NurbsSurface<3>) -> Vec<H> {
    match (s.weighted_points(), s.weights()) {
        (Some(wp), Some(w)) => wp
            .points()
            .iter()
            .zip(w.points())
            .map(|(p, &w)| [p[0], p[1], p[2], w])
            .collect(),
        _ => s
            .points()
            .points()
            .iter()
            .map(|p| [p[0], p[1], p[2], 1.0])
            .collect(),
    }
}

/// The surface on `u`, `v` with the homogeneous net `h` (`rows` by `cols`).
fn surface_of(
    s: &NurbsSurface<3>,
    h: &[H],
    v: KnotVector,
    rational: bool,
) -> Result<NurbsSurface<3>> {
    let u = s.knot_vector(ParamAxis::U).clone();
    let (rows, cols) = (u.point_count(), v.point_count());
    let net =
        |pts| Net::new(rows, cols, pts).map_err(|e| SkinError::Fit(SurfaceFitError::Surface(e)));
    let xyz: Vec<[f64; 3]> = h.iter().map(|h| [h[0], h[1], h[2]]).collect();
    if rational {
        let w: Vec<f64> = h.iter().map(|h| h[3]).collect();
        let w = Net::new(rows, cols, w).map_err(|e| SkinError::Fit(SurfaceFitError::Surface(e)))?;
        NurbsSurface::from_homogeneous(u, v, net(xyz)?, w)
    } else {
        NurbsSurface::new(u, v, net(xyz)?, None)
    }
    .map_err(|e| SkinError::Fit(SurfaceFitError::Surface(e)))
}

/// `s` moved by `t` (the pin's `Surface::translate`, point by point).
fn translate(s: &NurbsSurface<3>, t: [f64; 3], rational: bool) -> Result<NurbsSurface<3>> {
    let h: Vec<H> = net_of(s)
        .into_iter()
        .map(|h| rails::translated(h, t))
        .collect();
    surface_of(s, &h, s.knot_vector(ParamAxis::V).clone(), rational)
}

/// Knot values with their multiplicities, in order.
fn runs(k: &[f64]) -> Vec<(f64, usize)> {
    let mut out: Vec<(f64, usize)> = Vec::new();
    for &x in k {
        match out.last_mut() {
            Some((y, m)) if *y == x => *m += 1,
            _ => out.push((x, 1)),
        }
    }
    out
}

/// `s` and the rails on one knot vector across (the pin's `merge_knot_vectors`), the rails'
/// control points its first and last rows.
fn with_rails(
    s: &NurbsSurface<3>,
    rails: &[Option<NurbsCurve<4>>; 2],
    rail_knots: &KnotVector,
    rational: bool,
) -> Result<NurbsSurface<3>> {
    let p = rail_knots.degree();
    let (xs, xr) = rails::merge_knots(s.knot_vector(ParamAxis::V).knots(), rail_knots.knots(), p)
        .ok_or(SkinError::RailKnots(RailMismatch::Ends))?;
    let mut s = s.clone();
    for (t, m) in runs(&xs) {
        s = s
            .insert_knot(ParamAxis::V, t, m)
            .map_err(|e| SkinError::Fit(SurfaceFitError::Surface(e)))?;
    }
    let v = s.knot_vector(ParamAxis::V).clone();
    let cols = v.point_count();
    let mut h = net_of(&s);
    let rows = h.len() / cols.max(1);
    for (r, row) in rails.iter().zip([0, rows.saturating_sub(1)]) {
        let Some(r) = r else { continue };
        let mut r = r.clone();
        for (t, m) in runs(&xr) {
            r = r.insert_knot(t, m).map_err(SkinError::Rail)?;
        }
        let target = h
            .get_mut(row * cols..(row + 1) * cols)
            .ok_or(super::defect("a net row is missing"))?;
        if r.points().len() != cols {
            return Err(SkinError::RailKnots(RailMismatch::Ends));
        }
        target.copy_from_slice(r.points());
    }
    surface_of(&s, &h, v, rational)
}

/// How a G1 derivative curve is rescaled.
#[derive(Debug, Clone, Copy)]
enum Scale {
    /// By a constant.
    By(f64),
    /// By the linear function from the first value to the second over its domain.
    Line(f64, f64),
}

/// Whether weights are given and not all equal (the pin's `prune_rat`, for equal weights
/// exactly).
fn weighted(w: Option<&[f64]>) -> bool {
    w.is_some_and(|w| w.iter().any(|&x| Some(&x) != w.first()))
}

/// `c` as a polynomial curve of homogeneous points, unit weights when its own are all equal.
fn homogeneous(c: &NurbsCurve<3>) -> scx_nurbs::Result<NurbsCurve<4>> {
    let points: Vec<H> = match (c.weighted_points(), c.weights()) {
        (Some(wp), Some(w)) if weighted(Some(w)) => wp
            .iter()
            .zip(w)
            .map(|(p, &w)| [p[0], p[1], p[2], w])
            .collect(),
        _ => c.points().iter().map(|p| [p[0], p[1], p[2], 1.0]).collect(),
    };
    NurbsCurve::new(c.knot_vector().clone(), points, None)
}

/// The homogeneous lines of `strip.surface` beside its side (module docs): `i0, i1 = 0, 1`
/// at a min side with `fac = p / (U[p+1] - U[1])`, `n-1, n` at a max side with
/// `fac = p / (U[n+p] - U[n])`, along the side's knots.
fn strip_rows(strip: &Strip<'_>) -> scx_nurbs::Result<Rows> {
    let (s, side) = (strip.surface, strip.side);
    let across = side.along().opposite();
    let kv = s.knot_vector(across);
    let (p, k) = (kv.degree(), kv.knots());
    let last = kv.point_count().saturating_sub(1);
    let knot = |i: usize| k.get(i).copied().unwrap_or(f64::NAN);
    let (i0, i1, den, max) = match side {
        Boundary::UMin | Boundary::VMin => (0, 1, knot(p + 1) - knot(1), false),
        Boundary::UMax | Boundary::VMax => (
            last.saturating_sub(1),
            last,
            knot(last + p) - knot(last),
            true,
        ),
    };
    let unit = s.weights().is_none_or(|w| !weighted(Some(w.points())));
    let at = |i: usize, j: usize| -> H {
        let (i, j) = if across == ParamAxis::U {
            (i, j)
        } else {
            (j, i)
        };
        match (unit, s.weighted_points(), s.weights()) {
            (false, Some(wp), Some(w)) => {
                let (p, w) = (wp.get(i, j), w.get(i, j));
                p.zip(w)
                    .map_or([f64::NAN; 4], |(p, &w)| [p[0], p[1], p[2], w])
            }
            _ => s
                .points()
                .get(i, j)
                .map_or([f64::NAN; 4], |p| [p[0], p[1], p[2], 1.0]),
        }
    };
    let along = s.knot_vector(side.along());
    let line = |i: usize| (0..along.point_count()).map(|j| at(i, j)).collect();
    let rows = Rows {
        lo: line(i0),
        hi: line(i1),
        fac: p as f64 / den,
        max,
        knots: along.clone(),
        continuity: strip.continuity,
    };
    // The derivative curve must be a curve on the side's knots.
    NurbsCurve::new(rows.knots.clone(), rows.derivative(), None)?;
    Ok(rows)
}

/// `f d` on `knots` (the knots of `d` raised by one degree), `f` the linear function from `f0`
/// to `f1` over the domain of `d` (the pin's `CurveFunction::multiply_crv_4d` with the function
/// on `[0, 1]` mapped onto that domain): the product lies in that spline space, so it is the
/// interpolant of its values at the Greville abscissae.
fn times_line(d: &NurbsCurve<4>, f0: f64, f1: f64, knots: &KnotVector) -> Result<Vec<H>> {
    let (a, b) = d.knot_vector().ends();
    let q = knots.degree();
    let k = knots.knots();
    let n = knots.point_count();
    let t: Vec<f64> = (0..n)
        .map(|i| match i {
            0 => a,
            _ if i + 1 == n => b,
            _ => k
                .get(i + 1..=i + q)
                .map_or(f64::NAN, |w| w.iter().sum::<f64>() / q as f64),
        })
        .collect();
    let fit_err = |cause| {
        SkinError::Fit(SurfaceFitError::Fit {
            axis: ParamAxis::U,
            cause,
        })
    };
    let data = t
        .iter()
        .map(|&u| {
            let f = f0 + (f1 - f0) * ((u - a) / (b - a));
            d.point(u, Approach::Above)
                .map(|p| p.map(|x| x * f))
                .map_err(|e| fit_err(FitError::Nurbs(e)))
        })
        .collect::<Result<Vec<H>>>()?;
    fit::interpolate_on(knots, &data, &t, &End::Point, &End::Point)
        .map(|s| s.points().to_vec())
        .map_err(fit_err)
}

/// The length of the polygon through `pts`.
fn polygon(pts: impl Iterator<Item = [f64; 3]>) -> f64 {
    let pts: Vec<[f64; 3]> = pts.collect();
    pts.windows(2)
        .filter_map(|w| match w {
            [a, b] => Some(rails::distance(*a, *b)),
            _ => None,
        })
        .sum::<f64>()
}

fn norm<const N: usize>(a: &[f64; N]) -> f64 {
    a.iter().map(|x| x * x).sum::<f64>().sqrt()
}
