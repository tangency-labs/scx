// Written for solidcorex. Apache-2.0.
//! Whether a free-form path bends tighter than a profile square to it reaches (PF1091): the
//! skinned route's rule ([`crate::sweep_point_path`]), decided up front before any station is
//! placed.
//!
//! A section square to the path turns, as it moves along, about the path's centre of
//! curvature: a profile point `d` off the path in the section moves at `1 - κ (d · N)` times
//! the path's speed (the rotation-minimising frame, `N` the principal normal). Where `d · N`
//! reaches the radius of curvature `1 / κ`, the walls stop and fold back. The exact sweep
//! refuses an arc whose radius is not more than the zone beyond the profile's reach
//! (`scx_make`'s `clear_of_axes`, [`Refusal::TightArc`]); here each piece of the path is held
//! to the same rule:
//!
//! - **a line** never bends;
//! - **an arc** by its radius, exactly as the exact sweep reads it;
//! - **a free-form span** by its greatest curvature, a certified branch and bound
//!   ([`scx_curve::Curve::greatest`] with [`Measure::Curvature`]): the search gives a value met
//!   on the span and proves no curvature above it by more than its gap. The span is clear
//!   only when that proof puts every radius of curvature more than the zone beyond the reach;
//!   otherwise it is [`Refusal::TightArc`], its `radius` the least radius of curvature met.
//!   The gap is a quarter of the zone, read as a radius at the limit, so a span refused
//!   without being proved tight reaches within a quarter of the zone of the limit, a tie at
//!   the resolution. No sample decides: the answer is certified, and owes nothing.
//!   The search runs first to a coarse gap, [`COARSE_GAP`] of the limit: its value plus that
//!   gap is as much a proved bound as the fine one's, and clears the span when it is under the
//!   limit (PF4863: a cubic quarter turn bending at 0.998 of the limit took 1,859 enclosures
//!   to the fine gap, on a curvature that barely changes along it). Only a span the coarse
//!   bound does not clear is searched again to the fine gap, which decides it as before.
//!
//! On a path in one plane a plain profile keeps its place across that plane, so its reach is
//! read towards the side each bend turns to ([`Reach::Sided`], PF11780): how tall it stands along
//! the plane's normal, and how far out from the bend, fold nothing. Any other profile's reach is
//! its farthest point from the path at its largest scale, the same isotropic reach the exact
//! sweep reads (a twist or a turning frame may point it any way).
//! The pin's curve sweep skins the stations whatever the bend, and names the fold afterwards
//! where its check refuses the body: by the same reach towards the bend's inside, read at 257
//! stations of each span in a plane (`cad_geom::path::folding_bend`).

use scx_curve::{Curve, Measure};
use scx_make::{MakeError, Refusal};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::frames::radial_from_axis;
use std::sync::Arc;

use crate::fold::{Fold, SweepFold};
use crate::path_sweep::PathSweepCause;
use crate::point_path::PathCause;
use crate::space_path::PathSeg;

/// The first search's gap, as a part of the curvature limit (module docs): `2^-13`, so a span
/// bending at 0.999 of the limit is cleared without the fine search.
const COARSE_GAP: f64 = 1.0 / 8192.0;
/// The gap of the search before it, as a part of the curvature limit, where the bound itself is
/// not read ([`Bound::Limit`]): a span bending at under 3/4 of the limit is cleared by it.
const ROUGH_GAP: f64 = 0.25;

/// What a caller of [`search`] reads of a piece's curvature bound.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Bound {
    /// Its value: within [`COARSE_GAP`] of the curvature met.
    Value,
    /// Whether it is under the limit for the whole of the reach ([`Reach::most`]): the answer is
    /// that of [`Bound::Value`], and the bound as much proved, but it may be a quarter of the
    /// limit over the curvature met, so what it does not prove is no refusal (PF7602: the
    /// curvature of a bend near an arc hardly changes along it, and a bound within the coarse
    /// gap took 78 M instructions a bend).
    Limit,
}

/// What [`clear_of_bends`] found: the folds let through, and each piece's curvature bound.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Bends {
    /// The pieces that bend too tightly, under [`SweepFold::Allow`], in path order.
    pub(crate) folds: Vec<Fold>,
    /// Each piece's greatest curvature, proved (1/mm): a line's 0, an arc's its radius's
    /// inverse, a free-form span's the search's value plus its gap.
    pub(crate) most: Vec<f64>,
}

/// How far a profile reaches towards the centre a path bends about, as [`search`] holds the
/// path to it: a bend is clear while its radius of curvature is more than the zone over it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Reach {
    /// The same whichever way the path bends.
    Round(f64),
    /// On a path in one plane ([`one_plane`]), by the way it bends about the plane's unit
    /// `normal`: a profile standing to one side of the path is folded only by a bend towards
    /// that side (PF6369).
    Sided {
        /// The path's plane's unit normal.
        normal: Vec3,
        /// The reach against a bend turning right-handed about `normal`, and left-handed: 0
        /// for a profile wholly on the other side.
        sides: [f64; 2],
    },
}

impl Reach {
    /// The reach whichever way the path bends.
    pub(crate) fn most(self) -> f64 {
        match self {
            Self::Round(r) => r,
            Self::Sided { sides: [a, b], .. } => a.max(b),
        }
    }

    /// The reach against a bend whose turn about the plane's normal has the sign of `turn`.
    fn against(self, turn: f64) -> f64 {
        match self {
            Self::Sided { sides: [a, _], .. } if turn > 0.0 => a,
            Self::Sided { sides: [_, b], .. } if turn < 0.0 => b,
            _ => self.most(),
        }
    }

    /// The reach against a bend about `axis`, `turn` right-handed round it.
    fn about(self, axis: Vec3, turn: f64) -> f64 {
        match self {
            Self::Round(r) => r,
            Self::Sided { normal, .. } => self.against(axis.dot(normal) * turn),
        }
    }

    /// The reach against every bend of the span with the control points `ctrl`; `None` where it
    /// bends both ways and the two reaches differ.
    ///
    /// The turn `C' x C''` of a span has the sign of `det(H, H', H'')`, the sum over control
    /// points `i < j < k` of `w_i w_j w_k` times the turn of the triangle `P_i P_j P_k` times
    /// the Wronskian of their Bernstein polynomials, none of which is negative: so a span whose
    /// triangles all turn one way (to the rounding of their products) bends that way only.
    fn along(self, ctrl: &[[f64; 4]]) -> Option<f64> {
        let Self::Sided {
            normal,
            sides: [left, right],
        } = self
        else {
            return Some(self.most());
        };
        let points: Vec<Point3> = ctrl
            .iter()
            .map(|&[x, y, z, w]| Point3::new(x / w, y / w, z / w))
            .collect();
        let size = points
            .iter()
            .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
            .fold(0.0_f64, f64::max);
        let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
        for (i, &p) in points.iter().enumerate() {
            for (j, &q) in points.iter().enumerate().skip(i + 1) {
                for &r in points.iter().skip(j + 1) {
                    let turn = normal.dot((q - p).cross(r - p));
                    let slack = gamma(16) * size * ((q - p).length() + (r - p).length());
                    if turn.is_nan() {
                        return None;
                    }
                    if turn > slack {
                        hi = hi.max(turn);
                    } else if turn < -slack {
                        lo = lo.min(turn);
                    }
                }
            }
        }
        if left == right || lo == 0.0 {
            Some(left)
        } else if hi == 0.0 {
            Some(right)
        } else {
            None
        }
    }
}

/// The most times [`stretches`] halves a span that bends both ways: past it what still holds
/// an inflection is a part in 2^10 of the span, all but straight, held to the greater reach.
const INFLECTION_HALVINGS: usize = 10;

/// The span `ctrl` over `[0, 1]` in stretches `(control points, from, to, reach)`, each
/// bending one way where the reach depends on it ([`Reach::along`]), halved towards its
/// inflections.
fn stretches(ctrl: &[[f64; 4]], reach: Reach) -> Vec<(Vec<[f64; 4]>, f64, f64, f64)> {
    let mut out = Vec::new();
    let mut todo = vec![(ctrl.to_vec(), 0.0, 1.0, 0)];
    while let Some((c, from, to, depth)) = todo.pop() {
        match reach.along(&c) {
            Some(r) => out.push((c, from, to, r)),
            None if depth == INFLECTION_HALVINGS => out.push((c, from, to, reach.most())),
            None => {
                let mid = 0.5 * (from + to);
                let (left, right) = halved(&c);
                // the first half on top: the stretches come out in order
                todo.push((right, mid, to, depth + 1));
                todo.push((left, from, mid, depth + 1));
            }
        }
    }
    out
}

/// The two halves of a Bezier span (de Casteljau at a half, homogeneous).
fn halved(ctrl: &[[f64; 4]]) -> (Vec<[f64; 4]>, Vec<[f64; 4]>) {
    let [left, right] =
        scx_num::de_casteljau::split_by(ctrl, |&[px, py, pz, pw], &[qx, qy, qz, qw]| {
            [
                0.5 * (px + qx),
                0.5 * (py + qy),
                0.5 * (pz + qz),
                0.5 * (pw + qw),
            ]
        });
    (left, right)
}

/// Every piece of `segs` bends about a radius more than `zone` beyond `reach` (module docs);
/// under [`SweepFold::Allow`] each piece that does not is returned as a [`Fold`] instead of
/// refused, in path order (empty when the path is clear), with each piece's proved greatest
/// curvature ([`Bends`]).
///
/// # Errors
///
/// [`Refusal::TightArc`] (`piece` the segment) under [`SweepFold::Refuse`], or
/// [`PathSweepCause::Bend`] when the search for a span's greatest curvature gives no answer
/// (its budget, a stop, a span that stops).
pub(crate) fn clear_of_bends(
    segs: &[PathSeg],
    reach: Reach,
    zone: f64,
    fold: SweepFold,
    bound_read: Bound,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bends, PathSweepCause> {
    let mut folds = Vec::new();
    let most = search(
        segs,
        reach,
        zone,
        bound_read,
        budget,
        stop,
        &mut |f, _| match fold {
            SweepFold::Refuse => Err(PathSweepCause::Make(MakeError::Refused(
                Refusal::TightArc {
                    piece: f.piece,
                    radius: f.radius,
                    reach: f.reach,
                },
            ))),
            SweepFold::Allow => {
                folds.push(f);
                Ok(())
            }
        },
    )?;
    Ok(Bends { folds, most })
}

/// Each piece's proved greatest curvature, `tight` given each stretch of the path that bends
/// about a radius not more than `zone` beyond `reach` there, with the parameter of its
/// tightest point on its piece (0 to 1), in path order.
///
/// # Errors
///
/// What `tight` answers, or [`PathSweepCause::Bend`] as [`clear_of_bends`].
pub(crate) fn search(
    segs: &[PathSeg],
    reach: Reach,
    zone: f64,
    bound_read: Bound,
    budget: &mut Budget,
    stop: &Stop,
    tight: &mut dyn FnMut(Fold, f64) -> Result<(), PathSweepCause>,
) -> Result<Vec<f64>, PathSweepCause> {
    let mut most = Vec::with_capacity(segs.len());
    let whole = reach;
    for (i, seg) in segs.iter().enumerate() {
        match *seg {
            PathSeg::Line { .. } => most.push(0.0),
            PathSeg::Arc {
                a,
                centre,
                axis,
                angle,
            } => {
                let d = a - centre;
                let off = axis
                    .normalized()
                    .map(|k| d - k.as_vec() * k.as_vec().dot(d));
                let radius = off.map_or(f64::NAN, Vec3::length);
                most.push(1.0 / radius * (1.0 + gamma(8)));
                let reach = reach.about(axis, angle);
                if radius.is_nan() || radius - reach <= zone {
                    let toward = off.and_then(|o| (-o).normalized()).map(UnitVec3::as_vec);
                    tight(
                        Fold {
                            piece: i,
                            radius,
                            reach,
                            at: a,
                            toward,
                        },
                        0.0,
                    )?;
                }
            }
            // a helix bends everywhere alike, about the radius (r^2 + c^2) / r, toward its axis
            PathSeg::Helix { a, axis, angle, .. } => {
                let (radius, toward) = helix_bend(seg);
                most.push(1.0 / radius * (1.0 + gamma(8)));
                let reach = reach.about(axis, angle);
                if radius.is_nan() || radius - reach <= zone {
                    tight(
                        Fold {
                            piece: i,
                            radius,
                            reach,
                            at: a,
                            toward,
                        },
                        0.0,
                    )?;
                }
            }
            PathSeg::Bezier(b) => {
                let mut bound = 0.0_f64;
                for (ctrl, from, to, reach) in stretches(b.ctrl(), reach) {
                    // a curvature at or above this reaches within the zone of the centre of
                    // curvature
                    let limit = 1.0 / (reach + zone);
                    let curve = curve_of(&ctrl).ok_or(PathCause::Interval)?;
                    // a quarter of the zone, as a radius at the limit
                    let fine = 0.25 * zone * limit * limit;
                    let over = Extent1d::new(0.0, 1.0).ok_or(PathSweepCause::Station)?;
                    let mut greatest = |gap: f64| {
                        curve
                            .greatest(over, Measure::Curvature, gap, budget, stop)
                            .map_err(PathSweepCause::Bend)
                            .map(|found| (found, gap))
                    };
                    let coarse = (COARSE_GAP * limit).max(fine);
                    // The greatest curvature is under the rough bound, and the coarse search's
                    // bound at most the coarse gap over that: with room for it (twice, for
                    // rounding) under the lesser limit both answers are the coarse search's.
                    let least = 1.0 / (whole.most() + zone);
                    let rough = match bound_read {
                        Bound::Limit if ROUGH_GAP * least > coarse => {
                            Some(greatest(ROUGH_GAP * least)?)
                                .filter(|(found, gap)| found.value + gap + 2.0 * coarse < least)
                        }
                        _ => None,
                    };
                    let (found, gap) = match rough {
                        Some(rough) => rough,
                        None => match greatest(coarse)? {
                            (found, gap) if found.value + gap < limit => (found, gap),
                            _ => greatest(fine)?,
                        },
                    };
                    bound = bound.max(found.value + gap);
                    if found.value.is_nan() || found.value + gap >= limit {
                        let jet = curve.jet::<2>(found.at, Approach::Above);
                        let [d1, d2] = jet.d;
                        let along = d1.length_squared();
                        let toward = (along > 0.0)
                            .then(|| d2 - d1 * (d1.dot(d2) / along))
                            .and_then(Vec3::normalized)
                            .map(UnitVec3::as_vec);
                        tight(
                            Fold {
                                piece: i,
                                radius: 1.0 / found.value,
                                reach,
                                at: jet.point,
                                toward,
                            },
                            from + (to - from) * found.at,
                        )?;
                    }
                }
                most.push(bound);
            }
        }
    }
    Ok(most)
}

/// The first piece of `segs` whose curvature met at its start is already at or past the limit
/// for `reach` (the limit [`search`] holds every piece to), as the fold there: a tight bend
/// found without the certified search. Read first for an oblique profile (PF2693), whose reach
/// through its lean may be so large that the search would spend its gap, a quarter of the zone
/// as a radius at a limit near zero, proving what one point shows.
pub(crate) fn tight_at_a_start(segs: &[PathSeg], reach: Reach, zone: f64) -> Option<Fold> {
    segs.iter().enumerate().find_map(|(piece, seg)| {
        let (radius, reach, toward) = match *seg {
            PathSeg::Line { .. } => return None,
            PathSeg::Arc {
                a,
                centre,
                axis,
                angle,
            } => {
                let d = a - centre;
                let k = axis.normalized()?.as_vec();
                let off = d - k * k.dot(d);
                (off.length(), reach.about(axis, angle), -off)
            }
            PathSeg::Helix { axis, angle, .. } => {
                let (radius, toward) = helix_bend(seg);
                (
                    radius,
                    reach.about(axis, angle),
                    toward.unwrap_or(Vec3::ZERO),
                )
            }
            PathSeg::Bezier(b) => {
                let [d1, d2] = curve_of(b.ctrl())?.jet::<2>(0.0, Approach::Above).d;
                let (speed, turn) = (d1.length(), d1.cross(d2));
                (
                    speed * speed * speed / turn.length(),
                    reach.about(turn, 1.0),
                    d2 - d1 * (d1.dot(d2) / (speed * speed)),
                )
            }
        };
        (radius.is_nan() || radius <= reach + zone).then(|| Fold {
            piece,
            radius,
            reach,
            at: seg.start(),
            toward: toward.normalized().map(UnitVec3::as_vec),
        })
    })
}

/// A helix's radius of curvature, `(r^2 + c^2) / r` for radius r and rise c per radian (the
/// same all along it), and the unit direction it bends toward at its start (square to the
/// axis, toward it); NaN for a segment that is not a helix or has no axis or radius.
fn helix_bend(seg: &PathSeg) -> (f64, Option<Vec3>) {
    let PathSeg::Helix {
        a,
        centre,
        axis,
        rise,
        ..
    } = *seg
    else {
        return (f64::NAN, None);
    };
    if axis.normalized().is_none() {
        return (f64::NAN, None);
    }
    let off = radial_from_axis(centre, axis, a);
    let r = off.length();
    let radius = if r > 0.0 {
        (r * r + rise * rise) / r
    } else {
        f64::NAN
    };
    (radius, (-off).normalized().map(UnitVec3::as_vec))
}

/// The span as a curve on `[0, 1]`: one Bezier piece of its degree, rational with its weights.
pub(crate) fn curve_of(ctrl: &[[f64; 4]]) -> Option<Curve> {
    let n = ctrl.len().checked_sub(1)?;
    let knots: Vec<f64> = core::iter::repeat_n(0.0, n + 1)
        .chain(core::iter::repeat_n(1.0, n + 1))
        .collect();
    let knots = KnotVector::new(n, knots).ok()?;
    let weighted = ctrl.iter().map(|&[x, y, z, _]| [x, y, z]).collect();
    let weights = ctrl.iter().map(|&[.., w]| w).collect();
    let c = NurbsCurve::from_homogeneous(knots, weighted, weights).ok()?;
    Some(Curve::Nurbs(Arc::new(c)))
}

/// The unit normal of the plane every piece of `segs` lies in (within rounding, its control
/// points' and an arc's centre, its axis along the normal), where they bend somewhere; `None`
/// otherwise (PF4865). On such a path the rotation-minimising frame turns about the normal
/// with the tangent, so an oblique profile's walls fold only where the curvature times the
/// profile's reach across the normal's cross its plane's normal reaches the lean ([`crate::sweep_point_path`]).
pub(crate) fn one_plane(segs: &[PathSeg]) -> Option<UnitVec3> {
    let mut pts: Vec<Point3> = Vec::new();
    let mut axes: Vec<Vec3> = Vec::new();
    for seg in segs {
        match *seg {
            PathSeg::Line { a, b } => pts.extend([a, b]),
            PathSeg::Arc {
                a, centre, axis, ..
            } => {
                pts.extend([a, centre, seg.end()]);
                axes.push(axis);
            }
            // a helix that rises leaves every plane; one that does not is an arc
            PathSeg::Helix {
                a,
                centre,
                axis,
                rise,
                ..
            } => {
                if rise != 0.0 {
                    return None;
                }
                pts.extend([a, centre, seg.end()]);
                axes.push(axis);
            }
            PathSeg::Bezier(b) => {
                for &[x, y, z, w] in b.ctrl() {
                    if w.is_nan() || w <= 0.0 {
                        return None;
                    }
                    pts.push(Point3::new(x / w, y / w, z / w));
                }
            }
        }
    }
    let base = *pts.first()?;
    let normal = if let Some(&k) = axes.first() {
        k.normalized()?
    } else {
        // the chord to the farthest point from the first, and the widest cross with it: two passes,
        // and every point is held to the plane below
        let widest = |of: &dyn Fn(Point3) -> Vec3| {
            pts.iter().fold(Vec3::ZERO, |best, &p| {
                let v = of(p);
                if v.length_squared() > best.length_squared() {
                    v
                } else {
                    best
                }
            })
        };
        let chord = widest(&|p| p - base);
        widest(&|p| (p - base).cross(chord)).normalized()?
    };
    let k = normal.as_vec();
    let scale = pts
        .iter()
        .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
        .fold(0.0_f64, f64::max);
    let flat = gamma(64) * scale;
    let on = pts.iter().all(|&p| k.dot(p - base).abs() <= flat);
    let square = axes.iter().all(|a| {
        a.normalized()
            .is_some_and(|u| u.as_vec().cross(k).length() <= gamma(64))
    });
    (on && square).then_some(normal)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::space_path::SpaceBezier;

    /// 800 cubics end to end along a line lie in no one plane; the last control point off the line
    /// gives them one, and one more off that plane takes it away again.
    #[test]
    fn a_plane_is_found_from_the_farthest_points() {
        let line = |last: [Point3; 2]| -> Vec<PathSeg> {
            (0..800)
                .map(|i| {
                    let x = |j: u32| Point3::new(f64::from(3 * i + j), 0.0, 0.0);
                    let [c, d] = if i == 799 { last } else { [x(2), x(3)] };
                    PathSeg::Bezier(SpaceBezier::cubic([x(0), x(1), c, d]).unwrap())
                })
                .collect()
        };
        let on = Point3::new(2399.0, 0.0, 0.0);
        let end = Point3::new(2400.0, 0.0, 0.0);
        assert!(one_plane(&line([on, end])).is_none());
        let up = Point3::new(2400.0, 1e-3, 0.0);
        let normal = one_plane(&line([on, up])).unwrap().as_vec();
        assert!((normal.z.abs() - 1.0).abs() < 1e-12, "{normal:?}");
        let off = Point3::new(2399.0, 0.0, 1e-3);
        assert!(one_plane(&line([off, up])).is_none());
    }

    /// A quarter turn of radius `r` and one of `1.1 r` on from it.
    fn turns(r: f64) -> Vec<PathSeg> {
        let turn = |x: f64, r: f64| {
            let h = r * 0.552_284_749_830_793_4;
            let ctrl = [
                Point3::new(x, 0.0, 0.0),
                Point3::new(x + h, 0.0, 0.0),
                Point3::new(x + r, r - h, 0.0),
                Point3::new(x + r, r, 0.0),
            ];
            PathSeg::Bezier(SpaceBezier::cubic(ctrl).unwrap())
        };
        vec![turn(0.0, r), turn(3.0 * r, 1.1 * r)]
    }

    /// PF7602: where a caller reads only whether a bend is under the limit, the rough search
    /// gives the coarse one's answers: the same stretches tight, and the same bends under the
    /// limit for the whole reach, at every reach from far under the radius to past it; and a
    /// bend far under is read with a tenth of the enclosures.
    #[test]
    fn a_bound_read_only_against_the_limit_gives_the_same_answers() {
        const ZONE: f64 = 1.0e-5;
        let segs = turns(10.0);
        let found = |reach: Reach, read: Bound| {
            let (mut folds, mut budget) = (Vec::new(), Budget::unlimited());
            let most = search(
                &segs,
                reach,
                ZONE,
                read,
                &mut budget,
                &Stop::new(),
                &mut |f, x| {
                    folds.push((f, x));
                    Ok(())
                },
            )
            .unwrap();
            let past = most.iter().map(|k| k * (reach.most() + ZONE) >= 1.0);
            ((folds, past.collect::<Vec<_>>()), budget.used())
        };
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let mut tight = 0;
        for share in [
            0.1, 0.5, 0.7, 0.74, 0.76, 0.9, 0.99, 0.997, 0.9999, 1.0, 1.05, 1.2,
        ] {
            let r = 10.0 * share;
            for reach in [
                Reach::Round(r),
                Reach::Sided {
                    normal,
                    sides: [r, 0.3 * r],
                },
                Reach::Sided {
                    normal,
                    sides: [0.3 * r, r],
                },
            ] {
                let (value, _) = found(reach, Bound::Value);
                let (limit, _) = found(reach, Bound::Limit);
                assert_eq!(value, limit, "{reach:?}");
                tight += value.0.len();
            }
        }
        assert!(tight > 6, "{tight}");
        let cost = |read| found(Reach::Round(1.0), read).1;
        assert!(10 * cost(Bound::Limit) < cost(Bound::Value));
    }
}
