// Written for solidcorex. Apache-2.0.
//! `SURFACE_OF_REVOLUTION` and `SURFACE_OF_LINEAR_EXTRUSION` (SP6, research 74 §63) as the
//! kernel's kinds: the file's swept curve read as a [`SweptCurve`] (a `TRIMMED_CURVE`'s basis
//! run the standard's way, its trimmed piece), its surface recognised by
//! [`scx_surface::revolved`] and [`scx_surface::extruded`], the one home of the recognition
//! (the quadrics a line or a circle sweeps, every other generator procedural or exact NURBS).
//! A surface that needs the face's box waits as the file's kind where the caller gives none.

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::part42::geom::{self, Trim, TrimPreference};
use scx_surface::{
    RevolvedHalf, Surface, SweptCurve, SweptError, extruded, parameter_of, revolved_apart,
    revolved_halves,
};

use super::trims::runs_as_made;
use super::{NotMade, Recognize, curve, point, surface_err, vec};
use crate::import::{GeomCause, Waits};
use scx_num::units::{Accuracy, Length};

type Made = Result<(Surface, Option<Length>), NotMade>;

fn placement() -> NotMade {
    NotMade::Bad(GeomCause::Placement)
}

/// A recognition's refusal as the reader's: a surface that needs the face's box waits as
/// `waits`.
fn made(e: &SweptError, waits: Waits) -> NotMade {
    match e {
        SweptError::Unbounded => NotMade::Waits(waits),
        SweptError::Curve(e) => super::curve_err(*e),
        SweptError::Surface(e) => surface_err(*e),
        _ => placement(),
    }
}

/// A `VECTOR` in millimetres: `scale[i] . magnitude . orientation[i] / |orientation|`.
pub(super) fn vector_mm(v: &geom::Vector) -> Option<Vec3> {
    let o = vec(v.orientation);
    let unit = o.normalized()?.as_vec();
    let w = Vec3::new(
        v.scale[0] * unit.x,
        v.scale[1] * unit.y,
        v.scale[2] * unit.z,
    ) * v.magnitude;
    (w.is_finite() && w.length() > 0.0).then_some(w)
}

/// One end of a `TRIMMED_CURVE` as `g`'s parameter: the trim its preference names where it
/// has both, a parameter value read as ISO 10303-42 parametrises `basis` (a line's along its
/// written vector, a conic's as its angle).
fn trim_at(basis: &geom::Curve, g: &Curve, trims: &[Trim], pref: TrimPreference) -> Option<f64> {
    let param = trims.iter().find_map(|t| match t {
        Trim::Parameter(x) => Some(*x),
        Trim::Point(_) => None,
    });
    let at = trims.iter().find_map(|t| match t {
        Trim::Point(p) => Some(point(*p)),
        Trim::Parameter(_) => None,
    });
    let from_param = |t: f64| match basis {
        geom::Curve::Line { origin, vector } => {
            parameter_of(g, point(*origin) + vector_mm(vector)? * t)
        }
        // An open conic's parameter is ISO 10303-42's (`curve`).
        geom::Curve::Circle { .. }
        | geom::Curve::Ellipse { .. }
        | geom::Curve::Parabola { .. }
        | geom::Curve::Hyperbola { .. } => Some(t),
        _ => None,
    };
    match (pref, param, at) {
        (TrimPreference::Parameter, Some(t), _) | (_, Some(t), None) => from_param(t),
        (_, _, Some(p)) => parameter_of(g, p),
        (_, None, None) => None,
    }
}

/// The furthest from zero a trim of a circle or an ellipse is read, in radians. The range is a
/// choice, far past any real angle and short of where a turn is lost in the rounding (the next
/// `f64` is 2^-12 on). It holds for every pair of trims, also for one already in order.
const FURTHEST_ANGLE: f64 = (1_u64 << 40) as f64;

/// Where a piece of a circle or an ellipse from `t1` ends that is written to end at `t2`: `t2`
/// itself where it lies on from `t1` the way the piece runs (up with `sense`, else down), or
/// the fewest turns on from it that it first does, as computed: strictly past `t1`. `None` where
/// either is past [`FURTHEST_ANGLE`] or not finite.
pub(super) fn wound(t1: f64, t2: f64, sense: bool) -> Option<f64> {
    if !(t1.abs() <= FURTHEST_ANGLE && t2.abs() <= FURTHEST_ANGLE) {
        return None;
    }
    let way = if sense { 1.0 } else { -1.0 };
    let (from, to) = (way * t1, way * t2);
    if to > from {
        return Some(t2);
    }
    let turns = ((from - to) / TAU).floor() + 1.0;
    // The quotient may round up to a whole number, and the product down onto the start: the
    // count is then one less or one more.
    [turns - 1.0, turns, turns + 1.0]
        .into_iter()
        .map(|n| to + n * TAU)
        .find(|&end| end > from)
        .map(|end| way * end)
}

/// The swept curve: a `SURFACE_CURVE` is its 3-D curve, and a `TRIMMED_CURVE` its basis, run
/// backwards where `sense_agreement` is false (the standard's parametrisation of the trimmed
/// curve, which sets the surface's normal), with the middle of its trimmed piece.
fn generator(c: &geom::Curve) -> Result<SweptCurve, NotMade> {
    match c {
        geom::Curve::SurfaceCurve { curve_3d, .. } => generator(curve_3d),
        geom::Curve::Trimmed {
            basis,
            trim_1,
            trim_2,
            sense,
            preference,
        } => {
            let inner = generator(basis)?;
            let g = inner.curve;
            let ends = trim_at(basis, &g, trim_1, *preference).zip(trim_at(
                basis,
                &g,
                trim_2,
                *preference,
            ));
            let ends = match ends {
                // The trimmed piece runs from `t1` to `t2` forwards when it agrees with the
                // basis, backwards when not.
                Some((t1, t2)) if matches!(g, Curve::Circle(_) | Curve::Ellipse(_)) => {
                    let t2 = wound(t1, t2, *sense).ok_or(NotMade::Bad(GeomCause::Trim))?;
                    Some((t1, t2))
                }
                other => other,
            };
            let piece = ends.map(|(t1, t2)| (t1.min(t2), t1.max(t2)));
            let mid = piece.map(|(lo, hi)| 0.5 * (lo + hi));
            let ends = piece.filter(|(lo, hi)| lo < hi);
            if *sense {
                Ok(SweptCurve {
                    curve: g,
                    mid,
                    ends,
                })
            } else {
                // `Curve::reversed` is `C(-t)` for every kind, a NURBS curve's too.
                Ok(SweptCurve {
                    curve: g.reversed(),
                    mid: mid.map(|t| -t),
                    ends: ends.map(|(lo, hi)| (-hi, -lo)),
                })
            }
        }
        // A replica of a trimmed curve runs as the trimmed curve does.
        _ => {
            let made = curve(c)?;
            Ok(SweptCurve {
                curve: if runs_as_made(c) {
                    made
                } else {
                    made.reversed()
                },
                mid: None,
                ends: None,
            })
        }
    }
}

/// A `SURFACE_OF_REVOLUTION` ([`revolved`]): built only for a caller that gives `reach` (the
/// build; it can place a procedural face): with `None` a surface that is no quadric waits as
/// [`Waits::Revolution`].
pub(crate) fn revolution(
    profile: &geom::Curve,
    axis: &geom::Axis1,
    rec: &mut Recognize<'_>,
    reach: Option<&Extent3d>,
    corners: &[Point3],
) -> Made {
    let c = point(axis.origin);
    let v = match axis.direction {
        None => Vec3::Z,
        Some(d) => vec(d),
    };
    if v.normalized().is_none() || !c.is_finite() {
        return Err(placement());
    }
    let g = match generator(profile) {
        Err(NotMade::Waits(Waits::OtherCurve)) => return Err(NotMade::Waits(Waits::Revolution)),
        other => other?,
    };
    let acc = [rec.as_kind(), rec.accuracy].map(Accuracy::length);
    revolved_apart(&g, c, v, acc, reach, corners, rec.budget, rec.stop)
        .map_err(|e| made(&e, Waits::Revolution))
}

/// The halves of a whole revolved circle or ellipse a face may lie on ([`halves`]): the
/// generator, the axis's point and direction, and the two halves, the one [`revolution`]
/// turns first.
#[derive(Clone, Debug)]
pub(crate) struct Halves {
    pub g: SweptCurve,
    pub c: Point3,
    pub v: Vec3,
    pub pair: [RevolvedHalf; 2],
}

/// Where a face on the `SURFACE_OF_REVOLUTION` of `profile` about `axis`, its corners
/// `corners`, lies on either half of a whole circle or ellipse that meets the axis (its
/// boundary does not say which, [`revolved_halves`]): the two halves (row PF5745).
pub(crate) fn halves(
    profile: &geom::Curve,
    axis: &geom::Axis1,
    accuracy: Length,
    corners: &[Point3],
) -> Option<Halves> {
    let c = point(axis.origin);
    let v = axis.direction.map_or(Vec3::Z, vec);
    let g = generator(profile).ok()?;
    let halves = revolved_halves(&g, c, v, corners, accuracy.mm())?;
    Some(Halves {
        g,
        c,
        v,
        pair: halves,
    })
}

/// [`revolution`] on the half of its whole circle or ellipse round the parameter `mid` (a
/// [`RevolvedHalf::mid`] of [`halves`]), taken for the profile's written piece.
pub(crate) fn revolution_on(
    profile: &geom::Curve,
    axis: &geom::Axis1,
    rec: &mut Recognize<'_>,
    reach: Option<&Extent3d>,
    corners: &[Point3],
    mid: f64,
) -> Made {
    let v = axis.direction.map_or(Vec3::Z, vec);
    let acc = [rec.as_kind(), rec.accuracy].map(Accuracy::length);
    let mut g = generator(profile)?;
    g.mid = Some(mid);
    // The axis as written, its point and ratios: [`scx_surface::revolved`] turns a conic
    // about the foot of its centre and reads its side from these (t2 1220zzL3, 1220zzL6).
    let c = point(axis.origin);
    revolved_apart(&g, c, v, acc, reach, corners, rec.budget, rec.stop)
        .map_err(|e| made(&e, Waits::Revolution))
}

/// A `SURFACE_OF_LINEAR_EXTRUSION` ([`extruded`]); with `reach` `None` a surface that is no
/// cylinder or plane waits as [`Waits::Extrusion`].
pub(crate) fn extrusion(
    profile: &geom::Curve,
    vector: &geom::Vector,
    rec: &mut Recognize<'_>,
    reach: Option<&Extent3d>,
) -> Made {
    let a = vector_mm(vector).ok_or_else(placement)?;
    let g = match generator(profile) {
        Err(NotMade::Waits(Waits::OtherCurve)) => return Err(NotMade::Waits(Waits::Extrusion)),
        other => other?,
    };
    let acc = rec.as_kind().length();
    extruded(&g, a, acc, reach, rec.budget, rec.stop).map_err(|e| made(&e, Waits::Extrusion))
}

#[cfg(test)]
mod tests {
    use super::{FURTHEST_ANGLE, TAU, wound};

    /// The end is the first whole number of turns from the written one that lies on from the
    /// start: as written where it does already, a turn on from the start itself.
    #[test]
    fn a_trim_is_wound_on_past_its_start() {
        for (t1, t2, want) in [
            (0.0, 1.0, 1.0),
            (0.0, 9.0, 9.0),
            (1.0, 1.0, 1.0 + TAU),
            (3.0, 1.0, 1.0 + TAU),
            (100.0, 1.0, 1.0 + 16.0 * TAU),
        ] {
            assert_eq!(wound(t1, t2, true), Some(want));
            assert_eq!(wound(-t1, -t2, false), Some(-want));
        }
    }

    /// t2's case (1227W): 11 turns over a turn divide to just under 11, and 11 turns on from 0 is
    /// the start itself. The end is the first one past the start, found here turn by turn.
    #[test]
    fn a_trim_whole_turns_behind_ends_strictly_past_its_start() {
        for n in 1..=200 {
            let whole = f64::from(n) * TAU;
            for t1 in [whole.next_down(), whole, whole.next_up()] {
                for t2 in [0.0, 0.5, -0.5] {
                    let want = (0..=n + 2)
                        .map(|k| t2 + f64::from(k) * TAU)
                        .find(|&end| end > t1)
                        .unwrap();
                    assert_eq!(wound(t1, t2, true), Some(want), "{n} turns, {t1} {t2}");
                    assert_eq!(wound(-t1, -t2, false), Some(-want), "{n} turns, {t1} {t2}");
                }
            }
        }
        assert_eq!(wound(11.0 * TAU, 0.0, true), Some(12.0 * TAU));
    }

    /// However far apart the two are written, in one step: a trim of 1e15 took 1e14 steps of a
    /// turn, and one of 1e17, where a turn is lost in the rounding, never came past its start.
    #[test]
    fn a_far_trim_is_wound_in_one_step_or_refused() {
        for t1 in [1e6, 1e9, 1e12, FURTHEST_ANGLE] {
            let end = wound(t1, 0.5, true).unwrap();
            assert!(t1 < end && end <= t1 + TAU + 1e-3, "{t1}: {end}");
            assert_eq!(wound(-t1, -0.5, false), Some(-end));
        }
        for t in [
            FURTHEST_ANGLE.next_up(),
            1e15,
            1e17,
            f64::MAX,
            f64::INFINITY,
            f64::NAN,
        ] {
            for sense in [true, false] {
                for (t1, t2) in [(t, 0.0), (0.0, t), (-t, 0.0), (0.0, -t), (t, t)] {
                    assert_eq!(wound(t1, t2, sense), None, "{t1} {t2}");
                }
            }
        }
    }
}
