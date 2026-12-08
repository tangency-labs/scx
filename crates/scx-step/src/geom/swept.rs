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
use scx_surface::{Surface, SweptCurve, SweptError, extruded, parameter_of, revolved};

use super::{NotMade, Recognize, curve, point, surface_err, vec};
use crate::import::{GeomCause, Waits};
use scx_num::units::Length;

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
fn vector_mm(v: &geom::Vector) -> Option<Vec3> {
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
            let piece = ends.map(|(t1, mut t2)| {
                if matches!(g, Curve::Circle(_) | Curve::Ellipse(_)) {
                    // The trimmed piece runs from `t1` to `t2` forwards when it agrees with
                    // the basis, backwards when not, a whole turn at most.
                    if *sense {
                        while t2 <= t1 {
                            t2 += TAU;
                        }
                    } else {
                        while t2 >= t1 {
                            t2 -= TAU;
                        }
                    }
                }
                (t1.min(t2), t1.max(t2))
            });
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
        _ => Ok(SweptCurve {
            curve: curve(c)?,
            mid: None,
            ends: None,
        }),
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
    let acc = rec.accuracy.reveal_length();
    revolved(&g, c, v, acc, reach, corners, rec.budget, rec.stop)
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
    let acc = rec.accuracy.reveal_length();
    extruded(&g, a, acc, reach, rec.budget, rec.stop).map_err(|e| made(&e, Waits::Extrusion))
}
