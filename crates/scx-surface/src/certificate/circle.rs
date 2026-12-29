// Written for solidcorex. Apache-2.0.
//! The curve certificates of [`scx_curve::certificate`] with this crate's error.

use scx_curve::Circle;
use scx_curve::certificate::{self, CertificateError, Proof, Turn};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_nurbs::NurbsCurve;

use crate::error::SurfaceError;

impl From<CertificateError> for SurfaceError {
    fn from(e: CertificateError) -> Self {
        match e {
            CertificateError::Exhausted(e) => Self::Exhausted(e),
            CertificateError::Stopped => Self::Stopped,
            CertificateError::Defect { reason } => Self::Defect { reason },
        }
    }
}

/// Whether every point of the NURBS curve `c` lies within `tol` of `circle` (research 75
/// §6.5: a NURBS face's rim proved a circle before the face is rebuilt as its analytic
/// surface).
///
/// It is [`certificate::on_circle`], with its error as a [`SurfaceError`].
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set, and [`SurfaceError::Defect`] where a Bernstein form cannot be built.
pub fn on_circle(
    c: &NurbsCurve<3>,
    circle: &Circle,
    tol: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Proof<f64>, SurfaceError> {
    Ok(certificate::on_circle(c, circle, tol, budget, stop)?)
}

/// The signed angle the NURBS curve `c` sweeps about `circle`'s axis, counter-clockwise
/// about its frame's z positive, proved: `c` turns one way about the axis throughout
/// ([`turn_about_axis`]), and each Bezier span, seen along the axis, lies in the open half
/// plane about the bisector of its ends, so it turns less than a half turn and its angle is
/// the principal angle between its ends (solidcore's `prism::read::circle_span`). A span not
/// in its half plane is halved (de Casteljau at `1/2`), at most 12 times deep and `2^12`
/// pieces in all. `None` where the turn or a span is not proved. Each piece is one unit of
/// `budget` and polls `stop`.
///
/// It is [`certificate::arc_sweep`], with its error as a [`SurfaceError`].
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set, and [`SurfaceError::Defect`] where a Bernstein form cannot be built.
pub fn arc_sweep(
    c: &NurbsCurve<3>,
    circle: &Circle,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, SurfaceError> {
    Ok(certificate::arc_sweep(c, circle, budget, stop)?)
}

/// Which way the NURBS curve `c` turns about the axis through `origin` along `axis`, over
/// the parameters `over`: the sign of `axis . (P - origin) x P'` throughout, proved
/// ([`Turn::Positive`] or [`Turn::Negative`]), or [`Turn::Undecided`] (solidcore's
/// `turn_about_axis`, research 75 §6.5).
///
/// It is [`certificate::turn_about_axis`], with its error as a [`SurfaceError`].
///
/// # Errors
///
/// [`SurfaceError::Defect`] where a Bernstein form cannot be built.
pub fn turn_about_axis(
    c: &NurbsCurve<3>,
    origin: Point3,
    axis: UnitVec3,
    over: Extent1d,
) -> Result<Turn, SurfaceError> {
    Ok(certificate::turn_about_axis(c, origin, axis, over)?)
}
