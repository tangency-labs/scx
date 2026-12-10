// Written for solidcorex. Apache-2.0.
//! [`project_onto_face`]: sketch curves projected along a direction onto the face of a body,
//! each image cut to the face (research 88 PT41; the pin's `app/point_path.rs::project_onto_face`,
//! SMLib's parallel projection `CreateParallelProjectionCurves` on one record face).
//!
//! The pin hands each curve to SMLib, which projects it and gives the pieces that stay on the
//! face. The projection and the cut are `scx_bodyq::project_curve_onto_body` (the pin's
//! `project_curve_onto_brep`, rows `IN4` and `IN4b`: the closed-form image of
//! `scx_surface::project_curve`, cut to the face exactly where the image and the face's edges
//! are lines and conics in uv (Certified, `Claim::CutAtBoundary`), else by sampling, Sampled
//! [`Owed::ProjectTrim`](scx_num::cert::Owed::ProjectTrim)). What this entry adds is the pin's
//! app side: the face is the one holding `face_at`, the curves are sketch segments of a plane
//! (a line, an arc, a circle, a cubic), and the caps of the pin (a direction of some length, 1 to
//! 4096 curves, nothing landing is an error).
//!
//! A pair with no closed form (a circle on a cylinder, anything on a sphere or NURBS face)
//! takes the pin's fitter in bodyq (row `IN4b`: the curve swept both ways and met with the
//! surface, Sampled [`Owed::ProjectFit`](scx_num::cert::Owed::ProjectFit)); only a parabola or
//! a hyperbola is still refused, as `scx_surface::ProjectError::NeedsFitter`.
//!
//! | pin | here |
//! |---|---|
//! | `point_path::project_onto_face` | [`project_onto_face`] |
//! | `smlib_sweeps::project_onto_face`, `project_curves`, `directed::project_along` | `scx_bodyq::project_curve_onto_body` (duplicate) |
//! | `Error::Argument` for a direction of no length, > 4096 curves, none | [`ProjectCause::Input`] |
//! | `Error::Empty` when nothing lands | [`ProjectCause::Empty`] |

use std::sync::Arc;

use scx_bodyq::{BodyqError, OnFace, Picked, pick_at, project_curve_onto_body};
use scx_brep::{Brep, Entity, EntityKind, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;

use crate::error::Caused;

/// Most curves one projection takes (the pin's).
pub const MAX_CURVES: usize = 4096;

/// The pieces of the projection that lie on the face, each as `scx_bodyq` gives it (the curve,
/// its extent on the face and its basis: exact image, Sampled cut).
#[derive(Debug, Clone, PartialEq)]
pub struct Projection {
    /// The face the point picked.
    pub face: FaceId,
    /// The pieces, in the order of the curves and along each.
    pub pieces: Vec<OnFace>,
}

/// Why a projection was refused.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ProjectCause {
    /// A point or direction not finite, a direction of no length, no curve or over 4096.
    Input,
    /// No face of the body holds the point.
    NoFace,
    /// A sketch segment that is no line, arc, circle or cubic (an ellipse).
    Segment,
    /// The curve of a segment could not be made.
    Curve,
    /// The projection or its cut refused (the named missing fitter among them).
    Body(BodyqError),
    /// Nothing of the image lands on the face.
    Empty,
}

impl Caused for ProjectCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Input | Self::NoFace | Self::Empty | Self::Curve => ErrorKind::Refused,
            Self::Segment => ErrorKind::Unsupported,
            Self::Body(e) => e.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Input => "input",
            Self::NoFace => "no_face",
            Self::Segment => "segment",
            Self::Curve => "curve",
            Self::Body(e) => e.name(),
            Self::Empty => "empty",
        }
    }
}

/// A sketch segment of `frame`'s plane as its curve and the extent to project: a line over
/// `[0, 1]`, an arc as its circle from the counter-clockwise end over its sweep, a circle over
/// `[0, 2 pi]`, a cubic as its Bezier NURBS over `[0, 1]`.
fn curve_of(frame: &Frame, s: &Segment) -> Result<(Curve, Extent1d), ProjectCause> {
    let w = |p: scx_num::vector2d::Point2| {
        frame.origin() + frame.x().as_vec() * p.x + frame.y().as_vec() * p.y
    };
    let n = frame.z().as_vec();
    let unit = Extent1d::new(0.0, 1.0).ok_or(ProjectCause::Curve)?;
    let circle = |centre: Point3,
                  from: Vec3,
                  r: f64,
                  sweep: f64|
     -> Result<(Curve, Extent1d), ProjectCause> {
        let f = Frame::new(centre, n, from).ok_or(ProjectCause::Curve)?;
        let c =
            Circle::new(f, Length::from_mm(r), Sense::Forward).map_err(|_| ProjectCause::Curve)?;
        Ok((
            Curve::Circle(c),
            Extent1d::new(0.0, sweep).ok_or(ProjectCause::Curve)?,
        ))
    };
    match *s {
        Segment::Line { start, end } => Ok((
            Curve::Line(Line::through(w(start), w(end)).map_err(|_| ProjectCause::Curve)?),
            unit,
        )),
        Segment::Circle {
            centre,
            radius,
            seam,
            ..
        } => circle(
            w(centre),
            scx_planar::seam_axis(frame.x().as_vec(), frame.y().as_vec(), seam),
            radius,
            core::f64::consts::TAU,
        ),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            // Counter-clockwise from its first end: the start for a forward arc, the end for a
            // reversed one (the image runs the other way, as the extrude's rims do).
            let (first, last) = if sense == Sense::Forward {
                (start, end)
            } else {
                (end, start)
            };
            let (u, v) = (first - centre, last - centre);
            let mut sweep = fmath::atan2(u.x * v.y - u.y * v.x, u.x * v.x + u.y * v.y);
            if sweep <= 0.0 {
                sweep += core::f64::consts::TAU;
            }
            let from = frame.x().as_vec() * u.x + frame.y().as_vec() * u.y;
            circle(w(centre), from, 0.5 * (u.length() + v.length()), sweep)
        }
        Segment::Cubic { start, c1, c2, end } => {
            let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0])
                .map_err(|_| ProjectCause::Curve)?;
            let pts = [start, c1, c2, end].map(|p| {
                let q = w(p);
                [q.x, q.y, q.z]
            });
            let c =
                NurbsCurve::<3>::new(knots, pts.to_vec(), None).map_err(|_| ProjectCause::Curve)?;
            Ok((Curve::Nurbs(Arc::new(c)), unit))
        }
        _ => Err(ProjectCause::Segment),
    }
}

/// The curves `segs` of `frame`'s plane projected along `direction` (from them toward the face)
/// onto the face of `body` holding `face_at`, each image cut to the face (see the
/// [module](self)). The caller's `budget` and `stop` meter every inversion and the projection
/// (PF1489).
///
/// # Errors
///
/// [`ProjectCause`]: input out of range, no face at the point, a segment kind that is not
/// taken, the projection's refusals and [`Empty`](ProjectCause::Empty) when nothing lands on the
/// face.
///
/// The caller's `budget` and `stop` meter every inversion and the projection (PF1489).
pub fn project_onto_face(
    body: &Brep,
    face_at: Point3,
    frame: &Frame,
    segs: &[Segment],
    direction: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Projection, ProjectCause> {
    let along = direction
        .normalized()
        .filter(|_| direction.length() > 1e-12)
        .ok_or(ProjectCause::Input)?;
    if !(face_at.is_finite() && direction.is_finite()) || segs.is_empty() || segs.len() > MAX_CURVES
    {
        return Err(ProjectCause::Input);
    }
    let size = body
        .bounding_box()
        .map_or(0.0, |b| (b.max() - b.min()).length())
        .max(1e-9);
    // The face the point is on: the nearest, by its distance to the trimmed face, within the
    // pin's picking reach (`smlib_sweeps::pick_reach`), record order breaking a tie. The
    // distance counts a foot on the face's boundary (PF2723: a sphere's pole, where the foot's
    // uv lies on the collapsed edge's pcurve, so is neither inside nor outside its loops).
    let reach = Length::from_mm(size * 1e-3 + 1e-6);
    let picked = pick_at(body, &[face_at], EntityKind::Face, reach, budget, stop)
        .map_err(ProjectCause::Body)?;
    let face = match picked.first().and_then(|hits| hits.first()) {
        Some(Picked {
            entity: Entity::Face(face),
            ..
        }) => *face,
        _ => return Err(ProjectCause::NoFace),
    };
    let mut pieces = Vec::new();
    for s in segs {
        let (curve, extent) = curve_of(frame, s)?;
        pieces.extend(
            project_curve_onto_body(body, Some(&[face]), &curve, extent, along, budget, stop)
                .map_err(ProjectCause::Body)?,
        );
    }
    if pieces.is_empty() {
        return Err(ProjectCause::Empty);
    }
    Ok(Projection { face, pieces })
}
