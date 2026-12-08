// Written for solidcorex. Apache-2.0.
//! [`faces_clear_of_cylinder`]: whether a body's faces all lie clear of a round pencil of
//! space, from its exact surfaces and edges (row KC-6; SolidCraft's kernel crate
//! `Body::faces_clear_of_cylinder`, `crates/kernel/src/cylinder_clear.rs`, the proof a hole
//! callout takes to skip measuring the material in a hole's space).
//!
//! | SolidCraft | here |
//! |---|---|
//! | `bool`: `true` only when proved, `false` for any doubt | [`Clearance`]: `Clear`, or the first face not proved clear (or the body's accuracy) so a caller sees why |
//! | a mesh body, or a tolerance above `margin / 4` | [`Clearance::Coarse`] for a body whose resolution or any recorded accuracy is above `margin / 4` |
//! | bad sizes (`false`) | refused ([`NotFinite`](BodyqRefusal::NotFinite), [`NotPositive`](BodyqRefusal::NotPositive), [`NoDirection`](BodyqRefusal::NoDirection)) |
//! | `point_lies_on_face(c, margin)` is `None` | the plane's uv at `c` placed [`Outside`](UvSide::Outside) the face by its boundary |
//!
//! The pencil's inside is connected, so with every face clear of it, it is wholly inside the
//! material or wholly outside: the caller needs a point of it (on the axis) that is not in the
//! material to conclude that the body holds none of it.

use scx_brep::{Brep, EdgeShape, Face, FaceId, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::{BodyqError, BodyqRefusal};
use crate::reach::{finite, finite_point};

/// How far an axis may stray from parallel (radians, read as the sine) and still be taken as
/// parallel: SolidCraft's `cylinder_clear::PARALLEL`.
pub const PENCIL_PARALLEL: f64 = 1e-9;

/// The answer of [`faces_clear_of_cylinder`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Clearance {
    /// Every face is proved to lie more than the margin from the pencil.
    Clear,
    /// The body's resolution or a recorded accuracy is above a quarter of the margin, so no
    /// distance is read finely enough.
    Coarse,
    /// This face is not proved clear: it is near or across the pencil, or of a surface or
    /// edge the test does not read (only planes, cylinders, lines and circles are read).
    Unproved {
        /// The first such face.
        face: FaceId,
    },
}

/// The pencil: the axis from `top` to `bottom` (unit direction `a`, `length` long), its radius
/// and the margin the faces must clear it by.
struct Pencil {
    top: Point3,
    bottom: Point3,
    a: Vec3,
    length: f64,
    radius: f64,
    margin: f64,
}

/// Whether every face of `body` is proved to lie more than `margin` from the solid cylinder of
/// `radius` about the axis segment `top` to `bottom`.
///
/// Each face is placed by its exact surface, which holds the face:
/// - a plane with the whole cylinder on one side of it by more than `margin`;
/// - a cylinder with an axis parallel to the segment, with the pencil inside it or outside it
///   by more than `margin`;
/// - a plane square to the axis that the segment crosses, by its trim: every edge of the face
///   (lines and circles) is more than `radius + margin` from the point `c` where the plane
///   meets the axis, so the disc of `radius` about `c` is wholly in the face or wholly out of
///   it, and `c` is outside the face.
///
/// Nothing else is placed (cone, sphere, torus, NURBS, a tilted plane across the axis).
///
/// # Errors
///
/// Refused for a point or size that is not finite, a `radius` or `margin` not above zero, or
/// `top` and `bottom` one point; Exhausted or Cancelled (a plane's foot charges one unit).
pub fn faces_clear_of_cylinder(
    body: &Brep,
    top: Point3,
    bottom: Point3,
    radius: f64,
    margin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Clearance, BodyqError> {
    finite_point(top)?;
    finite_point(bottom)?;
    finite(radius)?;
    finite(margin)?;
    if !(radius > 0.0 && margin > 0.0) {
        return Err(BodyqError::Refused(BodyqRefusal::NotPositive));
    }
    let span = bottom - top;
    let a = span
        .normalized()
        .ok_or(BodyqError::Refused(BodyqRefusal::NoDirection))?
        .as_vec();
    let coarse = coarsest(body);
    if coarse.is_nan() || coarse > margin / 4.0 {
        return Ok(Clearance::Coarse);
    }
    let pencil = Pencil {
        top,
        bottom,
        a,
        length: span.length(),
        radius,
        margin,
    };
    for f in body.faces() {
        stop.check()?;
        if !face_clear(f, &pencil, budget, stop)? {
            return Ok(Clearance::Unproved { face: f.id() });
        }
    }
    Ok(Clearance::Clear)
}

/// The body's resolution or its largest recorded face or edge accuracy, whichever is larger
/// (SolidCraft's `Body::tolerance` and the record's tolerance).
fn coarsest(body: &Brep) -> f64 {
    let faces = body
        .faces()
        .filter_map(|f| f.accuracy().map(|a| a.reveal_length().mm()));
    let edges = body
        .edges()
        .filter_map(|e| e.accuracy().map(|r| r.acc.reveal_length().mm()));
    faces
        .chain(edges)
        .fold(body.resolution().zone().mm(), f64::max)
}

fn face_clear(
    f: Face<'_>,
    p: &Pencil,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    match f.surface() {
        Surface::Plane(plane) => {
            let frame = plane.frame();
            let (o, n) = (frame.origin(), frame.z().as_vec());
            // How far the axis's ends are from the plane, and how far the round side goes
            // either way of that.
            let (s_top, s_bottom) = (n.dot(p.top - o), n.dot(p.bottom - o));
            let tilt = n.cross(p.a).length();
            let spread = p.radius * tilt;
            if s_top.min(s_bottom) - spread > p.margin || s_top.max(s_bottom) + spread < -p.margin {
                return Ok(true);
            }
            // A plane across the pencil: only one square to the axis is read, by its trim.
            let cos = n.dot(p.a);
            if !(tilt <= PENCIL_PARALLEL && cos.abs() > 0.5) {
                return Ok(false);
            }
            let c = p.top + p.a * (-s_top / cos);
            if !c.is_finite() {
                return Ok(false);
            }
            let near = p.radius + p.margin;
            for u in f.uses() {
                let EdgeShape::Curve { curve, .. } = u.edge().shape() else {
                    return Ok(false);
                };
                if !edge_beyond(curve, c, p.a, near) {
                    return Ok(false);
                }
            }
            budget.charge(1)?;
            let uv = f
                .surface()
                .invert(c, None, None, budget, stop)
                .map_err(|e| BodyqError::of_surface(e, f.id()))?
                .into_foot()
                .at;
            Ok(f.contains_uv(uv) == Some(UvSide::Outside))
        }
        Surface::Cylinder(cyl) => {
            let frame = cyl.frame();
            let z = frame.z().as_vec();
            let tilt = z.cross(p.a).length();
            if tilt > PENCIL_PARALLEL {
                return Ok(false);
            }
            let r = cyl.radius().mm();
            let d = (frame.origin() - p.top).cross(p.a).length();
            let drift = tilt * p.length;
            Ok(r - (d + p.radius + drift) > p.margin || (d - p.radius - drift) - r > p.margin)
        }
        _ => Ok(false),
    }
}

/// Whether the curve (the whole line or circle it is a piece of) is more than `near` from the
/// point `c` on the axis `a`: a line by its distance, a circle square to the axis by its radius
/// and the distance of its centre from the axis.
fn edge_beyond(curve: &Curve, c: Point3, a: Vec3, near: f64) -> bool {
    match curve {
        Curve::Line(l) => {
            let Some(d) = l.direction().normalized() else {
                return false;
            };
            let dist = (c - l.origin()).cross(d.as_vec()).length();
            dist.is_finite() && dist > near
        }
        Curve::Circle(k) => {
            let frame = k.frame();
            if frame.z().as_vec().cross(a).length() > PENCIL_PARALLEL {
                return false;
            }
            let lateral = (frame.origin() - c).cross(a).length();
            lateral.is_finite() && (lateral - k.radius().mm()).abs() > near
        }
        _ => false,
    }
}
