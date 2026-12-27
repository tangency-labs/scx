// Written for solidcorex. Apache-2.0.
//! The solids a file gives by their construction alone, not by their faces: the primitives of
//! ISO 10303-42 (`BLOCK`, `SPHERE`, ...), and the areas and faces swept along a line or round an
//! axis (`EXTRUDED_AREA_SOLID`, ...).
//!
//! `scx-make` makes each of them, so what is here only says how the sizes and the placement of
//! the file are those of its constructors, and [`area`] says what region is swept. The read decides
//! what the data alone does ([`read()`]): a body with a fault there is [`Skipped`](crate::Skipped)
//! with it. The build ([`build()`]) makes the body, in the document's resolution, and a body it
//! cannot make is [`Unbuilt`](crate::Unbuilt).
//!
//! Such a body has no shell, face, edge or vertex in the file: [`ImportedBody::shells`] is empty,
//! and so are the entities of its [`Built`](crate::Built).

mod area;
mod touch;

use std::f64::consts::TAU;

use scx_brep::op::Cx;
use scx_brep::{Brep, Pinch, pinched};
use scx_make::{
    MakeError, Orientation, Path, PathFrame, Piece, Shape, Span, Turn, block, cone, cylinder,
    extrude_arcs_joined, revolve_arcs_joined, sphere, sweep_joined, torus, wedge,
};
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::error::{EntityCause, InvalidValue};
use scx_p21::part42::geom::{Axis1, Placement, Solid};
use scx_p21::part42::read::Reader;
use scx_p21::product::{BodyKind, body_kind};
use scx_p21::{Exchange, P21Error};
use scx_planar::CurveRegion;

use crate::curves::near;
use crate::geom::bounded::Drawn;
use crate::geom::{default_ref, frame};
use crate::import::{BuildError, Note};
use crate::units::Resolved;
use crate::{ImportedBody, ShellPlan, SolidOrSheet};
use area::Area;
use touch::{Axis, Near, Touch};

/// Whether the body `#id` is given by its construction.
pub(crate) fn is_constructed(ex: &Exchange, id: u64) -> bool {
    let kind = ex.get(id).and_then(|e| body_kind(e.name()));
    kind.is_some_and(BodyKind::is_constructed)
}

/// A solid as `scx-make` is asked for it.
#[derive(Clone, Debug, PartialEq)]
enum Plan {
    /// A primitive.
    Primitive(Primitive),
    /// The area moved so far.
    Extruded(Area, Vec3),
    /// The area turned about the y axis of its frame, by an angle; and that as the file gives it
    /// ([`Solid::Revolved`]).
    Revolved(Area, f64, f64),
}

/// A primitive as its constructor takes it.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Primitive {
    /// The box from the frame's origin.
    Block(Frame, [f64; 3]),
    /// The cylinder of a radius from the frame's origin up to a height.
    Cylinder(Frame, f64, f64),
    /// The cone of a radius at the frame's origin and one at a height.
    Cone(Frame, [f64; 2], f64),
    /// The ball of a radius about the frame's origin.
    Sphere(Frame, f64),
    /// The ring of a major and a minor radius about the frame's z axis.
    Torus(Frame, [f64; 2]),
    /// The box from the frame's origin that is so long in x at the end of its y.
    Wedge(Frame, [f64; 3], f64),
}

/// The solid `#id` in millimetres, its placement made a frame.
///
/// # Errors
///
/// What the data has wrong, at the entity that has it: [`Reader::solid`]'s causes, those of the
/// area ([`area::read`]), a placement whose directions make no frame, and an area that is moved
/// along its plane or turned about an axis outside it.
fn read(ex: &Exchange, id: u64, context: &Resolved) -> Result<Plan, P21Error> {
    let invalid = |why| P21Error::entity(id, EntityCause::Invalid(why));
    let placed = |p: Option<Frame>| p.ok_or_else(|| invalid(InvalidValue::SolidPlacement));
    let at = |p: &Placement| placed(frame(p));
    let about = |a: Axis1| {
        placed(frame(&Placement {
            origin: a.origin,
            axis: a.direction,
            ref_direction: None,
        }))
    };
    let mut reader = Reader::new(ex, context.units);
    let solid = reader.solid(id)?;
    let primitive = match solid {
        Solid::Block { position, size } => Primitive::Block(at(&position)?, size),
        Solid::Cylinder {
            position,
            height,
            radius,
        } => Primitive::Cylinder(about(position)?, radius, height),
        Solid::Cone {
            position,
            height,
            radius,
            semi_angle,
        } => {
            // It widens against the axis, from its narrow end at the location: up the frame of
            // the axis turned.
            let f = about(position)?;
            let down = -f.z().as_vec();
            let down = placed(Frame::new(f.origin(), down, default_ref(down)))?;
            let base = radius + height * fmath::tan(semi_angle);
            Primitive::Cone(down, [radius, base], height)
        }
        Solid::Sphere {
            radius,
            centre: [x, y, z],
        } => {
            let centre = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X);
            Primitive::Sphere(placed(centre)?, radius)
        }
        Solid::Torus {
            position,
            major_radius,
            minor_radius,
        } => Primitive::Torus(about(position)?, [major_radius, minor_radius]),
        Solid::Wedge {
            position,
            size,
            ltx,
        } => Primitive::Wedge(at(&position)?, size, ltx),
        Solid::Extruded {
            swept,
            direction,
            depth,
        } => {
            let area = area::read(ex, swept, &mut reader).map_err(|e| e.within(id))?;
            let by = area.moved(direction, depth);
            let by = by.ok_or_else(|| invalid(InvalidValue::SolidDirection))?;
            return Ok(Plan::Extruded(area, by));
        }
        Solid::Revolved {
            swept,
            axis,
            angle,
            written,
        } => {
            let area = area::read(ex, swept, &mut reader).map_err(|e| e.within(id))?;
            let about = area.about(&axis, near(context));
            let area = about.ok_or_else(|| invalid(InvalidValue::SolidAxis))?;
            return Ok(Plan::Revolved(area, angle, written));
        }
        _ => {
            let why = EntityCause::WrongType {
                expected: "a solid this crate builds",
                found: ex.get(id).map_or("", |e| e.name()).to_owned(),
            };
            return Err(P21Error::entity(id, why));
        }
    };
    Ok(Plan::Primitive(primitive))
}

/// What the solid `#id` is planned as where [`read()`] reads it: a solid of no shells, as the build
/// reads it again.
///
/// # Errors
///
/// As [`read()`].
pub(crate) fn plan(
    ex: &Exchange,
    id: u64,
    context: &Resolved,
) -> Result<(SolidOrSheet, Vec<ShellPlan>), P21Error> {
    read(ex, id, context).map(|_| (SolidOrSheet::Solid, Vec::new()))
}

/// The body of `body`, a solid given by its construction, on what is left of `work`, and what of
/// it is not as the file has it.
///
/// # Errors
///
/// [`BuildError::Malformed`] as [`read()`], and for an axis that leaves the plane along an area as
/// large as the one it turns ([`Area::off_plane`]); the faults of the curves round a swept area and
/// of that ([`Area::region`]); [`BuildError::RingCloses`]; and [`BuildError::Solid`] with the constructor's refusal: a size within
/// the document's resolution, an area on both sides of the axis it turns about.
pub(crate) fn build(
    ex: &Exchange,
    body: &ImportedBody,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<(Brep, Vec<Note>), BuildError> {
    let plan = read(ex, body.entity, &body.context)?;
    let (context, mut notes) = (&body.context, Vec::new());
    let made = match plan {
        Plan::Primitive(of) => {
            if let Primitive::Torus(_, [major, minor]) = of {
                let (hole, zone) = (major - minor, cx.doc.resolution().zone().mm());
                // `torus` makes one of these a horn torus.
                if hole <= zone {
                    let (entity, hole) = (body.entity, Some(hole));
                    return Err(BuildError::RingCloses { entity, hole, zone });
                }
            }
            cx.metered(work, |cx| primitive(of, cx))
        }
        Plan::Extruded(area, by) => {
            let (region, _) = area.region(ex, context, cx, work)?;
            cx.metered(work, |cx| extruded(&region, &area.frame, by, cx))
        }
        Plan::Revolved(area, angle, written) => {
            let (region, pieces) = area.region(ex, context, cx, work)?;
            let reach = Area::reach(&region, cx.stop, work)?;
            let off = area.off_plane(reach);
            if off.is_nan() || off > near(context) {
                let why = EntityCause::Invalid(InvalidValue::SolidAxis);
                return Err(P21Error::entity(body.entity, why).into());
            }
            // What cannot move a point by more than the zone is no difference in the document.
            let (solid, zone) = (body.entity, cx.doc.resolution().zone().mm());
            // At half a turn a point is twice as far from its place as the axis was from its own.
            let by = 2.0 * off;
            if by > zone {
                notes.push(Note::AxisIntoPlane { solid, by });
            }
            let slit = (angle - written).abs();
            let by = if slit > 0.0 { slit * reach.radius } else { 0.0 };
            if by > zone {
                notes.push(Note::TurnClosed { solid, written, by });
            }
            let made = cx.metered(work, |cx| revolved(&region, &area.frame, angle, cx));
            if let Ok(made) = &made {
                let round = (&region, &pieces[..]);
                notes.extend(pinched_on_axis(
                    made,
                    solid,
                    &area,
                    round,
                    (work, cx),
                    context,
                )?);
            }
            made
        }
    };
    made.map(|made| (made, notes)).map_err(|cause| {
        if cause.kind() == ErrorKind::Cancelled {
            return BuildError::Cancelled;
        }
        BuildError::Solid {
            entity: body.entity,
            cause: Box::new(cause),
        }
    })
}

/// A note for each point at which `made`, the solid `#solid` of `area` turned, touches itself alone.
///
/// # Errors
///
/// [`BuildError::RingCloses`] where the area is not known to meet its axis there: `made` has a hole
/// closed that the file may have.
fn pinched_on_axis(
    made: &Brep,
    solid: u64,
    area: &Area,
    (region, pieces): (&CurveRegion, &[Drawn]),
    (work, cx): (&mut Budget, &Cx<'_>),
    context: &Resolved,
) -> Result<Vec<Note>, BuildError> {
    let at = |of: Pinch| Some(made.vertex(of.vertex)?.point());
    let points: Vec<Point3> = pinched(made).into_iter().filter_map(at).collect();
    if points.is_empty() {
        return Ok(Vec::new());
    }
    let (frame, res) = (&area.frame, cx.doc.resolution());
    let zone = res.zone().mm();
    let scaled = context.units.len != 1.0;
    let near = Near::of(
        pieces,
        &Axis::new(area, region, scaled, zone),
        frame,
        res,
        (work, cx.stop),
    )?;
    let heights: Vec<f64> = points.iter().map(|p| frame.to_local(*p).y).collect();
    let note = |(k, at): (usize, Point3)| match near.at(&heights, k, work)? {
        Touch::Proved => Ok(Note::PinchedOnAxis { solid, at }),
        Touch::Open(hole) => Err(BuildError::RingCloses {
            entity: solid,
            hole,
            zone,
        }),
    };
    points.into_iter().enumerate().map(note).collect()
}

/// The region of the plane of `frame` moved by `by`.
fn extruded(
    region: &CurveRegion,
    frame: &Frame,
    by: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Brep, MakeError> {
    let (region, joins) = (&region.region, &region.joins);
    let z = frame.z().as_vec();
    let height = by.dot(z);
    // Square to the plane, but for the rounding of the two directions.
    if (by - z * height).length() <= cx.doc.resolution().zone().mm() {
        let [low, high] = [height.min(0.0), height.max(0.0)].map(Length::from_mm);
        return Ok(extrude_arcs_joined(region, joins, frame, Span::new(low, high), cx)?.body);
    }
    let from = frame.origin();
    let along = Piece::Line {
        from,
        to: from + by,
    };
    let path = Path::new(&[along], cx.doc.resolution())?;
    let kept = PathFrame::Shaped(Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.0,
        },
        ..Shape::PLAIN
    });
    Ok(sweep_joined(region, joins, frame, &path, &kept, cx)?.body)
}

/// The region of the plane of `frame` turned by `angle` about its y axis.
fn revolved(
    region: &CurveRegion,
    frame: &Frame,
    angle: f64,
    cx: &mut Cx<'_>,
) -> Result<Brep, MakeError> {
    let turn = if angle < TAU {
        Turn::Partial {
            from: 0.0,
            to: angle,
        }
    } else {
        Turn::Full
    };
    Ok(revolve_arcs_joined(&region.region, &region.joins, frame, turn, cx)?.body)
}

fn primitive(plan: Primitive, cx: &mut Cx<'_>) -> Result<Brep, MakeError> {
    let mm = Length::from_mm;
    Ok(match plan {
        Primitive::Block(at, size) => block(&at, size.map(mm), cx)?.body,
        Primitive::Cylinder(at, radius, height) => cylinder(&at, mm(radius), mm(height), cx)?.body,
        Primitive::Cone(at, radii, height) => cone(&at, radii.map(mm), mm(height), cx)?.body,
        Primitive::Sphere(at, radius) => sphere(&at, mm(radius), cx)?.body,
        Primitive::Torus(at, [major, minor]) => torus(&at, mm(major), mm(minor), cx)?.body,
        Primitive::Wedge(at, size, ltx) => {
            let top = [mm(0.0), mm(ltx)];
            let along = [mm(0.0), mm(size[2])];
            wedge(&at, size.map(mm), top, along, cx)?.body
        }
    })
}
