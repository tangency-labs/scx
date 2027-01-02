// Written for solidcorex. Apache-2.0.
//! The solids a file gives by their construction alone, not by their faces: the primitives of
//! ISO 10303-42 (`BLOCK`, `SPHERE`, ...), the areas and faces swept along a line or round an
//! axis (`EXTRUDED_AREA_SOLID`, ...), the discs and rings swept along a curve (`SWEPT_DISK_SOLID`),
//! the solids of trees (`CSG_SOLID`): one primitive, or what operations (`BOOLEAN_RESULT`) make of
//! solids of any kind and of half spaces, and the copies of solids (`SOLID_REPLICA`).
//!
//! In a `CSG_SHAPE_REPRESENTATION` the schema has a primitive stand only as the tree of a
//! `CSG_SOLID`. The body is the `CSG_SOLID`, which has the name and the colour, and a fault is that
//! of the node of the tree that has it. [`tree`] has the nodes in order, and the operations.
//!
//! `scx-make` makes each of the others, so what is here only says how the sizes and the placement
//! of the file are those of its constructors, [`area`] says what region is swept, and [`disc`] what
//! a disc is swept along. The read
//! decides what the data alone does ([`plan()`]): a body with a fault there is
//! [`Skipped`](crate::Skipped) with it. The build ([`build()`]) makes the body, in the document's
//! resolution, and a body it cannot make is [`Unbuilt`](crate::Unbuilt).
//!
//! Such a body has no shell, face, edge or vertex of its own in the file: [`ImportedBody::shells`]
//! is empty, and so are the entities of its [`Built`](crate::Built), also where its tree has solids
//! by faces.

mod area;
mod disc;
mod touch;
mod tree;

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
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_p21::error::{EntityCause, InvalidValue};
use scx_p21::part42::geom::{Axis1, Placement, Solid, Swept};
use scx_p21::part42::read::Reader;
use scx_p21::product::{BodyKind, body_kind, body_of};
use scx_p21::{Exchange, P21Error};
use scx_planar::CurveRegion;

use crate::assemble::Assembled;
use crate::curves::near;
use crate::geom::bounded::{Drawn, Refined};
use crate::geom::{default_ref, frame, point, vec};
use crate::import::{BuildError, Note, SourceSolid};
use crate::units::Resolved;
use crate::{ImportedBody, Numbering, ShellPlan, SolidOrSheet};
use area::Area;
pub(crate) use area::ahead;
use disc::Disc;
use touch::{Axis, Near, Touch};
use tree::Count;
pub(crate) use tree::{ByFaces, ENTRIES, Listed, Met};
pub use tree::{MAX_TREE_DEPTH, MAX_TREE_NODES, MAX_TREE_WORK};

/// What a body is planned as: what it is, and its shells.
type Planned = (SolidOrSheet, Vec<ShellPlan>);

/// What a solid by its construction is planned as, and whether a swept disc stands in its tree.
type PlannedTree = Result<(Planned, bool), P21Error>;

/// Whether the body `#id` is given by its construction.
pub(crate) fn is_constructed(ex: &Exchange, id: u64) -> bool {
    let kind = ex.get(id).and_then(body_of);
    kind.is_some_and(BodyKind::is_constructed)
}

/// Whether the body `#id` is a tree with an operation in it.
pub(crate) fn has_operation(ex: &Exchange, id: u64) -> bool {
    let root = ex.get(id).filter(|e| e.name() == "CSG_SOLID");
    let root = root.and_then(|e| e.params().get(1)?.as_ref_id());
    let root = root.and_then(|root| ex.get(root));
    root.is_some_and(|e| e.name() == "BOOLEAN_RESULT")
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
    /// The disc or ring swept along its curve.
    Swept(Disc),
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

/// `solid`, the entity `#id`, as `scx-make` is asked for it: in millimetres, and its placement made
/// a frame.
///
/// # Errors
///
/// What the data has wrong, at the entity that has it: the causes of the area ([`area::read`]), a
/// placement whose directions make no frame, an area that is moved along its plane or turned about
/// an axis outside it, those of the curve of a disc ([`disc::read`]), and that of `count`.
fn planned(
    ex: &Exchange,
    id: u64,
    solid: &Solid,
    reader: &mut Reader,
    context: &Resolved,
    count: &mut Count<'_>,
) -> Result<Plan, P21Error> {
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
    let primitive = match *solid {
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
            let area = area::read(ex, swept, reader, count).map_err(|e| e.within(id))?;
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
            let area = area::read(ex, swept, reader, count).map_err(|e| e.within(id))?;
            let about = area.about(&axis, near(context));
            let area = about.ok_or_else(|| invalid(InvalidValue::SolidAxis))?;
            return Ok(Plan::Revolved(area, angle, written));
        }
        Solid::SweptDisk {
            directrix,
            radius,
            inner_radius,
            span,
        } => {
            let disc = disc::read(ex, directrix, span, (radius, inner_radius), count);
            return Ok(Plan::Swept(disc.map_err(|e| e.within(id))?));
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

/// What the solid `#id` is planned as where [`tree::read()`] reads it: a solid of no shells, as the
/// build reads it again; and whether a swept disc stands in its tree. `met` has the nodes of the
/// file's trees read before.
///
/// # Errors
///
/// As [`tree::read()`].
pub(crate) fn plan(ex: &Exchange, id: u64, context: &Resolved, met: &mut Met) -> PlannedTree {
    let mut count = Count::of_file(id, met);
    let tree = tree::read(ex, id, context, &mut count)?;
    Ok(((SolidOrSheet::Solid, Vec::new()), tree.has_disc()))
}

/// The trees of a file as they are read now and as 0.8.0 read them: it took each instance of several
/// types for its first alone, the solid and the nodes of its tree.
///
/// What is read again in all of the trees has a limit, so whether 0.8.0 read one hangs on all it had
/// read before, the refused ones as far as it went. The two counts are one up to the first tree in
/// which they may differ; from there each has its own.
#[derive(Default)]
pub(crate) struct Trees {
    met: Met,
    /// The count of 0.8.0, once it is not `met`.
    by_first: Option<Met>,
}

impl Trees {
    /// [`plan()`] of `#id`, of `kind`, or none where that is no solid by its construction; and under
    /// [`Numbering::V0_8`] whether 0.8.0 read it as one, and if so whether a swept disc stands in it.
    // perf: under `V0_8` a tree is planned twice from the first one on that has a node of several
    // types that may be read otherwise. The second plan has the limits of the first; the caller is
    // not charged for it, and it asks for no stop.
    pub(crate) fn plan(
        &mut self,
        ex: &Exchange,
        (id, kind): (u64, BodyKind),
        context: &Resolved,
        numbering: Numbering,
    ) -> (Option<PlannedTree>, Option<bool>) {
        let now = kind
            .is_constructed()
            .then(|| plan(ex, id, context, &mut self.met));
        let first = ex.get(id).and_then(|e| body_kind(e.name()));
        if numbering != Numbering::V0_8 || !first.is_some_and(BodyKind::is_constructed) {
            return (now, None);
        }
        if self.by_first.is_none() {
            let before = match &now {
                Some(read) if !self.met.has_several_types() => {
                    let has_disc = read.as_ref().ok().map(|(_, has_disc)| *has_disc);
                    return (now, has_disc);
                }
                Some(_) => self.met.before_last(),
                None => self.met.clone(),
            };
            self.by_first = Some(before);
        }
        let once = self.by_first.as_mut().and_then(|met| {
            let tree = tree::read(ex, id, context, &mut Count::of_first(id, met));
            Some(tree.ok()?.has_disc())
        });
        (now, once)
    }
}

/// The body of `body`, a solid given by its construction, on what is left of `work`, and what of
/// it is not as the file has it. `by_faces` builds the solids by their faces in its tree.
///
/// # Errors
///
/// Those of [`tree::read_again()`] and of [`tree::build()`].
pub(crate) fn build(
    ex: &Exchange,
    body: &ImportedBody,
    by_faces: ByFaces,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<(Brep, Assembled), BuildError> {
    let tree = tree::read_again(ex, body, &|| cx.stop.is_set(), work)?;
    tree::build(ex, body, tree, by_faces, cx, work)
}

/// What `body`, a solid given by its construction, is made from: what the file says at its own
/// entity, or at the root of its `CSG_SOLID`, a primitive or an operation.
pub(crate) fn source(ex: &Exchange, body: &ImportedBody) -> Option<SourceSolid> {
    let reader = Reader::new(ex, body.context.units);
    let (entity, solid) = match reader.solid(body.entity).ok()? {
        Solid::Csg { root } => (root, reader.solid(root).ok()?),
        solid => (body.entity, solid),
    };
    Some(SourceSolid { entity, solid })
}

/// The bounded plane face for a swept solid. Resolve the profile in the original
/// exchange, including the trims, with its own length and angle units. A revolution
/// keeps the plane of the file here: the axis is applied when reading the new solid.
pub(crate) fn sweep_profile(
    ex: &Exchange,
    source: SourceSolid,
    context: &Resolved,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Option<Brep> {
    // The first look-up would go through the whole file and sort it, unpaid and unstopped.
    if !ex.sections.is_indexed() {
        return None;
    }
    let mut reader = Reader::new(ex, context.units);
    let solid = reader.solid(source.entity).ok()?;
    if solid != source.solid {
        return None;
    }
    let (Solid::Extruded { swept, .. } | Solid::Revolved { swept, .. }) = solid else {
        return None;
    };
    let mut met = Met::default();
    let stopped = || cx.stop.is_set();
    let mut count = Count::for_build(source.entity, &mut met, &stopped, work);
    // Unlike an import, a trial is one more read of the file, and each body can ask for one.
    let (Swept::Area(root) | Swept::Face(root)) = swept;
    ahead(ex, root, &mut |entries| count.charge(entries)).ok()?;
    let mut area = area::read(ex, swept, &mut reader, &mut count).ok()?;
    area.priced = true;
    let (region, _) = area.region(ex, context, cx, work).ok()?;
    // Keep the spans of one curve on one edge, just as the sweep does on its wall.
    let joins = region.joins.into_iter().map(Some).collect();
    let made = cx.metered(work, |cx| {
        scx_make::sheet_joined(&[region.region], &[joins], &area.frame, cx)
    });
    Some(made.ok()?.body)
}

/// A sweep whose records are in the file, by the numbers they have.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Swung {
    /// The plane of the profile. The y axis is the one it is turned about, if it is.
    pub frame: Frame,
    pub way: Way,
}

/// How far the profile is swept.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Way {
    Along {
        direction: UnitVec3,
        depth: f64,
    },
    About {
        /// 1 where the profile is on the side of the axis that x points to, and -1 on the other.
        side: f64,
        angle: f64,
    },
}

/// How `solid`, the one sweep of the section `ex`, sweeps its profile in the plane of `frame`.
fn way(ex: &Exchange, solid: &Solid, frame: &Frame, reader: &Reader) -> Option<Way> {
    match *solid {
        Solid::Extruded {
            direction, depth, ..
        } => Some(Way::Along {
            direction: vec(direction).normalized()?,
            depth,
        }),
        Solid::Revolved { angle, .. } => {
            let corners = ex.instances().filter(|(_, e)| e.name() == "VERTEX_POINT");
            let out = corners.filter_map(|(_, e)| {
                let at = reader.point(e.params().get(1)?.as_ref_id()?).ok()?;
                Some((point(at) - frame.origin()).dot(frame.x().as_vec()))
            });
            // It may touch the axis, but is not on both sides.
            let far = out.max_by(|a, b| a.abs().total_cmp(&b.abs()))?;
            let side = 1.0_f64.copysign(far);
            Some(Way::About { side, angle })
        }
        _ => None,
    }
}

/// Rebuild the writer's swept face in the output context, just as on import.
pub(crate) fn rebuild_sweep(
    ex: &Exchange,
    id: u64,
    uncertainty: f64,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Option<(Brep, Swung)> {
    let mut context =
        crate::units::resolve(ex, None, Some(scx_p21::units::Units::default())).ok()?;
    context.uncertainty = crate::Uncertainty::Stated(uncertainty);
    let mut reader = Reader::new(ex, context.units);
    let solid = reader.solid(id).ok()?;
    let mut met = Met::default();
    let stopped = || cx.stop.is_set();
    let mut count = Count::for_build(id, &mut met, &stopped, work);
    ahead(ex, id, &mut |entries| count.charge(entries)).ok()?;
    let mut plan = planned(ex, id, &solid, &mut reader, &context, &mut count).ok()?;
    let (Plan::Extruded(area, _) | Plan::Revolved(area, ..)) = &mut plan else {
        return None;
    };
    area.priced = true;
    let (frame, way) = (area.frame, way(ex, &solid, &area.frame, &reader)?);
    let (body, notes) = made(ex, id, plan, &context, cx, work).ok()?;
    notes.is_empty().then_some((body, Swung { frame, way }))
}

/// The nodes of the tree or the copy `source`, each after those it is made of, on what is left of
/// `work`. As in [`sweep_profile`] a trial is one more read of the file, which pays for all that it
/// looks at before it does.
pub(crate) fn listed(
    ex: &Exchange,
    source: SourceSolid,
    context: &Resolved,
    cx: &Cx<'_>,
    work: &mut Budget,
) -> Option<Vec<Listed>> {
    // The first look-up would go through the whole file and sort it, unpaid and unstopped.
    if !ex.sections.is_indexed() {
        return None;
    }
    let solid = Reader::new(ex, context.units).solid(source.entity).ok()?;
    if solid != source.solid {
        return None;
    }
    let mut met = Met::default();
    let stopped = || cx.stop.is_set();
    let mut count = Count::for_build(source.entity, &mut met, &stopped, work);
    ahead(ex, source.entity, &mut |entries| count.charge(entries)).ok()?;
    tree::listed(ex, source.entity, context, &mut count).ok()
}

/// Rebuild the writer's candidate tree or copy in the output context, just as on import. It has no
/// solid by its faces.
pub(crate) fn rebuild_tree(
    ex: &Exchange,
    id: u64,
    uncertainty: f64,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Option<Brep> {
    let units = Some(scx_p21::units::Units::default());
    let mut context = crate::units::resolve(ex, None, units).ok()?;
    context.uncertainty = crate::Uncertainty::Stated(uncertainty);
    let body = ImportedBody {
        entity: id,
        number: ImportedBody::UNNUMBERED,
        name: String::new(),
        kind: SolidOrSheet::Solid,
        representation: None,
        context,
        shells: Vec::new(),
        proved_to: crate::ProvedTo::default(),
        source: std::sync::Arc::default(),
    };
    let stopped = || cx.stop.is_set();
    let mut met = Met::default();
    let mut count = Count::for_build(id, &mut met, &stopped, work);
    ahead(ex, id, &mut |entries| count.charge(entries)).ok()?;
    let tree = tree::read_again(ex, &body, &stopped, work).ok()?.priced();
    let by_faces: ByFaces = |ex, body, cx, _| crate::build(ex, body, cx);
    let (made, parts) = tree::build(ex, &body, tree, by_faces, cx, work).ok()?;
    parts.notes.is_empty().then_some(made)
}

/// Rebuild the writer's candidate primitive by the same rules as an import. Its records
/// are in the part's frame, in millimetres and radians, with no external references.
pub(crate) fn rebuild_primitive(ex: &Exchange, id: u64, cx: &mut Cx<'_>) -> Option<Brep> {
    let context = crate::units::resolve(ex, None, Some(scx_p21::units::Units::default())).ok()?;
    let mut reader = Reader::new(ex, context.units);
    let solid = reader.solid(id).ok()?;
    let mut met = Met::default();
    let mut count = Count::of_file(id, &mut met);
    let plan = planned(ex, id, &solid, &mut reader, &context, &mut count).ok()?;
    let Plan::Primitive(_) = plan else {
        return None;
    };
    let (body, _) = made(ex, id, plan, &context, cx, &mut cx.budget()).ok()?;
    Some(body)
}

/// The body of `plan`, the solid `#node`, on what is left of `work`, and what of it is not as the
/// file has it.
///
/// # Errors
///
/// [`BuildError::Malformed`] for an axis that leaves the plane along an area as large as the one it
/// turns ([`Area::off_plane`]); the faults of the curves round a swept area and of that
/// ([`Area::region`]), and of the curve of a disc ([`Disc::build`]); [`BuildError::RingCloses`]; and
/// [`BuildError::Solid`] with the constructor's refusal: a size within the document's resolution, an
/// area on both sides of the axis it turns about, a disc that reaches past the centre of an arc it is
/// swept along.
fn made(
    ex: &Exchange,
    node: u64,
    plan: Plan,
    context: &Resolved,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<(Brep, Vec<Note>), BuildError> {
    let mut notes = Vec::new();
    let made = match plan {
        Plan::Primitive(of) => {
            if let Primitive::Torus(_, [major, minor]) = of {
                let (hole, zone) = (major - minor, cx.doc.resolution().zone().mm());
                // `torus` makes one of these a horn torus.
                if hole <= zone {
                    let (entity, hole) = (node, Some(hole));
                    return Err(BuildError::RingCloses { entity, hole, zone });
                }
            }
            cx.metered(work, |cx| primitive(of, cx))
        }
        Plan::Extruded(area, by) => {
            let (region, pieces) = area.region(ex, context, cx, work)?;
            notes.extend(Refined::notes(node, pieces.iter().map(|d| &d.written)));
            cx.metered(work, |cx| extruded(&region, &area.frame, by, cx))
        }
        Plan::Revolved(area, angle, written) => {
            let (region, pieces) = area.region(ex, context, cx, work)?;
            notes.extend(Refined::notes(node, pieces.iter().map(|d| &d.written)));
            let reach = Area::reach(&region, cx.stop, work)?;
            let off = area.off_plane(reach);
            if off.is_nan() || off > near(context) {
                let why = EntityCause::Invalid(InvalidValue::SolidAxis);
                return Err(P21Error::entity(node, why).into());
            }
            // What cannot move a point by more than the zone is no difference in the document.
            let (solid, zone) = (node, cx.doc.resolution().zone().mm());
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
        Plan::Swept(disc) => return disc.build(ex, node, context, cx, work),
    };
    made.map(|made| (made, notes))
        .map_err(|cause| solid_error(node, cause))
}

fn solid_error(node: u64, cause: MakeError) -> BuildError {
    if cause.kind() == ErrorKind::Cancelled {
        return BuildError::Cancelled;
    }
    BuildError::Solid {
        entity: node,
        cause: Box::new(cause),
    }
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
