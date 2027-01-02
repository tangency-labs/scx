// Written for solidcorex. Apache-2.0.
//! [`split`]: a solid cut in two by a surface or by a sheet, both sides from one pass
//! (BO15; 75 §2.6, §7).
//!
//! **One pipeline (R1).** The split is stages 1 to 6 once, over the body and the tool, and
//! one build that keeps every cell of the body solid with the tool's pieces inside it as
//! walls: one body whose regions are the two sides, each a solid of its own, the faces
//! between them shared. Nothing is copied per side and no Boolean is run twice (the pin's
//! `split_body` slices two copies, `O/split.rs:483-484`).
//!
//! - **A plane** is the half-space behind it cut down to a block, as [`section`](crate::section)
//!   makes it: the block's face on the plane reaches past the body's box on every side and its
//!   other faces lie clear of it, so stage 1 pairs only that face with the body's. A cell in
//!   the block is behind the plane, one out of it in front: the sides are read off the cells.
//! - **A NURBS or procedural surface** is the sheet of its whole domain (the `iso_tool`
//!   module), split by as a sheet is with its one face naming the sides: like the pin's sheet
//!   on the tool's domain, a tool that ends inside the body does not divide it.
//! - **A sheet** has no material, so its cells do not tell its sides apart. Its faces are
//!   turned to agree with the face `facing` across the edges two of them share, and each wall
//!   piece's region on its front side is in front of the sheet where its sheet face agrees
//!   with `facing`, behind it where it is turned. A region with no wall piece on it is a part of
//!   the body the sheet does not reach: it has no side, and is given apart ([`Sides::clear`]). A
//!   sheet that reaches no part, or has one region on both sides, does not divide the body
//!   ([`SplitRefusal::DoesNotDivide`]).
//!
//! The body is operand 0 of the result's lineage, the tool operand 1.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{PointClass, classify_point};
use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{
    Brep, Changes, Document, EdgeId, EdgeShape, EdgeUse, Entity, Face, FaceId, FaceSide, Loop,
    Operand, Origin, Region, RegionId, Use, UseGeom,
};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Vec3;
use scx_surface::one_to_one::Halted;
use scx_surface::{Carried, CarryError, NotCarried, Plane, Surface, SurfaceKind, carry_across};

use crate::boolean::{Meet, NoItems, meet, on_rest, same_document};
use crate::build::{Built, build};
use crate::cells::{Faces, Labels, Membership, Rule};
use crate::classify::Class;
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::geom::{Operands, Side, pay};
use crate::given::Incidences;
use crate::interference::query;
use crate::touching::Apart;
use crate::{iso_tool, quadric, section};

/// What a body is cut by.
#[derive(Debug, Clone, Copy)]
pub enum Tool<'a> {
    /// A surface, unbounded: a plane's front is the side its normal points to.
    Surface(&'a Surface),
    /// A sheet of the body's document, its sides named by face `facing`'s: in front is the
    /// side that face's normal points to. Its other faces are read turned to agree with
    /// `facing` across the edges two of them share.
    Sheet {
        /// The sheet: every face void on both sides.
        sheet: &'a Brep,
        /// The face whose normal names the sides.
        facing: FaceId,
    },
}

/// A body split in two: one body holding both sides, each side's regions listed, and the
/// regions a sheet left as they were. Every solid region of the body is in one of the three lists.
#[derive(Debug, Clone)]
pub struct Sides {
    /// The body, its solid regions the two sides with the tool's pieces between them as
    /// walls (each used by a shell of either side), what changed and the work done.
    pub done: Done<NoItems>,
    /// The regions in front of the tool, ascending.
    pub front: Vec<RegionId>,
    /// The regions behind it, ascending.
    pub back: Vec<RegionId>,
    /// The parts of the body that a sheet does not reach, or only touches from outside, ascending:
    /// a sheet ends, so they are on neither side of it. Each is here once and nowhere else, so a
    /// caller that reads only `front` and `back` loses them ([`Sides::all_on_a_side`]). A NURBS or
    /// procedural surface is split by as a sheet is. Empty after a split by a plane or a quadric,
    /// which have every part on a side.
    pub clear: Vec<RegionId>,
}

impl Sides {
    /// For a caller that needs every part of the body in front of the tool or behind it.
    ///
    /// # Errors
    ///
    /// [`SplitRefusal::DoesNotDivide`] where a part is on neither side ([`Sides::clear`]).
    pub const fn all_on_a_side(&self) -> Result<(), BooleanError> {
        if self.clear.is_empty() {
            Ok(())
        } else {
            Err(refused(SplitRefusal::DoesNotDivide))
        }
    }
}

impl Outcome for Sides {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn warnings(&self) -> Cow<'_, [scx_brep::op::Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// Why a split is refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SplitRefusal {
    /// The body is not solids: it has no solid region, or a face with solid or void on
    /// both sides.
    NotSolid,
    /// The sheet has a solid region, or no face.
    NotSheet,
    /// `facing` is not a face of the sheet.
    NoFace(FaceId),
    /// The sheet's faces cannot all be turned to agree with `facing` (a face reached
    /// turned both ways, or not reached across edges two faces share) where it cuts the
    /// body: the face named.
    Unoriented(FaceId),
    /// The sheet does not divide the body: no region of the result has a piece of the sheet on
    /// its boundary (the sheet misses the body), or one has the sheet's front on one piece and its
    /// back on another (the sheet ends inside it). [`Sides::all_on_a_side`] gives it too, where a
    /// part is on neither side.
    DoesNotDivide,
    /// [`split_carried`]: the surface cannot be carried on across the body's box, for the reason
    /// named.
    NotCarried(NotCarried),
    /// [`split_faces`](crate::split_faces) was asked no face.
    NoFaces,
    /// [`split_faces`](crate::split_faces) was given no tool.
    NoTools,
    /// A face asked of [`split_faces`](crate::split_faces) is not the body's.
    NotBodyFace(FaceId),
    /// A face asked of [`split_faces`](crate::split_faces) twice.
    FaceTwice(FaceId),
    /// No face is split, but tool `tool` (by index) ends inside `face`: its cut there
    /// meets the face's boundary or another cut at one end only, so it cuts nothing off
    /// (the pin's `ToolStopsShort`).
    ToolStopsShort {
        /// The tool, by index.
        tool: usize,
        /// The face it ends inside.
        face: FaceId,
    },
    /// Two tools (by index, ascending) cut `face` along a shared stretch that is not the
    /// whole of both cuts and is not a piece of each between their ends: a whole closed cut
    /// sharing part of itself with another. ([`split_faces`](crate::split_faces) makes cuts
    /// that are one stretch one edge, and parts cuts sharing part of a stretch at its ends.)
    ToolsOverlap {
        /// The tools.
        tools: [usize; 2],
        /// The face.
        face: FaceId,
    },
}

/// Why a split is not answered yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SplitUnsupported {
    /// The cutting surface is not one the call takes (its kind given): [`split`] and
    /// [`split_faces`](crate::split_faces) take a plane, cylinder, cone, sphere, torus,
    /// NURBS or procedural surface (one with no exact NURBS image on its fitted net), so this
    /// is a procedural surface whose domain has no end in a direction, or a NURBS or procedural
    /// surface whose whole domain's boundary meets itself other than as a closed surface's.
    Surface(SurfaceKind),
    /// Two tools' cuts (by index, ascending) may cross on `face`, where the crossing is not
    /// answered: no closed form or planar crossing applies, and met in space the cuts run
    /// together over a stretch not proved to keep each within the coincidence of the other,
    /// or the intersection does not take a cut's range or weights. Also where the cuts of a
    /// planar face part so little that their order at a shared end was read the wrong way round
    /// (the tools named are then the first two that cut the face).
    Crossing {
        /// The tools.
        tools: [usize; 2],
        /// The face.
        face: FaceId,
    },
}

const fn refused(cause: SplitRefusal) -> BooleanError {
    BooleanError::Refused(BooleanRefusal::Split(cause))
}

const fn defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// `body` split by `tool`, built in `body.edit()` (75 §2.6): the regions in front of the
/// tool and behind it, in one body, the tool's pieces inside the body walls between them.
/// A plane that misses the body leaves it whole on one side and nothing on the other. The parts
/// of the body a sheet does not reach are on neither side, but in [`Sides::clear`].
///
/// # Errors
///
/// - [`SplitRefusal`] (as [`BooleanRefusal::Split`]): a body that is not solids, a tool
///   sheet that is not a sheet or lacks `facing`, a sheet that cannot be turned to agree
///   with `facing` where it cuts, or that divides no part of the body, or ends inside one.
/// - [`SplitUnsupported`] (as [`BooleanUnsupported::Split`]): a NURBS or procedural surface
///   whose sheet is not written ([`SplitUnsupported::Surface`]).
/// - [`BooleanRefusal::OtherDocument`] for an operand of another resolution than
///   `cx.doc`'s.
/// - As [`combine`](crate::combine) otherwise: NURBS faces, pairs with no closed form, the
///   budget, the stop flag, defects.
pub fn split(body: &Brep, tool: &Tool<'_>, cx: &mut Cx<'_>) -> Result<Sides, BooleanError> {
    solid(body.faces())?;
    same_document(body, Operand::from_raw(0), cx)?;
    let other = match *tool {
        Tool::Sheet { sheet, .. } => Some(sheet),
        Tool::Surface(_) => None,
    };
    let (found, spent) = cx.own_budget(|budget, cx| {
        let found = crate::touching::look(body, Operand::from_raw(0), other, budget, cx.stop)?;
        Ok::<_, BooleanError>((found, budget.used()))
    })?;
    let found = found.filter(Apart::touches);
    let Some(found) = found.as_ref().filter(|f| f.takes(body)) else {
        let made = on_rest(spent, cx, BooleanError::of_limit, |cx| {
            one_way(body, tool, Alone::Yes, cx)
        });
        return match made {
            Ok(mut sides) => {
                sides.done.report.work = sides.done.report.work.saturating_add(spent);
                Ok(sides)
            }
            Err(e) => Err(found.as_ref().map_or(e, |f| f.named(e))),
        };
    };
    // Solids that touch, each by itself ([`crate::touching`]).
    let (done, told) = crate::touching::each(body, found, spent, cx, |part, cx| {
        let Sides {
            done,
            front,
            back,
            clear,
        } = one_way(part, tool, Alone::No, cx)?;
        Ok((done, [front, back, clear]))
    })?;
    let mut lists = [Vec::new(), Vec::new(), Vec::new()];
    for (moved, sides) in told {
        for (list, side) in lists.iter_mut().zip(sides) {
            list.extend(side.iter().map(|r| moved.get(r).copied().unwrap_or(*r)));
        }
    }
    let [mut front, mut back, mut clear] = lists;
    if front.is_empty() && back.is_empty() {
        cx.scratch.note_unreported(done.report.work);
        return Err(refused(SplitRefusal::DoesNotDivide));
    }
    for list in [&mut front, &mut back, &mut clear] {
        list.sort_unstable();
    }
    Ok(Sides {
        done,
        front,
        back,
        clear,
    })
}

/// Whether the body asked of is all there is to divide: one of several that the sheet does not reach
/// is clear of it, and no refusal.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Alone {
    Yes,
    No,
}

/// [`split`] of `body` taken whole.
fn one_way(
    body: &Brep,
    tool: &Tool<'_>,
    alone: Alone,
    cx: &mut Cx<'_>,
) -> Result<Sides, BooleanError> {
    match *tool {
        Tool::Surface(Surface::Plane(plane)) => by_plane(body, plane, cx),
        Tool::Surface(by) if quadric::takes(by) => by_quadric(body, by, cx),
        Tool::Surface(by @ Surface::Torus(t)) if t.pole().is_some() => by_horn(body, by, cx),
        Tool::Surface(by) if iso_tool::takes(by) => by_surface_sheet(body, by, alone, cx),
        Tool::Surface(other) => Err(BooleanError::Unsupported(BooleanUnsupported::Split(
            SplitUnsupported::Surface(SurfaceKind::of(other)),
        ))),
        Tool::Sheet { sheet, facing } => {
            same_document(sheet, Operand::from_raw(1), cx)?;
            by_sheet(body, sheet, facing, alone, cx)
        }
    }
}

/// `body` split by `by` run on straight past each of its sides that ends inside the body's material,
/// until it reaches across the body's box ([`carry_across`]): the split by a face, given its surface,
/// that ends inside the body. The front is the side the surface's normal points to. Trims don't count:
/// the surface is taken over its own whole domain, so a hole in the face does not leave a hole in the cut.
///
/// **Which sides** is asked of the body, as in the pin (`query::tool_reach::sides_meeting`): the surface
/// is met with it as it is, and a side is carried on where a piece of the surface in the material ends on
/// it with no wall of the body there. One that ends on a wall, or clear of the body (in a pocket, a gap, or the
/// empty corner beside an L-shaped body), stays where it is, and what lies past it is not cut. A longer
/// side is asked again in the longer surface. A surface no side of which ends in the material gives what
/// [`split`] gives by [`Tool::Surface`].
///
/// **How far** is asked of the box: a side that is carried on goes right across it, so past a gap it
/// cuts the material beyond the gap too, as in the pin.
///
/// The parts of the body the surface does not reach, carried on as it is, are in [`Sides::clear`], as in
/// [`split`].
///
/// perf: one build, of the surface as it cuts; it is met with the body once as given and once more each
/// time a side is found to end in the material, five times at most.
///
/// # Errors
///
/// Those of [`split`], and [`SplitRefusal::NotCarried`] (as [`BooleanRefusal::Split`]).
pub fn split_carried(body: &Brep, by: &Surface, cx: &mut Cx<'_>) -> Result<Sides, BooleanError> {
    if !matches!(by, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return split(body, &Tool::Surface(by), cx);
    }
    let tol = cx.doc.resolution().zone().mm();
    let proofs = cx.settings.proofs;
    cx.own_budget(|budget, cx| {
        // the faces' table with its empty slots, however few of them are live
        pay(0, budget, cx.stop)?;
        let faces = body.faces_by(|n| pay(n as u64, budget, cx.stop))?;
        pay(faces.len() as u64, budget, cx.stop)?;
        solid(faces)?;
        same_document(body, Operand::from_raw(0), cx)?;
        body.read_boxes_by(|n| pay(n as u64, budget, cx.stop))?;
        let across = body.bounding_box().ok_or_else(defect)?;
        let mut ends = [false; 4];
        let mut carried: Option<Carried> = None;
        loop {
            let on = carried.as_ref().map_or(by, |c| &c.surface);
            pay(net_points(on), budget, cx.stop)?;
            let (sheet, facing) = iso_tool::sheet(on, *cx.doc)?.ok_or_else(defect)?;
            let met = sheet_met(body, &sheet, budget, cx)?;
            let mut found = sides_in_material(&met, &sheet, facing, budget, cx.stop)?;
            if carried.is_none() {
                points_in_body(body, &sheet, facing, &mut found, budget, cx)?;
            }
            // A side carried on is out of the box, so each round adds one or is the last.
            if !ends.iter().zip(found).any(|(had, now)| now && !had) {
                let built = sheet_walls(body, &sheet, met, budget, cx)?;
                let sides = sheet_sides(built, &sheet, facing, Alone::Yes, budget, cx.stop)?;
                match carried {
                    Some(c) => c.owed.into_iter().for_each(|o| cx.scratch.owe(o, None)),
                    None => iso_tool::owed(by)
                        .into_iter()
                        .for_each(|o| cx.scratch.owe(o, None)),
                }
                return Ok(sides);
            }
            for (had, now) in ends.iter_mut().zip(found) {
                *had |= now;
            }
            carried = Some(
                carry_across(by, ends, &across, tol, proofs, budget, cx.stop).map_err(
                    |e| match e {
                        CarryError::Refused(why) => refused(SplitRefusal::NotCarried(why)),
                        CarryError::Halted(Halted::Exhausted(e)) => {
                            BooleanError::Exhausted { limit: e.limit }
                        }
                        CarryError::Halted(Halted::Stopped) => BooleanError::Cancelled,
                        CarryError::NoBox => defect(),
                    },
                )?,
            );
        }
    })
}

/// The points of the net a sheet on `s` is written from; 0 for a surface with none.
fn net_points(s: &Surface) -> u64 {
    let n = match s {
        Surface::Nurbs(n) => n.as_ref(),
        Surface::Procedural(p) => p.net(),
        _ => return 0,
    };
    n.points().points().len() as u64
}

/// The side of the one face `f`'s box a use of an edge runs along, in [`carry_across`]'s order.
fn side_of(f: Face<'_>, geom: &UseGeom) -> Option<usize> {
    let UseGeom::Pcurve { curve, interval } = geom else {
        return None;
    };
    let Surface::Nurbs(n) = f.surface() else {
        return None;
    };
    let d = n.domain();
    let (u, v) = (d.x_interval(), d.y_interval());
    let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
    [
        a.x == u.min() && b.x == u.min(),
        a.x == u.max() && b.x == u.max(),
        a.y == v.min() && b.y == v.min(),
        a.y == v.max() && b.y == v.max(),
    ]
    .iter()
    .position(|&on| on)
}

/// The sides of `sheet`'s one face `facing` that end in the body's material: a piece of the face in
/// the material ends on the side, and the body has no wall there. A unit is paid for each operand face,
/// piece, use and drawn edge before it is read.
fn sides_in_material(
    met: &Meet,
    sheet: &Brep,
    facing: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[bool; 4], BooleanError> {
    let (draft, face) = (&met.imprinted.draft, sheet.face(facing).ok_or_else(defect)?);
    let uses = |f: FaceId| {
        let uses = draft.face(f).into_iter().flat_map(Face::loops);
        uses.flat_map(Loop::uses).map(Use::record)
    };
    // The body's own edges, and what the sheet draws on its faces.
    let (mut walls, mut pieces) = (BTreeSet::<EdgeId>::new(), Vec::new());
    for (&(side, _), of) in &met.imprinted.pieces {
        pay(1, budget, stop)?;
        for &f in of {
            pay(1, budget, stop)?;
            if side == Side::B {
                pieces.push(f);
                continue;
            }
            for used in uses(f) {
                pay(1, budget, stop)?;
                walls.insert(used.edge);
            }
        }
    }
    let cuts = met.imprinted.cuts.iter().copied().map(Some);
    for drawn in cuts.chain(met.imprinted.lying.iter().copied()) {
        pay(1, budget, stop)?;
        walls.extend(drawn);
    }
    // A seam is no side, and a side that is one point is asked by it ([`points_in_body`]).
    let mut open = [false; 4];
    for used in face.loops().flat_map(Loop::uses) {
        pay(1, budget, stop)?;
        let e = used.edge();
        if e.fins().len() == 1
            && !matches!(e.shape(), EdgeShape::Collapsed)
            && let Some(slot) = side_of(face, used.geom()).and_then(|i| open.get_mut(i))
        {
            *slot = true;
        }
    }
    let mut out = [false; 4];
    for f in pieces {
        pay(1, budget, stop)?;
        if !matches!(met.classes.class.get(&f), Some(Class::In(_))) {
            continue;
        }
        let on_side =
            |u: &EdgeUse| !walls.contains(&u.edge) && matches!(u.geom, UseGeom::Pcurve { .. });
        for used in uses(f) {
            pay(1, budget, stop)?;
            if !on_side(used) {
                continue;
            }
            let side = side_of(face, &used.geom).ok_or_else(defect)?;
            if let (Some(slot), Some(&open)) = (out.get_mut(side), open.get(side)) {
                *slot |= open;
            }
        }
    }
    Ok(out)
}

/// Adds to `found` the sides of `sheet`'s one face `facing` that are one point, where that point is in
/// the body or on a face of it off its edges: a cut would end there. The pole of a surface closed
/// round it is no side.
fn points_in_body(
    body: &Brep,
    sheet: &Brep,
    facing: FaceId,
    found: &mut [bool; 4],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), BooleanError> {
    let face = sheet.face(facing).ok_or_else(defect)?;
    if sheet.edges().any(|e| e.fins().len() == 2) {
        return Ok(());
    }
    for used in face.loops().flat_map(Loop::uses) {
        pay(1, budget, cx.stop)?;
        let e = used.edge();
        if !matches!(e.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let at = e.start().point();
        let inside = match classify_point(body, at, budget, cx.stop).map_err(query)? {
            PointClass::In(r) => body.region(r).is_some_and(Region::is_solid),
            PointClass::On(Entity::Face(_)) => true,
            _ => false,
        };
        let side = side_of(face, used.geom()).ok_or_else(defect)?;
        if let Some(slot) = found.get_mut(side) {
            *slot |= inside;
        }
    }
    Ok(())
}

/// Refuses a body of `faces` that is not solids: every face solid on one side and void on the
/// other, and some region solid.
fn solid<'a>(faces: impl IntoIterator<Item = Face<'a>>) -> Result<(), BooleanError> {
    let mut any = false;
    for f in faces {
        let front = f.shell(FaceSide::Front).region().is_solid();
        let back = f.shell(FaceSide::Back).region().is_solid();
        if front == back {
            return Err(refused(SplitRefusal::NotSolid));
        }
        any = true;
    }
    if any {
        Ok(())
    } else {
        Err(refused(SplitRefusal::NotSolid))
    }
}

fn in_body(m: Membership) -> bool {
    m.contains(0)
}

/// The body whole, all on one side.
fn whole(body: &Brep, front: bool, doc: Document) -> Result<Sides, BooleanError> {
    let (out, changes) = body.edit().finish(&doc).map_err(|_| defect())?;
    let regions: Vec<RegionId> = out
        .regions()
        .filter(|r| r.is_solid())
        .map(Region::id)
        .collect();
    let (front, back) = if front {
        (regions, Vec::new())
    } else {
        (Vec::new(), regions)
    };
    Ok(Sides {
        done: Done::new(out, changes, Report::empty(0)),
        front,
        back,
        clear: Vec::new(),
    })
}

/// The split by a plane: the cells in the block behind it are the back.
fn by_plane(body: &Brep, plane: &Plane, cx: &mut Cx<'_>) -> Result<Sides, BooleanError> {
    let doc = *cx.doc;
    let Some(block) = section::tool(body, plane, doc)? else {
        let n: Vec3 = plane.frame().z().as_vec();
        let c = body.bounding_box().ok_or_else(defect)?.mid();
        return whole(body, (c - plane.frame().origin()).dot(n) > 0.0, doc);
    };
    by_block(body, &block, true, cx)
}

/// The split by a quadric: the cells in the solid it bounds are the back where its normal
/// points out of that solid, the front where it points in.
fn by_quadric(body: &Brep, by: &Surface, cx: &mut Cx<'_>) -> Result<Sides, BooleanError> {
    let outward = quadric::outward(by).ok_or_else(defect)?;
    let block = quadric::solid(body, by, *cx.doc)?.ok_or_else(defect)?;
    by_block(body, &block, outward, cx)
}

/// The split by a horn torus: the solid it bounds ([`quadric::horn_solid`]), the cells in it
/// behind where its normal points out of it, as a ring torus's. Its pole is a vertex of the
/// solid, so a body face through the pole and the equator divides it (PF1249).
fn by_horn(body: &Brep, by: &Surface, cx: &mut Cx<'_>) -> Result<Sides, BooleanError> {
    let Surface::Torus(t) = by else {
        return Err(defect());
    };
    let block = quadric::horn_solid(by, *cx.doc)?.ok_or_else(defect)?;
    by_block(
        body,
        &block,
        t.sense() == scx_num::frame::Sense::Forward,
        cx,
    )
}

/// The split by a NURBS or procedural surface: the sheet of its whole domain
/// ([`iso_tool::sheet`]), its one face naming the sides, so its front is the side the
/// surface's normal points to. A tool that ends inside the body does not divide it, as the
/// pin's sheet on the tool's domain does not (`O/split.rs:423`).
fn by_surface_sheet(
    body: &Brep,
    by: &Surface,
    alone: Alone,
    cx: &mut Cx<'_>,
) -> Result<Sides, BooleanError> {
    let (sheet, facing) = iso_tool::sheet(by, *cx.doc)?.ok_or_else(defect)?;
    let sides = by_sheet(body, &sheet, facing, alone, cx)?;
    // A fitted procedural tool divides within its net's bound of it (PF1455).
    if let Some(owed) = iso_tool::owed(by) {
        cx.scratch.owe(owed, None);
    }
    Ok(sides)
}

/// The split by `block`, a solid whose faces clear of the body's box are not met: the body's
/// cells in it are the back where `inside_back`, else the front.
fn by_block(
    body: &Brep,
    block: &Brep,
    inside_back: bool,
    cx: &mut Cx<'_>,
) -> Result<Sides, BooleanError> {
    cx.own_budget(|budget, cx| by_block_on(body, block, inside_back, budget, cx))
}

/// [`by_block`] on `budget`.
fn by_block_on(
    body: &Brep,
    block: &Brep,
    inside_back: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Sides, BooleanError> {
    let doc = *cx.doc;
    let rule = Rule {
        solid: &in_body,
        faces: Faces::Walls,
    };
    cx.rest_on_nets(body);
    let built = walls(Operands { a: body, b: block }, &rule, true, doc, budget, cx)?;
    let cells = built.cells.ok_or_else(defect)?;
    let (mut inside, mut outside) = (Vec::new(), Vec::new());
    for (r, m) in cells {
        if !in_body(m) {
            continue;
        }
        if m == Membership::A {
            outside.push(r);
        } else if m == Membership::BOTH {
            inside.push(r);
        } else {
            return Err(defect());
        }
    }
    let (front, back) = if inside_back {
        (outside, inside)
    } else {
        (inside, outside)
    };
    Ok(Sides {
        done: Done::new(
            built.body,
            built.changes,
            Report::new(built.warnings, Vec::new(), built.raised, budget.used()),
        ),
        front,
        back,
        clear: Vec::new(),
    })
}

/// Stages 1 to 6 over `ops` and the one build of `rule`.
fn walls(
    ops: Operands<'_>,
    rule: &Rule<'_>,
    cells: bool,
    doc: Document,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Built, BooleanError> {
    let met = met(ops, doc, budget, cx)?;
    walls_of(ops, met, rule, cells, doc, budget, cx)
}

/// Where `ops` meet: the stages before the build.
fn met(
    ops: Operands<'_>,
    doc: Document,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Meet, BooleanError> {
    let none = &Incidences::NONE;
    let (met, _) = meet(ops, none, None, doc, cx.settings.proofs, budget, cx.stop)?;
    Ok(met)
}

/// The build of `rule` from where `ops` `met`.
fn walls_of(
    ops: Operands<'_>,
    met: Meet,
    rule: &Rule<'_>,
    cells: bool,
    doc: Document,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Built, BooleanError> {
    build(
        ops,
        met.imprinted,
        &met.ff,
        &met.classes,
        rule,
        Labels::PLAIN,
        cells,
        scx_brep::op::MergeFaces::KeepOperandEdges,
        cx.promotes(),
        doc,
        budget,
        cx.stop,
        cx.trace,
    )
}

/// Both sides in the body: a piece of the sheet inside it.
fn both_in_body(m: Membership, o: Membership) -> bool {
    m.contains(0) && o.contains(0)
}

/// The split by a sheet: each region named by the sheet pieces on its boundary.
fn by_sheet(
    body: &Brep,
    sheet: &Brep,
    facing: FaceId,
    alone: Alone,
    cx: &mut Cx<'_>,
) -> Result<Sides, BooleanError> {
    if sheet.faces().len() == 0 || sheet.regions().any(Region::is_solid) {
        return Err(refused(SplitRefusal::NotSheet));
    }
    if sheet.face(facing).is_none() {
        return Err(refused(SplitRefusal::NoFace(facing)));
    }
    cx.own_budget(|budget, cx| by_sheet_on(body, sheet, facing, alone, budget, cx))
}

/// [`by_sheet`] on `budget`, past its checks of the sheet.
fn by_sheet_on(
    body: &Brep,
    sheet: &Brep,
    facing: FaceId,
    alone: Alone,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Sides, BooleanError> {
    let met = sheet_met(body, sheet, budget, cx)?;
    let built = sheet_walls(body, sheet, met, budget, cx)?;
    sheet_sides(built, sheet, facing, alone, budget, cx.stop)
}

/// Where the body and `sheet` meet, and which pieces of the sheet are in the material.
fn sheet_met(
    body: &Brep,
    sheet: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Meet, BooleanError> {
    cx.rest_on_nets(body);
    cx.rest_on_nets(sheet);
    met(Operands { a: body, b: sheet }, *cx.doc, budget, cx)
}

/// The body with the pieces of `sheet` in it as walls, from where they `met`.
fn sheet_walls(
    body: &Brep,
    sheet: &Brep,
    met: Meet,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Built, BooleanError> {
    let rule = Rule {
        solid: &in_body,
        faces: Faces::Where(&both_in_body),
    };
    let ops = Operands { a: body, b: sheet };
    walls_of(ops, met, &rule, false, *cx.doc, budget, cx)
}

/// The two sides of the body [`sheet_walls`] built, named by `facing`'s normal.
fn sheet_sides(
    built: Built,
    sheet: &Brep,
    facing: FaceId,
    alone: Alone,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sides, BooleanError> {
    let turned = turned(sheet, facing, budget, stop)?;
    // Each region's side: `Some(true)` in front.
    let mut side: BTreeMap<RegionId, bool> = BTreeMap::new();
    let mut name = |r: RegionId, front: bool| -> Result<(), BooleanError> {
        match side.insert(r, front) {
            Some(was) if was != front => Err(refused(SplitRefusal::DoesNotDivide)),
            _ => Ok(()),
        }
    };
    // both tables are paid for by their slots: a body cut from one with many deleted faces keeps them
    for f in (built.body).faces_by(|n| pay(n as u64, budget, stop))? {
        pay(1, budget, stop)?;
        let Some(origins) = built.changes.faces.origins(f.id()) else {
            continue;
        };
        for o in origins {
            pay(1, budget, stop)?;
            let Origin::Operand(op, Entity::Face(of)) = *o else {
                continue;
            };
            if op.raw() != 1 {
                continue;
            }
            let Some(&t) = turned.get(&of) else {
                return Err(refused(SplitRefusal::Unoriented(of)));
            };
            let t = t.ok_or_else(|| refused(SplitRefusal::Unoriented(of)))?;
            name(f.shell(FaceSide::Front).region().id(), !t)?;
            name(f.shell(FaceSide::Back).region().id(), t)?;
        }
    }
    let (mut front, mut back, mut clear) = (Vec::new(), Vec::new(), Vec::new());
    for slot in 0..built.body.region_slots() {
        pay(1, budget, stop)?;
        let id = u32::try_from(slot).ok().map(RegionId::from_raw);
        let region = id.and_then(|id| built.body.region(id));
        let Some(r) = region.filter(|r| r.is_solid()) else {
            continue;
        };
        match side.get(&r.id()) {
            Some(true) => front.push(r.id()),
            Some(false) => back.push(r.id()),
            None => clear.push(r.id()),
        }
    }
    if alone == Alone::Yes && front.is_empty() && back.is_empty() {
        return Err(refused(SplitRefusal::DoesNotDivide));
    }
    Ok(Sides {
        done: Done::new(
            built.body,
            built.changes,
            Report::new(built.warnings, Vec::new(), built.raised, budget.used()),
        ),
        front,
        back,
        clear,
    })
}

/// Each face of `sheet` reached from `facing` across edges two faces share: `Some(true)`
/// where it is turned against `facing`, `None` where it is reached both ways. A unit for each face
/// and for each use of an edge, the stop asked with it, before it is read.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
fn turned(
    sheet: &Brep,
    facing: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, Option<bool>>, BooleanError> {
    let mut out: BTreeMap<FaceId, Option<bool>> = BTreeMap::new();
    out.insert(facing, Some(false));
    let mut todo = vec![facing];
    while let Some(f) = todo.pop() {
        let Some(Some(t)) = out.get(&f).copied() else {
            continue;
        };
        pay(1, budget, stop)?;
        let Some(face) = sheet.face(f) else {
            continue;
        };
        for l in face.loops() {
            for u in l.uses() {
                pay(1, budget, stop)?;
                let mut fins = u.edge().fins();
                let (Some(p), Some(q), None) = (fins.next(), fins.next(), fins.next()) else {
                    continue;
                };
                let (mine, other) = if p.face == f { (p, q) } else { (q, p) };
                if other.face == f || mine.face != f {
                    continue;
                }
                // Faces turned alike use a shared edge in opposite senses.
                let want = t ^ (mine.sense == other.sense);
                match out.get(&other.face).copied() {
                    None => {
                        out.insert(other.face, Some(want));
                        todo.push(other.face);
                    }
                    Some(Some(w)) if w != want => {
                        out.insert(other.face, None);
                    }
                    _ => {}
                }
            }
        }
    }
    Ok(out)
}

impl scx_brep::Located for SplitRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoFace(c0)
            | Self::Unoriented(c0)
            | Self::NotBodyFace(c0)
            | Self::FaceTwice(c0) => c0.loci(),
            Self::ToolStopsShort { face, .. } | Self::ToolsOverlap { face, .. } => face.loci(),
            Self::NotSolid
            | Self::NotSheet
            | Self::DoesNotDivide
            | Self::NoFaces
            | Self::NoTools
            | Self::NotCarried(_) => Vec::new(),
        }
    }
}

impl scx_brep::Located for SplitUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Crossing { face, .. } => face.loci(),
            Self::Surface(..) => Vec::new(),
        }
    }
}

#[cfg(test)]
#[path = "split_carried_tests.rs"]
mod split_carried_tests;

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

    use super::*;

    /// The closed sheet of a prism of `n` sides, `n + 2` faces that use an edge `6 n` times.
    fn prism(n: u32) -> Brep {
        let at = |k: u32| {
            let a = core::f64::consts::TAU * f64::from(k % n) / f64::from(n);
            Point2::new(10.0 * fmath::cos(a), 10.0 * fmath::sin(a))
        };
        let sides = (0..n).map(|k| Segment::line(at(k), at(k + 1))).collect();
        let doc = Document::default();
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        extrude(&region, &Frame::WORLD, span, &doc).unwrap().body
    }

    /// The walk over a sheet is paid by the face and the use before each is read: it grows with the
    /// sheet, fits in just what it takes, and ends out of a unit less or at a stop.
    #[test]
    fn the_walk_over_a_sheet_is_paid_and_stops() {
        for (n, work) in [(6, 44), (60, 422)] {
            let sheet = prism(n);
            let facing = sheet.faces().next().unwrap().id();
            let walk = |limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let told = turned(&sheet, facing, &mut budget, stop);
                (told, budget.used())
            };
            let going = Stop::new();
            let (told, used) = walk(u64::MAX, &going);
            assert_eq!(used, work);
            let told = told.unwrap();
            assert_eq!(told.len(), sheet.faces().len());
            assert!(told.values().all(|t| *t == Some(false)));
            assert_eq!(walk(work, &going).0.unwrap(), told);
            let short = walk(work - 1, &going).0;
            assert!(matches!(short, Err(BooleanError::Exhausted { limit }) if limit == work - 1));
            let stop = Stop::new();
            stop.set();
            assert!(matches!(
                walk(work, &stop),
                (Err(BooleanError::Cancelled), 0)
            ));
        }
    }
}
