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
use std::collections::BTreeMap;

use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{Brep, Changes, Document, Entity, FaceId, FaceSide, Operand, Origin, RegionId};
use scx_num::budget::Budget;
use scx_num::vector3d::Vec3;
use scx_surface::{Plane, Surface, SurfaceKind};

use crate::boolean::{NoItems, meet, same_document};
use crate::build::{Built, build};
use crate::cells::{Faces, Labels, Membership, Rule};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::geom::Operands;
use crate::given::Incidences;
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
    /// or the intersection does not take a cut's range or weights.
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
    solid(body)?;
    same_document(body, Operand::from_raw(0), cx)?;
    match *tool {
        Tool::Surface(Surface::Plane(plane)) => by_plane(body, plane, cx),
        Tool::Surface(by) if quadric::takes(by) => by_quadric(body, by, cx),
        Tool::Surface(by @ Surface::Torus(t)) if t.pole().is_some() => by_horn(body, by, cx),
        Tool::Surface(by) if iso_tool::takes(by) => by_surface_sheet(body, by, cx),
        Tool::Surface(other) => Err(BooleanError::Unsupported(BooleanUnsupported::Split(
            SplitUnsupported::Surface(SurfaceKind::of(other)),
        ))),
        Tool::Sheet { sheet, facing } => {
            same_document(sheet, Operand::from_raw(1), cx)?;
            by_sheet(body, sheet, facing, cx)
        }
    }
}

/// Refuses a body that is not solids: every face solid on one side and void on the
/// other, and some region solid.
fn solid(body: &Brep) -> Result<(), BooleanError> {
    let mut any = false;
    for f in body.faces() {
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
        .map(scx_brep::Region::id)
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
fn by_surface_sheet(body: &Brep, by: &Surface, cx: &mut Cx<'_>) -> Result<Sides, BooleanError> {
    let (sheet, facing) = iso_tool::sheet(by, *cx.doc)?.ok_or_else(defect)?;
    let sides = by_sheet(body, &sheet, facing, cx)?;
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
    let (met, _) = meet(
        ops,
        &Incidences::NONE,
        None,
        doc,
        cx.settings.proofs,
        budget,
        cx.stop,
    )?;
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
    cx: &mut Cx<'_>,
) -> Result<Sides, BooleanError> {
    if sheet.faces().len() == 0 || sheet.regions().any(scx_brep::Region::is_solid) {
        return Err(refused(SplitRefusal::NotSheet));
    }
    if sheet.face(facing).is_none() {
        return Err(refused(SplitRefusal::NoFace(facing)));
    }
    cx.own_budget(|budget, cx| by_sheet_on(body, sheet, facing, budget, cx))
}

/// [`by_sheet`] on `budget`, past its checks of the sheet.
fn by_sheet_on(
    body: &Brep,
    sheet: &Brep,
    facing: FaceId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Sides, BooleanError> {
    let turned = turned(sheet, facing);
    let doc = *cx.doc;
    let rule = Rule {
        solid: &in_body,
        faces: Faces::Where(&both_in_body),
    };
    cx.rest_on_nets(body);
    cx.rest_on_nets(sheet);
    let built = walls(
        Operands { a: body, b: sheet },
        &rule,
        false,
        doc,
        budget,
        cx,
    )?;
    // Each region's side: `Some(true)` in front.
    let mut side: BTreeMap<RegionId, bool> = BTreeMap::new();
    let mut name = |r: RegionId, front: bool| -> Result<(), BooleanError> {
        match side.insert(r, front) {
            Some(was) if was != front => Err(refused(SplitRefusal::DoesNotDivide)),
            _ => Ok(()),
        }
    };
    for f in built.body.faces() {
        let Some(origins) = built.changes.faces.origins(f.id()) else {
            continue;
        };
        for o in origins {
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
    for r in built.body.regions().filter(|r| r.is_solid()) {
        match side.get(&r.id()) {
            Some(true) => front.push(r.id()),
            Some(false) => back.push(r.id()),
            None => clear.push(r.id()),
        }
    }
    if front.is_empty() && back.is_empty() {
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
/// where it is turned against `facing`, `None` where it is reached both ways.
fn turned(sheet: &Brep, facing: FaceId) -> BTreeMap<FaceId, Option<bool>> {
    let mut out: BTreeMap<FaceId, Option<bool>> = BTreeMap::new();
    out.insert(facing, Some(false));
    let mut todo = vec![facing];
    while let Some(f) = todo.pop() {
        let Some(Some(t)) = out.get(&f).copied() else {
            continue;
        };
        let Some(face) = sheet.face(f) else {
            continue;
        };
        for l in face.loops() {
            for u in l.uses() {
                let e = u.edge();
                let fins: Vec<_> = e.fins().collect();
                let [p, q] = fins.as_slice() else {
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
    out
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
            | Self::NoTools => Vec::new(),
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
