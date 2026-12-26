// Written for solidcorex. Apache-2.0.
//! [`section`] and [`face_section`]: where a surface meets a body (BO14; 75 §2.6, §7).
//!
//! **One pipeline (R1).** The cutting plane is made a solid operand: the half-space behind it,
//! cut down to a block whose one face on the plane reaches past the body's box on every side
//! and whose other five faces lie clear of it. Stage 1 pairs only that face with the body's
//! faces, so nothing else of the block is read past its boxes.
//!
//! - **A solid's section** is [`combine`] with no cell solid and the faces kept where the
//!   body's material lies on either side of them, a piece of the plane's face or a face of the
//!   body lying in the plane: the closure of the plane's meet with the body, as a sheet (void
//!   on both sides, its edges free) of the body's document. Where the plane only touches the
//!   body (along an edge or a line of a curved face, or at a point) and meets no material,
//!   the closure is lower-dimensional: the wire and points stages 1 to 4 found, as for a
//!   sheet. A plane that both crosses the material and touches it apart from the sheet
//!   gives the sheet with those wires and points beside it (PF1304, the pin's
//!   `create_planar_section_curves` keeping touch points and tangent curves beside the
//!   crossings), a piece ending at a sheet vertex in the sheet's shell; one ending inside a
//!   sheet edge cuts the edge there, and one joining two of the sheet's shells makes them one.
//! - **A body of solids and sheets** is sectioned as a solid, with the sheets' crossings
//!   written beside the solids' sheet as well and its sheet faces lying in the plane joined
//!   to it by [`scx_stitch::stitch`] (PF1304: at shared vertices, and along an edge they
//!   share, cut where either's corner falls inside the other's edge, a curve of both one
//!   edge, as the pin's `create_planar_section_curves` keeps a curve lying on one found
//!   before it once); where the plane meets no material, as a sheet.
//! - **A sheet's section** is the wire stages 1 to 4 find ([`intersect`](crate::intersect)'s
//!   body): every curve where the plane crosses a face, every edge lying in the plane, every
//!   point where it touches. A face lying in the plane is itself the meet there: it is kept
//!   as it is, and the wire is written beside it, a piece ending at its vertex in its shell
//!   (PF1304).
//! - **[`plane_section_regions`]** is a solid's section read as regions of the plane's frame:
//!   each face of the sheet one region, its outer loop and holes as the face's loops are
//!   (the pin's `plane_section_regions`, LP3-C).
//! - **[`face_section`]** is the second scoped to one face of either: its pairs only, so the
//!   other faces are read only where they share an edge or a vertex with it.
//!
//! The body is operand 0 of the result's lineage and the plane's block operand 1; the
//! block's face on the plane is its only face that can be an origin.

use std::collections::BTreeMap;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, FaceSide, RegionId,
    ShellRecord, VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_ssi::analytic::Contact;
use scx_surface::{Plane, Surface, SurfaceKind};

use crate::boolean::{NoItems, interfere_only, staged};
use crate::cells::{Faces, Membership, Rule};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::faceface::{FaceFace, face_face};
use crate::geom::{Operands, Side};
use crate::given::Incidences;
use crate::intersect::{Beside, holds, wire, wire_beside};
use crate::planar::{Reads, face_region_reading};

/// Why a section is not answered yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SectionUnsupported {
    /// The cutting surface is not a plane: a section by a curved surface waits on a tool
    /// body bounded by it (its kind given).
    Surface(SurfaceKind),
    /// The body has no faces: a wire's section is points, which stage 1's face pairs do not
    /// find.
    Wire,
    /// The body has both solid regions and faces with void on both sides, the plane crosses
    /// the solids' material, a face void on both sides lies in the plane, and the stitch that
    /// joins it to the solids' section cannot answer for them (a join it does not make yet,
    /// or an edge left open beside a partner it could not decide).
    Mixed,
    /// A sheet's section is a wire: it bounds no material, so it has no regions
    /// ([`plane_section_regions`]).
    SheetRegions,
}

/// Why a section is refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SectionRefusal {
    /// The face is not the body's.
    NoFace(FaceId),
}

/// What a body is made of, for a section.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Solid,
    Sheet,
    /// Solids and sheets both: faces with material on a side and faces void on both.
    Mixed,
}

/// The section of `body` by the surface `by`, built in `body.edit()` (75 §2.6): for a
/// solid, the sheet where the plane meets its material, or the wire and points where it only
/// touches it; for a sheet, the wire where the plane crosses its faces and the points where
/// it touches them, with its faces lying in the plane kept as they are and the wire beside
/// them. A plane that misses the body gives a body of nothing.
///
/// The sheet's faces lie on the plane, each void on both sides with its edges free; its
/// edges lie on the body's faces. The wire's edges are as [`intersect`](crate::intersect)
/// writes them.
///
/// # Errors
///
/// - [`BooleanRefusal::OtherDocument`] for a body of another resolution than `cx.doc`'s.
/// - [`SectionUnsupported`] (as [`BooleanUnsupported::Section`]): a surface that is not a
///   plane, a body with no faces, a body of solids and sheets whose sheet face lies in the
///   plane where the stitch cannot join it to the solids' section.
/// - The causes of [`combine`] for a solid and of [`intersect`](crate::intersect) for a
///   sheet: NURBS faces ([`BooleanUnsupported::Nurbs`]), pairs with no closed form, the
///   budget, the stop flag, defects.
pub fn section(body: &Brep, by: &Surface, cx: &mut Cx<'_>) -> Result<Done<NoItems>, BooleanError> {
    let plane = plane_of(by)?;
    let kind = kind(body)?;
    let doc = *cx.doc;
    same_document(body, doc)?;
    let Some(tool) = tool(body, &plane, doc)? else {
        return nothing(body, doc);
    };
    match kind {
        Kind::Solid => solid(body, &tool, Beside::Touches, cx),
        Kind::Mixed => solid(body, &tool, Beside::All, cx),
        Kind::Sheet => sheet(body, &tool, None, cx),
    }
}

/// The section of the solid `body` by `plane` as regions of the plane's frame: [`section`]'s
/// sheet, each face read as one [`Region`] (its outer loop and its holes) in the frame's `x, y`
/// coordinates at the body's resolution, in the sheet's face order. A plane that misses the
/// body or only touches it (along an edge, a line of a curved face, at a point) bounds no
/// area: no regions.
///
/// The pin's `plane_section_regions` (LP3-C) joined the section curves end to end within a
/// tolerance and placed holes by counting the loops round each; here the loops and holes are
/// the section sheet's own faces, which the cell rule already decided, so no tolerance is
/// asked for and no loop is placed by a count.
///
/// # Errors
///
/// - [`SectionUnsupported::SheetRegions`] for a sheet (its section is a wire), and
///   [`section`]'s causes.
/// - [`BooleanUnsupported::PlanarEdge`] for a section edge not read exactly as a line, an
///   arc, an ellipse arc or a cubic, or span by span as those (a cone's parabola or
///   hyperbola); a free-form section edge of several spans is read span by span after its
///   whole read refused (PF1479, the pin's retry: the operation owes `PinRetry`), and [`BooleanRefusal::BadProfile`] for a
///   face whose loops are no region at the resolution.
pub fn plane_section_regions(
    body: &Brep,
    plane: &Plane,
    cx: &mut Cx<'_>,
) -> Result<Vec<Region>, BooleanError> {
    if kind(body)? == Kind::Sheet {
        return Err(unsupported(SectionUnsupported::SheetRegions));
    }
    let done = section(body, &Surface::Plane(*plane), cx)?;
    let res = cx.doc.resolution();
    let mut out = Vec::new();
    for f in done.body.faces() {
        out.push(face_region_reading(
            f,
            Side::A,
            plane.frame(),
            res,
            Reads::WithEllipses,
        )?);
    }
    Ok(out)
}

/// The section of `face` of `body` by the surface `by`: the wire where the plane crosses
/// the face and the points where it touches it, built as [`section`]'s sheet case over that
/// face's pairs alone. A face of a solid and of a sheet alike give a wire; a face lying in
/// the plane gives itself, a sheet; a plane that misses the face gives a body of nothing.
///
/// # Errors
///
/// [`SectionRefusal::NoFace`] for a face the body does not have; as [`section`] otherwise.
pub fn face_section(
    body: &Brep,
    face: FaceId,
    by: &Surface,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let plane = plane_of(by)?;
    if body.face(face).is_none() {
        return Err(BooleanError::Refused(BooleanRefusal::Section(
            SectionRefusal::NoFace(face),
        )));
    }
    let doc = *cx.doc;
    same_document(body, doc)?;
    let Some(tool) = tool(body, &plane, doc)? else {
        return nothing(body, doc);
    };
    sheet(body, &tool, Some(face), cx)
}

const fn unsupported(cause: SectionUnsupported) -> BooleanError {
    BooleanError::Unsupported(BooleanUnsupported::Section(cause))
}

fn plane_of(by: &Surface) -> Result<Plane, BooleanError> {
    match by {
        Surface::Plane(p) => Ok(*p),
        other => Err(unsupported(SectionUnsupported::Surface(SurfaceKind::of(
            other,
        )))),
    }
}

fn same_document(body: &Brep, doc: Document) -> Result<(), BooleanError> {
    if body.resolution() == doc.resolution() {
        Ok(())
    } else {
        Err(BooleanError::Refused(BooleanRefusal::OtherDocument {
            operand: Side::A.operand(),
        }))
    }
}

/// Whether `body` is solids or sheets.
fn kind(body: &Brep) -> Result<Kind, BooleanError> {
    if body.faces().len() == 0 {
        return Err(unsupported(SectionUnsupported::Wire));
    }
    let solid_side = |f: scx_brep::Face<'_>, side: FaceSide| f.shell(side).region().is_solid();
    let (mut solids, mut sheets) = (false, false);
    for f in body.faces() {
        if solid_side(f, FaceSide::Front) || solid_side(f, FaceSide::Back) {
            solids = true;
        } else {
            sheets = true;
        }
    }
    match (solids, sheets) {
        (true, false) => Ok(Kind::Solid),
        (false, true) => Ok(Kind::Sheet),
        (true, true) => Ok(Kind::Mixed),
        (false, false) => Err(unsupported(SectionUnsupported::Wire)),
    }
}

/// A body of nothing, of `doc`, answering for the features `body` left out (PF2821).
fn nothing(body: &Brep, doc: Document) -> Result<Done<NoItems>, BooleanError> {
    let mut draft = Draft::new();
    draft.carry(body);
    let (body, changes) = draft
        .finish(&doc)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Build))?;
    Ok(Done::new(body, changes, Report::empty(0)))
}

/// A solid's section: [`combine`] keeping the faces with `body`'s material on a side, or,
/// where it keeps none, the wire of what stages 1 to 4 found. With [`Beside::All`] (a body
/// of solids and sheets both), the sheets' crossings are written beside the solids' sheet
/// too, and where the plane meets no material the section is the sheet case's.
fn solid(
    body: &Brep,
    tool: &Brep,
    what: Beside,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let never = |_: Membership| false;
    // A piece between cells `m` and `o` is kept when it lies on the block's face (or is a
    // face of the body coincident with it) and the body is on a side of it: the two cells
    // together are in both operands, and no side is in the block alone or in both at once
    // with the other side in the block (a piece of the body's face inside the block).
    let closure = |m: Membership, o: Membership| {
        m.union(o) == Membership::BOTH && !m.intersection(o).contains(1)
    };
    let rule = Rule {
        solid: &never,
        faces: Faces::Where(&closure),
    };
    let (done, (found, ff)) = staged(body, tool, &rule, &Incidences::NONE, cx)?;
    let ops = Operands { a: body, b: tool };
    let doc = *cx.doc;
    if what == Beside::All {
        // A sheet face lying in the plane is part of the meet, but the cell rule cannot tell
        // it from the block's face it lies on: kept apart from the rule, and written into
        // the solids' sheet where it meets that sheet nowhere.
        let lying = lying_sheet_faces(body, &ff)?;
        if done.body.faces().len() == 0 {
            if lying.is_empty() {
                let (out, changes) = wire(ops, &found, &ff, doc)?;
                return Ok(Done::new(out, changes, done.report));
            }
            let kept = keep_faces(body, &lying, doc, done.report)?;
            return wire_beside(ops, &found, &ff, kept, Beside::All, doc);
        }
        if lying.is_empty() {
            return wire_beside(ops, &found, &ff, done, Beside::All, doc);
        }
        let report = done.report.clone();
        let faces = keep_faces(body, &lying, doc, report)?;
        let both = joined_in_plane(done, &faces.body, cx)?;
        return wire_beside(ops, &found, &ff, both, Beside::All, doc);
    }
    if done.body.faces().len() == 0 {
        let (out, changes) = wire(ops, &found, &ff, doc)?;
        return Ok(Done::new(out, changes, done.report));
    }
    let zone = doc.resolution().zone().mm();
    if beside(ops, &done.body, &ff, zone)? {
        return wire_beside(ops, &found, &ff, done, Beside::Touches, doc);
    }
    Ok(done)
}

/// The solids' section `sheet` with the faces of `faces` (a sheet of the body's faces lying
/// in the plane, [`keep_faces`]) joined to it where they meet, as the pin's
/// `create_planar_section_curves` answers both sets of curves, a curve lying whole on one
/// found before it once: [`scx_stitch::stitch`] of the two sheets, which makes a vertex of
/// either within coincidence of the other's one vertex, cuts an edge at a vertex of the
/// other within coincidence of its inside, and joins the two sheets' edges with the same
/// ends within coincidence (each a curve of both, now one edge between a face of each).
/// Both lie in the plane and are faces of one valid body, so they meet nowhere but on
/// their boundaries. Its shells are then its pieces, as [`keep_faces`] makes them. The
/// result's changes name `faces`'s entities as the body's own (operand 0: `faces` keeps the
/// body's ids).
///
/// # Errors
///
/// [`SectionUnsupported::Mixed`] where the stitch cannot answer (a join or cut it does not
/// make yet, or an edge it leaves open beside a partner it did not decide, which would
/// leave two edges along one curve), the budget and the stop flag as the stitch meets them;
/// its own failure is [`BooleanError::Defect`].
// perf: a stitch of the two sheets (index, cut, join) and a reshell replace the vertex-only
// copy: +0.2M instructions (+6%) on a fin sharing a box's corner (3.22M -> 3.42M); the pin
// takes 179.6M there.
fn joined_in_plane(
    sheet: Done<NoItems>,
    faces: &Brep,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    use scx_stitch::{StitchError, Want, stitch};
    let stitched = stitch(&[&sheet.body, faces], Want::Sheets, cx).map_err(|e| match e {
        StitchError::Exhausted { limit } => BooleanError::Exhausted { limit },
        StitchError::Cancelled => BooleanError::Cancelled,
        StitchError::Defect(_) => BooleanError::Defect(BooleanDefect::Build),
        _ => unsupported(SectionUnsupported::Mixed),
    })?;
    if !stitched.report.left.is_empty() {
        return Err(unsupported(SectionUnsupported::Mixed));
    }
    let a = Side::A.operand();
    let changes = sheet
        .changes
        .then(stitched.done.changes, &stitched.done.body, |o| {
            if o == a { o } else { a }
        });
    // The stitch keeps a shell per sheet where they meet only at a vertex; the section's
    // pieces are its faces joined across an edge or at a vertex, as `keep_faces` makes them.
    let mut all: Vec<FaceId> = stitched.done.body.faces().map(scx_brep::Face::id).collect();
    all.sort_unstable();
    let shelled = keep_faces(&stitched.done.body, &all, *cx.doc, sheet.report)?;
    let changes = changes.then(shelled.changes, &shelled.body, |o| o);
    Ok(Done::new(shelled.body, changes, shelled.report))
}

/// The faces of `body` in stage 4's coincident pairs (lying in the plane) that are void on
/// both sides, in id order.
fn lying_sheet_faces(body: &Brep, ff: &FaceFace) -> Result<Vec<FaceId>, BooleanError> {
    let mut out = Vec::new();
    for c in &ff.coincident {
        let f = body
            .face(c.faces[0])
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        let solid = [FaceSide::Front, FaceSide::Back]
            .into_iter()
            .any(|side| f.shell(side).region().is_solid());
        if !solid {
            out.push(f.id());
        }
    }
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

/// Whether stage 4 found a place the plane only touches the body (a tangent curve, an edge
/// lying in the plane, a touch point) that `sheet` holds on none of its edges or vertices
/// within `zone`, judged at the curve's middle or the point.
fn beside(ops: Operands<'_>, sheet: &Brep, ff: &FaceFace, zone: f64) -> Result<bool, BooleanError> {
    let mut at = Vec::new();
    for s in &ff.sections {
        if s.contact == Contact::Tangent {
            at.push(s.curve.point(s.t.mid()));
        }
    }
    for l in &ff.lying {
        let edge = ops
            .of(l.side)
            .edge(l.edge)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        if let EdgeShape::Curve { curve, .. } = edge.shape() {
            at.push(curve.point(l.t.mid()));
        }
    }
    at.extend(ff.touches.iter().map(|t| t.at));
    for p in at {
        if !holds(sheet, p, zone) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A sheet's (or, with `only`, one face's) section: the wire stages 1 to 4 find. Faces
/// lying in the plane (stage 4's coincident pairs: the block's face on the plane reaches
/// past the body's box, so each such face lies wholly in it) are part of the meet
/// themselves: they are kept as they are, a sheet, and the wire is written beside them
/// (PF1304). The pin skips a face whose section fails (`Err(_) => continue`), an in-plane
/// face among them, and keeps only the other faces' curves; here a face in the plane is
/// decided from stage 4's coincidence, and any other face's failure is the operation's
/// typed error.
fn sheet(
    body: &Brep,
    tool: &Brep,
    only: Option<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    let mut budget = cx.budget();
    let ops = Operands { a: body, b: tool };
    let drawn = crate::clearance::drawn_in(ops, *cx.doc, cx.promotes(), &mut budget, cx.stop)?;
    let ops = drawn.ops(ops);
    let mut found = interfere_only(ops, only, &mut budget, cx.stop)?;
    let ff = face_face(ops, &mut found, &mut budget, cx.stop)?;
    let report = Report::empty(budget.used());
    if ff.coincident.is_empty() {
        let (out, changes) = wire(ops, &found, &ff, *cx.doc)?;
        return Ok(Done::new(out, changes, report));
    }
    let mut lying: Vec<FaceId> = ff.coincident.iter().map(|c| c.faces[0]).collect();
    lying.sort_unstable();
    lying.dedup();
    let kept = keep_faces(body, &lying, *cx.doc, report)?;
    wire_beside(ops, &found, &ff, kept, Beside::All, *cx.doc)
}

/// `body` with only the faces `keep`, each void on both sides: the edges and vertices no
/// kept face uses, the wires, the lone vertices and the solid regions go; each connected
/// piece of the kept faces (joined across an edge or at a vertex) is one shell of the
/// outside region. Built in `body.edit()`, so the kept faces, edges and vertices are the
/// body's own.
fn keep_faces(
    body: &Brep,
    keep: &[FaceId],
    doc: Document,
    report: Report<NoItems>,
) -> Result<Done<NoItems>, BooleanError> {
    let kept = |f: FaceId| keep.binary_search(&f).is_ok();
    let mut draft = body.edit();
    let mut used_edges: Vec<EdgeId> = Vec::new();
    for f in body.faces() {
        if kept(f.id()) {
            used_edges.extend(
                f.record()
                    .loops
                    .iter()
                    .flat_map(|l| &l.uses)
                    .map(|u| u.edge),
            );
        } else {
            draft.remove_face(f.id());
        }
    }
    used_edges.sort_unstable();
    used_edges.dedup();
    let mut used_verts: Vec<VertexId> = Vec::new();
    for e in body.edges() {
        if used_edges.binary_search(&e.id()).is_ok() {
            used_verts.extend(e.ends());
        } else {
            draft.remove_edge(e.id());
        }
    }
    used_verts.sort_unstable();
    used_verts.dedup();
    for v in body.vertices() {
        if used_verts.binary_search(&v.id()).is_err() {
            draft.remove_vertex(v.id());
        }
    }
    for s in body.shells() {
        draft.remove_shell(s.id());
    }
    for r in body.regions() {
        if r.id() != RegionId::OUTSIDE {
            draft.remove_region(r.id());
        }
    }
    // Connected pieces: union-find over the kept faces, joined where they share a vertex.
    let mut parent: Vec<usize> = (0..keep.len()).collect();
    let mut owner: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (k, &f) in keep.iter().enumerate() {
        let face = body
            .face(f)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        for u in face.record().loops.iter().flat_map(|l| &l.uses) {
            let edge = body
                .edge(u.edge)
                .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
            for v in edge.ends() {
                if let Some(&j) = owner.get(&v) {
                    let (ri, rj) = (root(&mut parent, k), root(&mut parent, j));
                    if let Some(slot) = parent.get_mut(ri.max(rj)) {
                        *slot = ri.min(rj);
                    }
                } else {
                    owner.insert(v, k);
                }
            }
        }
    }
    let mut shells: BTreeMap<usize, scx_brep::ShellId> = BTreeMap::new();
    for (k, &f) in keep.iter().enumerate() {
        let r = root(&mut parent, k);
        let s = if let Some(&s) = shells.get(&r) {
            s
        } else {
            let s = draft
                .add_shell(ShellRecord::new(RegionId::OUTSIDE))
                .map_err(defect)?;
            shells.insert(r, s);
            s
        };
        draft
            .face_mut(f)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?
            .sides = [s, s];
    }
    let (out, changes) = draft
        .finish(&doc)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Build))?;
    Ok(Done::new(out, changes, report))
}

/// The root of `i` in a union-find over indices; the root of a set is its lowest index.
fn root(parent: &mut [usize], mut i: usize) -> usize {
    while let Some(&p) = parent.get(i) {
        if p == i {
            break;
        }
        i = p;
    }
    i
}

/// The block behind `plane` whose face on it reaches past `body`'s box on every side and
/// whose other faces lie clear of the box, or `None` where the plane misses the box.
pub(crate) fn tool(
    body: &Brep,
    plane: &Plane,
    doc: Document,
) -> Result<Option<Brep>, BooleanError> {
    let Some(bx) = body.bounding_box() else {
        return Ok(None);
    };
    let frame = plane.frame();
    let n: Vec3 = frame.z().as_vec();
    let c = bx.mid();
    let h = bx.max_distance_to_point(c);
    let d = (c - frame.origin()).dot(n);
    let zone = doc.resolution().zone().mm();
    if d.abs() > h + zone {
        return Ok(None);
    }
    // Every point of the box lies within `h` of `c`: within `h` of `o` along the plane and
    // within `|d| + h` of it across. Twice those clear the box by `h` at least.
    let o = c - n * d;
    let reach = 2.0 * h.max(zone);
    let depth = 2.0 * (d.abs() + h).max(zone);
    block(o, frame, reach, depth, doc).map(Some)
}

/// One face of the block: its corners (bits `uvw`, set at the far end of that axis),
/// counter-clockwise about the outward normal, and that normal's axis and sign.
struct Role {
    ring: [u8; 4],
    axis: usize,
    outward: f64,
}

/// The block's faces; the first is the one on the plane (`w` at its far end).
const ROLES: [Role; 6] = [
    Role {
        ring: [0b001, 0b101, 0b111, 0b011],
        axis: 2,
        outward: 1.0,
    },
    Role {
        ring: [0b000, 0b010, 0b110, 0b100],
        axis: 2,
        outward: -1.0,
    },
    Role {
        ring: [0b000, 0b100, 0b101, 0b001],
        axis: 1,
        outward: -1.0,
    },
    Role {
        ring: [0b100, 0b110, 0b111, 0b101],
        axis: 0,
        outward: 1.0,
    },
    Role {
        ring: [0b110, 0b010, 0b011, 0b111],
        axis: 1,
        outward: 1.0,
    },
    Role {
        ring: [0b010, 0b000, 0b001, 0b011],
        axis: 0,
        outward: -1.0,
    },
];

fn defect<E>(_: E) -> BooleanError {
    BooleanError::Defect(BooleanDefect::Draft)
}

/// The block `[-reach, reach]² x [-depth, 0]` in the frame at `o` with `frame`'s axes.
fn block(
    o: Point3,
    frame: &Frame,
    reach: f64,
    depth: f64,
    doc: Document,
) -> Result<Brep, BooleanError> {
    let axes: [Vec3; 3] = [frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec()];
    let lo = [-reach, -reach, -depth];
    let hi = [reach, reach, 0.0];
    let point = |bits: u8| -> Point3 {
        let mut p = o;
        for (k, ((axis, lo), hi)) in axes.iter().zip(lo).zip(hi).enumerate() {
            let t = if bits >> (2 - k) & 1 == 1 { hi } else { lo };
            p += *axis * t;
        }
        p
    };
    let mut draft = Draft::new();
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(defect)?;
    let region = draft.add_region(true).map_err(defect)?;
    let inner = draft.add_shell(ShellRecord::new(region)).map_err(defect)?;
    let mut verts: [Option<VertexId>; 8] = [None; 8];
    let mut lines: Vec<((VertexId, VertexId), EdgeId)> = Vec::new();
    let unit = Extent1d::new(0.0, 1.0).ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
    for role in &ROLES {
        let mut ring = Vec::with_capacity(4);
        for bits in role.ring {
            let cell = verts
                .get_mut(usize::from(bits))
                .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
            let v = if let Some(v) = *cell {
                v
            } else {
                let v = draft
                    .add_vertex(VertexRecord::new(point(bits)))
                    .map_err(defect)?;
                *cell = Some(v);
                v
            };
            ring.push(v);
        }
        let mut uses = Vec::with_capacity(4);
        for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            let (lo_v, hi_v, sense) = if a < b {
                (a, b, Sense::Forward)
            } else {
                (b, a, Sense::Reversed)
            };
            let e = if let Some(&(_, e)) = lines.iter().find(|(k, _)| *k == (lo_v, hi_v)) {
                e
            } else {
                let p = draft
                    .vertex(lo_v)
                    .map(scx_brep::Vertex::point)
                    .ok_or_else(|| defect(()))?;
                let q = draft
                    .vertex(hi_v)
                    .map(scx_brep::Vertex::point)
                    .ok_or_else(|| defect(()))?;
                let line = Line::new(p, q - p).map_err(defect)?;
                let e = draft
                    .add_edge(EdgeGeom::new(
                        EdgeShape::Curve {
                            curve: Curve::Line(line),
                            interval: unit,
                        },
                        [lo_v, hi_v],
                    ))
                    .map_err(defect)?;
                lines.push(((lo_v, hi_v), e));
                e
            };
            uses.push((e, sense));
        }
        let [p0, p1, ..] = role.ring.map(point);
        let normal = *axes.get(role.axis).ok_or_else(|| defect(()))? * role.outward;
        let plane = Frame::new(p0, normal, p1 - p0).ok_or_else(|| defect(()))?;
        let surface = Surface::Plane(Plane::new(plane));
        let loops = draft.exact_loops(&surface, &[uses], &doc).map_err(defect)?;
        draft
            .add_face(FaceRecord::new(surface, [outside, inner], loops))
            .map_err(defect)?;
    }
    draft
        .finish(&doc)
        .map(|(b, _)| b)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Build))
}

impl scx_brep::Located for SectionRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoFace(c0) => c0.loci(),
        }
    }
}
