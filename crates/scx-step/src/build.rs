// Written for solidcorex (docs/research/74-step6-idiom-prep.md §29).
//! The analytic build of one body: the file's entities read into the shared finishing step
//! ([`crate::assemble`]), then the import check.
//!
//! This module reads: each `VERTEX_POINT` is a vertex and each `EDGE_CURVE` an edge, given to
//! the [`Assembler`] the first time a face uses it, so entities the file shares are shared (the
//! two `VERTEX_POINT`s of an edge written at one point, or of one no longer than the allowance, are one vertex, [`Reading::joins`]); each
//! face's surface is made and its bounds turned by `FACE_BOUND.orientation`
//! and any `ORIENTED_FACE`. The assembler does the rest (gaps, pcurves, seams, orientation; its
//! module lists the steps), and the body is checked under `Scope::Import`: a body with findings
//! is given with them.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Document, EdgeId, Entity, FaceSide, FinishCause, ShellId, StructureCause, VertexId,
};
use scx_check::{Finding, Scope};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_p21::Exchange;
use scx_p21::part42::read::Reader;
use scx_stitch::open_edges;
use scx_surface::Surface;

use crate::assemble::{
    Assembled, Assembler, BoundSpec, Corner, EdgeSpec, FaceSpec, ShellSpec, allowance, along,
    feature_reach, reversed, sew_on,
};
use crate::geom::{self, NotMade};
use crate::import::{
    AsSurfaces, BuildError, Built, GeomCause, Import, Note, Recognition, Unbuilt, Waits,
};
use crate::skeleton::{boolean, get, reference, refs, wrong};
use crate::{
    FacePlan, GapKind, ImportedBody, Raise, ReadOptions, ShellPlan, SolidOrSheet, StepError, read,
};

mod curveless;
mod slivers;
mod voids;

use voids::Voids;

type Result<T> = core::result::Result<T, BuildError>;

/// A loop's uses, in order, and the caller's key of each use's edge.
type KeyedUses = (Vec<(EdgeId, Sense)>, Vec<u64>);

fn made(entity: u64, n: NotMade) -> BuildError {
    n.at(entity)
}

/// The file's side of a build: the exchange, its reader, and the assembly it feeds.
struct Reading<'a> {
    ex: &'a Exchange,
    /// The body being built.
    body: &'a ImportedBody,
    /// Each `EDGE_CURVE` of the body with no curve and the faces using it, made at the first
    /// such edge ([`curveless::curveless_faces`]).
    curveless: Option<BTreeMap<u64, Vec<[u64; 2]>>>,
    /// What the build owes for the intersector's own fallbacks, noted on the operation when
    /// the faces are read ([`Reading::curve_from_faces`]).
    owed: Vec<Owed>,
    reader: Reader<'a>,
    asm: Assembler<'a>,
    /// The vertices made one and the edges collapsed ([`Reading::joins`]).
    joins: Joins,
    /// The key of each `POLY_LOOP` side, by its two `CARTESIAN_POINT`s (lower id first):
    /// sides no entity names, so each is keyed past the file's last entity
    /// ([`Reading::poly_loop`]).
    poly_sides: BTreeMap<[u64; 2], u64>,
    /// The key the next new side takes.
    next_side: u64,
}

/// Builds `body` from `ex` in `cx`'s document. The body is built once; the product tree
/// places it. Every step of the build draws on one budget of `cx`'s limit, and its work is
/// noted on `cx.scratch` (row PF1836).
///
/// # Errors
///
/// [`BuildError`]: a kind a later task reads ([`BuildError::Pending`]), an entity or
/// geometry the body cannot be made of, a gap the budget leaves undecided, a shell that
/// cannot be oriented, or records that do not finish; [`BuildError::Cancelled`] where
/// `cx.stop` was set before the build ended.
pub fn build(ex: &Exchange, body: &ImportedBody, cx: &mut Cx<'_>) -> Result<Built> {
    on_one_budget(cx, |cx, work| built(ex, body, cx, work))
}

/// [`build`] on `work`.
fn built(ex: &Exchange, body: &ImportedBody, cx: &mut Cx<'_>, work: &mut Budget) -> Result<Built> {
    if let Some(keep) = exterior_facets(ex, body, *cx.doc) {
        return exterior(ex, body, keep, cx, work);
    }
    let left = without_flat_voids(ex, body, *cx.doc);
    let (body, flat) = left
        .as_ref()
        .map_or((body, &[][..]), |(b, n)| (b, n.as_slice()));
    let (body_out, mut parts) = run(ex, body, cx, None, None, work)?;
    parts.notes.splice(0..0, flat.iter().copied());
    finished(body, body_out, parts, None, cx, work)
}

/// Runs a whole build, every step of it, on one budget of `cx`'s limit (row PF1836): the
/// joins, the recognition, the assembly, the stitch and the check each draw on what the
/// steps before them left, so the limit bounds the build, not each step. The work done is
/// noted on `cx.scratch` ([`scx_brep::op::Scratch::note_charged`]) for a caller that meters
/// its own budget across builds.
///
/// A build that fails once `cx.stop` is set fails as [`BuildError::Cancelled`], whichever
/// step saw the stop and however that step reports it (the import check's own
/// cancellation, a stitch's, a gap's): a caller is told a stop by one error on every path
/// (PF1920).
fn on_one_budget(
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>, &mut Budget) -> Result<Built>,
) -> Result<Built> {
    let mut work = cx.budget();
    let made = f(cx, &mut work);
    cx.scratch.note_charged(work.used());
    match made {
        Err(e) if cx.stop.is_set() || e.kind() == ErrorKind::Cancelled => {
            Err(BuildError::Cancelled)
        }
        made => made,
    }
}

/// The faces of a solid whose doubled triangle voids reach outside it that are kept as a
/// sheet ([`Voids::exterior_facets`]); `None` for any other body.
fn exterior_facets(ex: &Exchange, body: &ImportedBody, doc: Document) -> Option<BTreeSet<u64>> {
    if body.kind != SolidOrSheet::Solid || body.shells.len() < 2 {
        return None;
    }
    Voids::new(ex, body, allowance_of(doc, body)).exterior_facets(body)
}

/// The faces `keep` of `body` ([`exterior_facets`]) as a sheet, each face on edges and
/// vertices of its own: the file does not say how its triangles join, and a side may have
/// more than two uses (the pin's `finish_exterior_facets`).
fn exterior(
    ex: &Exchange,
    body: &ImportedBody,
    mut keep: BTreeSet<u64>,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<Built> {
    let faces = keep.len();
    // Each face once, the first time the body lists it.
    let sheets = exploded(body, |f| keep.remove(&f.entity));
    let join = allowance_of(*cx.doc, body);
    let (out, mut parts) = run(ex, &sheets, cx, Some(join), None, work)?;
    parts.notes.push(Note::ExteriorVoidsKept {
        body: body.entity,
        faces,
    });
    finished(&sheets, out, parts, None, cx, work)
}

/// `body` without its voids that enclose no volume ([`Voids::flat`]), with a note for each;
/// `None` where it has none.
fn without_flat_voids(
    ex: &Exchange,
    body: &ImportedBody,
    doc: Document,
) -> Option<(ImportedBody, Vec<Note>)> {
    if body.kind != SolidOrSheet::Solid || body.shells.len() < 2 {
        return None;
    }
    let flat = Voids::new(ex, body, allowance_of(doc, body)).flat(body);
    if flat.is_empty() {
        return None;
    }
    let notes = flat
        .iter()
        .filter_map(|&k| body.shells.get(k))
        .map(|s| Note::FlatVoidLeftOut { shell: s.entity })
        .collect();
    let shells = body
        .shells
        .iter()
        .enumerate()
        .filter(|(k, _)| !flat.contains(k))
        .map(|(_, s)| s.clone())
        .collect();
    Some((
        ImportedBody {
            shells,
            ..body.clone()
        },
        notes,
    ))
}

/// [`build`], and where the file's own topology leaves the body open, closes it through
/// `scx-stitch` (SP4, [`ReadOptions::closing_gaps`], 74 §68).
///
/// The file is built as [`build`] builds it first: a body that closes is exactly that body,
/// and the stitch is not run. Where that build is refused for loops that do not close or
/// edges that do not pair ([`BuildError::Unfinished`], [`BuildError::NotOrientable`]: where
/// the pin joins the vertices it reads at one point, the cause its joining answers), and for
/// a sheet that has open edges, each face is built as a sheet of its own, on edges and vertices of
/// its own, with the vertices of one face within the body's allowance (the file's stated
/// uncertainty, never below the document's zone) made one. The sheets are then sewn by
/// [`sew_within`] at that allowance: vertices and edges of different faces within it are one,
/// each join certified, and a solid's result is oriented by the certified volume sign. What
/// stays open past the allowance is [`BuildError::Stitch`] for a solid, and stays open (named
/// in [`Built::stitch`]) for a sheet. A sheet whose faces cannot be sewn (a face refused when
/// built alone) is the sheet as the file wrote it, built first (the pin's `surface_part`,
/// noted [`Owed::PinRetry`]).
///
/// # Errors
///
/// As [`build`]; [`BuildError::Stitch`] where the stitch refuses or cannot close a solid. A
/// build that ends with `cx.stop` set is not closed: its result stands.
pub fn build_closing_gaps(ex: &Exchange, body: &ImportedBody, cx: &mut Cx<'_>) -> Result<Built> {
    on_one_budget(cx, |cx, work| {
        let first = built(ex, body, cx, work);
        // A stopped build is not built again (the pin's `read_with`, #25377).
        if cx.stop.is_set() {
            return first;
        }
        match first {
            Err(BuildError::Unfinished(_) | BuildError::NotOrientable { .. }) => {
                close(ex, body, cx, work)
            }
            Ok(mut b) if body.kind == SolidOrSheet::Sheet && !open_edges(&b.body).is_empty() => {
                let mark = cx.scratch.owed_mark();
                match close(ex, body, cx, work) {
                    // The sheet as the file wrote it stands where its faces, each built alone,
                    // cannot be sewn (a face smaller than the allowance it is built alone at):
                    // the pin's `surface_part` reads an open shell's faces as the one sheet the
                    // file has (`read_solid_as_sheets`) where `stitched_part` fails. That second
                    // read after a failed sewing is the pin's own retry (PF2316, RD86), noted
                    // [`Owed::PinRetry`] and recorded on the sheet (the refused sewing's own
                    // notes are dropped with it); here the sheet was already built first, so
                    // nothing is built again.
                    Err(e) if !cx.stop.is_set() && e.kind() != ErrorKind::Cancelled => {
                        drop(cx.scratch.take_owed(mark));
                        cx.scratch.owe(Owed::PinRetry, None);
                        let _warnings = scx_brep::op::settle(&mut b.body, cx.scratch, mark);
                        Ok(b)
                    }
                    closed => closed,
                }
            }
            r => r,
        }
    })
}

/// The body as one sheet per face, sewn at its allowance, on what is left of `work`.
fn close(ex: &Exchange, body: &ImportedBody, cx: &mut Cx<'_>, work: &mut Budget) -> Result<Built> {
    let join = allowance_of(*cx.doc, body);
    let left = without_flat_voids(ex, body, *cx.doc);
    let (body, flat) = left
        .as_ref()
        .map_or((body, &[][..]), |(b, n)| (b, n.as_slice()));
    let sheets = exploded(body, |_| true);
    let (exploded, parts) = run(ex, &sheets, cx, Some(join), None, work)?;
    let (sewn, mut parts, report) = sew_on(&exploded, parts, body.kind, join, cx, work)?;
    parts.notes.splice(0..0, flat.iter().copied());
    finished(body, sewn, parts, Some(report), cx, work)
}

/// `body`'s faces that `keep` takes, each in a shell of its own, as a sheet: the faces do not
/// meet yet, and a shell is connected.
fn exploded(body: &ImportedBody, mut keep: impl FnMut(&FacePlan) -> bool) -> ImportedBody {
    ImportedBody {
        kind: SolidOrSheet::Sheet,
        shells: body
            .shells
            .iter()
            .flat_map(|s| s.faces.iter().map(move |f| (s, f)))
            .filter(|(_, f)| keep(f))
            .map(|(s, f)| ShellPlan {
                entity: s.entity,
                role: s.role,
                closed: s.closed,
                reversed: s.reversed,
                faces: vec![f.clone()],
            })
            .collect(),
        ..body.clone()
    }
}

/// A body whose build was refused with `refused`, built as a sheet of its faces
/// ([`ReadOptions::surfaces_of_refused`], PF1642): the pin's `surface_part` (its step 2,
/// kernel `step_in/parallel.rs`), the outcome its import gives a solid SMLib refuses.
///
/// Where the refusal is of a face or an edge, each face is built alone first, as a sheet of
/// its own at the body's allowance: a face that is refused alone is left out, named in
/// [`AsSurfaces::left_out`] with its own cause. Where it is of the shells or the body
/// ([`BuildError::Unfinished`], [`BuildError::NotOrientable`], [`BuildError::Flat`],
/// [`BuildError::Mass`], [`BuildError::Stitch`]), every face was made before it, and all are
/// kept.
/// The faces that build are then built and sewn as [`close`] does, as a sheet whatever the
/// file says the body is, open edges left open: the body is [`SolidOrSheet::Sheet`], with
/// [`Built::surfaces`] holding `refused` and a [`Note::ImportedAsSurfaces`]. A face the
/// body's shells use more than once is one face of the sheet.
///
/// One path, decided from the refusal: nothing of the solid's build is tried again, and a
/// stop request is not overruled (a stopped build stays refused).
///
/// # Errors
///
/// `refused`, unchanged, where `cx.stop` is set before it starts (and
/// [`BuildError::Cancelled`] where it is set during it), where no face builds alone, or where the
/// faces that do cannot be built together or sewn (the pin keeps the solid refused with the
/// reason it was, never a mesh of its faces).
// perf: under a face's or an edge's refusal every face is built alone and then each kept
// face again with the others (the alone builds decide which faces are in; the sew needs one
// body of them), and a face the solid's build never reached pays its own refusal: up to 55x
// the refused build (rod_doubled_edge, PF1642 slice report). Only refused bodies with the
// option on take it.
pub fn build_as_surfaces(
    ex: &Exchange,
    body: &ImportedBody,
    refused: BuildError,
    cx: &mut Cx<'_>,
) -> Result<Built> {
    if cx.stop.is_set() {
        return Err(refused);
    }
    on_one_budget(cx, |cx, work| as_surfaces(ex, body, refused, cx, work))
}

/// [`build_as_surfaces`] on `work`.
fn as_surfaces(
    ex: &Exchange,
    body: &ImportedBody,
    refused: BuildError,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<Built> {
    let mark = cx.scratch.owed_mark();
    let join = allowance_of(*cx.doc, body);
    let mut seen = BTreeSet::new();
    let mut left_out = Vec::new();
    // A refusal of the shells or the body came after every face was made (gaps and pcurves
    // written): no face is built alone to judge it.
    let faces_made = matches!(
        refused,
        BuildError::Unfinished(_)
            | BuildError::NotOrientable { .. }
            | BuildError::Flat { .. }
            | BuildError::Mass { .. }
            | BuildError::Stitch(_)
    );
    // Each face built alone is judged by the body's size, not its own (row PF2870).
    let outer = if faces_made {
        None
    } else {
        corners(ex, body, join, work, cx.stop)
    };
    for plan in body.shells.iter().flat_map(|s| &s.faces) {
        if !seen.insert(plan.entity) || faces_made {
            continue;
        }
        let mut first = true;
        let alone = exploded(body, |f| {
            f.entity == plan.entity && core::mem::take(&mut first)
        });
        if let Err(why) = run(ex, &alone, cx, Some(join), outer, work) {
            left_out.push(Unbuilt {
                entity: plan.entity,
                why,
            });
        }
    }
    // The face the solid's refusal names is left out too (the pin's first round), built alone
    // or not: the solid was refused on it.
    if let Some(f) = named_face(&refused, body)
        && !left_out.iter().any(|u| u.entity == f)
    {
        left_out.push(Unbuilt {
            entity: f,
            why: refused.clone(),
        });
    }
    let together = |out: &BTreeSet<u64>, cx: &mut Cx<'_>| {
        let mut once = BTreeSet::new();
        let sheets = exploded(body, |f| !out.contains(&f.entity) && once.insert(f.entity));
        let (exploded, parts) = run(ex, &sheets, cx, Some(join), outer, &mut *work)?;
        let (sewn, parts, report) =
            sew_on(&exploded, parts, SolidOrSheet::Sheet, join, cx, &mut *work)?;
        Ok((sheets, sewn, parts, report))
    };
    let Some((retries, (sheets, sewn, mut parts, report))) = left_out_rounds(
        &seen,
        &mut left_out,
        cx,
        |why| named_face(why, body),
        together,
    ) else {
        return Err(refused);
    };
    parts.notes.push(Note::ImportedAsSurfaces {
        body: body.entity,
        left_out: left_out.len(),
    });
    let mut built =
        finished(&sheets, sewn, parts, Some(report), cx, work).map_err(|_| refused.clone())?;
    // The rounds' PinRetry notes are recorded on the sheet (on its first edge that owes
    // nothing). `Built` has no warning list: `AsSurfaces::retries` reports the rounds on the
    // result, also for a sheet with no edge, where `settle` gives the note only as a warning.
    if retries > 0 {
        let _warnings = scx_brep::op::settle(&mut built.body, cx.scratch, mark);
    }
    built.surfaces = Some(AsSurfaces {
        refused,
        left_out,
        retries,
    });
    Ok(built)
}

/// Most builds of a refused body's kept faces together, each after the first leaving out the
/// face the build before named: the pin's `MAX_LEFT_OUT_ROUNDS` (kernel
/// `step_in/parallel.rs`), ported with it.
const MAX_LEFT_OUT_ROUNDS: usize = 8;

/// The pin's left-out rounds of `surface_part` (its step 1, kernel `step_in/parallel.rs`):
/// `together` builds the body's faces not in `left_out`; where it is refused naming one of
/// them (`named`: [`named_face`]), that face is left out too, with the refusal, and the rest built
/// again, at most [`MAX_LEFT_OUT_ROUNDS`] builds in all. Gives the number of builds after the
/// first and the build that was made; `None` where a refusal names no face still in, every face of `faces` is left out,
/// the rounds run out, or `cx.stop` is set.
///
/// Each build after the first is the pin's own retry (RD66, removal PF1650): it is noted
/// [`Owed::PinRetry`] on the operation.
fn left_out_rounds<T>(
    faces: &BTreeSet<u64>,
    left_out: &mut Vec<Unbuilt>,
    cx: &mut Cx<'_>,
    named: impl Fn(&BuildError) -> Option<u64>,
    mut together: impl FnMut(&BTreeSet<u64>, &mut Cx<'_>) -> Result<T>,
) -> Option<(usize, T)> {
    for round in 0..MAX_LEFT_OUT_ROUNDS {
        let out: BTreeSet<u64> = left_out.iter().map(|u| u.entity).collect();
        if cx.stop.is_set() || faces.iter().all(|f| out.contains(f)) {
            return None;
        }
        if round > 0 {
            // The pin's retry: the faces built again without the one the last refusal named.
            cx.scratch.owe(Owed::PinRetry, None);
        }
        match together(&out, cx) {
            Ok(t) => return Some((round, t)),
            Err(why) => {
                let f = named(&why).filter(|f| !out.contains(f))?;
                left_out.push(Unbuilt { entity: f, why });
            }
        }
    }
    None
}

/// The face of `body` a refusal names (the pin's `named_face`, which reads "face #n" from
/// the message): the face of a [`BuildError::Pcurve`] or [`BuildError::PastPatch`], or the
/// face, or the first face on the surface, a [`BuildError::Pending`] or
/// [`BuildError::Geometry`] names. An edge's or a vertex's refusal names no face.
fn named_face(why: &BuildError, body: &ImportedBody) -> Option<u64> {
    let e = match *why {
        BuildError::Pending { entity, .. } | BuildError::Geometry { entity, .. } => entity,
        BuildError::Pcurve { face, .. } | BuildError::PastPatch { face, .. } => face,
        _ => return None,
    };
    body.shells
        .iter()
        .flat_map(|s| &s.faces)
        .find(|f| f.entity == e || f.surface == e)
        .map(|f| f.entity)
}

/// The built body of `parts`, after the import check, run on what is left of `work`.
fn finished(
    body: &ImportedBody,
    body_out: Brep,
    mut parts: Assembled,
    stitch: Option<scx_stitch::StitchReport>,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<Built> {
    let body_out = joined_touching(body_out, &mut parts, cx, work)?;
    linked(&body_out, &parts)?;
    let findings = cx
        .metered(work, |cx| {
            scx_check::check_proved(&body_out, &parts.proofs, cx, Scope::Import)
        })
        .map_err(BuildError::Check)?;
    let _ = work.charge(findings.spent.work);
    // A gap kept within the file's stated uncertainty though past the body's size (row
    // PF2029) holds while the body's edges stay apart at the accuracies it gives them. Where
    // two edges (or an edge and a chain of two, PF2767) or vertices then lie within
    // coincidence, the body has no extent the file can
    // state, and it is refused as a gap past it is (row PF2063), never built with the finding.
    if let Some(past) = parts.kept_past.take()
        && findings.list.iter().any(|f| {
            matches!(
                f,
                Finding::EdgesWithinCoincidence { .. }
                    | Finding::EdgeAlongChain { .. }
                    | Finding::VerticesWithinCoincidence { .. }
            )
        })
    {
        return Err(past);
    }
    parts.raised.sort_by_key(|r| r.entity);
    Ok(Built {
        entity: body.entity,
        name: body.name.clone(),
        kind: body.kind,
        body: body_out,
        recognized: parts.recognized,
        raised: parts.raised,
        notes: parts.notes,
        findings,
        faces: parts.faces,
        edges: parts.edges,
        vertices: parts.vertices,
        stitch,
        surfaces: None,
    })
}

/// `body` with its copies of one line where it touches itself joined into one edge of four
/// fins ([`scx_stitch::join_touching`], all or nothing), the import's form of a self-touch
/// a file wrote with an `EDGE_CURVE` for each side (row PF2257; the pin glues them in every
/// Boolean, `glue_self_touching_edges`). The join is made once, where the body is built, as
/// `scx_import_sc` makes it where a record is opened, so the body given is finished. Each
/// file entity of an absorbed edge or vertex is listed against the one kept, and each joined
/// pair is noted ([`Note::CopiesJoined`]).
fn joined_touching(
    body: Brep,
    parts: &mut Assembled,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<Brep> {
    // perf: every built body pays join_touching's vertex sweep (about 2,000 instructions a
    // vertex, as on opening a record); bodies with nothing to join stop there, untouched.
    let touching = cx
        .metered(work, |cx| scx_stitch::join_touching(&body, cx))
        .map_err(BuildError::Stitch)?;
    let Some(t) = touching else {
        return Ok(body);
    };
    let edge_into: BTreeMap<EdgeId, EdgeId> = t
        .done
        .changes
        .edges
        .merged
        .iter()
        .flat_map(|m| m.absorbed.iter().map(move |&a| (a, m.survivor)))
        .collect();
    let vertex_into: BTreeMap<VertexId, VertexId> = t
        .done
        .changes
        .vertices
        .merged
        .iter()
        .flat_map(|m| m.absorbed.iter().map(move |&a| (a, m.survivor)))
        .collect();
    let entity_of = |id: EdgeId| parts.edges.iter().find(|e| e.1 == id).map(|e| e.0);
    for &(kept, copy) in &t.joined {
        if let (Some(kept), Some(copy)) = (entity_of(kept), entity_of(copy)) {
            parts.notes.push(Note::CopiesJoined {
                edges: [kept, copy],
            });
        }
    }
    for e in &mut parts.edges {
        e.1 = edge_into.get(&e.1).copied().unwrap_or(e.1);
    }
    for v in &mut parts.vertices {
        v.1 = vertex_into.get(&v.1).copied().unwrap_or(v.1);
    }
    // A join that moved past a copy's reach raised it: each file entity of the one kept.
    for r in &t.done.report.raised {
        let entities: Vec<u64> = match r.entity {
            Entity::Edge(id) => parts
                .edges
                .iter()
                .filter(|e| e.1 == id)
                .map(|e| e.0)
                .collect(),
            Entity::Vertex(id) => parts
                .vertices
                .iter()
                .filter(|v| v.1 == id)
                .map(|v| v.0)
                .collect(),
            _ => Vec::new(),
        };
        parts
            .raised
            .extend(entities.into_iter().map(|entity| Raise {
                entity,
                gap: GapKind::CopyToCopy,
                before: r.before.length().mm(),
                after: r.after.length().mm(),
            }));
    }
    Ok(t.done.body)
}

/// Refuses a shell the source wrote in pieces (row PF2514, [`Assembled::pieces`]) whose
/// pieces the join of their copies left apart, as the finish refuses a shell in pieces
/// ([`StructureCause::ShellNotConnected`], naming the least of their shells): linked, the
/// pieces' faces lie in one shell outside and a shell each inside, one more shell than
/// pieces; apart, two each.
fn linked(body: &Brep, parts: &Assembled) -> Result<()> {
    for (_, faces) in &parts.pieces {
        let shells: BTreeSet<ShellId> = faces
            .iter()
            .filter_map(|&f| body.face(f))
            .flat_map(|f| FaceSide::BOTH.map(|side| f.record().side(side)))
            .collect();
        if shells.len() != faces.len() + 1
            && let Some(&shell) = shells.first()
        {
            return Err(BuildError::Unfinished(FinishCause::Structure(
                StructureCause::ShellNotConnected { shell },
            )));
        }
    }
    Ok(())
}

/// The box of the vertices of `body` that lie on the curve of an edge they bound, within
/// `join` (row PF2870): the body's size as its faces built alone are judged by
/// ([`Assembler::within_body`]). A vertex lies at an end of each edge it is on, so the box is
/// within that of the body's edges (to `join`); a vertex written off its curves (a mistyped
/// point) is left out and never makes the body larger than its edges. A curve the file leaves
/// unset, or one not read here, places no vertex; a foot not found leaves its vertex out. The
/// feet are charged to `budget`. `None` where no vertex is placed.
fn corners(
    ex: &Exchange,
    body: &ImportedBody,
    join: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Extent3d> {
    let mut reader = Reader::new(ex, body.context.units);
    let at = |reader: &mut Reader<'_>, v: u64| -> Option<Point3> {
        let p = ex.get(v)?.record("VERTEX_POINT")?.get(1)?.as_ref_id()?;
        let q = reader.point(p).ok()?;
        Some(Point3::new(q[0], q[1], q[2]))
    };
    let curve = |reader: &mut Reader<'_>, edge: u64| -> Option<Curve> {
        let g = ex.get(edge)?.record("EDGE_CURVE")?.get(3)?.as_ref_id()?;
        let read = reader.curve(g).ok()?;
        geom::edge_curve(&read).ok().map(|(c, _)| c)
    };
    let mut placed = BTreeSet::new();
    let mut out: Option<Extent3d> = None;
    for (edge, ends, _) in body_edges(ex, body) {
        if ends.iter().all(|v| placed.contains(v)) {
            continue;
        }
        let Some(c) = curve(&mut reader, edge) else {
            continue;
        };
        for v in ends {
            if placed.contains(&v) {
                continue;
            }
            let Some(p) = at(&mut reader, v) else {
                continue;
            };
            let on = c
                .invert_within(p, None, budget, stop)
                .is_ok_and(|i| (c.point(i.foot().at) - p).length() <= join);
            if let (true, Some(b)) = (on, Extent3d::from_point(p)) {
                placed.insert(v);
                out = Some(out.map_or(b, |o| o.union(b)));
            }
        }
    }
    out
}

/// The body's allowance as [`Assembler::allowance`].
fn allowance_of(doc: Document, body: &ImportedBody) -> f64 {
    allowance(doc, body.context.uncertainty)
}

/// Everything of the build but the check: the finished body and what it says. With `join`,
/// every face is made on edges and vertices of its own, its vertices within `join` of each
/// other one vertex (a sheet per face, for [`close`]). With `outer`, `body` is some faces of
/// a body whose vertices span `outer` ([`Assembler::within_body`]). The joins, the
/// recognition and the assembly all draw on `work`.
fn run(
    ex: &Exchange,
    body: &ImportedBody,
    cx: &mut Cx<'_>,
    join: Option<f64>,
    outer: Option<Extent3d>,
    work: &mut Budget,
) -> Result<(Brep, Assembled)> {
    let shells = body
        .shells
        .iter()
        .map(|s| ShellSpec {
            entity: s.entity,
            role: s.role,
            reversed: s.reversed,
        })
        .collect();
    let mut b = Reading {
        ex,
        body,
        curveless: None,
        owed: Vec::new(),
        reader: Reader::new(ex, body.context.units),
        asm: {
            let asm = Assembler::new(
                cx.doc,
                body.kind,
                body.context.uncertainty,
                body.proved_to,
                shells,
                join,
            );
            match outer {
                Some(o) => asm.within_body(o),
                None => asm,
            }
        },
        joins: Joins::default(),
        poly_sides: BTreeMap::new(),
        next_side: past_last_entity(ex),
    };
    b.joins(body, cx.doc.resolution().zone().mm(), work, cx.stop);
    // A surface may be stated as a quadric within the body's allowance (SP2b), lowered as the
    // gaps' reach is where an edge is shorter than twice it (PF2387's feature reach): a quadric
    // further off its spline than that would stand an edge off its face by more than the edge
    // is long, and the edge would be taken for no edge (PF2030).
    let zone = cx.doc.resolution().zone().mm();
    let within = feature_reach(b.asm.allowance(), b.shortest_edge(body), zone);
    let accuracy = Accuracy::new(Length::from_mm(within)).ok_or(BuildError::Pending {
        entity: body.entity,
        waits: Waits::OtherSurface,
    })?;
    for (k, shell) in body.shells.iter().enumerate() {
        let kept: Vec<_> = shell
            .faces
            .iter()
            .filter(|p| !b.joins.dropped.contains(&p.entity))
            .collect();
        for plan in kept {
            let mut rec = geom::Recognize {
                accuracy,
                budget: &mut *work,
                stop: cx.stop,
            };
            let f = b.face(plan, k, &mut rec)?;
            b.asm.add_face(f);
        }
    }
    for owed in b.owed.drain(..) {
        cx.scratch.owe(owed, None);
    }
    let finished = b.asm.finish_on(cx, work);
    // A step that saw the stop may have decided short of its answer (a join left unmade, a
    // sign not refined), so a stopped build has no body, whatever the finish gave (the pin's
    // `read_at`, #25377).
    if cx.stop.is_set() {
        return Err(BuildError::Cancelled);
    }
    finished
}

/// One body of `ex` built as [`import`] builds it, under `opts`: [`build_closing_gaps`] when
/// [`ReadOptions::close_gaps`] is set, else [`build`]; on a refusal,
/// [`build_as_surfaces`] when [`ReadOptions::surfaces_of_refused`] is set; and the import-time
/// heal when [`ReadOptions::heal`] is set.
///
/// This is the per-body step of `import`, for callers that run each body on their own thread
/// and [`Cx`] (to report progress and stop between bodies). `body` comes from
/// [`read`](crate::read)'s [`bodies`](crate::Imported::bodies); the report's
/// [`raised`](crate::ImportReport::raised) is the caller's to collect from
/// [`Built::raised`], as `import` does. Stopping is the caller's: a build that sees
/// `cx.stop` returns [`BuildError::Cancelled`].
///
/// # Errors
///
/// [`BuildError`] where the body cannot be built (and, with `surfaces_of_refused`, cannot be
/// built as surfaces either).
pub fn build_body(
    ex: &Exchange,
    body: &ImportedBody,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> Result<Built> {
    let made = if opts.close_gaps {
        build_closing_gaps(ex, body, cx)
    } else {
        build(ex, body, cx)
    };
    let made = match made {
        Err(refused) if opts.surfaces_of_refused => build_as_surfaces(ex, body, refused, cx),
        made => made,
    };
    made.map(|b| {
        if opts.heal {
            crate::heal::healed(b, cx)
        } else {
            b
        }
    })
}

/// Reads `ex` and builds each body it lists, once. A body that cannot be built is
/// [`Unbuilt`] with its cause, and the rest are built, until `cx.stop` is set: every body
/// after that is [`BuildError::Cancelled`] without being started. The report's
/// [`raised`](crate::ImportReport::raised) holds every built body's raises in entity order.
///
/// # Errors
///
/// [`StepError`] where the read refuses the file.
pub fn import(
    ex: &Exchange,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> core::result::Result<Import, StepError> {
    let mut read = read(ex, opts)?;
    let mut built = Vec::new();
    let mut unbuilt = Vec::new();
    for body in &read.bodies {
        // Once the stop is set no further body is built: each is cancelled.
        if cx.stop.is_set() {
            unbuilt.push(Unbuilt {
                entity: body.entity,
                why: BuildError::Cancelled,
            });
            continue;
        }
        let made = build_body(ex, body, opts, cx);
        match made {
            Ok(b) => {
                read.report.raised.extend(b.raised.iter().copied());
                built.push(b);
            }
            Err(why) => unbuilt.push(Unbuilt {
                entity: body.entity,
                why,
            }),
        }
    }
    read.report.raised.sort_by_key(|r| r.entity);
    Ok(Import {
        read,
        built,
        unbuilt,
    })
}

/// The first id past every entity of `ex` (one past the largest; `u64::MAX` where the largest
/// is that).
fn past_last_entity(ex: &Exchange) -> u64 {
    ex.sections
        .iter()
        .filter_map(|s| s.instances().last().map(|(id, _)| *id))
        .max()
        .map_or(1, |id| id.saturating_add(1))
}

/// The `EDGE_CURVE`s of `body`, each once, in the order its faces list them, with their two
/// `VERTEX_POINT`s and `same_sense`. A reference the walk cannot follow is skipped; the build
/// reads it and refuses it.
fn body_edges(ex: &Exchange, body: &ImportedBody) -> Vec<(u64, [u64; 2], bool)> {
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    let list = |p: &[scx_p21::Param], i: usize| {
        p.get(i)
            .and_then(scx_p21::Param::as_list)
            .into_iter()
            .flatten()
            .filter_map(scx_p21::Param::as_ref_id)
            .collect::<Vec<_>>()
    };
    for plan in body.shells.iter().flat_map(|s| &s.faces) {
        let Some(fp) = ex.get(plan.entity).and_then(|f| {
            f.record("ADVANCED_FACE")
                .or_else(|| f.record("FACE_SURFACE"))
        }) else {
            continue;
        };
        for bid in list(fp, 1) {
            let lp = ex.get(bid).and_then(|be| {
                let bp = be
                    .record("FACE_OUTER_BOUND")
                    .or_else(|| be.record("FACE_BOUND"))?;
                ex.get(bp.get(1)?.as_ref_id()?)?.record("EDGE_LOOP")
            });
            let Some(lp) = lp else { continue };
            for oid in list(lp, 1) {
                let edge = ex.get(oid).and_then(|oe| {
                    let op = oe
                        .record("ORIENTED_EDGE")
                        .or_else(|| oe.record("SEAM_EDGE"))?;
                    let ec = op.get(3)?.as_ref_id()?;
                    let p = ex.get(ec)?.record("EDGE_CURVE")?;
                    let ends = [p.get(1)?.as_ref_id()?, p.get(2)?.as_ref_id()?];
                    Some((ec, ends, p.get(4)?.as_bool()?))
                });
                if let Some(e) = edge
                    && seen.insert(e.0)
                {
                    out.push(e);
                }
            }
        }
    }
    out
}

/// Vertices of the file made one, and edges dropped, before any edge is made
/// ([`Reading::joins`]).
#[derive(Default)]
struct Joins {
    /// Each joined `VERTEX_POINT` and the key of its vertex (the lowest of its set).
    root: BTreeMap<u64, u64>,
    /// The `EDGE_CURVE`s collapsed to their one vertex, which no loop uses.
    collapsed: BTreeSet<u64>,
    /// The faces left out as slivers ([`Reading::slivers`]).
    dropped: BTreeSet<u64>,
    /// Each `EDGE_CURVE` of a sliver made one with its pair's other: that edge, and whether
    /// it runs against it ([`Reading::slivers`]).
    merged: BTreeMap<u64, (u64, bool)>,
    /// The closed `EDGE_CURVE`s at the ends of walls left out ([`Reading::hairpins`]): left
    /// out of every loop, except an outer bound of nothing else, which stays whole.
    cut: BTreeSet<u64>,
    /// What was joined, in the body's order.
    notes: Vec<Note>,
}

impl Joins {
    fn find(&self, k: u64) -> u64 {
        self.root.get(&k).copied().unwrap_or(k)
    }

    /// The `EDGE_CURVE` that `e` is made one with ([`Self::merged`]), followed through each
    /// pair it was made one with in turn (a sliver's edge kept, then made one with another's
    /// as the next sliver goes), and whether it runs against it; `e` itself where it was not.
    fn edge(&self, mut e: u64) -> (u64, bool) {
        let mut against = false;
        // Each step makes a pair's edge one with another, so no chain is longer than the map.
        for _ in 0..=self.merged.len() {
            let Some(&(kept, a)) = self.merged.get(&e) else {
                break;
            };
            e = kept;
            against ^= a;
        }
        (e, against)
    }

    /// Makes `a` and `z` one vertex; false where they already are.
    fn join(&mut self, a: u64, z: u64) -> bool {
        let (ra, rz) = (self.find(a), self.find(z));
        if ra == rz {
            return false;
        }
        let (keep, drop) = (ra.min(rz), ra.max(rz));
        for r in self.root.values_mut().filter(|r| **r == drop) {
            *r = keep;
        }
        self.root.insert(drop, keep);
        true
    }
}

impl Reading<'_> {
    /// The vertices of `body` made one before any edge is made, decided over the whole body so
    /// that the order in which faces use them does not matter, each join noted:
    ///
    /// - An `EDGE_CURVE` whose two `VERTEX_POINT`s are written at one point (their coordinates
    ///   equal) is closed on one vertex (the pin's `Builder::edge` with `at_one_point` and
    ///   `meet`, solidcraft#18784, PF1122): a full circle or a closed spline so written is the
    ///   whole curve, as when the file writes that vertex once ([`Note::EndsJoined`]).
    /// - An `EDGE_CURVE` whose certified length is no more than the document's `zone` is no
    ///   edge at its resolution (the body check refuses an edge no longer than its accuracy):
    ///   its two vertices are made one and no loop uses it ([`Note::EdgeCollapsed`], PF1121,
    ///   12-05 ruling). The pin keeps such an edge at the file's tolerance and its healer
    ///   takes it out. An edge longer than the zone stays, however far under the file's
    ///   stated uncertainty (a round thinner than it is still that round). A loop of nothing
    ///   else is refused ([`Reading::face`]).
    ///
    /// Nothing else is joined: two vertices at one point that no edge closes on stay two (R3).
    /// An edge whose length the budget leaves unsettled, or whose curve or feet cannot be
    /// read here, is left to the build.
    fn joins(&mut self, body: &ImportedBody, zone: f64, budget: &mut Budget, stop: &Stop) {
        for (edge, [a, z], same) in body_edges(self.ex, body) {
            if a == z {
                continue;
            }
            let (Some(pa), Some(pz)) = (self.vertex_at(a), self.vertex_at(z)) else {
                continue;
            };
            if pa == pz {
                if self.joins.join(a, z) {
                    self.joins.notes.push(Note::EndsJoined {
                        edge,
                        vertices: [a, z],
                    });
                }
            } else if (pa - pz).length() <= zone
                && self.short(edge, [pa, pz], same, zone, budget, stop) == Some(true)
            {
                self.joins.join(a, z);
                self.joins.collapsed.insert(edge);
                self.joins.notes.push(Note::EdgeCollapsed {
                    edge,
                    vertices: [a, z],
                });
            }
        }
        self.slivers(body, zone, budget, stop);
        let allowance = self.asm.allowance();
        self.lenses(body, allowance, zone, budget, stop);
        self.hairpins(body, allowance, budget, stop);
        for n in self.joins.notes.clone() {
            self.asm.note(n);
        }
    }

    /// The shortest distance between the two vertices of an `EDGE_CURVE` of `body` that are
    /// not made one ([`Self::joins`]), as written: the pin's `shortest_edge`, read before any
    /// face is made. Infinite with none.
    fn shortest_edge(&self, body: &ImportedBody) -> f64 {
        body_edges(self.ex, body)
            .into_iter()
            .filter(|(_, [a, z], _)| self.joins.find(*a) != self.joins.find(*z))
            .filter_map(|(_, [a, z], _)| Some((self.vertex_at(a)? - self.vertex_at(z)?).length()))
            .filter(|&d| d > 0.0)
            .fold(f64::INFINITY, f64::min)
    }

    /// Where `VERTEX_POINT` `v` is written; `None` where it cannot be read here.
    fn vertex_at(&self, v: u64) -> Option<Point3> {
        let at = self
            .ex
            .get(v)?
            .record("VERTEX_POINT")?
            .get(1)?
            .as_ref_id()?;
        let q = self.reader.point(at).ok()?;
        Some(Point3::new(q[0], q[1], q[2]))
    }

    /// Whether the open `EDGE_CURVE` `edge` from `ends[0]` to `ends[1]` (its vertices' points)
    /// is certified no longer than `zone`: its curve between the vertices' feet, run the way
    /// `same` says (forward round a period).
    fn short(
        &mut self,
        edge: u64,
        ends: [Point3; 2],
        same: bool,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<bool> {
        let p = self.ex.get(edge)?.record("EDGE_CURVE")?;
        let g = p.get(3)?.as_ref_id()?;
        let read = self.reader.curve(g).ok()?;
        let (curve, _) = geom::edge_curve(&read).ok()?;
        let [s, t] = if same { ends } else { [ends[1], ends[0]] };
        Assembler::length_at_most(&curve, [s, t], zone, g, budget, stop)
    }

    fn vertex(&mut self, id: u64) -> Result<Corner> {
        // A vertex made one with another ([`Reading::joins`]) is that one, under its key.
        let id = self.joins.find(id);
        if let Some(v) = self.asm.vertex_of(id) {
            return Ok(v);
        }
        let e = get(self.ex, id)?;
        let p = e
            .record("VERTEX_POINT")
            .ok_or_else(|| wrong(e, id, "VERTEX_POINT"))?;
        let at = reference(id, p, 1)?;
        let q = self.reader.point(at).map_err(|x| x.within(id))?;
        self.asm.add_vertex(id, Point3::new(q[0], q[1], q[2]))
    }

    /// The edge of an `EDGE_CURVE`, and whether it runs the entity's way.
    fn edge(&mut self, id: u64, rec: &mut geom::Recognize<'_>) -> Result<(EdgeId, Sense)> {
        if let Some(e) = self.asm.edge_of(id) {
            return Ok(e);
        }
        let e = get(self.ex, id)?;
        let p = e
            .record("EDGE_CURVE")
            .ok_or_else(|| wrong(e, id, "EDGE_CURVE"))?;
        let (v1, v2) = (reference(id, p, 1)?, reference(id, p, 2)?);
        let (start, end) = (self.vertex(v1)?, self.vertex(v2)?);
        let ends = [start.point(), end.point()];
        let closed = start.id() == end.id();
        let (g, curve, same) = if matches!(p.get(3), Some(scx_p21::Param::Unset)) {
            // Some exporters leave an edge between two faces without its curve (`$`): it is
            // where the two faces' surfaces meet (PF1852). Its `same_sense` is the found
            // curve's way from the start to the end.
            if closed {
                return Err(BuildError::Curveless {
                    edge: id,
                    cause: crate::import::Curveless::ClosesOnOneVertex,
                });
            }
            let (curve, same) = self.curve_from_faces(id, ends, rec)?;
            (id, curve, same)
        } else {
            let g = reference(id, p, 3)?;
            let same = boolean(id, p, 4)?;
            let curve = self.written_curve(id, g, ends, same, closed, rec)?;
            (g, curve, same)
        };
        self.asm.add_edge(
            EdgeSpec {
                entity: id,
                curve_entity: g,
                curve,
                start,
                end,
                same_sense: same,
            },
            rec.budget,
            rec.stop,
        )
    }

    /// The curve `g` the file gives `EDGE_CURVE` `id`, which runs between `ends` its
    /// `same_sense` way (`closed`: from one vertex round to it), as the edge is built on it.
    fn written_curve(
        &mut self,
        id: u64,
        g: u64,
        ends: [Point3; 2],
        same: bool,
        closed: bool,
        rec: &mut geom::Recognize<'_>,
    ) -> Result<Curve> {
        let read = self.reader.curve(g).map_err(|x| x.within(id))?;
        // A two-point degree-1 B-spline is its line (PF1802); an edge is bounded by its
        // vertices, so the line's parameter need not be the file's.
        let (curve, _) = geom::edge_curve(&read).map_err(|n| made(g, n))?;
        // A rational spline that is exactly a circle is that circle's arc (PF1123).
        Ok(
            geom::circle::circle_edge(&curve, ends, same, closed, rec.budget, rec.stop)
                .unwrap_or(curve),
        )
    }

    /// The vertex at `CARTESIAN_POINT` `id` (a `POLY_LOOP`'s corner), one per point, keyed by
    /// the point's id (the pin's `Builder::point_vertex`).
    fn point_vertex(&mut self, id: u64) -> Result<Corner> {
        if let Some(v) = self.asm.vertex_of(id) {
            return Ok(v);
        }
        let q = self.reader.point(id)?;
        self.asm.add_vertex(id, Point3::new(q[0], q[1], q[2]))
    }

    /// A `POLY_LOOP` (ISO 10303-42: a closed polygon of points, `params` its record) as edge
    /// uses: a line from each point to the next and from the last back to the first, a point
    /// written twice in a row once, and a last point that is the first left out (the pin's
    /// `Builder::poly_loop`). Each point is a vertex and each side an edge, shared with every
    /// other loop that has the same two points, as the faces of a `FACETED_BREP` share them;
    /// a side runs from its point of the lower id. With the uses, each use's key.
    ///
    /// # Errors
    ///
    /// [`BuildError::Degenerate`] naming the loop for one of fewer than three points or with a
    /// side no longer than the body's allowance (the pin refuses both); the point reads'.
    fn poly_loop(
        &mut self,
        lid: u64,
        params: &[scx_p21::Param],
        rec: &mut geom::Recognize<'_>,
    ) -> Result<KeyedUses> {
        let mut pts = refs(lid, params, 1)?;
        pts.dedup();
        if pts.len() > 1 && pts.first() == pts.last() {
            pts.pop();
        }
        if pts.len() < 3 {
            return Err(BuildError::Degenerate { edge: lid });
        }
        let mut uses = Vec::with_capacity(pts.len());
        let mut keys = Vec::with_capacity(pts.len());
        for (k, &a) in pts.iter().enumerate() {
            let b = pts.get((k + 1) % pts.len()).copied().unwrap_or(a);
            let pair = [a.min(b), a.max(b)];
            let key = if let Some(&key) = self.poly_sides.get(&pair) {
                key
            } else {
                let key = self.next_side;
                // Keys past `u64::MAX` are none: no key is given twice.
                self.next_side =
                    key.checked_add(1)
                        .ok_or(BuildError::TableFull(scx_brep::TableFull {
                            kind: scx_brep::EntityKind::Edge,
                        }))?;
                self.poly_sides.insert(pair, key);
                key
            };
            let (edge, way) = if let Some(e) = self.asm.edge_of(key) {
                e
            } else {
                let (start, end) = (self.point_vertex(pair[0])?, self.point_vertex(pair[1])?);
                if (end.point() - start.point()).length() <= self.asm.allowance() {
                    return Err(BuildError::Degenerate { edge: lid });
                }
                let line = Line::through(start.point(), end.point()).map_err(|e| {
                    BuildError::Geometry {
                        entity: lid,
                        cause: GeomCause::Curve(e),
                    }
                })?;
                self.asm.add_edge(
                    EdgeSpec {
                        entity: key,
                        curve_entity: lid,
                        curve: Curve::Line(line),
                        start,
                        end,
                        same_sense: true,
                    },
                    rec.budget,
                    rec.stop,
                )?
            };
            uses.push((edge, along((a < b) == (way == Sense::Forward))));
            keys.push(key);
        }
        Ok((uses, keys))
    }

    /// The part of the spindle torus `read` that a face bounded by `loops` and `points` is
    /// on: the first of its boundary's points (each edge's middle, then its ends) that tells
    /// the parts apart; the last refusal (the surface's own, made alone) where none does.
    fn spindle(
        &self,
        read: &scx_p21::part42::geom::Surface,
        loops: &[BoundSpec],
        points: &[VertexId],
        mut refused: NotMade,
    ) -> core::result::Result<Surface, NotMade> {
        let sides = loops
            .iter()
            .flat_map(|l| l.uses.iter())
            .flat_map(|&(e, _)| self.asm.edge_points(e))
            .chain(points.iter().filter_map(|&v| self.asm.vertex_point(v)));
        for side in sides {
            match geom::spindle_at(read, side) {
                Some(Ok(s)) => return Ok(s),
                Some(Err(n)) => refused = n,
                None => break,
            }
        }
        Err(refused)
    }

    /// A face's surface and bounds, in the file's senses about the face's normal (turned
    /// where an `ORIENTED_FACE` reverses it).
    fn face(
        &mut self,
        plan: &FacePlan,
        shell: usize,
        rec: &mut geom::Recognize<'_>,
    ) -> Result<FaceSpec> {
        let (id, surface) = (plan.entity, plan.surface);
        let e = get(self.ex, id)?;
        let p = e
            .record("ADVANCED_FACE")
            .or_else(|| e.record("FACE_SURFACE"))
            .ok_or_else(|| wrong(e, id, "a face with a surface"))?;
        let bounds = refs(id, p, 1)?;
        let trimmed = self.reader.surface(surface).map_err(|x| x.within(id))?;
        // A face on a trimmed surface is on its basis, its normal turned by the senses.
        let (read, turned) = geom::untrimmed(&trimmed);
        let mut loops = Vec::with_capacity(bounds.len());
        let mut points = Vec::new();
        // Whether the face marks an outer bound: where it marks none, its first bound is
        // taken as the outer one (the pin's `outer.unwrap_or(0)`, [`Reading::hairpins`]).
        let marked = bounds.iter().any(|&b| {
            self.ex
                .get(b)
                .is_some_and(|be| be.record("FACE_OUTER_BOUND").is_some())
        });
        for (k, bid) in bounds.into_iter().enumerate() {
            let be = get(self.ex, bid)?;
            let (bp, outer) = if let Some(bp) = be.record("FACE_OUTER_BOUND") {
                (bp, true)
            } else if let Some(bp) = be.record("FACE_BOUND") {
                (bp, false)
            } else {
                return Err(wrong(be, bid, "a face bound").within(id).into());
            };
            let lid = reference(bid, bp, 1)?;
            let orientation = boolean(bid, bp, 2)?;
            let le = get(self.ex, lid)?;
            if let Some(vp) = le.record("VERTEX_LOOP") {
                // A point bound: the seam pass takes it where it is a pole.
                let v = self.vertex(reference(lid, vp, 1)?)?;
                points.push(v.id());
                continue;
            }
            if let Some(pp) = le.record("POLY_LOOP") {
                let (mut uses, mut keys) = self.poly_loop(lid, pp, rec)?;
                if orientation == plan.reversed {
                    uses = reversed(&uses);
                    keys.reverse();
                }
                for (&key, &(_, sense)) in keys.iter().zip(&uses) {
                    self.asm.copy_use(key, sense);
                }
                loops.push(BoundSpec {
                    uses,
                    outer,
                    pcurves: Vec::new(),
                });
                continue;
            }
            let lp = le
                .record("EDGE_LOOP")
                .ok_or_else(|| wrong(le, lid, "EDGE_LOOP"))?;
            let mut uses = Vec::new();
            let mut keys = Vec::new();
            let mut dropped = None;
            let oids = refs(lid, lp, 1)?;
            // A loop of nothing but the closed ends of walls left out goes, unless it is the
            // face's outer bound, which stays whole ([`Reading::hairpins`]).
            let cut_only = !self.joins.cut.is_empty()
                && oids.iter().all(|&o| {
                    self.ex
                        .get(o)
                        .and_then(|oe| {
                            oe.record("ORIENTED_EDGE")
                                .or_else(|| oe.record("SEAM_EDGE"))?
                                .get(3)?
                                .as_ref_id()
                        })
                        .is_some_and(|e| self.joins.cut.contains(&e))
                });
            if cut_only && !(outer || (k == 0 && !marked)) {
                continue;
            }
            for oid in oids {
                let oe = get(self.ex, oid)?;
                // A SEAM_EDGE is an oriented_edge with the pcurve it runs along (ISO 10303-42);
                // its edge and orientation are where an ORIENTED_EDGE has them, and the pcurve
                // is not read (the edge's own curve is).
                let op = oe
                    .record("ORIENTED_EDGE")
                    .or_else(|| oe.record("SEAM_EDGE"))
                    .ok_or_else(|| wrong(oe, oid, "ORIENTED_EDGE"))?;
                let ec = reference(oid, op, 3)?;
                // A sliver's edge made one with its pair's other ([`Reading::slivers`]).
                let (ec, against) = self.joins.edge(ec);
                if self.joins.collapsed.contains(&ec) {
                    // No edge at the document's resolution ([`Reading::joins`]).
                    dropped.get_or_insert(ec);
                    continue;
                }
                if !cut_only && self.joins.cut.contains(&ec) {
                    // A closed end of a wall left out ([`Reading::hairpins`]).
                    continue;
                }
                let forward = boolean(oid, op, 4)? != against;
                // The edge runs from the `EDGE_CURVE`'s second vertex to its first when it
                // runs against the entity.
                let (edge, way) = self.edge(ec, rec)?;
                uses.push((edge, along(forward == (way == Sense::Forward))));
                keys.push(ec);
            }
            if let (true, Some(edge)) = (uses.is_empty(), dropped) {
                // A loop of nothing but edges shorter than the allowance bounds no face.
                return Err(BuildError::Degenerate { edge });
            }
            if orientation == plan.reversed {
                // `FACE_BOUND.orientation`, turned again by an `ORIENTED_FACE` that
                // reverses the face (its bounds are `conditional_reverse`d).
                uses = reversed(&uses);
                keys.reverse();
            }
            for (&key, &(_, sense)) in keys.iter().zip(&uses) {
                self.asm.copy_use(key, sense);
            }
            loops.push(BoundSpec {
                uses,
                outer,
                pcurves: Vec::new(),
            });
        }
        // The face's vertices, where a spline side close to one is made a pole at it.
        let corners: Vec<Point3> = loops
            .iter()
            .flat_map(|l| &l.uses)
            .flat_map(|&(e, _)| self.asm.edge_points(e).into_iter().skip(1))
            .chain(points.iter().filter_map(|&v| self.asm.vertex_point(v)))
            .collect();
        // A swept surface unbounded along a direction is made over the piece its face needs:
        // the box of the face's edges' enclosures and its point bounds.
        let reach = if geom::reaches(read) {
            // Every edge enclosed, or no box: a box missing one edge holds no face.
            let boxes: Option<Vec<Extent3d>> = loops
                .iter()
                .flat_map(|l| &l.uses)
                .map(|&(e, _)| self.asm.edge_box(e))
                .collect();
            boxes.and_then(|boxes| {
                let mut hull = Hull3d::EMPTY;
                for bx in boxes {
                    hull.add_extent(bx);
                }
                for p in points.iter().filter_map(|&v| self.asm.vertex_point(v)) {
                    hull.add(p);
                }
                hull.finish()
            })
        } else {
            None
        };
        // A spindle torus is the part its face is on: made once the face's edges are read.
        let alone = match geom::cornered(read, rec, &corners, reach.as_ref()) {
            Err(n) if geom::sided(read) => Err(n),
            m => Ok(m.map_err(|n| made(surface, n))?),
        };
        if alone.is_ok()
            && let Some(j) = geom::knots_joined(read, rec.accuracy)
        {
            self.asm.note(Note::KnotsJoined {
                face: id,
                count: j.count,
                moved: j.moved.mm(),
            });
        }
        if let Ok((surf, Some(deviation))) = &alone {
            self.asm.note(Note::Recognized {
                face: id,
                deviation: deviation.mm(),
            });
            self.asm.recognized(Recognition {
                face: id,
                surface,
                built_on: surf.clone(),
                deviation: *deviation,
            });
        }
        let surf = match alone {
            Ok((surf, _)) => surf,
            Err(refused) => self
                .spindle(read, &loops, &points, refused)
                .map_err(|n| made(surface, n))?,
        };
        Ok(FaceSpec {
            entity: id,
            shell,
            surface: surf,
            natural: (plan.same_sense != plan.reversed) != turned,
            bounds: loops,
            points,
        })
    }
}

#[cfg(test)]
mod left_out_rounds_tests {
    use super::*;
    use scx_brep::op::{NoTrace, Scratch, Settings};

    /// A refusal naming face `f` (as the face a later task reads).
    fn naming(f: u64) -> BuildError {
        BuildError::Pending {
            entity: f,
            waits: Waits::OtherSurface,
        }
    }

    /// Runs the rounds over faces 1..=n with `together` given the faces out so far: the
    /// result, the faces left out, the builds made, and whether the operation owes a retry.
    fn rounds(
        n: u64,
        mut left_out: Vec<Unbuilt>,
        together: impl Fn(&BTreeSet<u64>) -> core::result::Result<(), BuildError>,
    ) -> (Option<usize>, Vec<u64>, usize, bool) {
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let before = scratch.owed_mark();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let faces: BTreeSet<u64> = (1..=n).collect();
        let mut builds = 0;
        let got = left_out_rounds(
            &faces,
            &mut left_out,
            &mut cx,
            |why| match *why {
                BuildError::Pending { entity, .. } => Some(entity),
                _ => None,
            },
            |out, _| {
                builds += 1;
                together(out)
            },
        );
        let owes = cx.scratch.owed_mark() != before;
        (
            got.map(|(r, ())| r),
            left_out.iter().map(|u| u.entity).collect(),
            builds,
            owes,
        )
    }

    /// The pin's rounds: a build refused naming a face leaves it out and builds the rest
    /// again; each build after the first owes the pin's retry.
    #[test]
    fn each_face_a_build_names_is_left_out_and_the_rest_built_again() {
        let (got, out, builds, owes) = rounds(5, Vec::new(), |out| match out.len() {
            0 => Err(naming(2)),
            1 => Err(naming(4)),
            _ => Ok(()),
        });
        assert_eq!((got, out, builds, owes), (Some(2), vec![2, 4], 3, true));
        // Built at once: no retry, nothing owed.
        let (got, out, builds, owes) = rounds(5, Vec::new(), |_| Ok(()));
        assert_eq!((got, out, builds, owes), (Some(0), vec![], 1, false));
    }

    /// At most the pin's eight builds; a refusal naming no face still in, or no face left,
    /// ends the rounds refused.
    #[test]
    fn the_rounds_end_at_eight_builds_or_on_a_refusal_naming_no_face_still_in() {
        let next = |out: &BTreeSet<u64>| Err(naming(out.len() as u64 + 1));
        let (got, out, builds, _) = rounds(20, Vec::new(), next);
        assert_eq!((got, out.len(), builds), (None, 8, 8));
        let (got, _, builds, _) = rounds(5, Vec::new(), |_| Err(BuildError::Flat { shell: 9 }));
        assert_eq!((got, builds), (None, 1));
        let again = vec![Unbuilt {
            entity: 3,
            why: naming(3),
        }];
        let (got, _, builds, _) = rounds(5, again, |_| Err(naming(3)));
        assert_eq!((got, builds), (None, 1));
        let (got, _, builds, _) = rounds(2, Vec::new(), next);
        assert_eq!((got, builds), (None, 2));
    }
}
