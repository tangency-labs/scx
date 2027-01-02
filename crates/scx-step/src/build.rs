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

use std::borrow::Cow;
use std::cell::LazyCell;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::OnceLock;

use scx_base::union_find::Sets;
use scx_brep::op::{Cx, Event};
use scx_brep::{
    Brep, Document, EdgeId, Entity, FaceId, FaceSide, FinishCause, Located, Locus, ShellId,
    StructureCause, VertexId,
};
use scx_check::{Finding, Findings, Scope, Undecided};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_p21::part42::geom as file;
use scx_p21::part42::read::Reader;
use scx_p21::{Exchange, P21Error};
use scx_stitch::{StitchDefect, StitchError, open_edges};
use scx_surface::{Crossing, Surface};

use crate::assemble::{
    Assembled, Assembler, BoundSpec, Corner, EdgeSpec, FaceSpec, ShellSpec, allowance, along,
    feature_reach, reversed, sew_on,
};
use crate::geom::trims::Trims;
use crate::geom::{self, NotMade};
use crate::import::{
    AsSurfaces, Blocked, BuildError, Built, BuiltBodies, GeomCause, Import, Note, Recognition,
    Unbuilt, Waits,
};
use crate::places::{Numbering, OldFaces};
use crate::read::{Whole, read_with};
use crate::skeleton::{
    self, Faults, Loop, boolean, each_ref, flat, get, is_own_plane, reference, refs, wrong,
};
use crate::solids;
use crate::tessellated::Reads;
use crate::{
    FacePlan, GapKind, ImportWarning, ImportedBody, Raise, ReadOptions, ShellPlan, ShellRole,
    SolidOrSheet, StepError,
};

mod curveless;
mod ellipsoid;
mod nested;
mod no_length;
mod old;
mod short_sides;
mod slivers;
mod together;
mod turned;
#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
mod unread_tests;
mod uses;
mod voids;
mod whole_rims;

use ellipsoid::{Ellipsoid, Ruled};
use voids::Voids;

type Result<T, E = BuildError> = core::result::Result<T, E>;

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
    /// What the reader was given of the locally refined curves and surfaces.
    locals: geom::refined::Locals,
    asm: Assembler<'a>,
    /// The vertices made one and the edges collapsed ([`Reading::joins`]).
    joins: Joins,
    /// The edges left where slivers went, whose two faces may lie on each other
    /// ([`slivers::on_one_side`]).
    left: BTreeSet<u64>,
    /// The key of each `POLY_LOOP` side, by its two `CARTESIAN_POINT`s (lower id first):
    /// sides no entity names, so each is keyed past the file's last entity
    /// ([`Reading::poly_loop`]).
    poly_sides: BTreeMap<[u64; 2], u64>,
    /// The key the next new side takes.
    next_side: u64,
    /// The shortest `POLY_LOOP` side that is no longer than the body's allowance and still a side
    /// ([`Reading::short_sides`]). Infinite with none.
    short_side: f64,
    /// What a face's surface is read once more on, by the limits of 0.8.0
    /// ([`other_by_0_8`], [`on_body_budget`]). `None` where nobody asks for the answer, and once the
    /// body is known to be [read since](Assembler::read_since_0_8).
    by_0_8: Option<&'a mut Budget>,
}

/// Builds `body` from `ex` in `cx`'s document. The body is built once; the product tree
/// places it. Every step of the build draws on one budget of `cx`'s limit, and its work is
/// noted on `cx.scratch` (row PF1836).
///
/// A body is given with what its check found and left undecided: a caller that needs it proved asks
/// `findings.is_proved()`, and whether the budget was the reason `findings.ran_short()`.
///
/// # Errors
///
/// [`BuildError`]: a kind a later task reads ([`BuildError::Pending`]), an entity or
/// geometry the body cannot be made of, a gap the budget leaves undecided, a shell that
/// cannot be oriented, or records that do not finish; [`BuildError::Cancelled`] where
/// `cx.stop` was set before the build ended.
pub fn build(ex: &Exchange, body: &ImportedBody, cx: &mut Cx<'_>) -> Result<Built> {
    let made = on_body_budget(ex, body, cx, |cx, work, by_0_8| {
        as_written(ex, body, cx, work, by_0_8)
    })?;
    old::numbered(ex, body, &ReadOptions::default(), made, cx)
}

/// [`built`], with a word on open edges that lie on each other ([`together::edges_meet`]): the
/// caller did not ask for them to be joined.
fn as_written(
    ex: &Exchange,
    body: &ImportedBody,
    cx: &mut Cx<'_>,
    work: &mut Budget,
    by_0_8: Option<&mut Budget>,
) -> Result<Built> {
    let mut made = built(ex, body, cx, work, by_0_8)?;
    let word = together::edges_meet(body, &made, cx, work)?;
    made.notes.extend(word);
    Ok(made)
}

/// [`build`] on `work`.
fn built(
    ex: &Exchange,
    body: &ImportedBody,
    cx: &mut Cx<'_>,
    work: &mut Budget,
    mut by_0_8: Option<&mut Budget>,
) -> Result<Built> {
    if solids::is_constructed(ex, body.entity) {
        let by_faces: solids::ByFaces = |ex, body, cx, work| built(ex, body, cx, work, None);
        return constructed(ex, body, by_faces, cx, work);
    }
    let mut uses = uses::count(ex, faces_of(body));
    let mut left = None;
    if has_voids(body) {
        let join = allowance_of(*cx.doc, body);
        let again = repeated_voids(body, work, cx.stop)?;
        let mut voids = Voids::new(ex, body, join, &uses, (&mut *work, cx.stop));
        if let Some(keep) = voids.exterior_facets(body)? {
            return exterior(ex, body, keep, cx, work, by_0_8);
        }
        left = without_idle_voids(body, &mut voids, &again)?;
    }
    let (body, idle) = left
        .as_ref()
        .map_or((body, &[][..]), |l| (&l.body, l.notes.as_slice()));
    let both_ways = left.as_ref().map(|l| &l.both_ways);
    let repeated = left.as_ref().is_some_and(|l| l.repeated);
    if !idle.is_empty() {
        // A void left out becomes no face, so its uses do not count.
        uses = uses::count(ex, faces_of(body));
    }
    uses.within(body.entity)?;
    let together = together::joined(ex, body, work, cx.stop)?;
    let body = together.as_ref().map_or(body, |t| &t.body);
    // By the rules of 0.8.0 the shells stay apart.
    let since = repeated || together.is_some();
    let mut made = |proofs, cx: &mut Cx<'_>, work: &mut Budget| {
        let by_0_8 = by_0_8.as_deref_mut();
        let under = (None, None, both_ways);
        let (made, spline) = run_under(ex, body, cx, under, proofs, work, by_0_8);
        let built = made.and_then(|(body_out, mut parts)| {
            parts.notes.splice(0..0, idle.iter().copied());
            parts.read_since_0_8 |= since;
            let mut b = finished(ex, body, body_out, parts, None, cx, work)?;
            if let Some(t) = &together {
                b.notes.extend(together::left_open(t, &b, work, cx)?);
            }
            Ok(b)
        });
        (built, spline)
    };
    // Under Defer and Sample a spline or procedural face's edges keep the gaps their fitted
    // pcurves show (`Owed::StepEdgeGap`, rows SD147, PF5824). An edge that stands off its
    // face past the zone is not placed so: the build is refused, or its check finds the edge
    // off. Such a body is built again with every gap proved, as under Prove, so a sampled
    // build never keeps an edge off its face. A stop is never built again.
    let proofs = cx.settings.proofs;
    match made(proofs, cx, work) {
        (Ok(b), _) if b.findings.list.is_empty() => Ok(b),
        (Err(e), _) if e.kind() == ErrorKind::Cancelled || cx.stop.is_set() => Err(e),
        // perf: a second build, of a refused or faulted spline or procedural body (PF5824)
        // under Defer or Sample only
        (_, true) if !cx.proves() => made(Proofs::Prove, cx, work).0,
        (first, _) => first,
    }
}

/// [`build`] of a solid given by its construction on `work`, the solids by faces in its tree each
/// built by `by_faces`.
fn constructed(
    ex: &Exchange,
    body: &ImportedBody,
    by_faces: solids::ByFaces,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<Built> {
    let (made, parts) = solids::build(ex, body, by_faces, cx, work)?;
    let mut built = finished(ex, body, made, parts, None, cx, work)?;
    built.source_solid = solids::source(ex, body).map(Box::new);
    Ok(built)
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
    let before = cx.scratch.charged();
    let made = cx.counted(|cx| {
        let made = f(cx, &mut work);
        let noted = cx.scratch.charged().saturating_sub(before);
        debug_assert!(noted <= work.used(), "a step noted work outside the budget");
        // The check of a body ends at the unit that does not fit, which is asked for and not done,
        // and says what it has not decided. The body stands, and the work done is the limit.
        let done = match &made {
            Ok(_) => work.used().min(work.limit()),
            Err(_) => work.used(),
        };
        (made, done)
    });
    match made {
        Err(e) if cx.stop.is_set() || e.kind() == ErrorKind::Cancelled => {
            Err(BuildError::Cancelled)
        }
        made => made,
    }
}

/// [`on_one_budget`] for a build of `body` whose faces 0.8.0 may be asked to number: `f` is also given
/// what the second reading of the surfaces draws on ([`other_by_0_8`]), one grant of `cx`'s limit
/// for the whole build, however often its faces are read. It is no part of the body's own budget, so
/// that asking for the old numbers leaves no body unbuilt, and what was spent of it is counted
/// beside that budget's work, however the build ends. Where it runs out the body counts as read since,
/// and nothing else is lost by it, so it is no step's overrun
/// ([`scx_brep::op::Scratch::overruns`]). `None` where no answer is used: no number of 0.8.0 is
/// asked for, the build is by its rules already, or the solid is given by its construction
/// ([`old::number`]).
fn on_body_budget(
    ex: &Exchange,
    body: &ImportedBody,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>, &mut Budget, Option<&mut Budget>) -> Result<Built>,
) -> Result<Built> {
    let asks = body.source.numbering() == Numbering::V0_8
        && !body.source.is_as_in_0_8()
        && !solids::is_constructed(ex, body.entity);
    let mut by_0_8 = cx.settings.budget();
    let made = on_one_budget(cx, |cx, work| f(cx, work, asks.then_some(&mut by_0_8)));
    // The unit that did not fit was asked for and not done.
    cx.counted(|_| ((), by_0_8.used().min(by_0_8.limit())));
    made
}

/// Whether `body` is a solid with voids, some of which may bound no material ([`Voids`]).
fn has_voids(body: &ImportedBody) -> bool {
    body.kind == SolidOrSheet::Solid && body.shells.len() > 1
}

/// The faces `keep` of `body` ([`Voids::exterior_facets`]) as a sheet, each face on edges and
/// vertices of its own: the file does not say how its triangles join, and a side may have
/// more than two uses (the pin's `finish_exterior_facets`).
fn exterior(
    ex: &Exchange,
    body: &ImportedBody,
    mut keep: BTreeSet<u64>,
    cx: &mut Cx<'_>,
    work: &mut Budget,
    by_0_8: Option<&mut Budget>,
) -> Result<Built> {
    let faces = keep.len();
    // Each face once, the first time the body lists it.
    let sheets = exploded(body, |f| keep.remove(&f.entity));
    let join = allowance_of(*cx.doc, body);
    let (out, mut parts) = run(ex, &sheets, cx, Some(join), None, work, by_0_8)?;
    parts.notes.push(Note::ExteriorVoidsKept {
        body: body.entity,
        faces,
    });
    finished(ex, &sheets, out, parts, None, cx, work)
}

/// The voids of `body` that list the faces of one before them: the same shell named twice, or its
/// faces in two shells. Each with that one, by their places among the shells, and whether it has a
/// face the other way round than that one has. The copies of a void that has faces of its own are
/// told by their geometry where the body is assembled. By the rules of 0.8.0 there are none:
/// the same faces in two shells make no solid there, and the body is the sheet of its faces, each once.
fn repeated_voids(
    body: &ImportedBody,
    work: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<usize, (usize, bool)>> {
    let mut first: BTreeMap<Vec<u64>, (usize, Vec<bool>)> = BTreeMap::new();
    let mut again = BTreeMap::new();
    if body.source.is_as_in_0_8() {
        return Ok(again);
    }
    let voids = body.shells.iter().enumerate();
    for (k, s) in voids.filter(|(_, s)| s.role == ShellRole::Void) {
        stop.check().map_err(|_| BuildError::Cancelled)?;
        work.charge(1 + s.faces.len() as u64)
            .map_err(BuildError::Exhausted)?;
        let turned = |f: &FacePlan| s.reversed != f.reversed;
        let mut faces: Vec<(u64, bool)> = s.faces.iter().map(|f| (f.entity, turned(f))).collect();
        faces.sort_unstable();
        let (faces, ways): (Vec<u64>, Vec<bool>) = faces.into_iter().unzip();
        match first.entry(faces) {
            Entry::Occupied(of) => {
                let (of, as_first) = of.get();
                again.insert(k, (*of, ways != *as_first));
            }
            Entry::Vacant(of) => {
                of.insert((k, ways));
            }
        }
    }
    Ok(again)
}

/// A body without some of its voids ([`without_idle_voids`]).
struct Without {
    body: ImportedBody,
    /// A note for each void left out.
    notes: Vec<Note>,
    /// The voids kept that were listed again the other way round, by their places in `body`.
    both_ways: BTreeSet<usize>,
    /// Whether a void was listed again, which 0.8.0 did not ask
    /// ([`Assembled::read_since_0_8`]).
    repeated: bool,
}

/// `body` without its voids that enclose no volume ([`Voids::flat`]) and those that are `again` one
/// before them ([`repeated_voids`]); `None` where it has none.
fn without_idle_voids(
    body: &ImportedBody,
    voids: &mut Voids<'_>,
    again: &BTreeMap<usize, (usize, bool)>,
) -> Result<Option<Without>> {
    let flat = voids.flat(body)?;
    if flat.is_empty() && again.is_empty() {
        return Ok(None);
    }
    let shell = |k: usize| body.shells.get(k).map(|s| s.entity);
    let note = |k: usize| {
        let shell_k = shell(k)?;
        if flat.contains(&k) {
            return Some(Note::FlatVoidLeftOut { shell: shell_k });
        }
        let &(first, turned) = again.get(&k)?;
        Some(Note::RepeatedVoidLeftOut {
            shell: shell_k,
            first: shell(first)?,
            turned,
        })
    };
    let notes = (0..body.shells.len()).filter_map(note).collect();
    let turned = again.values().filter(|(_, turned)| *turned);
    let turned: BTreeSet<usize> = turned.map(|&(first, _)| first).collect();
    let mut both_ways = BTreeSet::new();
    let mut shells = Vec::new();
    for (k, s) in body.shells.iter().enumerate() {
        if flat.contains(&k) || again.contains_key(&k) {
            continue;
        }
        if turned.contains(&k) {
            both_ways.insert(shells.len());
        }
        shells.push(s.clone());
    }
    let kept = ImportedBody {
        shells,
        ..body.clone()
    };
    Ok(Some(Without {
        body: kept,
        notes,
        both_ways,
        repeated: !again.is_empty(),
    }))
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
/// in [`Built::stitch`]) for a sheet. Each set of faces that closes is a solid in a surface model
/// of several shells ([`together`]). A sheet whose faces cannot be sewn (a face refused when
/// built alone) is the sheet as the file wrote it, built first (the pin's `surface_part`,
/// noted [`Owed::PinRetry`]).
///
/// **The voids of a solid so sewn do not get the check of [`build`]**, which asks whether each lies in
/// the solid and apart from the others and leaves out what takes nothing from it. Of a solid to be
/// sewn only a void of no volume, and one that lists the faces of another, are left out. The stitch
/// then places the shells by how they lie in each other, whatever the file calls them: a void in the
/// solid and in no other is one, but a void outside the solid, or in another void, becomes a solid of
/// its own and adds its volume. Shells that cross are refused. [`Note::VoidsNotHeld`] says how many
/// voids were not asked of.
///
/// # Errors
///
/// As [`build`]; [`BuildError::Stitch`] where the stitch refuses or cannot close a solid. A
/// build that ends with `cx.stop` set is not closed: its result stands, but for an open surface model,
/// which was still to be sewn. An open surface model whose sewing is refused is no error
/// ([`Note::NotSewn`]), but one whose sewing is stopped or has no work left is:
/// [`BuildError::Cancelled`] and [`BuildError::Exhausted`].
pub fn build_closing_gaps(ex: &Exchange, body: &ImportedBody, cx: &mut Cx<'_>) -> Result<Built> {
    let made = on_body_budget(ex, body, cx, |cx, work, by_0_8| {
        closing(ex, body, cx, work, by_0_8)
    })?;
    let opts = ReadOptions::default().closing_gaps();
    old::numbered(ex, body, &opts, made, cx)
}

/// [`build_closing_gaps`] on `work`: also of each solid by faces in the tree of another.
fn closing(
    ex: &Exchange,
    body: &ImportedBody,
    cx: &mut Cx<'_>,
    work: &mut Budget,
    mut by_0_8: Option<&mut Budget>,
) -> Result<Built> {
    if solids::is_constructed(ex, body.entity) {
        let by_faces: solids::ByFaces = |ex, body, cx, work| closing(ex, body, cx, work, None);
        return constructed(ex, body, by_faces, cx, work);
    }
    let first = built(ex, body, cx, work, by_0_8.as_deref_mut());
    let to_sew = |b: &Built| body.kind == SolidOrSheet::Sheet && !open_edges(&b.body).is_empty();
    // A stopped build is not built again (the pin's `read_with`, #25377). A sheet left to be sewn
    // is not what was asked for, and nothing in it would say so.
    if cx.stop.is_set() {
        return first.and_then(|b| {
            if to_sew(&b) {
                Err(BuildError::Cancelled)
            } else {
                Ok(b)
            }
        });
    }
    match first {
        Err(BuildError::Unfinished { .. } | BuildError::NotOrientable { .. }) => {
            close(ex, body, cx, work, by_0_8).map_err(|e| e.why)
        }
        Ok(mut b) if to_sew(&b) => {
            let (mark, before) = (cx.scratch.owed_mark(), cx.scratch.overruns());
            match close(ex, body, cx, work, by_0_8) {
                // A sewing that was stopped or had no work left is no sewing that failed, whatever
                // the step that met it names.
                Err(_) if cx.stop.is_set() => Err(BuildError::Cancelled),
                Err(_) if cx.scratch.overruns() > before || work.charge(0).is_err() => {
                    Err(nested::exhausted(cx))
                }
                Err(e) if matches!(e.why.kind(), ErrorKind::Cancelled | ErrorKind::Exhausted) => {
                    Err(e.why)
                }
                // The sheet as the file wrote it stands where its faces, each built alone,
                // cannot be sewn (a face smaller than the allowance it is built alone at):
                // the pin's `surface_part` reads an open shell's faces as the one sheet the
                // file has (`read_solid_as_sheets`) where `stitched_part` fails. That second
                // read after a failed sewing is the pin's own retry (PF2316, RD86), noted
                // [`Owed::PinRetry`] and recorded on the sheet (the refused sewing's own
                // notes are dropped with it); here the sheet was already built first, so
                // nothing is built again. The sheet says why ([`Built::unsewn`]).
                Err(e) => {
                    drop(cx.scratch.take_owed(mark));
                    cx.scratch.owe(Owed::PinRetry, None);
                    let _warnings = scx_brep::op::settle(&mut b.body, cx.scratch, mark);
                    b.notes.push(Note::NotSewn {
                        body: body.entity,
                        face: e.face,
                    });
                    b.unsewn = Some(Box::new(e.why));
                    Ok(b)
                }
                // Shells that close as written are no less solid for what else is in the model.
                Ok(sewn) if holds_solid(&b.body) && !holds_solid(&sewn.body) => {
                    drop(cx.scratch.take_owed(mark));
                    let why = |n: &Note| matches!(n, Note::ClosedNotSolid { .. });
                    b.notes.extend(sewn.notes.into_iter().filter(why));
                    Ok(b)
                }
                Ok(sewn) => Ok(sewn),
            }
        }
        r => r,
    }
}

fn holds_solid(b: &Brep) -> bool {
    b.regions().any(scx_brep::Region::is_solid)
}

/// The phase in which the faces of a body, built each alone, are sewn.
const SEWING: &str = "closing.sewing";

/// Why the gaps of a body could not be closed.
struct NotClosed {
    why: BuildError,
    /// The file's face `why` is at, where it names one.
    face: Option<u64>,
}

impl From<BuildError> for NotClosed {
    fn from(why: BuildError) -> Self {
        Self { why, face: None }
    }
}

/// The body as one sheet per face, sewn at its allowance, on what is left of `work`.
fn close(
    ex: &Exchange,
    body: &ImportedBody,
    cx: &mut Cx<'_>,
    work: &mut Budget,
    by_0_8: Option<&mut Budget>,
) -> Result<Built, NotClosed> {
    let join = allowance_of(*cx.doc, body);
    let mut left = None;
    if has_voids(body) {
        let uses = uses::count(ex, faces_of(body));
        let again = repeated_voids(body, work, cx.stop)?;
        let mut voids = Voids::new(ex, body, join, &uses, (&mut *work, cx.stop));
        left = without_idle_voids(body, &mut voids, &again)?;
    }
    let (body, idle) = left
        .as_ref()
        .map_or((body, &[][..]), |l| (&l.body, l.notes.as_slice()));
    let sheets = exploded(body, |_| true);
    // A solid that is not closed is refused, and its error says no more than it did.
    let of_sheet = body.kind == SolidOrSheet::Sheet;
    let (exploded, parts) = match run(ex, &sheets, cx, Some(join), None, work, by_0_8) {
        Ok(made) => made,
        Err(why) => {
            let face = of_sheet.then(|| face_at(&why, ex, body, work, cx.stop));
            let face = face.flatten();
            return Err(NotClosed { why, face });
        }
    };
    // Two vertices a face keeps apart ([`Reading::rounds`]) stay two in the sewing: at half their
    // distance none is within reach of both.
    cx.stop.check().map_err(|_| BuildError::Cancelled)?;
    (work.charge(parts.notes.len() as u64)).map_err(BuildError::Exhausted)?;
    let reach = parts.notes.iter().filter_map(|n| match n {
        Note::EndsKeptApart { apart, .. } => Some(0.5 * apart),
        _ => None,
    });
    let zone = cx.doc.resolution().zone().mm();
    let join = reach.fold(join, f64::min).max(zone);
    cx.trace.event(Event::Phase(SEWING));
    let faces = parts.faces.clone();
    let (sewn, mut parts, report) = match together::sewn(body, &exploded, parts, join, cx, work) {
        Ok(made) => made,
        Err(why) => {
            let at = match &why {
                BuildError::Stitch(e) if of_sheet => sheet_at(e, &exploded, work, cx.stop),
                _ => None,
            };
            let at = at.filter(|_| may_look(faces.len(), work, cx.stop));
            let face = at.and_then(|at| faces.iter().find(|(_, f)| *f == at));
            let face = face.map(|&(entity, _)| entity);
            return Err(NotClosed { why, face });
        }
    };
    parts.notes.splice(0..0, idle.iter().copied());
    parts.notes.extend(voids_not_held(body));
    parts.read_since_0_8 |= left.as_ref().is_some_and(|l| l.repeated);
    let mut made = match finished(ex, body, sewn, parts, Some(report), cx, work) {
        Ok(made) => made,
        Err(why) => {
            let face = of_sheet.then(|| face_at(&why, ex, body, work, cx.stop));
            let face = face.flatten();
            return Err(NotClosed { why, face });
        }
    };
    let open = together::stays_open(body, &made, work, cx)?;
    made.notes.extend(open);
    Ok(made)
}

/// Whether `n` entities may be looked through for the face a refusal is at: paid from `work` before
/// they are read, and not once `stop` is set. [`closing`] asks both after, so neither end is taken for
/// a refusal that names no face.
fn may_look(n: usize, work: &mut Budget, stop: &Stop) -> bool {
    !stop.is_set() && work.charge(u64::try_from(n).unwrap_or(u64::MAX)).is_ok()
}

/// The face of `exploded`, whose faces have edges and vertices of their own, that the refused
/// sewing `why` is at: the first it names, else the one with the first edge or vertex it names.
/// `None` where it names an entity of the sewn body alone, which was not given out, and where the
/// look for it is not paid ([`may_look`]).
fn sheet_at(why: &StitchError, exploded: &Brep, work: &mut Budget, stop: &Stop) -> Option<FaceId> {
    if let StitchError::Defect(StitchDefect::Finish(_) | StitchDefect::Pcurve { .. }) = why {
        return None;
    }
    let at = why.loci();
    let of = |is: fn(&Entity) -> bool| {
        at.iter().find_map(|l| match l {
            Locus::Entity(e) if is(e) => Some(*e),
            _ => None,
        })
    };
    match of(|e| matches!(e, Entity::Face(_))).or_else(|| of(|_| true))? {
        Entity::Face(f) => Some(f),
        Entity::Edge(e) => exploded.edge(e)?.fins().next().map(|f| f.face),
        Entity::Vertex(v) if may_look(exploded.edges().len(), work, stop) => (exploded.edges())
            .find(|e| e.start().id() == v || e.end().id() == v)?
            .fins()
            .next()
            .map(|f| f.face),
        _ => None,
    }
}

/// That the voids of `body`, a solid closed by its gaps, were not asked whether they are voids of it;
/// `None` where it has none.
fn voids_not_held(body: &ImportedBody) -> Option<Note> {
    if body.kind != SolidOrSheet::Solid {
        return None;
    }
    let of = |role: ShellRole| body.shells.iter().filter(move |s| s.role == role);
    let voids = of(ShellRole::Void).count();
    let outer = of(ShellRole::Outer).next()?.entity;
    (voids > 0).then_some(Note::VoidsNotHeld { outer, voids })
}

/// `body`'s faces that `keep` takes, each in a shell of its own, as a sheet: the faces do not
/// meet yet, and a shell is connected. Only the faces taken are copied, never the body's
/// other shells (a face built alone is asked of every face of a refused body).
fn exploded(body: &ImportedBody, mut keep: impl FnMut(&FacePlan) -> bool) -> ImportedBody {
    sheet_of(
        body,
        body.shells
            .iter()
            .flat_map(|s| s.faces.iter().map(move |f| (s, f)))
            .filter(|(_, f)| keep(f))
            .map(|(s, f)| alone_in(s, f))
            .collect(),
    )
}

/// Whether `faces`, all that one body lists, have few enough uses to be walked one by one
/// ([`uses`]): a body with more is refused before any work.
pub(crate) fn few_enough_uses<'a>(
    ex: &Exchange,
    faces: impl IntoIterator<Item = &'a FacePlan>,
) -> bool {
    uses::bounded(ex, 0, faces).is_ok()
}

/// The faces of `body` as its shells list them.
fn faces_of(body: &ImportedBody) -> impl Iterator<Item = &FacePlan> {
    body.shells.iter().flat_map(|s| &s.faces)
}

/// `body` as a sheet of `shells`.
fn sheet_of(body: &ImportedBody, shells: Vec<ShellPlan>) -> ImportedBody {
    ImportedBody {
        entity: body.entity,
        number: body.number,
        name: body.name.clone(),
        kind: SolidOrSheet::Sheet,
        representation: body.representation,
        context: body.context,
        proved_to: body.proved_to,
        source: std::sync::Arc::clone(&body.source),
        shells,
    }
}

/// Each face of `shells` once, with the shell that lists it first, in the order listed: a
/// search of the body for each face would make the alone builds quadratic in the faces.
fn first_listed(shells: &[ShellPlan]) -> Vec<(&ShellPlan, &FacePlan)> {
    let mut seen = BTreeSet::new();
    shells
        .iter()
        .flat_map(|s| s.faces.iter().map(move |f| (s, f)))
        .filter(|(_, f)| seen.insert(f.entity))
        .collect()
}

/// Face `f` of shell `s` in a shell of its own.
fn alone_in(s: &ShellPlan, f: &FacePlan) -> ShellPlan {
    ShellPlan {
        entity: s.entity,
        role: s.role,
        closed: s.closed,
        reversed: s.reversed,
        faces: vec![f.clone()],
        place: s.place,
    }
}

/// A body whose build was refused with `refused`, built as a sheet of its faces
/// ([`ReadOptions::surfaces_of_refused`], PF1642): the pin's `surface_part` (its step 2,
/// kernel `step_in/parallel.rs`), the outcome its import gives a solid SMLib refuses.
///
/// Where the refusal is of a face or an edge, each face is built alone first, as a sheet of
/// its own at the body's allowance: a face that is refused alone is left out, named in
/// [`AsSurfaces::left_out`] with its own cause. So is each where the body's records are not valid
/// at a face ([`BuildError::Unfinished`] naming one, row PF11638): the finish stops at the first
/// such face, and there may be more. Where it is of the shells or the body
/// (an [`BuildError::Unfinished`] at no face, [`BuildError::NotOrientable`], [`BuildError::Flat`],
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
/// [`BuildError::Cancelled`] where it is set during it), where the grant is spent before every face
/// was built alone, where no face builds alone, or where the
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
    let made = on_one_budget(cx, |cx, work| {
        as_surfaces(ex, body, refused, cx, work, &mut false)
    })?;
    old::numbered(ex, body, &ReadOptions::default(), made, cx)
}

/// [`build_as_surfaces`] on `work`. `short` is set where a face was left out, or the sheet refused, for
/// want of budget: with more there may be another sheet.
fn as_surfaces(
    ex: &Exchange,
    body: &ImportedBody,
    refused: BuildError,
    cx: &mut Cx<'_>,
    work: &mut Budget,
    short: &mut bool,
) -> Result<Built> {
    let mut ran_out = |why: &BuildError| *short |= old::ran_short(why);
    let mark = cx.scratch.owed_mark();
    let join = allowance_of(*cx.doc, body);
    let mut left_out = Vec::new();
    // A refusal of the shells or the body came after every face was made (gaps and pcurves
    // written): no face is built alone to judge it.
    let faces_made = matches!(
        refused,
        BuildError::Unfinished { face: None, .. }
            | BuildError::NotOrientable { .. }
            | BuildError::Flat { .. }
            | BuildError::EitherHalf { .. }
            | BuildError::Folded { .. }
            | BuildError::Mass { .. }
            | BuildError::Stitch(_)
    );
    let listed = first_listed(&body.shells);
    let seen: BTreeSet<u64> = listed.iter().map(|(_, f)| f.entity).collect();
    if !faces_made {
        // Where the faces that may be built have too many uses together, no sheet of them is
        // made, and none is read or built alone to find that out. A face refused alone for what
        // it lists is left out below, and does not count.
        let kept = listed.iter().map(|&(_, f)| f);
        let kept = kept.filter(|f| uses::alone(ex, body.entity, f).is_ok());
        if uses::bounded(ex, body.entity, kept).is_err() {
            return Err(refused);
        }
    }
    // Each face built alone is judged by the body's size, not its own (row PF2870).
    let outer = if faces_made {
        None
    } else {
        corners(ex, body, join, work, cx.stop)
    };
    if !faces_made {
        let plans = listed.into_iter().map(|(s, f)| (f.entity, (s, f)));
        let mut faults = Faults::default();
        let Some(bad) = each_alone(plans, cx, work, |(shell, plan), cx, work| {
            readable(ex, plan, &mut faults, work, cx.stop)?;
            let alone = sheet_of(body, vec![alone_in(shell, plan)]);
            run(ex, &alone, cx, Some(join), outer, work, None).map(|_| ())
        }) else {
            return Err(refused);
        };
        for left in &bad {
            ran_out(&left.why);
        }
        left_out = bad;
    }
    // The face the solid's refusal names is left out too (the pin's first round), built alone
    // or not: the solid was refused on it. A face whose records alone are valid was at fault only
    // for the faces it shares its edges with, and stays.
    if !matches!(refused, BuildError::Unfinished { .. })
        && let Some(f) = named_face(&refused, body)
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
        let made = run(ex, &sheets, cx, Some(join), outer, &mut *work, None)
            .and_then(|(b, parts)| sew_on(&b, parts, SolidOrSheet::Sheet, join, cx, &mut *work));
        let (sewn, parts, report) = made.inspect_err(&mut ran_out)?;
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
    let mut built = finished(ex, &sheets, sewn, parts, Some(report), cx, work)
        .inspect_err(&mut ran_out)
        .map_err(|_| refused.clone())?;
    // Every face may have gone as one of no width: no sheet is left to give.
    if built.body.faces().len() == 0 {
        return Err(refused);
    }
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

/// Refuses the face `plan` where it does not read, with why: a unit of `work` for it, and one for
/// each part of its list of bounds that is walked for that.
fn readable(
    ex: &Exchange,
    plan: &FacePlan,
    faults: &mut Faults,
    work: &mut Budget,
    stop: &Stop,
) -> Result<()> {
    let mut spent = None;
    let read = faults.why(ex, plan, &mut || {
        if stop.is_set() {
            return Err(P21Error::Cancelled);
        }
        work.charge(1).map_err(|e| {
            spent = Some(e);
            P21Error::Cancelled
        })
    });
    match (read, spent) {
        (_, Some(e)) => Err(BuildError::Exhausted(e)),
        (Err(e), None) if e.kind() == ErrorKind::Cancelled => Err(BuildError::Cancelled),
        (read, None) => Ok(read?),
    }
}

/// The faces of `plans` (each with its entity) that `build` refuses alone, with why; `None` where
/// `cx.stop` is set or `work` is spent before every face was judged. No further face is begun
/// then, and the face it happened in is not called bad: what was not judged is not at fault.
fn each_alone<P>(
    plans: impl Iterator<Item = (u64, P)>,
    cx: &mut Cx<'_>,
    work: &mut Budget,
    mut build: impl FnMut(P, &mut Cx<'_>, &mut Budget) -> Result<()>,
) -> Option<Vec<Unbuilt>> {
    let mut bad = Vec::new();
    for (entity, plan) in plans {
        if cx.stop.is_set() || work.remaining() == 0 {
            return None;
        }
        if let Err(why) = build(plan, cx, work) {
            if cx.stop.is_set() || work.remaining() == 0 {
                return None;
            }
            bad.push(Unbuilt { entity, why });
        }
    }
    Some(bad)
}

/// Most builds of a refused body's kept faces together, each after the first leaving out the
/// face the build before named: the pin's `MAX_LEFT_OUT_ROUNDS` (kernel
/// `step_in/parallel.rs`), ported with it.
const MAX_LEFT_OUT_ROUNDS: usize = 8;

/// The most bounds a face may list: the pin's `MAX_BOUNDS` (`solidcore_step::topology`), as many
/// as a loop may have edges there since SolidCraft #41387 (10,000 before), so that a plate or a
/// sieve of some ten thousand holes comes in. How often one loop may be listed is a limit of its
/// own ([`uses`]).
pub const MAX_BOUNDS: usize = 100_000;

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
/// the message): the face of a [`BuildError::Pcurve`], [`BuildError::PastPatch`] or
/// [`BuildError::Unfinished`], or the
/// face, or the first face on the surface, a [`BuildError::Pending`] or
/// [`BuildError::Geometry`] names. An edge's or a vertex's refusal names no face.
fn named_face(why: &BuildError, body: &ImportedBody) -> Option<u64> {
    let e = match *why {
        BuildError::Pending { entity, .. } | BuildError::Geometry { entity, .. } => entity,
        BuildError::LocalSpline { face, .. }
        | BuildError::LocalCurve { user: face, .. }
        | BuildError::Pcurve { face, .. }
        | BuildError::PastPatch { face, .. }
        | BuildError::EitherHalf { face, .. }
        | BuildError::Unfinished {
            face: Some(face), ..
        } => face,
        _ => return None,
    };
    // By its own number first: a shell may list the surface of another of its faces as a face.
    let by = |is: &dyn Fn(&FacePlan) -> bool| faces_of(body).find(|f| is(f)).map(|f| f.entity);
    by(&|f| f.entity == e).or_else(|| by(&|f| f.surface == e))
}

/// The face of `body` a refusal is at: the one it names ([`named_face`]), else the first with the
/// edge it names. `None` too where the look for it is not paid ([`may_look`]).
fn face_at(
    why: &BuildError,
    ex: &Exchange,
    body: &ImportedBody,
    work: &mut Budget,
    stop: &Stop,
) -> Option<u64> {
    // The plans of the faces, looked through up to twice.
    let faces: usize = body.shells.iter().map(|s| s.faces.len()).sum();
    if !may_look(faces.saturating_mul(2), work, stop) {
        return None;
    }
    let entity = match *why {
        BuildError::Unfitted { face, .. } => return Some(face),
        BuildError::Curveless { edge, .. } | BuildError::Degenerate { edge } => edge,
        BuildError::Undecided { entity, .. }
        | BuildError::Gap { entity, .. }
        | BuildError::GapPastBody { entity, .. } => entity,
        _ => return named_face(why, body),
    };
    if faces_of(body).any(|f| f.entity == entity) {
        return Some(entity);
    }
    // Each bound is paid before it is followed, and the uses of its loop, by the length of their list,
    // before they are read. Nothing past the loop that has the edge is followed.
    let mut loops = BTreeSet::new();
    for (face, bound) in bounds_of(ex, body) {
        if !may_look(1, work, stop) {
            return None;
        }
        let Some((id, lp)) = loop_of(ex, bound) else {
            continue;
        };
        if !loops.insert(id) {
            continue;
        }
        if !may_look(listed(lp, 1).len(), work, stop) {
            return None;
        }
        if uses_of(ex, lp).any(|(edge, _)| edge == entity) {
            return Some(face);
        }
    }
    None
}

/// What a body planned as `planned` was built as: a surface model whose shells all close
/// ([`ShellRole::Model`](crate::ShellRole)) is a solid, every face of it between material and
/// the outside (rows PF3605 and PF3606); one with a face without material on either side (a
/// sheet's, or a closed surface's, PF7473) stays a sheet, a closed shell's material beside it
/// or not.
fn built_kind(planned: SolidOrSheet, body: &Brep) -> SolidOrSheet {
    let sheet_face = body.faces().any(|f| {
        f.record().side(FaceSide::Front) == f.record().side(FaceSide::Back)
            || FaceSide::BOTH
                .iter()
                .all(|&side| !f.shell(side).region().is_solid())
    });
    if planned == SolidOrSheet::Sheet && body.faces().len() > 0 && !sheet_face {
        SolidOrSheet::Solid
    } else {
        planned
    }
}

/// Notes each `CLOSED_SHELL` of `body` whose faces do not close in `built` ([`Note::ClosedShellOpen`],
/// row PF3026): the pin's `OpenBody` issue, given where the part is not closed, was not read
/// as surfaces after a refusal (nor kept as a sheet of exterior voids,
/// [`Note::ExteriorVoidsKept`]) and is not declared open (`declared_open`: an `OPEN_SHELL`, a
/// face on its own, or a surface model listing an open shell). A shell is noted where one of
/// its faces has an open edge.
fn open_closed_shells(body: &ImportedBody, built: &Brep, parts: &mut Assembled) {
    let declared_open = body.shells.iter().any(|s| !s.closed);
    let as_surfaces = parts.notes.iter().any(|n| {
        matches!(
            n,
            Note::ImportedAsSurfaces { .. } | Note::ExteriorVoidsKept { .. }
        )
    });
    if declared_open || as_surfaces {
        return;
    }
    // perf: every body read from closed shells pays one pass over its edges here, linear in
    // the body's size
    let open: BTreeSet<FaceId> = open_edges(built)
        .into_iter()
        .filter_map(|e| built.edge(e))
        .flat_map(|e| e.fins().map(|f| f.face))
        .collect();
    if open.is_empty() {
        return;
    }
    let entities: BTreeSet<u64> = parts
        .faces
        .iter()
        .filter(|(_, f)| open.contains(f))
        .map(|&(entity, _)| entity)
        .collect();
    let mut noted = BTreeSet::new();
    for s in &body.shells {
        if s.faces.iter().any(|f| entities.contains(&f.entity)) && noted.insert(s.entity) {
            parts.notes.push(Note::ClosedShellOpen { shell: s.entity });
        }
    }
}

/// The refusal of a body whose check, its findings and open questions `found`, is not clean, by one
/// of `kept`, the edges kept past the body's size ([`Assembled::kept_on_one`],
/// [`Assembled::kept_wide`]); `None` where it is clean or none was kept. It is the edge the check is
/// at, else the first, with its own gap, and what the check says beside it ([`Blocked`]). `named` gives an entity's key in the file and how
/// far off it lies: it is asked in one pass over the findings with at most one extra finding (the
/// first is read again where none is a contact beside a kept edge), and not at all for `None`.
fn blocked(
    kept: &[BuildError],
    (list, undecided): (&[Finding], &[Undecided]),
    named: impl Fn(Entity) -> Option<(u64, f64)>,
) -> Option<BuildError> {
    if kept.is_empty() || (list.is_empty() && undecided.is_empty()) {
        return None;
    }
    let mut index: BTreeMap<u64, usize> = BTreeMap::new();
    for (k, past) in kept.iter().enumerate() {
        if let BuildError::GapPastBody { entity, .. } = past {
            index.entry(*entity).or_insert(k);
        }
    }
    // The first kept edge at one of `sites`, and the first other entity of the file there.
    let at = |sites: [Option<Entity>; 3]| {
        let sites = sites.map(|s| s.and_then(&named));
        let edge = sites
            .iter()
            .flatten()
            .filter_map(|s| index.get(&s.0).map(|&k| (k, s.0)))
            .min();
        let other = |s: &(u64, f64)| Some(s.0) != edge.map(|e| e.1);
        (edge.map(|e| e.0), sites.into_iter().flatten().find(other))
    };
    // A chain's second link is not among a finding's two sites.
    let two = |(first, second), last: Option<EdgeId>| [Some(first), second, last.map(Entity::Edge)];
    let found_at = |f: &Finding| match f {
        Finding::EdgeAlongChain { chain, .. } => at(two(f.sites(), Some(chain[1]))),
        _ => at(two(f.sites(), None)),
    };
    let open_at = |u: &Undecided| match u {
        Undecided::EdgeAlongChain { chain, .. } => at(two(u.sites(), Some(chain[1]))),
        _ => at(two(u.sites(), None)),
    };
    let contact = list
        .iter()
        .filter(|f| {
            matches!(
                f,
                Finding::TubeNotClear { .. }
                    | Finding::EdgesWithinCoincidence { .. }
                    | Finding::EdgeAlongChain { .. }
            )
        })
        .find_map(|f| match found_at(f) {
            (Some(edge), Some((entity, gap))) => Some((edge, Blocked::RunsInto { entity, gap })),
            _ => None,
        });
    let fault = || {
        let (edge, other) = found_at(list.first()?);
        let at = other.map(|o| o.0);
        Some((edge.unwrap_or(0), Blocked::Fault { at }))
    };
    let open = || {
        let (edge, other) = open_at(undecided.first()?);
        let at = other.map(|o| o.0);
        Some((edge.unwrap_or(0), Blocked::Unsettled { at }))
    };
    let (edge, why) = contact.or_else(fault).or_else(open)?;
    let mut past = kept.get(edge)?.clone();
    if let BuildError::GapPastBody { blocked, .. } = &mut past {
        *blocked = Some(why);
    }
    Some(past)
}

/// [`blocked`] of the built `body` of `parts`, whose check on `work` found `findings`. Where the check
/// found no fault and every question it left open ran short of budget, that is the refusal: the
/// edge is not to blame.
fn blocked_in(
    kept: &[BuildError],
    parts: &Assembled,
    body: &Brep,
    (findings, work): (&Findings, &Budget),
) -> Option<BuildError> {
    if kept.is_empty() || findings.is_clean() {
        return None;
    }
    if findings.list.is_empty() && findings.undecided.iter().all(Undecided::ran_short) {
        let limit = work.limit();
        return Some(BuildError::Exhausted(Exhausted { limit }));
    }
    // The file's key of each entity, made once, for a refusal alone.
    let keys = LazyCell::new(|| {
        let faces = parts.faces.iter().map(|&(k, id)| (Entity::Face(id), k));
        let edges = parts.edges.iter().map(|&(k, id)| (Entity::Edge(id), k));
        let vertices = parts
            .vertices
            .iter()
            .map(|&(k, id)| (Entity::Vertex(id), k));
        let mut keys: BTreeMap<Entity, u64> = BTreeMap::new();
        for (e, k) in faces.chain(edges).chain(vertices) {
            keys.entry(e).or_insert(k);
        }
        keys
    });
    blocked(kept, (&findings.list, &findings.undecided), |e| {
        let acc = match e {
            Entity::Edge(id) => body.edge(id)?.accuracy(),
            Entity::Vertex(id) => body.vertex(id)?.accuracy(),
            _ => None,
        };
        let entity = *keys.get(&e)?;
        Some((entity, acc.map_or(0.0, |r| r.acc.length().mm())))
    })
}

impl Assembled {
    /// The refusal of the built `body` for an edge kept with a wide gap ([`Self::kept_wide`]), where
    /// its check at import, run on `work`, is not clean: its `findings` hold a fault or an open
    /// question. `None` where it is clean or no such edge was kept, and [`BuildError::Exhausted`] where
    /// the check only ran short of `work`. A caller that checks the body itself asks this
    /// before it gives the body out; [`import`](crate::import) does.
    #[must_use]
    pub fn wide_refusal(
        &self,
        body: &Brep,
        findings: &Findings,
        work: &Budget,
    ) -> Option<BuildError> {
        blocked_in(&self.kept_wide, self, body, (findings, work))
    }
}

/// The built body of `parts`, after the import check, run on what is left of `work`.
fn finished(
    ex: &Exchange,
    body: &ImportedBody,
    body_out: Brep,
    mut parts: Assembled,
    stitch: Option<scx_stitch::StitchReport>,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<Built> {
    let body_out = joined_touching(body_out, &mut parts, cx, work)?;
    linked(&body_out, &parts)?;
    open_closed_shells(body, &body_out, &mut parts);
    // Before the check: the body stands where that ends short of its answer for want of budget.
    let beside_polygons = beside_polygons(ex, body, cx.stop, work)?;
    let findings = cx
        .metered(work, |cx| {
            scx_check::check_proved(&body_out, &parts.proofs, cx, Scope::Import)
        })
        .map_err(BuildError::Check)?;
    let sides = turned::turned_sides(body, &body_out, stitch.is_some(), &parts);
    parts.notes.extend(sides);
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
    // An edge kept past the body's size as its faces are on one surface (row PF9173) opens the
    // body only if the check is clean, nothing found and nothing left open: a refusal never becomes
    // a body with a fault, nor one whose wide edges are not known to be clear of the rest. So does one
    // kept with a gap up to a fiftieth of the body's size (#3236).
    let mut kept = core::mem::take(&mut parts.kept_on_one);
    kept.append(&mut parts.kept_wide);
    if let Some(refused) = blocked_in(&kept, &parts, &body_out, (&findings, work)) {
        return Err(refused);
    }
    parts.raised.sort_by_key(|r| r.entity);
    Ok(Built {
        entity: body.entity,
        number: body.number,
        name: body.name.clone(),
        kind: built_kind(body.kind, &body_out),
        body: body_out,
        source_solid: None,
        recognized: parts.recognized,
        raised: parts.raised,
        notes: parts.notes,
        findings,
        faces: parts.faces,
        edges: parts.edges,
        edge_repairs: parts.edge_repairs,
        vertices: parts.vertices,
        stitch,
        surfaces: None,
        unsewn: None,
        unused_numbers: parts.unused_numbers,
        read_since_0_8: parts.read_since_0_8 || beside_polygons,
        met_nesting_limit: parts.met_nesting_limit,
        old_faces: OldFaces::Counted,
        source: std::sync::Arc::clone(&body.source),
        origins: parts.origins,
        healed: BTreeSet::new(),
    })
}

/// Whether `body` lists a `FACE` of polygons, which 0.8.0 did not read, beside a face of another kind:
/// it was the sheet of some of those others then ([`old`]). Only [`Numbering::V0_8`] asks, and only then
/// is there work: each planned face is charged before it is looked at.
///
/// # Errors
///
/// [`BuildError::Exhausted`] and [`BuildError::Cancelled`].
fn beside_polygons(
    ex: &Exchange,
    body: &ImportedBody,
    stop: &Stop,
    work: &mut Budget,
) -> Result<bool> {
    stop.check().map_err(|_| BuildError::Cancelled)?;
    if body.source.numbering() != Numbering::V0_8 {
        return Ok(false);
    }
    let (mut polygons, mut others) = (false, false);
    for (k, plan) in faces_of(body).enumerate() {
        geom::poll(k, stop).map_err(|_| BuildError::Cancelled)?;
        work.charge(1).map_err(BuildError::Exhausted)?;
        if is_own_plane(ex, plan) {
            polygons = true;
        } else {
            others = true;
        }
    }
    Ok(polygons && others)
}

/// `body` with its copies of one line where it touches itself joined into one edge of four
/// fins ([`scx_stitch::join_touching`], all or nothing), the import's form of a self-touch
/// a file wrote with an `EDGE_CURVE` for each side (row PF2257; the pin glues them in every
/// Boolean, `glue_self_touching_edges`). The join is made once, where the body is built, as
/// `scx_import_sc` makes it where a record is opened, so the body given is finished. Each
/// file entity of an absorbed edge or vertex is listed against the one kept, and each joined
/// pair is noted ([`Note::CopiesJoined`]).
///
/// # Errors
///
/// [`BuildError::Stitch`]: the join ran out of `work` or was stopped, or its own method failed.
pub fn joined_touching(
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
    {
        let mut record = crate::repair::record(
            &body,
            &t.done.body,
            crate::RepairStage::JoinCopies,
            None,
            &mut parts.edge_repairs,
        );
        for (entity, edge) in &mut parts.edges {
            let target = edge_into.get(edge).copied().unwrap_or(*edge);
            record(*entity, *edge, &[target]);
            *edge = target;
        }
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
            return Err(BuildError::Unfinished {
                face: None,
                cause: FinishCause::Structure(StructureCause::ShellNotConnected { shell }),
            });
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
    let mut locals = geom::refined::Locals::default();
    let at = |reader: &mut Reader<'_>, v: u64| -> Option<Point3> {
        let p = ex.get(v)?.record("VERTEX_POINT")?.get(1)?.as_ref_id()?;
        let q = reader.point(p).ok()?;
        Some(Point3::new(q[0], q[1], q[2]))
    };
    let mut curve = |reader: &mut Reader<'_>, edge: u64, budget: &mut Budget| -> Option<Curve> {
        let g = ex.get(edge)?.record("EDGE_CURVE")?.get(3)?.as_ref_id()?;
        locals.offer(ex, reader, g, budget, stop).ok()?;
        let read = reader.curve(g).ok()?;
        geom::edge_curve(&read).ok().map(|(c, _)| c)
    };
    let mut placed = BTreeSet::new();
    let mut out: Option<Extent3d> = None;
    for (edge, ends, _) in body_edges(ex, body) {
        if ends.iter().all(|v| placed.contains(v)) {
            continue;
        }
        let Some(c) = curve(&mut reader, edge, budget) else {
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
/// recognition and the assembly all draw on `work`; with `by_0_8`, a look at what 0.8.0 read draws
/// on that ([`Reading::by_0_8`]).
fn run(
    ex: &Exchange,
    body: &ImportedBody,
    cx: &mut Cx<'_>,
    join: Option<f64>,
    outer: Option<Extent3d>,
    work: &mut Budget,
    by_0_8: Option<&mut Budget>,
) -> Result<(Brep, Assembled)> {
    uses::bounded(ex, body.entity, faces_of(body))?;
    run_under(
        ex,
        body,
        cx,
        (join, outer, None),
        Proofs::Prove,
        work,
        by_0_8,
    )
    .0
}

/// The faces of `faces`, left out of `body` by a rule that came after 0.8.0, that were faces of
/// the body until then: each that builds by itself. One with no area at all does not (its loop
/// turns neither way), so the body it is in was refused, or read as the sheet of its other faces.
///
/// # Errors
///
/// [`BuildError::Cancelled`] and [`BuildError::Exhausted`], where a face was not judged.
// perf: a build of one face for each face so left out, and the body's box once: a body without
// one pays nothing.
fn built_before(
    ex: &Exchange,
    body: &ImportedBody,
    faces: &BTreeSet<u64>,
    cx: &mut Cx<'_>,
    work: &mut Budget,
) -> Result<BTreeSet<u64>> {
    let mark = cx.scratch.owed_mark();
    let outer = corners(ex, body, allowance_of(*cx.doc, body), work, cx.stop);
    let mut built = BTreeSet::new();
    let mut seen = BTreeSet::new();
    let listed = (body.shells.iter()).flat_map(|s| s.faces.iter().map(move |f| (s, f)));
    for (k, (shell, plan)) in listed.enumerate() {
        geom::poll(k, cx.stop).map_err(|_| BuildError::Cancelled)?;
        work.charge(1).map_err(BuildError::Exhausted)?;
        // Once, in the shell that lists it first.
        if !faces.contains(&plan.entity) || !seen.insert(plan.entity) {
            continue;
        }
        let alone = sheet_of(body, vec![alone_in(shell, plan)]);
        let made = run(ex, &alone, cx, None, outer, work, None);
        cx.stop.check().map_err(|_| BuildError::Cancelled)?;
        match made {
            Ok(_) => {
                built.insert(plan.entity);
            }
            Err(BuildError::Exhausted(e)) => return Err(BuildError::Exhausted(e)),
            Err(_) => {}
        }
    }
    // Nothing of these builds is in the body.
    drop(cx.scratch.take_owed(mark));
    Ok(built)
}

/// [`run`] with the assembly's forked sites under `proofs` ([`Assembler::under`]), and
/// whether a face of the body is a spline's (where, under Defer and Sample, an edge's gap was
/// left to its fitted pcurve: `Owed::StepEdgeGap`), refused or not. `both_ways` has the voids given
/// once of those listed again the other way round ([`Assembler::facing_both_ways`]).
fn run_under(
    ex: &Exchange,
    body: &ImportedBody,
    cx: &mut Cx<'_>,
    (join, outer, both_ways): (Option<f64>, Option<Extent3d>, Option<&BTreeSet<usize>>),
    proofs: Proofs,
    work: &mut Budget,
    by_0_8: Option<&mut Budget>,
) -> (Result<(Brep, Assembled)>, bool) {
    let mut spline = false;
    let made = (|| {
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
            locals: geom::refined::Locals::default(),
            asm: {
                let asm = Assembler::new(
                    cx.doc,
                    body.kind,
                    body.context.uncertainty,
                    body.proved_to,
                    shells,
                    join,
                )
                .under(proofs)
                .facing_both_ways(both_ways.cloned().unwrap_or_default());
                let asm = match outer {
                    Some(o) => asm.within_body(o),
                    None => asm,
                };
                if body.source.is_as_in_0_8() {
                    asm.by_rules_of_0_8()
                } else {
                    asm
                }
            },
            joins: Joins::default(),
            left: BTreeSet::new(),
            poly_sides: BTreeMap::new(),
            next_side: past_last_entity(ex),
            short_side: f64::INFINITY,
            by_0_8,
        };
        b.joins(body, cx.doc.resolution().zone().mm(), work, cx.stop)?;
        // A side of a spline may be closed, joined or made a pole within the body's allowance,
        // lowered as the gaps' reach is where an edge is shorter than twice it (PF2387's feature
        // reach): moved further than that it would stand an edge off its face by more than the
        // edge is long, and the edge would be taken for no edge (PF2030). Another kind it is
        // only within the zone (#4145); 0.8.0 knew the one limit.
        let zone = cx.doc.resolution().zone().mm();
        let shortest = b.shortest_edge(body).min(b.short_side);
        let within = feature_reach(b.asm.allowance(), shortest, zone);
        let accuracy = Accuracy::new(Length::from_mm(within)).ok_or(BuildError::Pending {
            entity: body.entity,
            waits: Waits::OtherSurface,
        })?;
        let kind = if body.source.is_as_in_0_8() {
            within
        } else {
            zone
        };
        // A spline that meets itself both ways is closed both ways (#4953); 0.8.0 left it open.
        let ends = if body.source.is_as_in_0_8() {
            geom::Ends::OneWay
        } else {
            geom::Ends::EACH
        };
        let mut hull = b.hull(body, work, cx.stop)?;
        // A sewn body never had the faces left out: the stitch takes out a face that its own
        // edges cover.
        // Only the numbers of 0.8.0 ask.
        let asked = body.source.numbering() == Numbering::V0_8;
        let counted = if asked && join.is_none() && !b.joins.numbered.is_empty() {
            built_before(ex, body, &b.joins.numbered, cx, work)?
        } else {
            BTreeSet::new()
        };
        if counted.len() < b.joins.numbered.len() {
            // One of no area, for which 0.8.0 refused the body, or one of a body to sew.
            b.asm.read_since_0_8();
        }
        // The shells of faces to sew, one each, whose face is left out.
        let mut empty = BTreeSet::new();
        // The place in the file of each face given to the assembler, in the order given.
        let mut places = Vec::new();
        for (k, shell) in body.shells.iter().enumerate() {
            let gone = |p: &FacePlan| b.joins.dropped.contains(&p.entity);
            if join.is_some() && !shell.faces.is_empty() && !b.joins.dropped.is_empty() {
                cx.stop.check().map_err(|_| BuildError::Cancelled)?;
                (work.charge(shell.faces.len() as u64)).map_err(BuildError::Exhausted)?;
                if shell.faces.iter().all(gone) {
                    // 0.8.0 kept the shell, without a face.
                    b.asm.read_since_0_8();
                    if body.source.is_as_in_0_8() {
                        continue;
                    }
                    empty.insert(k);
                    continue;
                }
            }
            // A face on either half of a whole revolved conic waits until its shell is
            // read; its half is then decided with the shell's other faces, before it is made
            // or the shell turned (row PF5745). The others are added as read.
            let mut seen = Vec::new();
            let mut waiting = Vec::new();
            for plan in &shell.faces {
                if b.joins.dropped.contains(&plan.entity) {
                    if counted.contains(&plan.entity) {
                        b.asm.number_unused();
                    }
                    continue;
                }
                let mut rec = geom::Recognize {
                    accuracy,
                    kind,
                    rims: Vec::new(),
                    ends,
                    hull: hull.as_mut(),
                    budget: &mut *work,
                    stop: cx.stop,
                };
                match b.face(plan, k, &mut rec)? {
                    Read::Made(f) => {
                        seen.push(Seen::of(f.entity, &f.bounds, Some(&f.surface), f.natural));
                        b.asm.add_face(f);
                        places.push(plan.place);
                    }
                    Read::Either(either) => {
                        let (part, _) = &*either;
                        seen.push(Seen {
                            lies: Lies::Halves(part.surface),
                            ..Seen::of(part.id, &part.loops, None, part.natural)
                        });
                        waiting.push((either, plan.place));
                    }
                }
            }
            let mut mids = Vec::with_capacity(waiting.len());
            for (w, _) in &waiting {
                let mut rec = geom::Recognize {
                    accuracy,
                    kind,
                    rims: Vec::new(),
                    ends,
                    hull: hull.as_mut(),
                    budget: &mut *work,
                    stop: cx.stop,
                };
                mids.push(b.half(&seen, &w.0, &w.1, shell, &mut rec)?);
            }
            for ((either, place), mid) in waiting.into_iter().zip(mids) {
                let mut rec = geom::Recognize {
                    accuracy,
                    kind,
                    rims: Vec::new(),
                    ends,
                    hull: hull.as_mut(),
                    budget: &mut *work,
                    stop: cx.stop,
                };
                let f = b.surfaced(either.0, mid, &mut rec)?;
                b.asm.add_face(f);
                places.push(place);
            }
        }
        b.asm.leave_out_shells(&empty, work, cx.stop)?;
        for owed in b.owed.drain(..) {
            cx.scratch.owe(owed, None);
        }
        for (&entity, &count) in b.reader.unused_points() {
            b.asm.note(Note::UnusedControlPoints { entity, count });
        }
        for entity in b.reader.unread_associated() {
            b.asm.note(Note::AssociatedUnread { entity });
        }
        spline = b.asm.has_spline_face();
        let finished = b.asm.finish_on(cx, work);
        // A step that saw the stop may have decided short of its answer (a join left unmade, a
        // sign not refined), so a stopped build has no body, whatever the finish gave (the pin's
        // `read_at`, #25377).
        if cx.stop.is_set() {
            return Err(BuildError::Cancelled);
        }
        let (made, mut parts) = finished?;
        if let Some([face, beside]) = slivers::on_one_side(&made, &mut parts, &b.left, cx, work)? {
            return Err(BuildError::Folded { face, beside });
        }
        parts.met_nesting_limit = b.reader.met_nesting_limit();
        for (k, o) in parts.origins.iter_mut().enumerate() {
            geom::poll(k, cx.stop).map_err(|_| BuildError::Cancelled)?;
            work.charge(1).map_err(BuildError::Exhausted)?;
            // Every one is of a face given.
            o.place = places.get(o.place).copied().unwrap_or(usize::MAX);
        }
        Ok((made, parts))
    })();
    (made, spline)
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
/// `cx.stop` returns [`BuildError::Cancelled`]. A surface model whose closed shells
/// touch along edges they share is one body here, and refused: [`build_bodies`] makes a body of
/// each.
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
    let made = on_body_budget(ex, body, cx, |cx, work, by_0_8| {
        as_asked(ex, body, opts, cx, work, by_0_8)
    });
    let made = or_instead(ex, body, made, opts, cx)?;
    old::numbered(ex, body, opts, made, cx)
}

/// [`build_body`] without a look at which faces 0.8.0 numbered ([`old`]), nor at whether it is
/// needed: for a caller that looks in any case.
fn unnumbered(
    ex: &Exchange,
    body: &ImportedBody,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> Result<Built> {
    let made = on_one_budget(cx, |cx, work| as_asked(ex, body, opts, cx, work, None));
    or_instead(ex, body, made, opts, cx)
}

/// `body` built, its gaps closed where `opts` asks for that.
fn as_asked(
    ex: &Exchange,
    body: &ImportedBody,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
    work: &mut Budget,
    by_0_8: Option<&mut Budget>,
) -> Result<Built> {
    if opts.close_gaps {
        closing(ex, body, cx, work, by_0_8)
    } else {
        as_written(ex, body, cx, work, by_0_8)
    }
}

/// `made` of `body`, healed where `opts` asks for that, or [`instead`] of one refused.
fn or_instead(
    ex: &Exchange,
    body: &ImportedBody,
    made: Result<Built>,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> Result<Built> {
    match made {
        Err(refused) => instead(ex, body, refused, opts, cx),
        Ok(b) => Ok(healed(b, opts, cx)),
    }
}

/// What `opts` asks for in place of `body`, refused for `why`: its faces as surfaces, or nothing. As
/// [`unnumbered`].
fn instead(
    ex: &Exchange,
    body: &ImportedBody,
    why: BuildError,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> Result<Built> {
    if !opts.surfaces_of_refused || cx.stop.is_set() {
        return Err(why);
    }
    let made = on_one_budget(cx, |cx, work| {
        as_surfaces(ex, body, why, cx, work, &mut false)
    });
    made.map(|b| healed(b, opts, cx))
}

fn healed(b: Built, opts: &ReadOptions, cx: &mut Cx<'_>) -> Built {
    if opts.heal {
        crate::heal::healed(b, cx)
    } else {
        b
    }
}

/// `body` built as [`import`] builds it, where that may be several bodies: a surface model whose
/// closed shells touch along edges they share has one of each, and any other body is given as
/// [`build_body`] makes it. For callers that build body by body.
///
/// A shell that lies in another and is written the other way round is that one's hollow. The two are
/// one body, which is refused where they share an edge ([`Waits::NonManifold`]), or comes in as
/// surfaces where [`ReadOptions::surfaces_of_refused`] asks for them. Where they share none, and only
/// a third shell ties them together, the inner one is taken out if its faces point inward and those
/// of the shell round it outward. Written the other way, both inside out, they are a solid each in
/// one body, and nothing is taken out ([`Note::ClosedShellWithin`]). Whether one shell lies in
/// another that faces the same way, or crosses it, is not told: the bodies may hold the same space
/// twice, and [`BuiltBodies::warnings`] says so.
///
/// Where the budget ends before each shell is built and the hollows among them are found, no shell is
/// a body of its own, as it may be another's hollow: the model is one body, refused as [`ErrorKind::Exhausted`], or its faces as
/// surfaces. So it is, as [`BuildError::Cancelled`], where `cx.stop` is set meanwhile. A shell
/// refused for what the file says of it is left out, and the others are built.
///
/// Each of several bodies has the numbers of its shells ([`crate::BodySource::numbers`]). Under
/// [`Numbering::V0_8`] the first has `body`'s number and the others are
/// [`ImportedBody::UNNUMBERED`]; `import` numbers them past all others. The model's placements are
/// those of each.
pub fn build_bodies<'a>(
    ex: &Exchange,
    body: &'a ImportedBody,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> BuiltBodies<'a> {
    if skeleton::touching(ex, body, cx.stop) {
        let number = |k: usize| match k {
            0 => body.number,
            _ => ImportedBody::UNNUMBERED,
        };
        return nested::split(ex, body, number, opts, cx);
    }
    let made = build_body(ex, body, opts, cx);
    BuiltBodies::one(body, made)
}

/// Reads `ex`, builds each body it lists, once, those of the layers of composite parts
/// ([`Import::layers`]) and of its construction geometry ([`Import::construction`]) among them,
/// and reads each mesh it lists. A body that
/// cannot be built is [`Unbuilt`] with its cause, and the rest are built, until `cx.stop` is
/// set: every body after that is [`BuildError::Cancelled`] without being started, and every mesh
/// cancelled too. The report's [`raised`](crate::ImportReport::raised) holds every built body's
/// raises in entity order.
///
/// # Errors
///
/// [`StepError`] where the read refuses the file.
pub fn import(
    ex: &Exchange,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> core::result::Result<Import, StepError> {
    import_on(ex, opts, cx, None)
}

/// As [`import`], with independent bodies built by the caller's executor.
/// Each gets its own scratch space and the same settings, budget per body,
/// document and cancellation token. The results are collected in file order, and
/// what each scratch counted is added to the caller's: the work charged, the work
/// no report carries and the step budgets that ran out.
///
/// Already running builds poll the stop independently, so a stop on the way can
/// leave a later body built beside an earlier one that is
/// [`BuildError::Cancelled`].
///
/// # Errors
///
/// As [`import`]. A failed body is reported in the corresponding unbuilt list.
pub fn import_with_executor(
    ex: &Exchange,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
    executor: &dyn crate::Executor,
) -> core::result::Result<Import, StepError> {
    import_on(ex, opts, cx, Some(executor))
}

fn import_on(
    ex: &Exchange,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
    executor: Option<&dyn crate::Executor>,
) -> core::result::Result<Import, StepError> {
    let (presentation, used) = crate::presentation::read(ex);
    let Whole {
        mut read,
        holding,
        taken: crate::unused::Taken { looks, .. },
        past,
        ..
    } = read_with(ex, opts, None, used)?;
    let mut raised = Vec::new();
    let said = read.report.warnings.iter();
    let apart: BTreeSet<u64> = said
        .filter_map(|w| match w {
            ImportWarning::ClosedShellsApart { model, .. } => Some(*model),
            _ => None,
        })
        .collect();
    let mut said = Vec::new();
    let lists = [&read.bodies, &read.layers, &read.construction];
    let numbers = lists.into_iter().flatten().map(|b| b.number + 1);
    let end = numbers.max().unwrap_or_default();
    // For the models 0.8.0 read, and for those of several types, which it skipped.
    let mut past = [past.unwrap_or(end), end];
    let mut all = |bodies: &[ImportedBody]| {
        // The number of the second shell of each model whose shells touch, for `Numbering::V0_8`
        // (under the file's lists each shell has its own): past the bodies 0.8.0 read, or for one
        // it skipped past all others (`read::number_by_turn`). So no other body's number changes,
        // and a shell's does not depend on what is made of it.
        let work: Vec<(&ImportedBody, Option<usize>)> = bodies
            .iter()
            .map(|b| {
                let second = skeleton::touching(ex, b, cx.stop).then(|| {
                    let several = ex.get(b.entity).is_some_and(skeleton::is_apart);
                    let [read, skipped] = &mut past;
                    let past = if several { skipped } else { read };
                    let second = *past;
                    *past += b.shells.len() - 1;
                    second
                });
                (b, second)
            })
            .collect();
        let mut every: Vec<BuiltBodies<'_>> = Vec::with_capacity(work.len());
        if let Some(pool) = executor.filter(|_| work.len() > 1 && !cx.stop.is_set()) {
            // perf: no shared mutable assembler or caches. Each slot is
            // consumed exactly once, including with a partial executor.
            let limits = cx.scratch.limits();
            let make = |&(body, second): &(_, Option<usize>)| {
                let mut scratch = scx_brep::op::Scratch::with_limits(limits);
                let mut local = Cx::new(cx.doc, cx.settings, &mut scratch, cx.stop, cx.trace);
                let made = build_one(ex, body, second, opts, &mut local);
                (
                    made,
                    scratch.charged(),
                    scratch.unreported(),
                    scratch.overruns(),
                )
            };
            let slots: Vec<_> = work.iter().map(|_| OnceLock::new()).collect();
            pool.scope(work.len(), &|i| {
                if let Some((slot, body)) = slots.get(i).zip(work.get(i)) {
                    slot.get_or_init(|| make(body));
                }
            });
            for (slot, body) in slots.into_iter().zip(&work) {
                let (made, charged, unreported, overruns) =
                    slot.into_inner().unwrap_or_else(|| make(body));
                cx.scratch.note_charged(charged);
                cx.scratch.note_unreported(unreported);
                cx.scratch.note_overruns(overruns);
                every.push(made);
            }
        } else {
            for (body, second) in work {
                every.push(build_one(ex, body, second, opts, cx));
            }
        }
        let mut each = Vec::with_capacity(every.len());
        for of_one in every {
            said.extend(of_one.warnings);
            each.extend(of_one.bodies);
        }
        each.sort_by_key(|(body, _)| body.number);
        let (mut built, mut unbuilt, mut pieces) = (Vec::new(), Vec::new(), Vec::new());
        for (body, made) in each {
            if apart.contains(&body.entity) {
                said.extend(nested::left_out(&body, &made));
            }
            match made {
                Ok(b) => {
                    raised.extend(b.raised.iter().copied());
                    said.extend(b.notes.iter().filter_map(|n| match *n {
                        Note::HollowOnWall { face, wall } => Some(ImportWarning::HollowOnWall {
                            body: b.entity,
                            face,
                            wall,
                        }),
                        _ => None,
                    }));
                    built.push(b);
                }
                Err(why) => unbuilt.push(Unbuilt {
                    entity: body.entity,
                    why,
                }),
            }
            if let Cow::Owned(piece) = body {
                pieces.push(piece);
            }
        }
        (built, unbuilt, pieces)
    };
    let (built, unbuilt, of_parts) = all(&read.bodies);
    let (layers, layers_unbuilt, of_layers) = all(&read.layers);
    let (construction, construction_unbuilt, of_construction) = all(&read.construction);
    raised.sort_by_key(|r: &Raise| r.entity);
    let mut meshes = Vec::new();
    if !read.meshes.is_empty() {
        let mut reads = Reads::new(ex, cx.doc, cx.stop, &presentation, opts);
        if reads.fail(&read.meshes, &holding) {
            // What was left out for a solid or set that does not read is listed and placed too.
            read = read_with(ex, opts, Some(&mut reads), looks)?.read;
        }
        meshes = reads.of(&read.meshes);
    }
    if !of_construction.is_empty() {
        let mut numbers: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
        for b in &of_construction {
            numbers.entry(b.entity).or_default().push(b.number);
        }
        // One list for every use of an entity, as the read has them.
        let numbers: BTreeMap<u64, std::sync::Arc<[usize]>> =
            numbers.into_iter().map(|(e, n)| (e, n.into())).collect();
        for item in &mut read.products.construction {
            if let Some(numbers) = numbers.get(&item.entity) {
                item.numbers = std::sync::Arc::clone(numbers);
            }
        }
    }
    put_apart(&mut read.bodies, of_parts);
    put_apart(&mut read.layers, of_layers);
    put_apart(&mut read.construction, of_construction);
    read.report.raised = raised;
    let (curves, left_out) = crate::curves::make(ex, &read.curves, cx);
    read.report.warnings.extend(left_out);
    read.report.warnings.extend(said);
    Ok(Import {
        read,
        presentation,
        built,
        unbuilt,
        meshes,
        layers,
        layers_unbuilt,
        construction,
        construction_unbuilt,
        curves,
    })
}

/// The body or bodies of `body` for [`import_on`], none started once `cx.stop` is set. Where its
/// shells touch, `second` is the number of the second.
fn build_one<'a>(
    ex: &Exchange,
    body: &'a ImportedBody,
    second: Option<usize>,
    opts: &ReadOptions,
    cx: &mut Cx<'_>,
) -> BuiltBodies<'a> {
    if let Some(second) = second {
        let number = |k: usize| k.checked_sub(1).map_or(body.number, |k| second + k);
        return nested::split(ex, body, number, opts, cx);
    }
    let made = if cx.stop.is_set() {
        Err(BuildError::Cancelled)
    } else {
        build_body(ex, body, opts, cx)
    };
    BuiltBodies::one(body, made)
}

/// Puts the bodies `pieces` in `list` for those of the same models, in the order of the numbers.
fn put_apart(list: &mut Vec<ImportedBody>, pieces: Vec<ImportedBody>) {
    if pieces.is_empty() {
        return;
    }
    let models: BTreeSet<u64> = pieces.iter().map(|b| b.entity).collect();
    list.retain(|b| !models.contains(&b.entity));
    list.extend(pieces);
    list.sort_by_key(|b| b.number);
}

/// The first id past every entity of `ex` (one past the largest; `u64::MAX` where the largest
/// is that).
fn past_last_entity(ex: &Exchange) -> u64 {
    ex.last_id().map_or(1, |id| id.saturating_add(1))
}

/// Gives `on` each `EDGE_LOOP` of `body` with the face it bounds, in the file's order: its
/// `EDGE_CURVE`s, each with its `ORIENTED_EDGE` orientation, `None` where that is not one. Each
/// loop is read by itself, whatever else bounds the face. A reference the walk cannot follow is
/// skipped; the build reads it and refuses it.
///
/// A face listed again is walked once, and a loop that bounds many faces is read only where
/// `wanted`, given the face and the `EDGE_LOOP`, says so: a file names either again in a few
/// bytes.
fn each_edge_loop(
    ex: &Exchange,
    body: &ImportedBody,
    mut wanted: impl FnMut(u64, u64) -> bool,
    mut on: impl FnMut(u64, &[(u64, Option<bool>)]),
) {
    for (face, bound) in bounds_of(ex, body) {
        let Some((id, lp)) = loop_of(ex, bound) else {
            continue;
        };
        if wanted(face, id) {
            let uses: Vec<_> = uses_of(ex, lp).collect();
            on(face, &uses);
        }
    }
}

/// The list at `i` of a record's `params`; empty where there is none.
fn listed(params: &[scx_p21::Param], i: usize) -> &[scx_p21::Param] {
    let list = params.get(i).and_then(scx_p21::Param::as_list);
    list.unwrap_or_default()
}

/// What the faces of `body` list as their bounds, each with the face, in the file's order; a face
/// listed again is walked once. Nothing is read before it is asked for.
fn bounds_of<'a>(
    ex: &'a Exchange,
    body: &'a ImportedBody,
) -> impl Iterator<Item = (u64, &'a scx_p21::Param)> {
    let mut faces = BTreeSet::new();
    (body.shells.iter().flat_map(|s| &s.faces))
        .filter(move |plan| faces.insert(plan.entity))
        .filter_map(|plan| {
            let f = ex.get(plan.entity)?;
            let fp = f
                .record("ADVANCED_FACE")
                .or_else(|| f.record("FACE_SURFACE"))?;
            Some((plan.entity, fp))
        })
        .flat_map(|(face, fp)| listed(fp, 1).iter().map(move |b| (face, b)))
}

/// The `EDGE_LOOP` of the face bound `bound` names, by its number, and its parameters.
fn loop_of<'a>(ex: &'a Exchange, bound: &scx_p21::Param) -> Option<(u64, &'a [scx_p21::Param])> {
    let be = ex.get(bound.as_ref_id()?)?;
    let bp = be
        .record("FACE_OUTER_BOUND")
        .or_else(|| be.record("FACE_BOUND"))?;
    let id = bp.get(1)?.as_ref_id()?;
    Some((id, ex.get(id)?.record("EDGE_LOOP")?))
}

/// The `EDGE_CURVE`s an `EDGE_LOOP` of parameters `lp` lists, each with its `ORIENTED_EDGE`
/// orientation, `None` where that is not one.
fn uses_of<'a>(
    ex: &'a Exchange,
    lp: &'a [scx_p21::Param],
) -> impl Iterator<Item = (u64, Option<bool>)> + 'a {
    listed(lp, 1).iter().filter_map(|use_| {
        let oe = ex.get(use_.as_ref_id()?)?;
        let op = oe
            .record("ORIENTED_EDGE")
            .or_else(|| oe.record("SEAM_EDGE"))?;
        let way = op.get(4).and_then(scx_p21::Param::as_bool);
        Some((op.get(3)?.as_ref_id()?, way))
    })
}

/// The `EDGE_CURVE`s of `body`, each once, in the order its faces list them, with their two
/// `VERTEX_POINT`s and `same_sense`. A reference the walk cannot follow is skipped, and so is a
/// use without an orientation; the build reads it and refuses it.
fn body_edges(ex: &Exchange, body: &ImportedBody) -> Vec<(u64, [u64; 2], bool)> {
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    // A loop that bounds another face too has no edge not seen.
    let mut loops = BTreeSet::new();
    let first = |_, l| loops.insert(l);
    each_edge_loop(ex, body, first, |_, uses| {
        for &(ec, _) in uses.iter().filter(|(_, way)| way.is_some()) {
            let edge = ex.get(ec).and_then(|e| {
                let p = e.record("EDGE_CURVE")?;
                let ends = [p.get(1)?.as_ref_id()?, p.get(2)?.as_ref_id()?];
                Some((ec, ends, p.get(4)?.as_bool()?))
            });
            if let Some(e) = edge
                && seen.insert(ec)
            {
                out.push(e);
            }
        }
    });
    out
}

/// The `VERTEX_POINT`s the edges of the faces `kept` of `body` end at. Each of their loops is read
/// once, however many of them it bounds; a loop only of faces not kept is not read.
///
/// # Errors
///
/// [`Stopped`](scx_num::budget::Stopped) once `stop` is set.
fn edge_ends(
    ex: &Exchange,
    body: &ImportedBody,
    kept: &BTreeSet<u64>,
    stop: &Stop,
) -> core::result::Result<BTreeSet<u64>, scx_num::budget::Stopped> {
    let mut ends = BTreeSet::new();
    let mut loops = BTreeSet::new();
    // Whether the face is kept is asked first: a loop met on a dropped one is still to be read.
    let wanted = |face, l| !stop.is_set() && kept.contains(&face) && loops.insert(l);
    each_edge_loop(ex, body, wanted, |_, uses| {
        for (i, &(ec, _)) in uses.iter().enumerate() {
            if geom::poll(i, stop).is_err() {
                return;
            }
            let at = ex.get(ec).and_then(|e| {
                let p = e.record("EDGE_CURVE")?;
                Some([p.get(1)?.as_ref_id()?, p.get(2)?.as_ref_id()?])
            });
            ends.extend(at.into_iter().flatten());
        }
    });
    // A set stop stays set.
    stop.check()?;
    Ok(ends)
}

/// The points of the sides of a clamped B-spline surface whose control points are all one
/// point, as the file writes them (so the side is that point, whatever its weights); none for
/// any other surface.
fn collapsed_sides(s: &scx_p21::part42::geom::Surface) -> Vec<Point3> {
    let scx_p21::part42::geom::Surface::BSpline(b) = s else {
        return Vec::new();
    };
    let clamped = |m: &[usize], degree: usize| {
        m.first() == Some(&(degree + 1)) && m.last() == Some(&(degree + 1))
    };
    let mut sides: Vec<Vec<[f64; 3]>> = Vec::new();
    if clamped(&b.u_multiplicities, b.u_degree) {
        sides.extend(b.points.first().cloned());
        sides.extend(b.points.last().cloned());
    }
    if clamped(&b.v_multiplicities, b.v_degree) {
        sides.push(b.points.iter().filter_map(|r| r.first().copied()).collect());
        sides.push(b.points.iter().filter_map(|r| r.last().copied()).collect());
    }
    sides
        .into_iter()
        .filter_map(|side| {
            let first = *side.first()?;
            side.iter()
                .all(|q| *q == first)
                .then(|| Point3::new(first[0], first[1], first[2]))
        })
        .collect()
}

/// Each `EDGE_LOOP` of face `face`, as the `VERTEX_POINT`s each use runs from and to (its
/// `ORIENTED_EDGE`'s orientation and its `EDGE_CURVE`'s ends); a use that cannot be read
/// here leaves its loop out. `wanted` is asked of each `EDGE_LOOP`, and one it does not want is
/// not read.
fn face_loops(ex: &Exchange, face: u64, mut wanted: impl FnMut(u64) -> bool) -> Vec<Vec<[u64; 2]>> {
    let list = |p: &[scx_p21::Param], i: usize| {
        p.get(i)
            .and_then(scx_p21::Param::as_list)
            .into_iter()
            .flatten()
            .filter_map(scx_p21::Param::as_ref_id)
            .collect::<Vec<_>>()
    };
    let Some(fp) = ex.get(face).and_then(|f| {
        f.record("ADVANCED_FACE")
            .or_else(|| f.record("FACE_SURFACE"))
    }) else {
        return Vec::new();
    };
    list(fp, 1)
        .into_iter()
        .filter_map(|bid| {
            let be = ex.get(bid)?;
            let bp = be
                .record("FACE_OUTER_BOUND")
                .or_else(|| be.record("FACE_BOUND"))?;
            let lid = bp.get(1)?.as_ref_id()?;
            let lp = ex.get(lid)?.record("EDGE_LOOP")?;
            if !wanted(lid) {
                return None;
            }
            list(lp, 1)
                .into_iter()
                .map(|oid| {
                    let op = ex.get(oid).and_then(|oe| {
                        oe.record("ORIENTED_EDGE")
                            .or_else(|| oe.record("SEAM_EDGE"))
                    })?;
                    let p = ex.get(op.get(3)?.as_ref_id()?)?.record("EDGE_CURVE")?;
                    let ends = [p.get(1)?.as_ref_id()?, p.get(2)?.as_ref_id()?];
                    Some(if op.get(4)?.as_bool()? {
                        ends
                    } else {
                        [ends[1], ends[0]]
                    })
                })
                .collect()
        })
        .collect()
}

/// Vertices of the file made one, and edges dropped, before any edge is made
/// ([`Reading::joins`]).
#[derive(Default)]
struct Joins {
    /// The joined `VERTEX_POINT`s; the key of their vertex is the lowest of the set.
    root: Sets<u64>,
    /// The `EDGE_CURVE`s collapsed to their one vertex, which no loop uses.
    collapsed: BTreeSet<u64>,
    /// The `EDGE_CURVE`s on a `LINE` whose two ends the file writes at one point: of no length,
    /// each left out with the narrow face it bounds or by itself ([`Reading::no_length`]).
    no_length: BTreeSet<u64>,
    /// The faces left out as slivers ([`Reading::slivers`]).
    dropped: BTreeSet<u64>,
    /// Those of [`Self::dropped`] left out by a rule that came after 0.8.0: the number of one
    /// that was built until then stays unused ([`built_before`], [`Built::face_numbers`]).
    numbered: BTreeSet<u64>,
    /// Each `EDGE_CURVE` of a sliver made one with its pair's other: that edge, and whether
    /// it runs against it ([`Reading::slivers`]).
    merged: BTreeMap<u64, (u64, bool)>,
    /// Each `EDGE_CURVE` left out with the face between it and a chain of others
    /// ([`Reading::chained_slivers`]): those, from its start to its end, each with whether it
    /// runs against it. None of them is a key here or in [`Self::merged`].
    chained: BTreeMap<u64, Vec<(u64, bool)>>,
    /// The closed `EDGE_CURVE`s at the ends of walls left out ([`Reading::hairpins`]): left
    /// out of every loop, except an outer bound of nothing else, which stays whole.
    cut: BTreeSet<u64>,
    /// The `EDGE_CURVE`s that are only the short piece of a closed curve between two vertices near
    /// each other ([`Reading::rounds`]): no edge of a face that makes the two one.
    short: BTreeSet<u64>,
    /// Those of [`Self::short`] a face lost ([`Reading::lost_in_join`]), each noted once.
    lost: BTreeSet<u64>,
    /// Whether the faces joined to each loop asked about leave no border, by the loop's place in
    /// the body's ([`slivers::FileFaces`]).
    closed: BTreeMap<usize, bool>,
    /// The `CARTESIAN_POINT`s at the ends of `POLY_LOOP` sides thinner than the resolution, each
    /// with the one whose corner it is ([`Reading::short_sides`]).
    corners: BTreeMap<u64, u64>,
    /// What was joined, in the body's order.
    notes: Vec<Note>,
}

impl Joins {
    fn find(&self, k: u64) -> u64 {
        self.root.root(k)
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
        self.root.join(a, z)
    }
}

/// What an edge is of its closed curve, cut at two vertices near each other.
enum Round {
    /// Proved at most twice as long as the two are apart, and the rest of the curve is not.
    Short,
    /// The rest is proved that short, and the edge is not.
    Whole,
    /// Neither, or both.
    Unproved,
}

/// How narrow the length of a piece is asked, as a part of its limit.
const LENGTH_WIDTH: f64 = 1.0 / 1_048_576.0;

/// Whether `curve`, which closes, is proved at most `limit` long from `from` forward to `to`: its
/// pieces before and after its joint together, with what the joint leaves open. `None` where the
/// question was cut short or a length cannot be read.
fn short_run(
    curve: &Curve,
    [from, to]: [f64; 2],
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<bool> {
    let (pieces, open) = match curve.domain() {
        ParamDomain::Periodic { period, .. } => {
            let run = (to - from).rem_euclid(period);
            ([Some((from, from + run)), None], 0.0)
        }
        ParamDomain::Bounded(whole) if from > to => {
            let open = (curve.point(whole.min()) - curve.point(whole.max())).length();
            (
                [Some((from, whole.max())), Some((whole.min(), to))],
                open.next_up(),
            )
        }
        ParamDomain::Bounded(_) => ([Some((from, to)), None], 0.0),
        _ => return None,
    };
    // Each piece gets what those before it left of the limit.
    let mut left = limit - open;
    for (lo, hi) in pieces.into_iter().flatten().filter(|(lo, hi)| lo < hi) {
        if left <= 0.0 {
            return Some(false);
        }
        let piece = Extent1d::new(lo, hi)?;
        let width = limit * LENGTH_WIDTH;
        let Some(length) = curve.length_up_to(piece, left, width, budget, stop).ok()? else {
            return Some(false);
        };
        left = (left - length.upper).next_down();
    }
    Some(left >= 0.0)
}

impl Reading<'_> {
    /// The rule the parents of the body's scaled replicas are read by.
    fn replicas(&self) -> geom::Replicas {
        if self.body.source.is_as_in_0_8() {
            geom::Replicas::AsStated
        } else {
            geom::Replicas::InTheirUnits
        }
    }

    /// What the file's edges and faces are before any is made. A rule added here changes which faces
    /// the body has, so 0.8.0 must not have it: see `old`.
    ///
    /// The vertices of `body` made one before any edge is made, decided over the whole body so
    /// that the order in which faces use them does not matter, each join noted:
    ///
    /// - An `EDGE_CURVE` whose two `VERTEX_POINT`s are written at one point (their coordinates
    ///   equal) is closed on one vertex (the pin's `Builder::edge` with `at_one_point` and
    ///   `meet`, solidcraft#18784, PF1122): a full circle or a closed spline so written is the
    ///   whole curve, as when the file writes that vertex once ([`Note::EndsJoined`]). On a
    ///   `LINE` such an edge, or one on one vertex, has no length: no loop uses it
    ///   ([`Reading::no_length`], [`Note::EdgeCollapsed`]).
    /// - An `EDGE_CURVE` whose certified length is below the body's shortest edge (the document's
    ///   `zone`, less the rounding of its ends' coordinates) is no edge at its resolution, and the
    ///   body check refuses it; it takes one of exactly the zone (#4951). Its two vertices are made
    ///   one and no loop uses it ([`Note::EdgeCollapsed`], PF1121, 12-05 ruling). The pin keeps such
    ///   an edge at the file's tolerance and its healer takes it out. An edge from there up stays,
    ///   however far under the file's stated uncertainty (a round thinner than it is still that
    ///   round). A loop of nothing else is refused ([`Reading::face`]).
    ///
    /// - Two `VERTEX_POINT`s written at one point where one use of a loop ends and the next
    ///   starts, at a side of the face's B-spline surface that is one point by its control
    ///   points ([`Reading::pole_joints`], [`Note::JoinedAtPole`], PF3204).
    ///
    /// - The two points of a `POLY_LOOP` side thinner than the resolution ([`Reading::short_sides`],
    ///   #4849).
    ///
    /// Nothing else is joined: two vertices at one point that no edge closes on stay two (R3).
    /// An edge whose length the budget leaves unsettled, or whose curve or feet cannot be
    /// read here, is left to the build.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] and [`BuildError::Cancelled`]: which faces go is then not known.
    fn joins(
        &mut self,
        body: &ImportedBody,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<()> {
        let edges = body_edges(self.ex, body);
        if !body.source.is_as_in_0_8() {
            self.whole_rims(&edges, budget, stop)?;
        }
        for &(edge, [a, z], same) in &edges {
            if a == z {
                if no_length::on_line(self.ex, edge) {
                    self.joins.no_length.insert(edge);
                }
                continue;
            }
            let (Some(pa), Some(pz)) = (self.vertex_at(a), self.vertex_at(z)) else {
                continue;
            };
            if pa == pz {
                if no_length::on_line(self.ex, edge) {
                    self.joins.no_length.insert(edge);
                }
                if self.joins.join(a, z) {
                    self.joins.notes.push(Note::EndsJoined {
                        edge,
                        vertices: [a, z],
                    });
                }
            } else if (pa - pz).length() <= zone
                && self.is_no_edge(edge, [pa, pz], same, zone, budget, stop)
            {
                self.joins.join(a, z);
                self.joins.collapsed.insert(edge);
                self.joins.notes.push(Note::EdgeCollapsed {
                    edge,
                    vertices: [a, z],
                });
            }
        }
        self.pole_joints(body, budget, stop);
        let faces = slivers::file_faces(self.ex, body);
        // Asked of the file as it is, so that no sliver's answer hangs on another's.
        let wrong = self.left_by_loops(body);
        self.slivers(&faces, &wrong, zone, budget, stop);
        let allowance = self.asm.allowance();
        self.lenses(&faces, allowance, zone, budget, stop);
        self.hairpins(&faces, allowance, budget, stop);
        if body.source.is_as_in_0_8() {
            // A search above that ended early only kept its face.
            stop.check().map_err(|_| BuildError::Cancelled)?;
            budget.charge(0).map_err(BuildError::Exhausted)?;
        } else {
            self.chained_slivers(&faces, zone, budget, stop)?;
        }
        self.no_length(body);
        if !body.source.is_as_in_0_8() {
            self.rounds(&edges, budget, stop)?;
            self.short_sides(body, &mut |work| {
                stop.check().map_err(|_| BuildError::Cancelled)?;
                budget.charge(work).map_err(BuildError::Exhausted)
            })?;
            // Faces read one by one, as surfaces, need not bound anything.
            if !self.asm.joins_near() {
                self.left = self.joins.left_by_slivers(budget, stop)?;
            }
        }
        for n in self.joins.notes.clone() {
            self.asm.note(n);
        }
        Ok(())
    }

    /// Joins the two `VERTEX_POINT`s where a loop of a face of `body` passes a side of the
    /// face's surface that has no length and is not written (PF3204, a ruled panel between two
    /// curves from one point, its fourth side that point): the end of one use and the start of
    /// the next are two vertices written at one point (coordinates equal), and that point is
    /// a side of the face's clamped B-spline surface whose control points are all that point
    /// ([`collapsed_sides`]). Decided by the file's numbers alone, no tolerance: the surface
    /// says the side is one point, so the loop is closed there, and the pcurve writer gives
    /// the joint the side's collapsed edge.
    fn pole_joints(&mut self, body: &ImportedBody, budget: &mut Budget, stop: &Stop) {
        // A loop passed once on a surface has nothing left to join there.
        let mut passed = BTreeSet::new();
        for plan in body.shells.iter().flat_map(|s| &s.faces) {
            let Some(read) = self.surface(plan.surface, budget, stop) else {
                continue;
            };
            let poles = collapsed_sides(geom::untrimmed(&read).0);
            if poles.is_empty() {
                continue;
            }
            for lp in face_loops(self.ex, plan.entity, |l| passed.insert((plan.surface, l))) {
                let n = lp.len();
                for (k, &[_, end]) in lp.iter().enumerate() {
                    let Some(&[start, _]) = lp.get((k + 1) % n) else {
                        continue;
                    };
                    if self.joins.find(end) == self.joins.find(start) {
                        continue;
                    }
                    let (Some(pa), Some(pz)) = (self.vertex_at(end), self.vertex_at(start)) else {
                        continue;
                    };
                    if pa == pz && poles.contains(&pa) && self.joins.join(end, start) {
                        self.joins.notes.push(Note::JoinedAtPole {
                            face: plan.entity,
                            vertices: [end, start],
                        });
                    }
                }
            }
        }
    }

    /// The hull of the solid `body` ([`geom::Hull`]), of the faces that are kept. `None` for a sheet,
    /// which bounds nothing, and where a face is on a surface whose points do not hold it (any but
    /// a plane or a B-spline of positive weights): a plane is then read as it was. Each surface is
    /// read once, however many faces lie on it, and the reader keeps it for them.
    fn hull(
        &mut self,
        body: &ImportedBody,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<geom::Hull>> {
        if body.kind != SolidOrSheet::Solid {
            return Ok(None);
        }
        let mut hull = geom::Hull::default();
        let mut kept = BTreeSet::new();
        for face in body.shells.iter().flat_map(|s| &s.faces) {
            if self.joins.dropped.contains(&face.entity) {
                continue;
            }
            stop.check().map_err(|_| BuildError::Cancelled)?;
            kept.insert(face.entity);
            // A surface that cannot be read refuses its face, and so the body, when it is made.
            if hull.lacks(face.surface) {
                let (ex, id) = (self.ex, face.surface);
                self.locals.offer(ex, &mut self.reader, id, budget, stop)?;
                let Ok(s) = self.reader.surface(id) else {
                    continue;
                };
                if !hull
                    .add(face.surface, &s, stop)
                    .map_err(|_| BuildError::Cancelled)?
                {
                    return Ok(None);
                }
            }
        }
        if !hull.has_nets() {
            return Ok(None);
        }
        let ends = edge_ends(self.ex, body, &kept, stop).map_err(|_| BuildError::Cancelled)?;
        for (i, v) in ends.into_iter().enumerate() {
            geom::poll(i, stop).map_err(|_| BuildError::Cancelled)?;
            if let Some(p) = self.vertex_at(v) {
                hull.add_end(p);
            }
        }
        Ok(Some(hull))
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

    /// The curve `id`, for one that looks at it before its edge is made; `None` where it cannot be read.
    fn curve(
        &mut self,
        id: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<std::sync::Arc<file::Curve>> {
        let given = self
            .locals
            .offer(self.ex, &mut self.reader, id, budget, stop);
        given.ok()?;
        self.reader.curve(id).ok()
    }

    /// [`Self::curve`] of the surface `id`.
    fn surface(
        &mut self,
        id: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<std::sync::Arc<file::Surface>> {
        let given = self
            .locals
            .offer(self.ex, &mut self.reader, id, budget, stop);
        given.ok()?;
        self.reader.surface(id).ok()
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

    /// Whether the open `EDGE_CURVE` `edge` between `ends`, no farther apart than `zone`, is
    /// certified shorter than the body check takes an edge to be there ([`Self::shortest`]). 0.8.0 took
    /// one of exactly the zone for none too.
    fn is_no_edge(
        &mut self,
        edge: u64,
        ends: [Point3; 2],
        same: bool,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> bool {
        let source = &self.body.source;
        let (as_in_0_8, asked) = (source.is_as_in_0_8(), source.numbering() == Numbering::V0_8);
        let apart = (ends[1] - ends[0]).length();
        // A length is asked against a limit that it may reach.
        let least = self.shortest(ends).next_down();
        let mut within = |most: f64| {
            apart <= most && self.short(edge, ends, same, most, budget, stop) == Some(true)
        };
        if as_in_0_8 {
            return within(zone);
        }
        let gone = within(least);
        if !gone && asked && within(zone) {
            self.asm.read_since_0_8();
        }
        gone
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
        let read = self.curve(g, budget, stop)?;
        let (curve, _) = geom::edge_curve(&read).ok()?;
        let near = self.asm.allowance();
        let run = geom::trims::run(&read, &curve, ends, same, near, budget, stop);
        let same = run.ok()?.same;
        let [s, t] = if same { ends } else { [ends[1], ends[0]] };
        if !self.asm.is_whole(edge) && self.asm.is_over_the_gap(&curve, [s, t], g, budget, stop)? {
            return Some((s - t).length() <= zone);
        }
        Assembler::length_at_most(&curve, [s, t], zone, g, budget, stop)
    }

    /// What each edge of `edges` is on a curve that closes, where face by face its two vertices may
    /// be made one ([`Round`]). Read after that join, an edge from a vertex to itself is the whole
    /// curve, and the short piece of a rim covered the rim a second time. So it is read from where
    /// the file has its two vertices. Where neither of the two pieces they cut the curve into is
    /// proved short, or both are, the two are kept apart in every face, and the edge as the file
    /// trims it.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] and [`BuildError::Cancelled`] where the question was cut short.
    fn rounds(
        &mut self,
        edges: &[(u64, [u64; 2], bool)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<()> {
        if !self.asm.joins_near() {
            return Ok(());
        }
        let near = self.asm.allowance();
        // Two vertices are made one with a third that lies within the allowance of both.
        let reach = 2.0 * near;
        // The others each vertex is that near to, along such an edge.
        let mut beside: BTreeMap<u64, BTreeSet<u64>> = BTreeMap::new();
        let mut ones = Vec::new();
        for &(edge, ends, same) in edges {
            stop.check().map_err(|_| BuildError::Cancelled)?;
            budget.charge(1).map_err(BuildError::Exhausted)?;
            let [v1, v2] = ends.map(|v| self.joins.find(v));
            let (Some(pa), Some(pz)) = (self.vertex_at(v1), self.vertex_at(v2)) else {
                continue;
            };
            if v1 == v2 || pa == pz || (pa - pz).length() > reach {
                continue;
            }
            let round = self.round(edge, [pa, pz], same, budget, stop);
            // An answer cut short is none.
            stop.check().map_err(|_| BuildError::Cancelled)?;
            budget.charge(1).map_err(BuildError::Exhausted)?;
            match round {
                Some(Round::Short) => {
                    self.asm.read_since_0_8();
                    self.joins.short.insert(edge);
                    if (pa - pz).length() <= near {
                        ones.push([v1, v2]);
                    }
                }
                Some(Round::Unproved) => {
                    self.asm.read_since_0_8();
                    self.asm.keep_apart(edge, [v1, v2]);
                }
                Some(Round::Whole) | None => continue,
            }
            beside.entry(v1).or_default().insert(v2);
            beside.entry(v2).or_default().insert(v1);
        }
        // Two that every face makes one are one in the body, so that the faces on both sides of the
        // rim start it at the same one. Not where a third is near one of them: which of the three
        // are one is then each face's.
        for [a, z] in ones {
            stop.check().map_err(|_| BuildError::Cancelled)?;
            budget.charge(1).map_err(BuildError::Exhausted)?;
            let only = |v: u64| beside.get(&v).map_or(0, BTreeSet::len) == 1;
            if only(a) && only(z) && self.asm.kept_from(a) == 0 && self.asm.kept_from(z) == 0 {
                self.joins.join(a, z);
            }
        }
        Ok(())
    }

    /// Whether `edge` is no edge of the face being read: only the short piece of its closed curve
    /// between two vertices that are one there ([`Self::rounds`]).
    ///
    /// # Errors
    ///
    /// As [`Self::vertex`]; [`BuildError::Exhausted`] and [`BuildError::Cancelled`].
    fn lost_in_join(&mut self, edge: u64, rec: &mut geom::Recognize<'_>) -> Result<bool> {
        if !self.asm.joins_near() {
            return Ok(false);
        }
        let Some([v1, v2]) = self.ends_of(edge) else {
            return Ok(false);
        };
        // What making its two vertices reads.
        rec.stop.check().map_err(|_| BuildError::Cancelled)?;
        let kept = self.asm.kept_from(v1) + self.asm.kept_from(v2);
        (rec.budget.charge(kept as u64)).map_err(BuildError::Exhausted)?;
        if !self.joins.short.contains(&edge) {
            return Ok(false);
        }
        if self.vertex(v1)?.id() != self.vertex(v2)?.id() {
            return Ok(false);
        }
        if self.joins.lost.insert(edge) {
            let vertices = self.file_ends(edge).unwrap_or([v1, v2]);
            self.asm.note(Note::EdgeCollapsed { edge, vertices });
        }
        Ok(true)
    }

    /// What `edge`, from `ends[0]` to `ends[1]` the way `same` says, is of its curve; `None` where
    /// that curve cannot be read here or does not close within the allowance.
    fn round(
        &mut self,
        edge: u64,
        ends: [Point3; 2],
        same: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Round> {
        let g = (self.ex.get(edge)?.record("EDGE_CURVE")?)
            .get(3)?
            .as_ref_id()?;
        let read = self.curve(g, budget, stop)?;
        let (curve, _) = geom::edge_curve(&read).ok()?;
        let near = self.asm.allowance();
        match curve.domain() {
            ParamDomain::Periodic { .. } => {}
            ParamDomain::Bounded(whole) => {
                let [first, last] = [whole.min(), whole.max()].map(|x| curve.point(x));
                if (first - last).length() > near {
                    return None;
                }
            }
            _ => return None,
        }
        if self.asm.is_whole(edge) {
            return Some(Round::Whole);
        }
        let Ok(run) = geom::trims::run(&read, &curve, ends, same, near, budget, stop) else {
            return Some(Round::Unproved);
        };
        let [s, t] = if run.same { ends } else { [ends[1], ends[0]] };
        let mut foot = |q: Point3| {
            let foot = curve.invert_within(q, None, budget, stop).ok()?;
            Some(foot.foot().at)
        };
        let (Some(a), Some(z)) = (foot(s), foot(t)) else {
            return Some(Round::Unproved);
        };
        let limit = 2.0 * (s - t).length();
        let mut short = |feet: [f64; 2], ends: [Point3; 2]| {
            // Cut short, it is no answer, and nor is the next: [`Self::rounds`] asks for both.
            (self.asm.over_the_gap(&curve, feet, ends, budget, stop)).is_ok_and(|over| over)
                || short_run(&curve, feet, limit, budget, stop) == Some(true)
        };
        let (own, rest) = (short([a, z], [s, t]), short([z, a], [t, s]));
        Some(match (own, rest) {
            (true, false) => Round::Short,
            (false, true) => Round::Whole,
            _ => Round::Unproved,
        })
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
            let (curve, run) = self.written_curve(id, g, ends, same, closed, rec)?;
            match run.trims {
                Trims::Agree => {}
                Trims::Disagree { other } => {
                    self.asm.note(Note::TrimsDisagree { edge: id, other });
                }
                Trims::Unread => self.asm.note(Note::TrimsUnread { edge: id }),
            }
            (g, curve, run.same)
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
    /// `same_sense` way (`closed`: from one vertex round to it), as the edge is built on it, and
    /// how the edge runs along it.
    fn written_curve(
        &mut self,
        id: u64,
        g: u64,
        ends: [Point3; 2],
        same: bool,
        closed: bool,
        rec: &mut geom::Recognize<'_>,
    ) -> Result<(Curve, geom::trims::Run)> {
        let (read, given) = self.locals.on_edge(self.ex, &mut self.reader, id, g, rec)?;
        if let Some(note) = given.note {
            self.asm.note(note);
        }
        // A two-point degree-1 B-spline is its line (PF1802); an edge is bounded by its
        // vertices, so the line's parameter need not be the file's.
        let (curve, _) = geom::edge_curve(&read).map_err(|n| made(g, n))?;
        let near = self.asm.allowance();
        let run = geom::trims::run(&read, &curve, ends, same, near, rec.budget, rec.stop)
            .map_err(|e| made(g, NotMade::Bad(GeomCause::Curve(e))))?;
        let same = run.same;
        // A rational spline that is exactly a circle is that circle's arc (PF1123).
        let circle = geom::circle::circle_edge(&curve, ends, same, closed, rec.budget, rec.stop);
        Ok((circle.unwrap_or(curve), run))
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

    /// The plane of the `FACE` `id`, which names no surface ([`flat`]), from the polygons of its
    /// `bounds`: through the mean of their corners, its normal the way they turn, each as its
    /// bound's orientation has it. Their areas are added up: a hole turns the other way and is
    /// smaller than the outline round it, so which bound is the outline need not be known.
    /// Each bound and each corner is charged to the body's work before it is read.
    ///
    /// # Errors
    ///
    /// The face's where a bound is no polygon, as of a face without a surface;
    /// [`BuildError::Degenerate`] naming it where its polygons have no area, or so little that its
    /// direction is rounding.
    fn plane_of(
        &self,
        id: u64,
        bounds: &[u64],
        rec: &mut geom::Recognize<'_>,
    ) -> Result<file::Surface> {
        let mut twice = Vec3::ZERO;
        let mut corners = Vec::new();
        let poll = |k: usize, stop: &Stop| geom::poll(k, stop).map_err(|_| BuildError::Cancelled);
        rec.stop.check().map_err(|_| BuildError::Cancelled)?;
        for (k, &bid) in bounds.iter().enumerate() {
            rec.budget.charge(1).map_err(BuildError::Exhausted)?;
            poll(k, rec.stop)?;
            let be = get(self.ex, bid)?;
            let bp = be
                .record("FACE_OUTER_BOUND")
                .or_else(|| be.record("FACE_BOUND"))
                .ok_or_else(|| wrong(be, bid, "a face bound").within(id))?;
            let lid = reference(bid, bp, 1)?;
            let Some(Loop::Poly(pp)) = Loop::of(get(self.ex, lid)?) else {
                let e = get(self.ex, id)?;
                return Err(wrong(e, id, "a face with a surface").into());
            };
            // Its first corner and the last one read. The area is taken from the first, so that a
            // face far from the origin keeps its digits.
            let mut last: Option<(Point3, Point3)> = None;
            let mut area = Vec3::ZERO;
            each_ref(lid, pp, 1, |q| {
                rec.budget.charge(1).map_err(BuildError::Exhausted)?;
                poll(corners.len(), rec.stop)?;
                let [x, y, z] = self.reader.point(q)?;
                let p = Point3::new(x, y, z);
                corners.push(p);
                let first = last.map_or(p, |(first, before)| {
                    area += (before - first).cross(p - first);
                    first
                });
                last = Some((first, p));
                Ok::<_, BuildError>(())
            })?;
            twice = if boolean(bid, bp, 2)? {
                twice + area
            } else {
                twice - area
            };
        }
        let none = BuildError::Degenerate { edge: id };
        let &first = corners.first().ok_or_else(|| none.clone())?;
        let (size, normal) = twice.length_and_unit().ok_or_else(|| none.clone())?;
        let share = 1.0 / corners.len() as f64;
        let (mut mean, mut long) = (Vec3::ZERO, 0.0_f64);
        for (k, &p) in corners.iter().enumerate() {
            poll(k, rec.stop)?;
            mean += (p - first) * share;
            long = long.max((p - first).length());
        }
        // All but a line: narrower than the allowance on its longest reach from a corner. Its
        // corners are on a plane through that line whichever way it is turned about it; where they
        // are not, the area is rounding and so is the normal.
        let allowed = self.asm.allowance();
        if size <= allowed * long {
            for (k, &p) in corners.iter().enumerate() {
                poll(k, rec.stop)?;
                if (p - first - mean).dot(normal.as_vec()).abs() > allowed {
                    return Err(none);
                }
            }
        }
        Ok(file::Surface::Plane {
            position: file::Placement {
                origin: (first + mean).to_array(),
                axis: Some(normal.as_vec().to_array()),
                ref_direction: None,
            },
        })
    }

    /// A `POLY_LOOP` (ISO 10303-42: a closed polygon of points, `params` its record) as edge
    /// uses: a line from each point to the next and from the last back to the first, a point
    /// written twice in a row once, and a last point that is the first left out (the pin's
    /// `Builder::poly_loop`). Each point is a vertex and each side an edge, shared with every
    /// other loop that has the same two points, as the faces of a `FACETED_BREP` share them;
    /// a side runs from its point of the lower id. Points that a side thinner than the resolution
    /// joins are one ([`Reading::short_sides`]). With the uses, each use's key.
    ///
    /// The accuracy the file states takes no side out: it says how far a point may be off (#4849).
    /// The pin reads it so too; 0.8.0 refused a side no longer than that.
    ///
    /// # Errors
    ///
    /// [`BuildError::Degenerate`] naming the loop for one of fewer than three points or with a
    /// side thinner than the resolution that is left; the point reads'.
    fn poly_loop(
        &mut self,
        lid: u64,
        params: &[scx_p21::Param],
        rec: &mut geom::Recognize<'_>,
    ) -> Result<KeyedUses> {
        let mut pts = refs(lid, params, 1)?;
        if !self.joins.corners.is_empty() {
            self.asm.read_since_0_8();
            for p in &mut pts {
                *p = self.joins.corners.get(p).copied().unwrap_or(*p);
            }
        }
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
                let (from, to) = (start.point(), end.point());
                let within = (to - from).length() <= self.asm.allowance();
                let old = self.body.source.is_as_in_0_8();
                if if old { within } else { self.is_thin(from, to) } {
                    return Err(BuildError::Degenerate { edge: lid });
                }
                if within {
                    self.asm.read_since_0_8();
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
    ) -> core::result::Result<(Surface, geom::Spindle), NotMade> {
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
    ) -> Result<Read> {
        // The build ends at the first that does not read: nothing is kept for another.
        readable(self.ex, plan, &mut Faults::default(), rec.budget, rec.stop)?;
        let (id, surface) = (plan.entity, plan.surface);
        let e = get(self.ex, id)?;
        let p = e
            .record("ADVANCED_FACE")
            .or_else(|| e.record("FACE_SURFACE"))
            .or_else(|| flat(e, |i| self.ex.get(i)))
            .ok_or_else(|| wrong(e, id, "a face with a surface"))?;
        let bounds = refs(id, p, 1)?;
        // A face listing more bounds than any face needs is refused before any is read: one
        // naming the same loop a million times would read it a million times (the pin's
        // `MAX_BOUNDS` in `solidcore_step::topology`, row PF5012). In a solid read as surfaces
        // the face is left out.
        if bounds.len() > MAX_BOUNDS {
            return Err(uses::too_many_bounds(id, bounds.len()));
        }
        let polygons = surface == id && flat(e, |i| self.ex.get(i)).is_some();
        if polygons && self.body.source.is_as_in_0_8() {
            return Err(wrong(e, id, "a face with a surface").into());
        }
        let (trimmed, given) = if polygons {
            (
                std::sync::Arc::new(self.plane_of(id, &bounds, rec)?),
                geom::refined::Given::default(),
            )
        } else {
            self.locals
                .on_face(self.ex, &mut self.reader, id, surface, rec)?
        };
        if let Some(note) = given.note {
            self.asm.note(note);
        }
        let rounding = given.moved;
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
            let lp = match Loop::of(le) {
                Some(Loop::Vertex(vp)) => {
                    // A point bound: the seam pass takes it where it is a pole.
                    let v = self.vertex(reference(lid, vp, 1)?)?;
                    points.push(v.id());
                    continue;
                }
                Some(Loop::Poly(pp)) => {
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
                Some(Loop::Edge(lp)) => lp,
                None => return Err(wrong(le, lid, "EDGE_LOOP").into()),
            };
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
                // An edge left out with the face between it and others is those
                // ([`Reading::chained_slivers`]), the last first where the loop runs back.
                let mut stands = None;
                if let Some(chain) = self.joins.chained.get(&ec) {
                    rec.stop.check().map_err(|_| BuildError::Cancelled)?;
                    (rec.budget.charge(chain.len() as u64)).map_err(BuildError::Exhausted)?;
                    let mut chain = chain.clone();
                    if !forward {
                        chain.reverse();
                    }
                    stands = Some(chain);
                }
                let stands = stands.unwrap_or_else(|| vec![(ec, false)]);
                for (k, (ec, against)) in stands.into_iter().enumerate() {
                    geom::poll(k, rec.stop).map_err(|_| BuildError::Cancelled)?;
                    let forward = forward != against;
                    if self.lost_in_join(ec, rec)? {
                        dropped.get_or_insert(ec);
                        continue;
                    }
                    // The edge runs from the `EDGE_CURVE`'s second vertex to its first when it
                    // runs against the entity.
                    let (edge, way) = self.edge(ec, rec)?;
                    uses.push((edge, along(forward == (way == Sense::Forward))));
                    keys.push(ec);
                }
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
        let natural = (plan.same_sense != plan.reversed) != turned;
        // A face on either half of a whole revolved conic: its half is decided with its
        // shell's other faces ([`Reading::half`]), before its surface is made.
        let either = geom::halves(read, rec.accuracy.length(), &corners)
            .map(|h| self.either(h, &loops, natural, rec.accuracy.length()));
        let part = Part {
            id,
            surface,
            trimmed,
            rounding,
            shell,
            natural,
            loops,
            points,
            corners,
            reach,
        };
        match either {
            Some(either) => Ok(Read::Either(Box::new((part, either)))),
            None => self.surfaced(part, None, rec).map(Read::Made),
        }
    }

    /// The edges of `loops` whose ends lie within twice the accuracy of each other, the only ones
    /// that can run round a side that closes to a point within it ([`geom::Rim`]), without those
    /// proved to leave it ([`Assembler::leaves`]). Each edge is one unit of the budget.
    fn rims(&self, loops: &[BoundSpec], rec: &mut geom::Recognize<'_>) -> Result<Vec<geom::Rim>> {
        let near = 2.0 * rec.accuracy.length().mm();
        let mut rims = Vec::new();
        for l in loops {
            rec.stop.check().map_err(|_| BuildError::Cancelled)?;
            rec.budget
                .charge(l.uses.len() as u64)
                .map_err(BuildError::Exhausted)?;
            for (k, &(edge, _)) in l.uses.iter().enumerate() {
                geom::poll(k, rec.stop).map_err(|_| BuildError::Cancelled)?;
                let Some(ends) = self.asm.edge_ends(edge) else {
                    continue;
                };
                if ends[0].distance(ends[1]) > near {
                    continue;
                }
                if !self.leaves(edge, ends[0], rec)? {
                    rims.push(geom::Rim { ends });
                }
            }
        }
        Ok(rims)
    }

    /// Whether the edge is proved to leave a side within the accuracy of a point that `end`, one
    /// of its ends, is on ([`strays`], [`geom::Rim::away`]). `false` where it is not, which does
    /// not show that the edge stays.
    fn leaves(&self, edge: EdgeId, end: Point3, rec: &mut geom::Recognize<'_>) -> Result<bool> {
        let Some((curve, over)) = self.asm.edge_run(edge) else {
            return Ok(false);
        };
        let away = geom::Rim::away(rec.accuracy.length().mm());
        strays(curve, over, (end, away), &mut || {
            rec.stop.check().map_err(|_| BuildError::Cancelled)?;
            rec.budget.charge(1).map_err(BuildError::Exhausted)
        })
    }

    /// The face `part`'s surface made (on the half of its whole revolved conic round `mid`
    /// where given), and the face.
    fn surfaced(
        &mut self,
        part: Part,
        mid: Option<f64>,
        rec: &mut geom::Recognize<'_>,
    ) -> Result<FaceSpec> {
        let Part {
            id,
            surface,
            trimmed,
            rounding,
            shell,
            natural,
            loops,
            points,
            corners,
            reach,
        } = part;
        let (read, _) = geom::untrimmed(&trimmed);
        let asked = self.body.source.numbering() == Numbering::V0_8;
        let replicas = self.replicas();
        if asked && geom::on_scaled_replica(read) {
            self.asm.read_since_0_8();
        }
        // A cone from past its apex is read by its corners, which 0.8.0 did not ask.
        let corners = if asked && geom::on_other_nappe(read, rec, &corners, replicas) {
            self.asm.read_since_0_8();
            if self.body.source.is_as_in_0_8() {
                Vec::new()
            } else {
                corners
            }
        } else {
            corners
        };
        // A spindle torus is the part its face is on: made once the face's edges are read.
        // The face's bound, for a face on a cone that may be its cylinder ([`geom::face_surface`]).
        let bound = |frame: &Frame| geom::round_cone::FaceBound {
            loops: loops
                .iter()
                .map(|l| geom::round_cone::LoopBound {
                    curves: l.uses.iter().map(|&(e, _)| self.asm.edge_run(e)).collect(),
                    turns: self.asm.turns_about(frame, &l.uses),
                })
                .collect(),
            points: points.iter().map(|&v| self.asm.vertex_point(v)).collect(),
        };
        let rec = &mut geom::refined::remaining(rec, rounding);
        if geom::nets(read) && !self.body.source.is_as_in_0_8() {
            rec.rims = self.rims(&loops, rec)?;
        }
        let under = |rec: &mut geom::Recognize<'_>| {
            mid.and_then(|m| geom::cornered_on(read, rec, &corners, reach.as_ref(), m))
                .unwrap_or_else(|| {
                    geom::face_surface(read, rec, &corners, reach.as_ref(), replicas, bound)
                })
        };
        let found = under(rec);
        // perf: each face's surface is read twice, only where the numbers of 0.8.0 are asked for and
        // until one is known to be another.
        if let Some(work) = self.by_0_8.take() {
            let other = self.asm.is_read_since_0_8() || other_by_0_8(&found, under, rec, work)?;
            if other {
                self.asm.read_since_0_8();
            } else {
                self.by_0_8 = Some(work);
            }
        }
        let alone = match found {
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
            let deviation = geom::refined::combined(*deviation, rounding);
            self.asm.note(Note::Recognized {
                face: id,
                deviation: deviation.mm(),
            });
            self.asm.recognized(Recognition {
                face: id,
                surface,
                built_on: surf.clone(),
                deviation,
            });
        }
        let surf = match alone {
            Ok((surf, _)) => {
                if matches!(surf, Surface::Nurbs(_))
                    && let Some(part) = geom::spindle_named(read)
                {
                    self.asm.on_spindle(id, part);
                }
                surf
            }
            Err(refused) => {
                let (surf, part) = self
                    .spindle(read, &loops, &points, refused)
                    .map_err(|n| made(surface, n))?;
                self.asm.on_spindle(id, part);
                surf
            }
        };
        Ok(FaceSpec {
            entity: id,
            shell,
            surface: surf,
            natural,
            bounds: loops,
            points,
        })
    }

    /// What decides the half of a face on either half `h` of a whole revolved conic, its
    /// bounds `loops`, its normal the surface's where `natural` (t2 1218zzHF and 1218zzIA,
    /// row PF5745).
    ///
    /// The seam: an edge the bounds use twice, the two uses opposed, lying on one meridian
    /// (its points in one half-plane through the axis). The rim: every other use, each a
    /// circle read as one ([`Reading::rim_arc`]): centred on the axis, square to it, off it,
    /// all at one height and radius, every one turning the same way about the axis. Any
    /// other use, or a rim that does not agree with itself, and the halves say nothing.
    ///
    /// A half's surface normal is `(v x w) x g'` (ISO 10303-42's `S_u x S_v`, `u` the turn,
    /// `w` the point off the axis's origin, `g'` the generator's tangent there), and the
    /// rim's positive tangent is `s (v x w)`, `s` the way the bound runs it about `v`; the
    /// way into the face from the rim, the normal crossed with that tangent, is then
    /// `s |v x w|^2 g'` with the face's sense. Where the half crosses the rim's plane once
    /// between its poles, the face runs from the rim along the axis's way where
    /// `g' . v`, `s` and the sense agree; elsewhere the half says nothing.
    fn either(&self, h: geom::Halves, loops: &[BoundSpec], natural: bool, acc: Length) -> Either {
        let acc = acc.mm();
        let geom::Halves {
            g,
            c,
            v,
            pair: halves,
        } = h;
        // The axis as written (`u`, its ratios) and its unit direction.
        let u = v;
        let v = v.normalized().map_or(v, scx_num::math::UnitVec3::as_vec);
        // Everything below is read about the conic's centre and its offset `fo` from the
        // axis, taken from the written point and ratios: no length is the axis's point's
        // distance, however far along the axis it is written (t2 1220zzL3), and no foot is
        // made in world space, whose rounding would move the axis (t2 1220zzL4).
        let (centre, fo) = scx_surface::conic_centre(&g)
            .and_then(|o| Some((o, scx_surface::axis_offset(o, c, u)?)))
            .unwrap_or((c, Vec3::ZERO));
        let uses: Vec<(EdgeId, Sense)> =
            loops.iter().flat_map(|l| l.uses.iter().copied()).collect();
        let count = |e: EdgeId| uses.iter().filter(|&&(o, _)| o == e).count();
        // An edge used twice: a seam where its uses are opposed and it lies on a meridian.
        let twice: BTreeSet<EdgeId> = uses
            .iter()
            .map(|&(e, _)| e)
            .filter(|&e| count(e) == 2)
            .collect();
        let seams: BTreeSet<EdgeId> = twice
            .iter()
            .copied()
            .filter(|&e| {
                let senses: BTreeSet<bool> = uses
                    .iter()
                    .filter(|&&(o, _)| o == e)
                    .map(|&(_, s)| s == Sense::Forward)
                    .collect();
                senses.len() == 2 && self.meridian(e, (c, u), v, acc)
            })
            .collect();
        let mut rim: Vec<(EdgeId, Sense)> = Vec::new();
        let mut arcs = Vec::new();
        let mut whole = twice.len() == seams.len();
        for &(e, sense) in uses.iter().filter(|&&(e, _)| !seams.contains(&e)) {
            match (count(e), self.rim_arc(e, sense, (centre, fo), v, acc)) {
                (1, Some(arc)) => {
                    rim.push((e, sense));
                    arcs.push(arc);
                }
                _ => whole = false,
            }
        }
        // The common rim: the band of heights and radii every arc reaches (its circle's own,
        // widened by its centre's offset from the axis and its tilt), at most twice the
        // accuracy across, and its middle; one way. No arc is read before another
        // (t2 1220zzIS).
        let band = |lo: fn(&RimArc) -> f64, hi: fn(&RimArc) -> f64| {
            arcs.iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), a| {
                    (l.min(lo(a)), h.max(hi(a)))
                })
        };
        let (h_lo, h_hi) = band(|a| a.height - a.tilt, |a| a.height + a.tilt);
        let (r_lo, r_hi) = band(|a| a.radius - a.off - a.tilt, |a| a.radius + a.off);
        let ways: BTreeSet<bool> = arcs.iter().map(|a| a.way).collect();
        let one = whole
            && !arcs.is_empty()
            && h_hi - h_lo <= 2.0 * acc
            && r_hi - r_lo <= 2.0 * acc
            && ways.len() == 1;
        let (height, radius) = (0.5 * (h_lo + h_hi), 0.5 * (r_lo + r_hi));
        let s = ways.contains(&true);
        // Each half asked once, at the common rim's height over the conic's centre and radius:
        // no point is made on the rim, so no arc's azimuth has a say (t2 1220zzKS).
        let crossings = halves.map(|half| half.crossing(&g, c, u, height, radius, acc));
        let heads = crossings.map(|x| match x {
            Crossing::At(rise) if one => Some((rise == s) == natural),
            _ => None,
        });
        // A half the rim's circle is off past the allowance: the rim is not on it (t2
        // 1220zzL1).
        let off = crossings.map(|x| one && x == Crossing::Off);
        // The common rim's height over the axis's point, where its arcs agree.
        let level = one.then_some(height);
        Either {
            conic: g.curve.clone(),
            mids: halves.map(|half| half.mid()),
            heads,
            off,
            rim,
            level,
            radius: r_hi,
            axis: (centre, fo, v),
            seam: !seams.is_empty(),
        }
    }

    /// The use `sense` of edge `e` as an arc of the rim of a face on a whole revolved conic
    /// about the axis along unit `v` through the foot of the conic's centre `centre`, `fo`
    /// from it ([`Reading::either`]): its curve a circle
    /// centred on the axis, square to it within `acc` over its radius, off it, and the way
    /// the use turns about `v` from the circle's own sense (its angle running with the
    /// edge's interval from its first vertex to its second). `None` for any other curve.
    fn rim_arc(
        &self,
        e: EdgeId,
        sense: Sense,
        (centre, fo): (Point3, Vec3),
        v: Vec3,
        acc: f64,
    ) -> Option<RimArc> {
        let (curve, run) = self.asm.edge_run(e)?;
        let Curve::Circle(k) = curve else {
            return None;
        };
        let f = k.frame();
        let (o, z) = (f.origin(), f.z().as_vec());
        let radius = k.radius().mm();
        // The circle's centre from the foot of the conic's centre, differenced where both are
        // written: its height over the conic's centre and its offset from the axis.
        let w = (o - centre) + fo;
        let off = (w - v * w.dot(v)).length();
        let tilt = z.cross(v).length() * radius;
        let sweep = run.length();
        let turns = z.dot(v);
        if !(radius > acc && off <= acc && tilt <= acc && sweep > 0.0 && turns != 0.0) {
            return None;
        }
        // The angle grows anticlockwise about the circle's z where it runs forward.
        let up = (turns > 0.0) == (k.sense() == Sense::Forward);
        Some(RimArc {
            height: w.dot(v),
            radius,
            off,
            tilt,
            way: up == (sense == Sense::Forward),
        })
    }

    /// Whether edge `e` lies on one meridian of the axis through `c` along the written ratios
    /// `u` (unit `v`), each control point's offset from it [`scx_surface::axis_offset`]'s, within
    /// `acc`: its curve over its interval enclosed by its NURBS form's control polygon (weights
    /// positive), every control point within `acc` of the half-plane through the axis and the
    /// one farthest off it (the half-plane widened by a ball is convex, so the curve is too).
    /// Probes of the curve cannot show this (t2 1220zzIS, 1220zzJK).
    fn meridian(&self, e: EdgeId, (c, u): (Point3, Vec3), v: Vec3, acc: f64) -> bool {
        let Some(form) = self
            .asm
            .edge_run(e)
            .and_then(|(curve, run)| curve.nurbs_form(run).ok())
        else {
            return false;
        };
        let k = &form.curve;
        if k.weights().is_some_and(|w| w.iter().any(|&w| w <= 0.0)) {
            return false;
        }
        let off: Vec<Vec3> = k
            .points()
            .iter()
            .map(|&[x, y, z]| scx_surface::axis_offset(Point3::new(x, y, z), c, u))
            .collect::<Option<_>>()
            .unwrap_or_default();
        let Some(dir) = off
            .iter()
            .max_by(|p, q| p.length().total_cmp(&q.length()))
            .filter(|r| r.length() > acc)
            .and_then(|r| r.normalized())
        else {
            return false;
        };
        let dir = dir.as_vec();
        let Some(n) = v.cross(dir).normalized() else {
            return false;
        };
        let n = n.as_vec();
        // Within `acc` of the half-plane: across it, and behind the axis (t2 1220zzJK).
        off.iter()
            .all(|r| fmath::hypot(r.dot(n), r.dot(dir).min(0.0)) <= acc)
    }

    /// The half a face `part` of `shell` on either half of a whole revolved conic is made on
    /// (`None` for a seamed face whose seam decides: the half its boundary reads), the
    /// shell's faces summed up in `faces`. A face is decided by its rim's disk: the one other
    /// face using the rim's edges, a plane holding the rim. The disk's outward normal, turned
    /// for a shell the file reverses and again for a void (whose region is the cavity), points
    /// away from the region the shell bounds; the face runs from the rim into that region, so
    /// against that normal along the axis. Exactly one half doing so is the face's, where the
    /// other says the opposite or is off the rim's circle past the allowance; both, or
    /// neither, or a half that says nothing, and no seam, is refused
    /// ([`BuildError::EitherHalf`]): the file does not say which. A face no such
    /// disk decides is decided by its rims together, or by a shell all inside the conic's surface
    /// ([`Reading::ellipsoid_half`]). Each face is decided by its own disk, each shell (a void too) on its own, so no choice waits on another's
    /// (t2 1218zzHF, row PF5745).
    fn half(
        &self,
        faces: &[Seen],
        part: &Part,
        e: &Either,
        shell: &ShellPlan,
        rec: &mut geom::Recognize<'_>,
    ) -> Result<Option<f64>> {
        let region_up = self
            .disk(faces, part.id, e)
            .map(|n_up| (n_up != shell.reversed) != (shell.role == ShellRole::Void));
        // A sheet bounds no region, nor does an open shell of a surface model.
        let sheet =
            shell.role == ShellRole::Sheet || (shell.role == ShellRole::Model && !shell.closed);
        let along = region_up.filter(|_| !sheet).map(|up| !up);
        let on: Vec<f64> = e
            .heads
            .iter()
            .zip(e.mids)
            .filter(|&(&h, _)| along.is_some() && h == along)
            .map(|(_, m)| m)
            .collect();
        match (e.heads, on.as_slice()) {
            ([Some(_), Some(_)], &[m]) => Ok(Some(m)),
            // One half crosses the rim where the disk says, the other is off the rim's circle
            // past the allowance: the rim is on the first only (t2 1220zzL1).
            ([Some(_), None], &[m]) if e.off[1] => Ok(Some(m)),
            ([None, Some(_)], &[m]) if e.off[0] => Ok(Some(m)),
            _ if e.seam => Ok(None),
            _ => {
                let proved = if sheet {
                    None
                } else {
                    self.ellipsoid_half(faces, part, e, shell, rec)?
                };
                proved.map(Some).ok_or(BuildError::EitherHalf {
                    shell: shell.entity,
                    face: part.id,
                })
            }
        }
    }

    /// The half of the face `part` on a revolved conic that is an ellipsoid, where the file
    /// proves whether the face's normal points out of it (rows PF7477, PF7600, PF7601: a
    /// squashed ball with a hole in its side, or cut by a plane however it lies). It is the
    /// half whose normal, with the face's sense, does so. Two statements prove it:
    ///
    /// - **Its rims, two or more**, none going round the axis and all running the same way
    ///   round: the face, which reaches them all, is outside each, for inside each it would be
    ///   as many pieces. So they run clockwise about its normal ([`Assembler::rims_run`]).
    /// - **Its shell**: the other faces are each on a plane, a cylinder or a cone, so inside the
    ///   hull of their edges (and the cone's tip), or on this same surface. Where every edge is
    ///   inside the ellipsoid, which is convex, so is the shell and the region it bounds. The
    ///   region is then on the ellipsoid's inner side of this face, whose outward normal is so
    ///   the ellipsoid's own.
    ///
    /// Both take the file at its word that each edge is on the faces it bounds, so that is shown
    /// first, to the allowance, all roundings enclosed: a rim off the ellipsoid, or off the plane
    /// of its cut, proves nothing.
    ///
    /// `None` where neither holds (a block with one dimple: its rim bounds a dimple or a knob,
    /// and the file does not say which), or where the halves' normals do not tell them apart.
    ///
    /// # Errors
    ///
    /// [`BuildError`] where the budget runs out or the caller stops.
    fn ellipsoid_half(
        &self,
        faces: &[Seen],
        part: &Part,
        e: &Either,
        shell: &ShellPlan,
        rec: &mut geom::Recognize<'_>,
    ) -> Result<Option<f64>> {
        let Some(ball) = Ellipsoid::of(&e.conic, e.axis, self.asm.allowance()) else {
            return Ok(None);
        };
        // Both statements are about rims on the ellipsoid.
        let mine = part.loops.iter().flat_map(|l| &l.uses);
        if !mine.clone().all(|&(x, _)| ball.has_on_it(&self.asm, x)) {
            return Ok(None);
        }
        let rims = || {
            let [first, _, ..] = part.loops.as_slice() else {
                return None;
            };
            let way = self.asm.rims_run(ball.centre, ball.axis, &first.uses)?;
            let same = |l: &BoundSpec| self.asm.rims_run(ball.centre, ball.axis, &l.uses);
            part.loops
                .iter()
                .all(|l| same(l) == Some(way))
                .then_some(!way)
        };
        // The face's normal as the file has it leaves the region, but for a shell the file
        // reverses, and again for a void, whose region is the cavity.
        let region = || {
            self.shell_inside(&ball, faces, part)
                .then_some(shell.reversed == (shell.role == ShellRole::Void))
        };
        let Some(leaves) = rims().or_else(region) else {
            return Ok(None);
        };
        let Some(at) = mine.clone().find_map(|&(x, _)| {
            let (curve, over) = self.asm.edge_run(x)?;
            Some(curve.point(over.min() + 0.5 * over.length()))
        }) else {
            return Ok(None);
        };
        let (read, _) = geom::untrimmed(&part.trimmed);
        let mut fits = Vec::new();
        for mid in e.mids {
            let made = geom::cornered_on(read, rec, &part.corners, part.reach.as_ref(), mid);
            let Some(Ok((surface, _))) = made else {
                return Ok(None);
            };
            let foot = surface
                .invert(at, None, None, rec.budget, rec.stop)
                .map_err(|e| BuildError::Geometry {
                    entity: part.surface,
                    cause: GeomCause::Surface(e),
                })?
                .into_foot();
            let Some(n) = surface.normal(foot.at, [Approach::Above; 2]) else {
                return Ok(None);
            };
            let out = n.as_vec().dot(at - ball.centre);
            if out == 0.0 || out.is_nan() {
                return Ok(None);
            }
            if ((out > 0.0) == part.natural) == leaves {
                fits.push(mid);
            }
        }
        Ok(match fits[..] {
            [mid] => Some(mid),
            _ => None,
        })
    }

    /// Whether every face of the shell `faces` but `part` is inside the ellipsoid `ball` of
    /// `part`'s surface or on it ([`Reading::ellipsoid_half`]).
    fn shell_inside(&self, ball: &Ellipsoid, faces: &[Seen], part: &Part) -> bool {
        let own: BTreeSet<EdgeId> = part
            .loops
            .iter()
            .flat_map(|l| l.uses.iter().map(|&(x, _)| x))
            .collect();
        faces.iter().filter(|f| f.entity != part.id).all(|f| {
            let mut edges = f.loops.iter().flatten().map(|&(x, _)| x);
            match f.lies {
                // `part`'s own edges are on the ellipsoid already.
                Lies::Ruled(on) => {
                    ball.holds_tip(&on)
                        && edges.all(|x| {
                            on.has_on_it(&self.asm, x)
                                && (own.contains(&x) || ball.holds_edge(&self.asm, x))
                        })
                }
                // On the same surface, written once.
                Lies::Halves(surface) => {
                    surface == part.surface && edges.all(|x| ball.has_on_it(&self.asm, x))
                }
                Lies::Other => false,
            }
        })
    }

    /// The rim's disk of the face `id` ([`Reading::half`]): whether its outward normal, as
    /// the file writes it in its shell, points the axis's way. The disk is the one other face
    /// of the shell using any of the rim's edges: a plane holding the rim's vertices, each arc's
    /// whole circle ([`circle_off_plane`]) and the whole common circle, bounded by one loop that is the whole rim, each of its edges used once and
    /// against the face's use (t2 1218zzIA). `None` otherwise: a plane with a hole the rim
    /// bounds (an annulus) has material beyond the rim, so its normal does not say which
    /// half closes it.
    fn disk(&self, faces: &[Seen], id: u64, e: &Either) -> Option<bool> {
        let (centre, fo, v) = e.axis;
        let level = e.level?;
        let on_rim = |x: EdgeId| e.rim.iter().any(|&(r, _)| r == x);
        let mut disk = None;
        for f in faces {
            if f.entity == id || !f.loops.iter().flatten().any(|&(x, _)| on_rim(x)) {
                continue;
            }
            if disk.is_some() {
                return None;
            }
            disk = Some(f);
        }
        let f = disk?;
        let [l] = f.loops.as_slice() else {
            return None;
        };
        let matched = l.len() == e.rim.len()
            && e.rim.iter().all(|&(x, s)| {
                let mut on = l.iter().filter(|&&(y, _)| y == x);
                matches!((on.next(), on.next()), (Some(&(_, t)), None) if t != s)
            });
        let (o, n) = f.plane?;
        let acc = self.asm.allowance();
        // The whole common circle within the allowance of the plane, its greatest radius
        // taken: no point of it is a witness the others are not (t2 1220zzJK).
        // The circle's centre is `level` along the axis from its foot `centre - fo`, read
        // from the conic's centre so no foot is made in world space (t2 1220zzL4).
        let square = ((centre - o).dot(n) - fo.dot(n) + level * v.dot(n)).abs()
            + e.radius * n.cross(v).length()
            <= acc;
        // The rim's written vertices, and each arc's whole circle in its own frame; no point
        // made on a curve in world space, whose rounding where the rim is split could decide
        // (t2 1220zzKN).
        let holds = e.rim.iter().all(|&(x, _)| {
            self.asm
                .edge_ends(x)
                .is_some_and(|ends| ends.iter().all(|&p| (p - o).dot(n).abs() <= acc))
        }) && e.rim.iter().all(|&(x, _)| {
            self.asm
                .edge_run(x)
                .is_some_and(|(curve, _)| circle_off_plane(curve, o, n) <= acc)
        });
        let way = n.dot(v);
        (matched && square && holds && way != 0.0).then_some((way > 0.0) == f.natural)
    }
}

/// The farthest a circle `curve` reaches off the plane through `o` with unit normal `n`, over
/// its whole turn in its own frame: its distance `A + B cos t + D sin t` is at most
/// `|A| + hypot(B, D)`, its rounding covered. A rim's arcs bounded so, the disk's test does
/// not hang on where the rim is split, which points an edge gives (t2 1220zzJU). Infinite
/// for any other curve.
fn circle_off_plane(curve: &Curve, o: Point3, n: Vec3) -> f64 {
    let Curve::Circle(k) = curve else {
        return f64::INFINITY;
    };
    let f = k.frame();
    let r = k.radius().mm();
    let w = f.origin() - o;
    let reach = w.dot(n).abs() + r * fmath::hypot(f.x().as_vec().dot(n), f.y().as_vec().dot(n));
    reach + 8.0 * f64::EPSILON * (w.length() + r)
}

/// What [`Reading::disk`] reads of each face of a shell: its key, its bounds' uses, its
/// plane (a point and the unit normal) where it is on one, and whether its normal is the
/// surface's.
struct Seen {
    lies: Lies,
    entity: u64,
    loops: Vec<Vec<(EdgeId, Sense)>>,
    plane: Option<(Point3, Vec3)>,
    natural: bool,
}

/// Where a face lies, for its reach ([`Reading::shell_inside`]).
#[derive(Clone, Copy)]
enum Lies {
    /// On a surface of straight lines, inside the hull of its edges (and a cone's tip).
    Ruled(Ruled),
    /// On either half of the revolved conic of this surface entity.
    Halves(u64),
    /// On another surface.
    Other,
}

impl Seen {
    fn of(entity: u64, bounds: &[BoundSpec], surface: Option<&Surface>, natural: bool) -> Self {
        let uv = scx_num::vector2d::Point2::ORIGIN;
        Self {
            entity,
            loops: bounds.iter().map(|l| l.uses.clone()).collect(),
            plane: match surface {
                Some(Surface::Plane(p)) => Some((p.point(uv), p.normal(uv).as_vec())),
                _ => None,
            },
            natural,
            lies: match surface {
                Some(s) => Ruled::of(s).map_or(Lies::Other, Lies::Ruled),
                None => Lies::Other,
            },
        }
    }
}

/// A face read ([`Reading::face`]): made, or on either half of a whole revolved conic and
/// made once its shell has decided the half ([`Reading::half`]).
enum Read {
    Made(FaceSpec),
    Either(Box<(Part, Either)>),
}

/// A face read up to its surface.
struct Part {
    id: u64,
    /// Its surface entity.
    surface: u64,
    /// Its surface as the file writes it.
    trimmed: std::sync::Arc<file::Surface>,
    /// Error of the conversion from a local basis, before recognition.
    rounding: f64,
    shell: usize,
    natural: bool,
    loops: Vec<BoundSpec>,
    points: Vec<VertexId>,
    corners: Vec<Point3>,
    reach: Option<Extent3d>,
}

/// What decides the half of a face on either half of a whole revolved conic
/// ([`Reading::either`]).
struct Either {
    /// The conic turned.
    conic: Curve,
    /// Each half's middle, for the generator's written piece.
    mids: [f64; 2],
    /// For each half, whether the face runs from its rim the axis's way; `None` where that
    /// half says nothing.
    heads: [Option<bool>; 2],
    /// Whether the rim's circle is off each half past the allowance (`Crossing::Off`).
    off: [bool; 2],
    /// The rim's uses, in the face's bounds.
    rim: Vec<(EdgeId, Sense)>,
    /// The common rim's height over the conic's centre along the axis (so over `axis.0`, its
    /// foot), where its arcs agree on one circle and way.
    level: Option<f64>,
    /// The rim's greatest radius.
    radius: f64,
    /// The conic's centre, its offset from the axis (the centre less its foot on the axis)
    /// and the axis's unit direction.
    axis: (Point3, Vec3, Vec3),
    /// Whether the face's bounds use an edge twice, opposed, on a meridian (a seam).
    seam: bool,
}

/// An arc of a rim ([`Reading::rim_arc`]): its circle's height along the axis over the
/// conic's centre and radius, how
/// far off them the arc may reach, and whether its use turns anticlockwise about the axis.
struct RimArc {
    height: f64,
    radius: f64,
    /// Its centre's distance from the axis.
    off: f64,
    /// How far its tilt off square to the axis takes it along the axis, at most.
    tilt: f64,
    way: bool,
}

/// A surface as it is made, and how far it was moved for it.
type Found = std::result::Result<(Surface, Option<Length>), NotMade>;

/// Whether the limits of 0.8.0 make another surface than `found`, which `under` gave for `rec`. 0.8.0
/// read a surface as another kind within the file's whole accuracy, and made a side within it of a
/// point a pole whatever ran round it, and closed no spline both ways: then a face may be gone, or its body refused, and the numbers
/// of the others with it. `true` as well where `work`, which pays for this alone, runs out.
///
/// # Errors
///
/// [`BuildError::Cancelled`].
fn other_by_0_8(
    found: &Found,
    under: impl FnOnce(&mut geom::Recognize<'_>) -> Found,
    rec: &mut geom::Recognize<'_>,
    work: &mut Budget,
) -> Result<bool> {
    let whole = rec.accuracy.length().mm();
    let ring = rec.ends == geom::Ends::Each { since_0_8: true };
    if rec.kind >= whole && rec.rims.is_empty() && !ring {
        return Ok(false);
    }
    rec.stop.check().map_err(|_| BuildError::Cancelled)?;
    let was = under(&mut geom::Recognize {
        accuracy: rec.accuracy,
        kind: whole,
        rims: Vec::new(),
        ends: geom::Ends::OneWay,
        hull: rec.hull.as_deref_mut(),
        budget: &mut *work,
        stop: rec.stop,
    });
    let same = match (found, &was) {
        (Ok((now, _)), Ok((was, _))) => match old::same_surface(now, was, work, rec.stop) {
            Err(BuildError::Exhausted(_)) => false,
            same => same?,
        },
        (Err(_), Err(_)) => work.remaining() > 0,
        _ => false,
    };
    rec.stop.check().map_err(|_| BuildError::Cancelled)?;
    Ok(!same)
}

/// Whether a point of `curve` over `over` is proved farther than `away` from `end`: asked in the
/// middle of each of a spline's spans and at eight places of any other curve. `false` where none
/// is, which does not show that the curve stays near. `pay` is called before each place is read
/// (a knot written several times is read again for each).
fn strays(
    curve: &Curve,
    over: Extent1d,
    (end, away): (Point3, f64),
    pay: &mut dyn FnMut() -> Result<()>,
) -> Result<bool> {
    let (a, b) = (over.min(), over.max());
    let end = end.to_vec().map(Ivl::from);
    let past = Ivl::from(away).square().hi;
    let mut far = |t: f64| -> Result<bool> {
        pay()?;
        let off = curve.point_over(Ivl::from(t)).to_vec() - end;
        Ok(off.dot(off).lo > past)
    };
    if let Curve::Nurbs(n) = curve {
        let knots = n.knots();
        let first = knots.partition_point(|&k| k <= a);
        let inside = knots.iter().skip(first).copied().take_while(|&k| k < b);
        let mut from = a;
        for to in inside.chain([b]) {
            if far(from.midpoint(to))? {
                return Ok(true);
            }
            from = to;
        }
        return Ok(false);
    }
    for k in 0..8_u8 {
        if far(a + (b - a) * (f64::from(k) + 0.5) / 8.0)? {
            return Ok(true);
        }
    }
    Ok(false)
}

#[cfg(test)]
mod other_by_0_8_tests {
    use super::*;
    use scx_surface::Cylinder;

    fn round(r: f64) -> Surface {
        Surface::Cylinder(Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// The second reading has the file's accuracy for its limit and no rim, and is asked only where
    /// that is not what the first had. It is paid for on its own, with the comparison: one unit short
    /// counts as another surface, and a stop, before it or in it, ends it as stopped.
    #[test]
    fn a_surface_is_read_again_by_the_one_limit_on_its_own_grant() {
        // Asks with a first reading of radius 3 by `kind` and `rims`, a second of radius `was` that
        // takes 5 units and sets the stop where `halt`; with how much was paid and how often it was read.
        let ask = |kind: f64, rims: usize, was: f64, grant: u64, halt: Option<bool>| {
            let (mut first, mut own, stop) = (Budget::new(0), Budget::new(grant), Stop::new());
            if halt == Some(false) {
                stop.set();
            }
            let rim = geom::Rim {
                ends: [Point3::ORIGIN; 2],
            };
            let mut rec = geom::Recognize {
                accuracy: Accuracy::new(Length::from_mm(0.01)).unwrap(),
                kind,
                rims: vec![rim; rims],
                ends: geom::Ends::EACH,
                hull: None,
                budget: &mut first,
                stop: &stop,
            };
            let mut read = 0;
            let under = |rec: &mut geom::Recognize<'_>| {
                read += 1;
                assert_eq!((rec.kind, rec.rims.len()), (0.01, 0));
                if halt == Some(true) {
                    stop.set();
                }
                // A reading that runs out may still give what it has.
                let _ = rec.budget.charge(5);
                Ok((round(was), None))
            };
            let got = other_by_0_8(&Ok((round(3.0), None)), under, &mut rec, &mut own);
            (got, own.used(), read)
        };
        for (kind, rims) in [(1e-5, 0), (1e-5, 1), (0.01, 1)] {
            let (got, paid, read) = ask(kind, rims, 3.0, 6, None);
            assert_eq!((got.unwrap(), paid, read), (false, 6, 1));
            assert!(ask(kind, rims, 3.0, 5, None).0.unwrap(), "one short");
            assert!(ask(kind, rims, 3.006, 6, None).0.unwrap(), "another");
            for halt in [false, true] {
                let (got, _, read) = ask(kind, rims, 3.0, 6, Some(halt));
                assert!(matches!(got, Err(BuildError::Cancelled)));
                assert_eq!(read, usize::from(halt));
            }
        }
        let (got, paid, read) = ask(0.01, 0, 3.006, 6, None);
        assert_eq!((got.unwrap(), paid, read), (false, 0, 0));
    }
}

#[cfg(test)]
mod by_0_8_tests;

#[cfg(test)]
mod strays_tests {
    use super::*;
    use scx_nurbs::{KnotVector, NurbsCurve};

    /// A circle of radius `r` about the z axis as a closed rational quadratic of `n` equal arcs.
    fn ring(r: f64, n: u32) -> (Curve, Extent1d) {
        let half = core::f64::consts::PI / f64::from(n);
        let w = fmath::cos(half);
        let (mut points, mut weights) = (vec![[r, 0.0, 0.0]], vec![1.0]);
        for k in 1..=2 * n {
            let t = f64::from(k) * half;
            let (r, w) = if k % 2 == 1 { (r / w, w) } else { (r, 1.0) };
            points.push([r * fmath::cos(t), r * fmath::sin(t), 0.0]);
            weights.push(w);
        }
        let mut knots = vec![0.0];
        for k in 0..=n {
            knots.extend([f64::from(k); 2]);
        }
        knots.push(f64::from(n));
        let kv = KnotVector::new(2, knots).unwrap();
        let curve = NurbsCurve::new(kv, points, Some(weights)).unwrap();
        (
            Curve::Nurbs(curve.into()),
            Extent1d::new(0.0, f64::from(n)).unwrap(),
        )
    }

    /// A rim of many spans that stays near is read to its end, each place paid for before it is
    /// read; a grant one short and a stop half way end the walk there. One that goes away is
    /// left as soon as a place shows it.
    #[test]
    fn a_long_rim_is_paid_for_span_by_span() {
        let (curve, over) = ring(0.004, 5000);
        let end = Point3::new(0.004, 0.0, 0.0);
        // Runs with a grant, the stop set once `at` places are paid for: the answer and what was paid.
        let run = |r: (&Curve, Extent1d), end: Point3, grant: u64, at: Option<u64>| {
            let (mut budget, stop, mut paid) = (Budget::new(grant), Stop::new(), 0);
            let got = strays(r.0, r.1, (end, 0.03), &mut || {
                stop.check().map_err(|_| BuildError::Cancelled)?;
                budget.charge(1).map_err(BuildError::Exhausted)?;
                paid += 1;
                if at == Some(paid) {
                    stop.set();
                }
                Ok(())
            });
            (got, paid)
        };
        let near = (&curve, over);
        let (got, whole) = run(near, end, 1 << 20, None);
        assert!(!got.unwrap());
        // Each inner knot is written twice.
        assert_eq!(whole, 2 * 4999 + 1);
        assert!(!run(near, end, whole, None).0.unwrap());
        let (short, paid) = run(near, end, whole - 1, None);
        assert!(matches!(short, Err(BuildError::Exhausted(_))));
        assert_eq!(paid, whole - 1);
        let (stopped, paid) = run(near, end, 1 << 20, Some(whole / 2));
        assert!(matches!(stopped, Err(BuildError::Cancelled)));
        assert_eq!(paid, whole / 2);
        let (wide, over) = ring(4.0, 5000);
        let (got, paid) = run((&wide, over), Point3::new(4.0, 0.0, 0.0), 1 << 20, None);
        assert!(got.unwrap() && paid < 100, "{paid}");
    }
}

#[cfg(test)]
mod listed_tests {
    use super::*;
    use crate::ShellRole;

    fn face(entity: u64, reversed: bool) -> FacePlan {
        FacePlan {
            entity,
            reads: true,
            surface: entity + 100,
            surface_kind: "PLANE".into(),
            same_sense: true,
            bounds: 1,
            reversed,
            place: 0,
        }
    }

    fn shell(entity: u64, reversed: bool, faces: Vec<FacePlan>) -> ShellPlan {
        ShellPlan {
            entity,
            role: ShellRole::Sheet,
            closed: false,
            reversed,
            faces,
            place: 0,
        }
    }

    /// A face two shells list, and one listed twice by one of them, is built once, in the shell
    /// that lists it first and as that shell lists it, whichever shell comes first.
    #[test]
    fn a_face_two_shells_list_is_the_first_shells() {
        let a = shell(
            1,
            false,
            vec![face(10, false), face(11, false), face(10, true)],
        );
        let b = shell(2, true, vec![face(12, true), face(10, true)]);
        let got = |shells: [&ShellPlan; 2]| {
            let shells = shells.map(Clone::clone);
            first_listed(&shells)
                .into_iter()
                .map(|(s, f)| (s.entity, s.reversed, f.entity, f.reversed))
                .collect::<Vec<_>>()
        };
        assert_eq!(
            got([&a, &b]),
            [
                (1, false, 10, false),
                (1, false, 11, false),
                (2, true, 12, true),
            ]
        );
        assert_eq!(
            got([&b, &a]),
            [
                (2, true, 12, true),
                (2, true, 10, true),
                (1, false, 11, false),
            ]
        );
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

    /// Faces 1..=5 built alone on a grant of `limit`, each costing 10: the entities called bad, and
    /// the faces begun. `build` is given the face and the flag.
    fn alone(
        limit: u64,
        build: impl Fn(u64, &Stop) -> core::result::Result<(), BuildError>,
    ) -> (Option<Vec<u64>>, Vec<u64>) {
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (mut work, mut begun) = (Budget::new(limit), Vec::new());
        let got = each_alone((1..=5).map(|f| (f, f)), &mut cx, &mut work, |f, _, work| {
            begun.push(f);
            work.charge(10).map_err(BuildError::Exhausted)?;
            build(f, &stop)
        });
        let bad = got.map(|b| b.iter().map(|u| u.entity).collect());
        (bad, begun)
    }

    /// A stop or a spent grant ends the faces built alone: the next is not begun, and none is
    /// called bad for it.
    #[test]
    fn no_face_is_built_alone_after_a_stop_or_a_spent_grant() {
        let two = |f, _: &Stop| if f == 2 { Err(naming(2)) } else { Ok(()) };
        assert_eq!(alone(100, two), (Some(vec![2]), vec![1, 2, 3, 4, 5]));
        // stopped in the second face, which fails for it or is done all the same
        let halted = |f, stop: &Stop| {
            if f == 2 {
                stop.set();
                return Err(BuildError::Cancelled);
            }
            Ok(())
        };
        assert_eq!(alone(100, halted), (None, vec![1, 2]));
        let done = |f, stop: &Stop| {
            if f == 2 {
                stop.set();
            }
            Ok(())
        };
        assert_eq!(alone(100, done), (None, vec![1, 2]));
        // spent in the third face, and to the unit by the second
        assert_eq!(alone(25, |_, _| Ok(())), (None, vec![1, 2, 3]));
        assert_eq!(alone(20, |_, _| Ok(())), (None, vec![1, 2]));
        // a face's own limit is its own refusal
        let own = |f, _: &Stop| match f {
            4 => Err(BuildError::Exhausted(Exhausted { limit: 1 })),
            _ => Ok(()),
        };
        assert_eq!(alone(100, own), (Some(vec![4]), vec![1, 2, 3, 4, 5]));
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

#[cfg(test)]
mod blocked_tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};

    use scx_check::Why;
    use scx_surface::Bracket;

    /// The refusal of an unclean check with the file's edges 101 and 102 kept, each 0.5 off; edge
    /// `n` of the body is the file's `100 + n` and vertex `n` its `200 + n`, 0.1 off.
    fn refused(list: &[Finding], undecided: &[Undecided]) -> Option<(u64, f64, Blocked)> {
        let kept = [101, 102].map(|entity| BuildError::GapPastBody {
            entity,
            gap: 0.5,
            size: 9.0,
            blocked: None,
        });
        let named = |e| match e {
            Entity::Edge(id) => Some((100 + id.index() as u64, 0.1)),
            Entity::Vertex(id) => Some((200 + id.index() as u64, 0.1)),
            _ => None,
        };
        match blocked(&kept, (list, undecided), named)? {
            BuildError::GapPastBody {
                entity,
                gap,
                blocked: Some(why),
                ..
            } => Some((entity, gap, why)),
            other => panic!("{other:?}"),
        }
    }

    /// Row PF9173: the refusal names an edge that was kept, and its own gap, whatever the check
    /// found; what it runs into only where the check shows the two in contact.
    #[test]
    fn the_refusal_names_a_kept_edge_and_only_a_contact_of_its_own() {
        let (edge, vertex) = (EdgeId::from_raw, VertexId::from_raw);
        let (near, allowed) = (Bracket::new(0.0, 0.1).unwrap(), Length::from_mm(0.2));
        let pair = |a, b| Finding::EdgesWithinCoincidence {
            a: edge(a),
            b: edge(b),
            gap: near,
            allowed,
        };
        let corners = Finding::VerticesWithinCoincidence {
            a: vertex(5),
            b: vertex(6),
            distance: near,
            allowed,
        };
        let tube = |entity, reaches| Undecided::TubeNotClear {
            entity,
            reaches,
            distance: near,
            allowed,
            why: Why::Exhausted,
        };
        let fault = |at| Blocked::Fault { at: Some(at) };
        let runs = |entity| Blocked::RunsInto { entity, gap: 0.1 };
        assert_eq!(refused(&[], &[]), None);
        // Two edges that were not kept, and two vertices.
        assert_eq!(refused(&[pair(7, 8)], &[]), Some((101, 0.5, fault(107))));
        assert_eq!(refused(&[corners], &[]), Some((101, 0.5, fault(205))));
        // The contact of the second kept edge, behind an unrelated pair.
        let both = [pair(7, 8), pair(2, 9)];
        assert_eq!(refused(&both, &[]), Some((102, 0.5, runs(109))));
        // One the check left open is no contact shown.
        let open = tube(Entity::Edge(edge(2)), Entity::Vertex(vertex(5)));
        let left = Blocked::Unsettled { at: Some(205) };
        assert_eq!(refused(&[], &[open]), Some((102, 0.5, left)));
        // The second kept edge as either link of a chain, the first being the edge along it.
        for chain in [[2, 9], [9, 2]] {
            let along = Finding::EdgeAlongChain {
                edge: edge(8),
                chain: chain.map(edge),
                gap: near,
                allowed,
            };
            assert_eq!(refused(&[along], &[]), Some((102, 0.5, runs(108))));
        }
    }

    /// The refusal reads each finding once, however many are at other edges, and none where no edge
    /// was kept or the check is clean.
    #[test]
    fn findings_away_from_the_kept_edges_are_each_read_once() {
        let edge = EdgeId::from_raw;
        let pair = |a, b| Finding::EdgesWithinCoincidence {
            a: edge(a),
            b: edge(b),
            gap: Bracket::new(0.0, 0.1).unwrap(),
            allowed: Length::from_mm(0.2),
        };
        let mut list: Vec<Finding> = (5..2005).map(|n| pair(2 * n, 2 * n + 1)).collect();
        list.push(pair(3, 4));
        let kept = || {
            vec![BuildError::GapPastBody {
                entity: 4,
                gap: 0.5,
                size: 9.0,
                blocked: None,
            }]
        };
        let asked = AtomicUsize::new(0);
        let named = |e| {
            asked.fetch_add(1, Ordering::Relaxed);
            match e {
                Entity::Edge(id) => Some((id.index() as u64, 0.1)),
                _ => None,
            }
        };
        let runs = Blocked::RunsInto {
            entity: 3,
            gap: 0.1,
        };
        let Some(BuildError::GapPastBody {
            entity, blocked: b, ..
        }) = blocked(&kept(), (&list, &[]), named)
        else {
            panic!("not refused by its gap");
        };
        assert_eq!((entity, b), (4, Some(runs)));
        assert_eq!(asked.into_inner(), 2 * list.len());
        let never = |e| panic!("{e:?} asked for");
        assert_eq!(blocked(&[], (&list, &[]), never), None);
        assert_eq!(blocked(&kept(), (&[], &[]), never), None);
    }
}

#[cfg(test)]
mod edge_ends_tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::collections::BTreeSet;

    use scx_num::budget::{Stop, Stopped};

    use super::edge_ends;

    /// A loop that bounds two faces, the first of them dropped, is read for the second: the ends of
    /// its edges are the kept face's. A loop of no kept face gives none, and a set stop is passed on.
    #[test]
    fn a_loop_met_first_on_a_dropped_face_is_read_for_a_kept_one() {
        // The cylinder's wall #25, and a face #901 before it in the shell on the same loop.
        let text = include_str!("../tests/data/wall_edges_off.step");
        let two = text.replace("(#25)", "(#901,#25)").replace(
            "#25=ADVANCED_FACE('',(#24),#7,.T.);",
            "#25=ADVANCED_FACE('',(#24),#7,.T.);\n#901=ADVANCED_FACE('',(#24),#7,.T.);",
        );
        let ex = scx_p21::parse(&two).unwrap().exchange;
        let read = crate::read(&ex, &crate::ReadOptions::default()).unwrap();
        let body = &read.bodies[0];
        let faces: Vec<u64> = (body.shells.iter().flat_map(|s| &s.faces))
            .map(|f| f.entity)
            .collect();
        assert_eq!(faces, [901, 25]);
        let ends =
            |kept: &[u64], stop: &Stop| edge_ends(&ex, body, &kept.iter().copied().collect(), stop);
        let both = BTreeSet::from([12, 13]);
        for kept in [&[25][..], &[901], &[901, 25]] {
            assert_eq!(ends(kept, &Stop::new()), Ok(both.clone()), "{kept:?}");
        }
        assert_eq!(ends(&[], &Stop::new()), Ok(BTreeSet::new()));
        let stop = Stop::new();
        stop.set();
        assert_eq!(ends(&[25], &stop), Err(Stopped));
    }
}

#[cfg(test)]
mod face_at_tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::fmt::Write as _;

    use scx_num::budget::{Budget, Stop};

    use super::{BuildError, face_at};

    /// The look for the face of the last edge of a loop of `n` pays the face's bound and every use of
    /// its loop, whatever bounds come after: on one unit less nothing is named, and nor is it once the
    /// stop is set. A bound that names no loop of edges is paid too.
    #[test]
    fn the_loop_with_the_edge_is_paid_whole_and_none_after_it() {
        let text = include_str!("../tests/data/wall_edges_off.step");
        for n in [4, 64, 1024] {
            // Faces #901 of `n` uses and #902 of four, and one of the three bounds of #903 is no loop.
            let mut more = String::new();
            for k in 0..n {
                let _ = writeln!(more, "#{}=EDGE_CURVE('',#12,#12,#8,.T.);", 10_000 + k);
                let _ = writeln!(
                    more,
                    "#{}=ORIENTED_EDGE('',*,*,#{},.T.);",
                    20_000 + k,
                    10_000 + k
                );
            }
            let uses: Vec<String> = (0..n).map(|k| format!("#{}", 20_000 + k)).collect();
            let all = uses.join(",");
            let four: Vec<String> = (0..4).map(|k| format!("#{}", 30_000 + k)).collect();
            for k in 0..4 {
                let _ = writeln!(more, "#{}=ORIENTED_EDGE('',*,*,#16,.T.);", 30_000 + k);
            }
            let _ = write!(
                more,
                "#911=EDGE_LOOP('',({all}));\n#912=EDGE_LOOP('',({}));\n\
                 #913=VERTEX_LOOP('',#12);\n#921=FACE_BOUND('',#911,.T.);\n\
                 #922=FACE_BOUND('',#912,.T.);\n#923=FACE_BOUND('',#913,.T.);\n\
                 #901=ADVANCED_FACE('',(#921),#7,.T.);\n#902=ADVANCED_FACE('',(#922),#7,.T.);\n\
                 #903=ADVANCED_FACE('',(#923,#922,#921),#7,.T.);\n",
                four.join(",")
            );
            // The uses of the loops passed before, each bound followed, and the face that is named.
            for (shell, before, bounds, named) in [
                ("(#901,#902)", 0, 1, 901),
                ("(#902,#901)", 4, 2, 901),
                ("(#903,#901)", 4, 3, 903),
            ] {
                let text = text
                    .replace("(#25)", shell)
                    .replace("#25=ADVANCED_FACE", &format!("{more}#25=ADVANCED_FACE"));
                let ex = scx_p21::parse(&text).unwrap().exchange;
                let read = crate::read(&ex, &crate::ReadOptions::default()).unwrap();
                let body = &read.bodies[0];
                let why = BuildError::Degenerate {
                    edge: 10_000 + n - 1,
                };
                let on = |limit: u64, stop: &Stop| {
                    let mut work = Budget::new(limit);
                    let face = face_at(&why, &ex, body, &mut work, stop);
                    (face, work.used())
                };
                // The plans of the two faces, twice.
                let cost = 2 * 2 + bounds + before + n;
                let go = Stop::new();
                assert_eq!(on(u64::MAX, &go), (Some(named), cost), "{shell} {n}");
                assert_eq!(on(cost, &go), (Some(named), cost), "{shell} {n}");
                assert_eq!(on(cost - 1, &go).0, None, "{shell} {n}");
                let set = Stop::new();
                set.set();
                assert_eq!(on(u64::MAX, &set), (None, 0), "{shell} {n}");
            }
        }
    }
}
