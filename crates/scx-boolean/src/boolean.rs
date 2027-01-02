// Written for solidcorex. Apache-2.0.
//! [`boolean`]: the operation's signature, and the stages built so far.

use scx_brep::op::{
    Cx, Done, Marks, MergeFaces, Proofs, Report, decided_warnings, note_owed, record_owed,
};
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, CrossProof, Document, EdgeId, Entity, FaceId, Operand};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Owed};
use scx_ssi::analytic::ThinLens;

use crate::build::build;
use crate::cells::{Labels, Rule};
use crate::classify::{Classes, Reading, classify};
use crate::contact::{Contact, Refusal, Rests, Sampling, Span, Touched, interferences, note_taken};
use crate::corner_crossing::{without_corner_crossings, without_meetings_before_leaving};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::faceface::{FaceFace, face_face_sampled};
use crate::geom::{Operands, Side};
use crate::given::{Given, Incidences};
use crate::imprint::{Dangling, Imprint, imprint};
use crate::one_touch::without_twin_touches;
use crate::pairs::face_pairs;
use crate::points::{Point, coincident_corners, merge};
use crate::rim_touch;
use crate::touching::Apart;
use crate::witness::refute_empty;

/// Which Boolean.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BooleanOp {
    /// What is in either.
    Union,
    /// What is in `a` and not in `b`.
    Subtract,
    /// What is in both.
    Intersect,
}

/// A Boolean has no items to skip: it finishes whole or fails.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoItems {}

impl scx_brep::op::NoSkips for NoItems {
    fn never<T>(self) -> T {
        match self {}
    }
}

/// The Boolean `op` of `a` and `b`, built in `a.edit()`: `a` is operand 0 and `b` operand 1
/// in the result's lineage (72 §5.4).
///
/// Both operands are finished bodies of `cx.doc`: one operation, one document, one
/// resolution (72 §12.4 row 4). Where they meet is judged within coincidence of that
/// resolution and the entities' accuracies; neither operand's tolerances are rewritten.
///
/// # Errors
///
/// - [`BooleanRefusal::OtherDocument`] for an operand finished under another resolution
///   than `cx.doc`'s.
/// - [`BooleanRefusal::VerticesWithinCoincidence`] where two vertices of one operand meet
///   the other operand at one place and lie within coincidence of each other.
/// - [`BooleanRefusal::ChainCutTwice`] where two vertices of one operand farther apart than
///   coincidence are one place only through a chain of contacts, and splitting it at them
///   would cut one entity of the other operand twice within its coincidence; and
///   [`BooleanRefusal::ChainContactUnplaced`] where such a chain has a contact on a face of
///   the other operand whose surface every vertex of the chain is proved off.
/// - [`BooleanRefusal::SpreadPastCoincidence`] where contacts chain into one merged point
///   whose contacts' places spread farther apart than twice their coincidence, and
///   [`BooleanRefusal::CollapsedPastResolution`] where chained lens or strip collapses would
///   carry an edge farther than twice its coincidence (clause (f) of the 12-10 sub-resolution
///   ruling).
/// - [`BooleanRefusal::TouchUndecided`] where a tangent hit of two edges lies within
///   coincidence of a vertex touch along the piece between them and the angle between the
///   edges is proved nonzero at neither point, the edges not parting past the hit (PF1229,
///   PF1793).
/// - [`BooleanRefusal::ThinnerThanResolution`] where the result would lose a solid thinner
///   than the resolution between two faces meeting tangentially within coincidence, or
///   close such a wall along a tangent line into an edge of four fins (`PF506`).
/// - [`BooleanUnsupported::Nurbs`] for NURBS geometry where the operands meet.
/// - [`BooleanUnsupported::SsiPair`] for a pair of analytic faces whose intersection has
///   no closed form here.
/// - [`BooleanUnsupported::Pcurve`] where a face's new loops need a pcurve with no exact
///   form (a fitted one).
/// - [`BooleanUnsupported::NonManifold`] where two kept faces leave an edge in one
///   direction with tied bends, where a tangent line or circle ends inside a kept face,
///   where a touch inside a face falls on a piece's boundary, or where an operand is
///   non-manifold at a place a query reads.
/// - [`BooleanUnsupported::Nesting`] where the result's connected sets of faces nest in a
///   way other than cavities of one set.
/// - [`BooleanUnsupported::Mass`] where the shell placement needs a volume sign scx-mass
///   cannot settle yet.
/// - [`BooleanError::Exhausted`] when `cx`'s budget runs out, [`BooleanError::Cancelled`]
///   when `cx.stop` is set, and [`BooleanError::Defect`] for the method's own failure.
pub fn boolean(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    boolean_with(a, b, op, MergeFaces::KeepOperandEdges, cx)
}

/// [`boolean`], with whether kept faces of one operand on one surface merge across that
/// operand's own edge between them (`PF1686`). [`boolean`] keeps such edges
/// ([`MergeFaces::KeepOperandEdges`]), as the pin's Boolean merges only across edges with a
/// mate in the other operand; [`MergeFaces::AcrossOperandEdges`] merges them too. Faces of
/// two operands brought onto one surface merge either way.
///
/// A block whose +X side is split at z = 5, united with a block on its -X side: the split
/// stays by default and goes when asked.
///
/// ```
/// use scx_boolean::{BooleanOp, Tool, boolean_with, split_faces};
/// use scx_brep::op::{Cx, MergeFaces, NoTrace, Scratch, Settings};
/// use scx_brep::{Brep, Document, Face};
/// use scx_num::budget::Stop;
/// use scx_num::frame::Frame;
/// use scx_num::units::Length;
/// use scx_num::vector3d::{Point3, Vec3};
/// use scx_surface::{Plane, Surface};
/// use scx_testkit::bodies::made::block;
///
/// let doc = Document::default();
/// let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
/// let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
/// let at = |x: f64, z: f64| Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
/// let size = |x: f64| [x, 10.0, 10.0].map(Length::from_mm);
/// let on_x = |b: &Brep, x: f64| -> Vec<_> {
///     b.faces()
///         .filter(|f| match f.surface() {
///             Surface::Plane(p) => {
///                 let o = p.frame().origin();
///                 p.frame().z().as_vec().cross(Vec3::X).length() < 1e-12 && (o.x - x).abs() < 1e-9
///             }
///             _ => false,
///         })
///         .map(Face::id)
///         .collect()
/// };
/// let a = block(&at(0.0, 0.0), size(10.0), &doc).unwrap().body;
/// let cut = Surface::Plane(Plane::new(at(0.0, 5.0)));
/// let a = split_faces(&a, &on_x(&a, 10.0), &[Tool::Surface(&cut)], &mut cx).unwrap().body;
/// let b = block(&at(-2.0, 0.0), size(2.0), &doc).unwrap().body;
///
/// let kept = boolean_with(&a, &b, BooleanOp::Union, MergeFaces::KeepOperandEdges, &mut cx);
/// assert_eq!(on_x(&kept.unwrap().body, 10.0).len(), 2);
/// let asked = boolean_with(&a, &b, BooleanOp::Union, MergeFaces::AcrossOperandEdges, &mut cx);
/// assert_eq!(on_x(&asked.unwrap().body, 10.0).len(), 1);
/// ```
///
/// # Errors
///
/// As [`boolean`].
pub fn boolean_with(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    across: MergeFaces,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    marked_with(a, b, op, across, cx).map_err(|f| f.error)
}

/// A Boolean's failure with the entities of the caller's operands it names, where the error is
/// known to name them (row `PF5779`, t2 1218zzHC): what an app marks on the operands drawn.
#[derive(Debug, Clone, PartialEq)]
pub struct Failed {
    /// The error, as [`boolean`] returns it.
    pub error: BooleanError,
    /// The entities of `a` (operand 0) and `b` (operand 1) the error names, each with its
    /// operand; empty where the error came from a step
    /// between bodies built on the way (a union taken a part at a time, [`crate::rejoin`]),
    /// whose ids are not the operands'.
    pub entities: Vec<(Operand, Entity)>,
}

impl Failed {
    /// [`BooleanError::of_limit`].
    pub(crate) fn of_limit(mut self, limit: u64) -> Self {
        self.error = self.error.of_limit(limit);
        self
    }
}

/// [`boolean`], its failure with the operands' entities it names ([`Failed`]).
///
/// # Errors
///
/// As [`boolean`], in [`Failed::error`].
pub fn boolean_marked(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, Failed> {
    marked_with(a, b, op, MergeFaces::KeepOperandEdges, cx)
}

/// Which bodies an error's ids are in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Named {
    /// The caller's two operands: their entities are marked.
    Operands,
    /// Bodies built on the way (a step's accumulated body, an operand's part): none is.
    Steps,
}

/// `error` with the entities it names as [`Failed`] holds them, its ids in the bodies `named`
/// says.
fn failed(error: BooleanError, named: Named) -> Failed {
    let entities = match named {
        Named::Operands => error.operand_entities(),
        Named::Steps => Vec::new(),
    };
    Failed { error, entities }
}

/// [`boolean_with`] and [`boolean_marked`]: one Boolean, its failure marked by where it came
/// from.
fn marked_with(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    across: MergeFaces,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, Failed> {
    marked_given(a, b, op, across, &Incidences::NONE, cx)
}

/// [`marked_with`] with `facts` stated.
pub(crate) fn marked_given(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    across: MergeFaces,
    facts: &Incidences,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, Failed> {
    let operands = |e| failed(e, Named::Operands);
    if one_body(a, b) {
        return same_body(a, op, cx).map_err(operands);
    }
    let (found, spent) = touching_of(a, b, cx).map_err(operands)?;
    if !found.iter().flatten().any(Apart::touches) {
        return on_rest(spent, cx, Failed::of_limit, |cx| {
            one_way(a, b, op, across, facts, cx)
        })
        .map(|d| searched(d, spent));
    }
    marked_apart([a, b], &found, op, across, facts, spent, cx)
}

/// [`marked_given`] of operands with pieces that touch, `found` by a look that spent `spent`.
fn marked_apart(
    [a, b]: [&Brep; 2],
    found: &[Option<Apart>; 2],
    op: BooleanOp,
    across: MergeFaces,
    facts: &Incidences,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, Failed> {
    // A facts' entity is not in every part, so stated facts are asked of the whole.
    if facts.facts().is_empty()
        && let Some(done) = crate::touching::apart(
            [a, b],
            found.each_ref().map(Option::as_ref),
            op,
            across,
            spent,
            cx,
        )
    {
        return done;
    }
    on_rest(spent, cx, Failed::of_limit, |cx| {
        one_way(a, b, op, across, facts, cx)
    })
    .map(|d| searched(d, spent))
    .map_err(|f| {
        let error = (found.iter().flatten()).fold(f.error, |e, x| x.named(e));
        if error == f.error {
            f
        } else {
            failed(error, Named::Operands)
        }
    })
}

/// `f` on what `spent` leaves of the operation's budget: where that runs out the error has the limit
/// of the operation (`of_limit`), and a failure's work has `spent` in it.
pub(crate) fn on_rest<T, E>(
    spent: u64,
    cx: &mut Cx<'_>,
    of_limit: impl FnOnce(E, u64) -> E,
    f: impl FnOnce(&mut Cx<'_>) -> Result<T, E>,
) -> Result<T, E> {
    if spent == 0 {
        return f(cx);
    }
    let limit = cx.settings.budget;
    let settings = cx.settings.with_budget(limit.saturating_sub(spent));
    let made = f(&mut Cx::new(
        cx.doc, &settings, cx.scratch, cx.stop, cx.trace,
    ));
    made.map_err(|e| {
        cx.scratch.note_unreported(spent);
        of_limit(e, limit)
    })
}

/// `done` with the work `spent` on the look for pieces that touch.
fn searched(mut done: Done<NoItems>, spent: u64) -> Done<NoItems> {
    done.report.work = done.report.work.saturating_add(spent);
    done
}

/// The pieces of each operand that has several ([`crate::touching`]), and what the look spent.
fn touching_of(
    a: &Brep,
    b: &Brep,
    cx: &mut Cx<'_>,
) -> Result<([Option<Apart>; 2], u64), BooleanError> {
    let res = cx.doc.resolution();
    if a.resolution() != res || b.resolution() != res {
        return Ok(([None, None], 0));
    }
    cx.own_budget(|budget, cx| {
        let mut of = |x: &Brep, side: Side, other: &Brep| {
            crate::touching::look(x, side.operand(), Some(other), budget, cx.stop)
        };
        let found = [of(a, Side::A, b)?, of(b, Side::B, a)?];
        Ok((found, budget.used()))
    })
}

/// [`marked_given`] with both operands taken whole.
pub(crate) fn one_way(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    across: MergeFaces,
    facts: &Incidences,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, Failed> {
    let operands = |e| failed(e, Named::Operands);
    // PF3407: a union that could join the sides of an operand's own crevice line is asked a
    // part at a time ([`crate::rejoin`]).
    let rejoined = if op == BooleanOp::Union {
        crate::rejoin::rejoined(a, b, across, cx)
    } else {
        None
    };
    let mut done = if let Some(done) = rejoined {
        // a step's operands are the body built so far and a part of `a` or `b`, as numbered
        // by the step: not the caller's (t2 1218zzHC)
        done.map_err(|e| failed(e, Named::Steps))?
    } else {
        let rule = Rule::of(op);
        run(a, b, &rule, across, facts, cx).map_err(operands)?
    };
    check_empty(a, b, op, &mut done, cx).map_err(operands)?;
    Ok(done)
}

// The witness check is a separate step. On failure the scratch carries
// both spends. On success the caller charges only the final report.
fn check_empty(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    done: &mut Done<NoItems>,
    cx: &mut Cx<'_>,
) -> Result<(), BooleanError> {
    if done.body.faces().next().is_none() {
        done.report.work = cx.own_budget(|budget, cx| {
            // Combine and its witness check share one allowance.
            // On failure own_budget records the whole debit once.
            budget.charge(done.report.work)?;
            refute_empty(
                a,
                b,
                op,
                opened_whole(done),
                cx.settings.proofs,
                budget,
                cx.stop,
            )?;
            Ok::<_, BooleanError>(budget.used())
        })?;
    }
    Ok(())
}

/// [`boolean`] with the result's crossing proof (research 101): the face pairs of the result
/// the Boolean's own stages answered, for scx-check's `check_since` to take instead of
/// asking them again. Two pieces of one operand's faces are proved by that operand
/// (`Inherited`: the caller's operands are bodies that pass their check), and pieces of two
/// operands' faces by stage 4's certified answer for their pair (`Met`). Building it reads
/// only what the stages hold; the body and its changes are [`boolean`]'s.
///
/// # Errors
///
/// As [`boolean`].
pub fn boolean_proved(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<(Done<NoItems>, CrossProof), BooleanError> {
    proved_with(a, b, op, [true; 2], cx)
}

/// [`boolean_proved`], each operand's own pairs held where `inherit` says: not for an
/// operand built on the way ([`crate::boolean_all_proved`]'s union of a group of tools).
pub(crate) fn proved_with(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    inherit: [bool; 2],
    cx: &mut Cx<'_>,
) -> Result<(Done<NoItems>, CrossProof), BooleanError> {
    if one_body(a, b) {
        let done = same_body(a, op, cx)?;
        let proof = CrossProof::new(&done.body, []);
        return Ok((done, proof));
    }
    let (found, spent) = touching_of(a, b, cx)?;
    // A body put together from its pieces' results: no pair of it is held.
    if found.iter().flatten().any(Apart::touches) {
        let across = MergeFaces::KeepOperandEdges;
        let done = marked_apart([a, b], &found, op, across, &Incidences::NONE, spent, cx)
            .map_err(|f| f.error)?;
        let proof = CrossProof::new(&done.body, []);
        return Ok((done, proof));
    }
    on_rest(spent, cx, BooleanError::of_limit, |cx| {
        proved_one_way(a, b, op, inherit, cx)
    })
    .map(|(done, proof)| (searched(done, spent), proof))
}

/// [`proved_with`] with both operands taken whole.
fn proved_one_way(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    inherit: [bool; 2],
    cx: &mut Cx<'_>,
) -> Result<(Done<NoItems>, CrossProof), BooleanError> {
    // PF3407 ([`crate::rejoin`]): the steps' bodies are built on the way, so no pair of the
    // result is held.
    if op == BooleanOp::Union
        && let Some(done) = crate::rejoin::rejoined(a, b, MergeFaces::KeepOperandEdges, cx)
    {
        let done = done?;
        let proof = CrossProof::new(&done.body, []);
        return Ok((done, proof));
    }
    let rule = Rule::of(op);
    let (mut done, proof) = crate::merge::merge_for(
        &[a, b],
        crate::mouth::Pinch::of(&rule),
        &Incidences::NONE,
        cx,
    )?
    .into_select_proved(&rule, MergeFaces::KeepOperandEdges, inherit, cx)?;
    check_empty(a, b, op, &mut done, cx)?;
    Ok((done, proof))
}

/// Whether the empty result records or names a wall it opened ([`scx_brep::op::Removal::Opened`]):
/// the guard removed what the selection left as films proved under the resolution, a body
/// removed whole ([`crate::guard::sheets_held`], a lost lump, Brett 12-12 `PF3173`). A vertex
/// of an operand on that film shows its material, which is gone, so the empty result's
/// witness ([`refute_empty`]) passes over the films' own vertices and asks every other
/// (PF3843: a cone hollowed to a wall `w` at its base thinner than the resolution square to
/// its generators, `w cos a`, whose base corner stands `w`, past the resolution, outside the
/// inner cone).
fn opened_whole<C>(done: &Done<C>) -> bool {
    let how = scx_brep::op::Removal::Opened;
    let named = scx_brep::op::WarningKind::FeatureRemoved { how };
    // A lens whose figure is owed is named alone (PF6251).
    done.body.removed().iter().any(|r| r.how == how)
        || done.report.warnings.iter().any(|w| w.kind == named)
}

/// `body` as a manifold result, for a caller that cannot take an edge contact (`BO31c`): an
/// edge of more than two fins, which [`boolean`] builds where the operands touch along a
/// line (D5, BO31), is refused by name as [`BooleanUnsupported::NonManifold`] at the first
/// such edge. One pass over the edges.
///
/// # Errors
///
/// [`BooleanUnsupported::NonManifold`] at an edge of more than two fins.
pub fn manifold(body: &Brep) -> Result<(), BooleanError> {
    match body.edges().find(|e| e.fins().len() > 2) {
        Some(e) => Err(BooleanError::Unsupported(BooleanUnsupported::NonManifold {
            at: Entity::Edge(e.id()),
        })),
        None => Ok(()),
    }
}

/// [`manifold`] of a Boolean's result, which also refuses one whose operands left an edge contact
/// that the build opened ([`scx_brep::op::Removal::Opened`] named at an edge, row `PF8542`): for a
/// caller to whom the contact itself is the answer, as a shell's walls that meet along a line.
///
/// # Errors
///
/// [`BooleanUnsupported::NonManifold`] at an edge of more than two fins, or an edge opened.
pub fn uncontacted<C>(done: &Done<C>) -> Result<(), BooleanError> {
    manifold(&done.body)?;
    let how = scx_brep::op::Removal::Opened;
    let opened = scx_brep::op::WarningKind::FeatureRemoved { how };
    let mut warned = done.report.warnings.iter().filter(|w| w.kind == opened);
    match warned.find(|w| matches!(w.entity, Entity::Edge(_))) {
        Some(w) => Err(BooleanError::Unsupported(BooleanUnsupported::NonManifold {
            at: w.entity,
        })),
        None => Ok(()),
    }
}

/// Whether `b` is `a` as a Boolean reads it: the same `&Brep`, or a body of the same
/// resolution whose every face is one face with a face of `a`
/// ([`congruent`](crate::twin_faces::congruent): a copy of `a` moved over itself, row
/// PF4180).
fn one_body(a: &Brep, b: &Brep) -> bool {
    core::ptr::eq(a, b)
        || (a.resolution() == b.resolution() && crate::twin_faces::congruent(Operands { a, b }))
}

/// `a` combined with itself: the closed form, with no stage run (75 §7, BO20). A union or an
/// intersection of a body with itself is the body (ids kept, `changes` empty), and the
/// difference is the empty body, every entity of `a` removed. The same `&Brep` counts, and
/// so does a body [`one_body`] finds is `a` (row PF4180): its entities all go, `a`'s stay.
/// Any other copy is another operand and goes through the pipeline.
fn same_body(a: &Brep, op: BooleanOp, cx: &Cx<'_>) -> Result<Done<NoItems>, BooleanError> {
    if a.resolution() != cx.doc.resolution() {
        return Err(BooleanError::Refused(BooleanRefusal::OtherDocument {
            operand: Side::A.operand(),
        }));
    }
    let draft = if op == BooleanOp::Subtract {
        a.edit_empty()
    } else {
        a.edit()
    };
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Build))?;
    Ok(Done::new(body, changes, Report::empty(0)))
}

/// The selection `rule` over the cells of `a` and `b`, built in `a.edit()` as [`boolean`]
/// builds: the cells `rule` makes solid, bounded by the faces between solid and void cells,
/// and the walls, laminas and sheets its [`Faces`](crate::Faces) keep (BO25). A result may
/// so hold faces with solid on both sides (each cell its own region) or void on both (a
/// lamina, or a sheet with free edges). [`Rule::of`] is the regularised Boolean.
///
/// It is the selection of `rule` over the [`merge`] of `[a, b]` (BO12), and does the same
/// work.
///
/// # Errors
///
/// As [`boolean`].
pub fn combine(
    a: &Brep,
    b: &Brep,
    rule: &Rule<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    combine_with(a, b, rule, MergeFaces::KeepOperandEdges, cx)
}

/// [`combine`], merging faces across an operand's own edges as `across` says (as
/// [`boolean_with`]).
///
/// # Errors
///
/// As [`boolean`].
pub fn combine_with(
    a: &Brep,
    b: &Brep,
    rule: &Rule<'_>,
    across: MergeFaces,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    run(a, b, rule, across, &Incidences::NONE, cx)
}

/// [`combine_with`] with `facts` stated. It goes through the merge, which takes the operands'
/// wires out before the stages and writes back those `rule` keeps.
pub(crate) fn run(
    a: &Brep,
    b: &Brep,
    rule: &Rule<'_>,
    across: MergeFaces,
    facts: &Incidences,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    crate::merge::merge_for(&[a, b], crate::mouth::Pinch::of(rule), facts, cx)?
        .into_select(rule, across, cx)
}

/// [`combine`] with what stages 1 to 4 found, for a caller that reads the meet as well as the
/// built body ([`section`](crate::section)).
pub(crate) fn staged(
    a: &Brep,
    b: &Brep,
    rule: &Rule<'_>,
    cx: &mut Cx<'_>,
) -> Result<(Done<NoItems>, (Interference, FaceFace)), BooleanError> {
    for (side, body) in Side::BOTH.into_iter().zip([a, b]) {
        same_document(body, side.operand(), cx)?;
    }
    let mut budget = cx.budget();
    let ops = Operands { a, b };
    let drawn = crate::clearance::drawn_in(ops, *cx.doc, cx.promotes(), &mut budget, cx.stop)?;
    let ops = drawn.ops(ops);
    let mut sampling = Sampling::new(cx.settings.proofs).promoting(cx.promotes());
    let (met, found) = meet_sampling(
        ops,
        &Incidences::NONE,
        crate::mouth::Pinch::of(rule),
        *cx.doc,
        cx.settings.proofs,
        &mut sampling,
        &mut budget,
        cx.stop,
    )
    .map_err(|e| sampling.refused(cx, e))?;
    let Meet {
        imprinted,
        classes,
        ff,
        sampled,
        ..
    } = met;
    let built = build(
        ops,
        imprinted,
        &ff,
        &classes,
        rule,
        Labels::PLAIN,
        false,
        MergeFaces::KeepOperandEdges,
        cx.promotes(),
        *cx.doc,
        &mut budget,
        cx.stop,
        cx.trace,
    )
    .map_err(|e| note_taken(cx, &sampled, e))?;
    let (mut body, mut warnings) = (built.body, built.warnings);
    let taken: Vec<_> = sampled.iter().map(|t| (t, true)).collect();
    record_sampled(
        &mut body,
        &mut warnings,
        &taken,
        (&built.origins, &built.bystanders),
        cx,
    );
    let changes = drawn.since(built.changes, &body);
    Ok((
        Done::new(
            body,
            changes,
            Report::new(warnings, Vec::new(), built.raised, budget.used()),
        ),
        (found, ff),
    ))
}

/// Refuses an operand finished under another resolution than `cx.doc`'s.
pub(crate) fn same_document(
    body: &Brep,
    operand: Operand,
    cx: &Cx<'_>,
) -> Result<(), BooleanError> {
    if body.resolution() == cx.doc.resolution() {
        Ok(())
    } else {
        Err(BooleanError::Refused(BooleanRefusal::OtherDocument {
            operand,
        }))
    }
}

/// What a selection is built from: stages 1 to 6 over two operands, the left one imprinted
/// with the right's faces and every piece classified.
#[derive(Debug, Clone)]
pub(crate) struct Meet {
    pub(crate) imprinted: Imprint,
    pub(crate) classes: Classes,
    /// What stage 4 found, which the build reads again (touches, tangent contacts).
    pub(crate) ff: FaceFace,
    /// The face pairs stage 4 answered ([`Interference::pairs`]), for the result's crossing
    /// proof (research 101).
    pub(crate) asked: Vec<(FaceId, FaceId)>,
    /// The marks of stage 2's decision sites whose sampled arm ran ([`meet_sampling`]), for
    /// the selection to record on what it builds ([`record_sampled`]).
    pub(crate) sampled: Vec<crate::contact::Taken>,
}

/// Records stage 2's sampled decisions `taken` (row PF3627) on a result: each decision
/// `Decided` on every face of `body` cut from a face it names (`origins`, the build's: a
/// face's note goes on its first edge), so a later check asks those faces again (scx-check's
/// face crossings and gaps, Full scope); at body level where none of them is left, or where
/// `origins` is `None` (a step before a merge's last, whose faces the result renumbers). The
/// body's Decided warnings are joined to `warnings`. Nothing where no sampled arm ran.
///
/// A face of `apart`, of a solid that took no part (row `PF9998`), keeps its records: what a decision
/// owes for it goes on the pieces of the other faces it names, and at body level where it names none.
/// So does what names no face, where there is such a solid. The proof of a net, a deferral no body
/// keeps, goes on a face of another solid, also where nothing is left of the net's own.
pub(crate) fn record_sampled(
    body: &mut Brep,
    warnings: &mut Vec<scx_brep::op::Warning>,
    taken: &[(&crate::contact::Taken, bool)],
    (origins, apart): (&BTreeMap<FaceId, (Side, FaceId)>, &BTreeSet<FaceId>),
    cx: &mut Cx<'_>,
) {
    if taken.is_empty() {
        return;
    }
    let mark = cx.scratch.owed_mark();
    let mut nets: BTreeSet<(Option<FaceId>, Owed)> = BTreeSet::new();
    // where a net's debt goes that has no piece left on a solid that takes part
    let mut spare: Option<Option<FaceId>> = None;
    for &(t, last) in taken {
        let mut pieces: Vec<FaceId> = if last {
            origins
                .iter()
                .filter(|(_, o)| t.faces.contains(o))
                .map(|(&id, _)| id)
                .collect()
        } else {
            Vec::new()
        };
        if let Rests::Net(owed) = t.what {
            if !net_said(body, &pieces, owed) {
                if !apart.is_empty() {
                    pieces.retain(|f| !apart.contains(f));
                    if pieces.is_empty() {
                        pieces.extend(*spare.get_or_insert_with(|| {
                            let others = body.faces().map(scx_brep::Face::id);
                            let others: Vec<_> = others.filter(|f| !apart.contains(f)).collect();
                            net_slot(body, &others)
                        }));
                    }
                }
                nets.insert((net_slot(body, &pieces), owed));
            }
            continue;
        }
        pieces.retain(|f| !apart.contains(f));
        if pieces.is_empty() {
            t.what.note(cx, None);
        }
        for id in pieces {
            t.what.note(cx, Some(Entity::Face(id)));
        }
    }
    // the nets' last: each goes where nothing is owed yet, else into a warning (`Brep::owe`)
    for (at, owed) in nets {
        if at.is_none() && !apart.is_empty() {
            // nothing is left but solids that took no part
            warnings.push(scx_brep::op::Warning {
                entity: Entity::Region(scx_brep::RegionId::OUTSIDE),
                kind: scx_brep::op::WarningKind::Deferred { owed },
            });
            continue;
        }
        Rests::Net(owed).note(cx, at.map(Entity::Face));
    }
    let unplaced = if apart.is_empty() {
        record_owed(body, cx.scratch, mark)
    } else {
        note_owed(body, cx.scratch, mark)
    };
    warnings.extend(unplaced.unwrap_or_default());
    warnings.extend(decided_warnings(body));
    warnings.sort();
    warnings.dedup();
}

/// The marks of the edges round face `id` of `body`.
fn rim_marks(body: &Brep, id: FaceId) -> impl Iterator<Item = Marks> + '_ {
    let uses = body.face(id).into_iter().flat_map(scx_brep::Face::uses);
    uses.map(|u| Marks::of_edge(u.edge()))
}

/// Whether an edge of one of `pieces`, what is left of an operand's face, says already that it
/// owes the proof `owed` of the face's net (row PF7071).
fn net_said(body: &Brep, pieces: &[FaceId], owed: Owed) -> bool {
    (pieces.iter()).any(|&id| rim_marks(body, id).any(|m| m.0.deferred().any(|o| o == owed)))
}

/// Where a result owes the proof of an operand's net, `pieces` what is left of its face: the
/// first with an edge that owes nothing, else the first, else the whole body (`None`).
fn net_slot(body: &Brep, pieces: &[FaceId]) -> Option<FaceId> {
    let free = |m: Marks| m.0.is_empty();
    let open = (pieces.iter().copied()).find(|&id| rim_marks(body, id).any(free));
    open.or_else(|| pieces.first().copied())
}

/// Stages 1 to 6 over `ops`, with what stages 1 to 4 found. Stage 2's decision sites run
/// their Prove arms: a caller that records their marks on its result asks [`meet_sampling`].
pub(crate) fn meet(
    ops: Operands<'_>,
    facts: &Incidences,
    pinch: Option<crate::mouth::Pinch>,
    doc: Document,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Meet, Interference), BooleanError> {
    let mut sampling = Sampling::new(Proofs::Prove);
    meet_sampling(ops, facts, pinch, doc, proofs, &mut sampling, budget, stop)
}

/// [`meet`], with stage 2's decision sites run under `sampling`'s mode (row PF3627): the
/// marks of those whose sampled arm ran are in the [`Meet`]'s `sampled`, for the caller to
/// record on its result; where a stage refuses they are left in `sampling`, for the caller
/// to note ([`Sampling::refused`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn meet_sampling(
    ops: Operands<'_>,
    facts: &Incidences,
    pinch: Option<crate::mouth::Pinch>,
    doc: Document,
    proofs: Proofs,
    sampling: &mut Sampling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Meet, Interference), BooleanError> {
    sampling.rest_on_nets(ops, proofs);
    sampling.common = pinch.is_some_and(crate::mouth::Pinch::keeps_common);
    sampling.unites = pinch.is_some_and(crate::mouth::Pinch::unites);
    let given = Given::of(ops, facts)?;
    let mut found = interfere_given(ops, &given, sampling, budget, stop)?;
    given.judge_edges(ops, &found, proofs, budget, stop)?;
    found.tangent = given.tangent_pairs();
    found.cuts = given.cuts();
    found.pinch = pinch;
    let lens = if pinch.is_some_and(crate::mouth::Pinch::unites) {
        ThinLens::Cross
    } else {
        ThinLens::Touch
    };
    rim_touch::fold(ops, &mut found, lens, budget, stop)?;
    let (mut ff, mut imprinted, mut classes) =
        stages_4_to_6(ops, &given, &mut found, doc, proofs, sampling, budget, stop)?;
    // PF3057: an exact line touch whose wall the mouth would open is kept at its tangent
    // answer on this pass (`ff.touching`), and so is a two cylinders' crevice (PF3356). Its
    // line is read on this arrangement: where it is the sole link between the material
    // either side (two posts meeting along it, two free cylinders), it stays the edge of
    // four fins; every other is opened (the crevice closed), stages 4 to 6 again with it.
    // perf: stages 4 to 6 twice, only where an exact line touch's wall is opened: a hole
    // tangent to a wall's end 12.24M to 14.23M instructions, a rod touching a block's top
    // from inside 14.01M to 14.79M (pin 97.7M, 115.7M; 88, PF3057). A sole link builds on
    // the first pass (the split refusals' 13-20M to 5.8-7.1M). A closed crevice of two
    // tilted pins on a block pays the first pass too: +2.4M, 32.28M to 34.69M at tilt -0.8,
    // 265.19M to 267.50M at 0.5 (pin 118.8M, 120.1M; 88, PF3356).
    if let Some(pinch) = pinch
        && !ff.touching.is_empty()
    {
        let (links, owed) =
            crate::mouth::sole_links(ops, &ff, &imprinted, &classes, pinch, budget, stop)?;
        if links != ff.touching {
            let opens =
                |walls: &[FaceId; 2]| ff.held_crevices.contains(walls) && !links.contains(walls);
            rim_touch::shut(&mut found, opens, ops.a.resolution().zone().mm());
            found.links = Some(links);
            // The points a held touch left over stand on the mouth's closing arcs (PF8231).
            found.points.append(&mut ff.left_over);
            (ff, imprinted, classes) =
                stages_4_to_6(ops, &given, &mut found, doc, proofs, sampling, budget, stop)?;
        }
        if let Some(owed) = owed {
            imprinted.draft.rest_on(owed);
        }
    }
    ff.near = crate::near_touch::find(ops, &mut found, &ff, budget, stop)?;
    let promotes = sampling.promotes;
    crate::clearance::hold_classes(
        ops,
        &found.pairs,
        &imprinted,
        &classes,
        proofs,
        promotes,
        budget,
        stop,
    )?;
    let met = Meet {
        imprinted,
        classes,
        ff,
        asked: found.pairs.clone(),
        sampled: sampling.take(),
    };
    Ok((met, found))
}

/// Stages 4 to 6 over `ops`, after stages 1 to 3 found `found`. Stage 6's classification is
/// the decision site [`DecisionSite::SampledRoots`] under `sampling`'s mode (row PF3304): under
/// [`Proofs::Sample`], where either operand has a NURBS face, its points are read by the pin's
/// ray fire ([`Reading::sampled`]) and the decision's mark, at body level, joins `sampling`'s; under Prove and Defer, and for a caller that records no marks
/// ([`meet`]), the certified reading.
fn stages_4_to_6(
    ops: Operands<'_>,
    given: &Given,
    found: &mut Interference,
    doc: Document,
    proofs: Proofs,
    sampling: &mut Sampling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(FaceFace, Imprint, Classes), BooleanError> {
    let mut ff = match face_face_sampled(ops, found, proofs, budget, stop) {
        Ok(ff) => ff,
        Err(e) => return Err(found.after_feet(e)),
    };
    for &[fa, fb] in &ff.by_cut {
        sampling.owe_on(Owed::SharedCut, vec![(Side::A, fa), (Side::B, fb)]);
    }
    for &(owed, [fa, fb]) in &ff.passed {
        sampling.owe_on(owed, vec![(Side::A, fa), (Side::B, fb)]);
    }
    crate::mouth::drop_lying(ops, &mut ff);
    if found.pinch.is_some_and(crate::corner_strip::folds) {
        crate::corner_strip::fold(ops, &found.points, &mut ff, budget, stop)?;
    }
    crate::shared_cuts::shared_cuts(ops, &mut found.points, &mut ff, budget, stop)?;
    given.judge_faces(&ff)?;
    let imprinted = imprint(
        ops,
        found,
        &ff,
        doc,
        proofs,
        Dangling::Refused,
        budget,
        stop,
    )
    .map_err(|e| ff.after_feet(e))?;
    let nurbs = has_nurbs(ops);
    let d = sampling.proofs().fork_decision_when(
        DecisionSite::SampledRoots,
        &mut (&mut *budget, stop),
        (),
        |_, ()| Ok(nurbs),
        |run, ()| {
            classify(
                ops,
                &ff,
                &imprinted,
                Reading::certified(proofs),
                run.0,
                run.1,
            )
            .map_err(Refusal::of)
        },
        |run, licence, ()| crate::sampled::classified(licence, ops, &ff, &imprinted, run),
    );
    // The classification picks which pieces are kept and cuts none: its mark names no face
    // (none for the crossing proof to ask again, no edge's record raised over the debt it
    // owes) and is kept at body level.
    let classes = sampling.keep(d, Vec::new).map_err(|e| ff.after_feet(e))?;
    Ok((ff, imprinted, classes))
}

/// Whether either operand has a NURBS face, or a procedural one read through a net that states
/// an estimate (row PF7071): where neither has, the pin's ray fire and the
/// certified search read every ray alike (analytic faces are met in closed form by both), so
/// [`DecisionSite::SampledRoots`] takes no sampled arm.
fn has_nurbs(ops: Operands<'_>) -> bool {
    Side::BOTH.into_iter().any(|side| {
        ops.of(side).faces().any(|f| match f.surface() {
            scx_surface::Surface::Nurbs(_) => true,
            scx_surface::Surface::Procedural(p) => p.pad_is_estimate(),
            _ => false,
        })
    })
}

/// Where the operands meet: stages 1 to 3, with what they read of the faces.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Interference {
    /// The plane faces stated left by one cut, `a`'s then `b`'s ([`crate::Fact::OneCut`]).
    pub(crate) cuts: Vec<[FaceId; 2]>,
    /// The face pairs whose boxes meet, by `a`'s id then `b`'s.
    pub(crate) pairs: Vec<(FaceId, FaceId)>,
    /// The merged points, in order.
    pub(crate) points: Vec<Point>,
    /// Where an edge lies on a face of the other operand, by side, edge, face, start.
    pub(crate) spans: Vec<Span>,
    /// The seams stage 2 read on neither of the two walls they stand between, by wall.
    pub(crate) apart: Vec<crate::contact::Apart>,
    /// The faces the pairs name, with their parts, read once.
    pub(crate) touched: Touched,
    /// The curved NURBS edges a contact was placed on through its foot, by side: what
    /// builds from them owes [`Owed::NurbsEdgeFoot`](scx_num::cert::Owed::NurbsEdgeFoot)
    /// (80 `BO23k` as built).
    pub(crate) feet: BTreeSet<(Side, EdgeId)>,
    /// The curved NURBS edges a stretch of which lies on a face of the other side by the
    /// pin's coincident drop, sampled, by side (80 `BO23m`).
    pub(crate) ranged: BTreeSet<(Side, EdgeId)>,
    /// The NURBS faces stage 2 read as the plane or cylinder they are (PF907, PF2242),
    /// for stage 4 to read on from.
    pub(crate) readings: crate::reading::Readings,
    /// The face pairs stated tangent along an edge ([`Fact::TangentAlong`](crate::Fact::TangentAlong)),
    /// for stage 4 to prove and skip (row AR-24).
    pub(crate) tangent: Vec<crate::given::TangentPair>,
    /// The selection's solid cells, where stage 4 opens a wall it pinches at a tangent
    /// contact ([`crate::mouth`], PF2786); `None` for a caller that reads the meet for no one
    /// selection.
    pub(crate) pinch: Option<crate::mouth::Pinch>,
    /// Where stage 4 is asked again after an exact line touch was read (PF3057): the
    /// touches whose line is the sole link between the material either side, kept at
    /// their tangent answer, every other opened. `None` on the first ask, which keeps
    /// every such touch at its tangent answer ([`FaceFace::touching`]).
    pub(crate) links: Option<BTreeSet<[FaceId; 2]>>,
    /// The crossings stage 2 read as an end vertex's touch and left out of the contacts
    /// (PF3279, [`crate::points::face_touch_of_vertex`]).
    pub(crate) touches: Vec<crate::points::VertexTouch>,
    /// The edges stage 3 shortened: two crossings of one edge made one point (PF3679,
    /// [`crate::points::Shortened`]).
    pub(crate) shortened: Vec<crate::points::Shortened>,
    /// The crossings [`rim_touch::fold`] took out between two walls whose crevice a union closes, with
    /// those walls: no section ends there once it is closed (PF8128).
    pub(crate) shut: Vec<(Point, [FaceId; 2])>,
}

impl Interference {
    /// `e` from stage 4, refused as [`BooleanUnsupported::Nurbs`](crate::BooleanUnsupported::Nurbs)
    /// at the first curved NURBS edge a contact was placed on through its foot or a stretch of
    /// which lies on a face by a sampled range, where it is a defect: stage 4 does not yet
    /// read every such point, so a failure after one is that edge's (80 `BO23m`, as `BO23k`
    /// does for the later stages).
    pub(crate) fn after_feet(&self, e: BooleanError) -> BooleanError {
        match (e, self.feet.first().or_else(|| self.ranged.first())) {
            (BooleanError::Defect(d), Some(&(side, edge))) => {
                crate::geom::nurbs_at(edge, side, crate::error::NurbsSite::AfterFoot(d))
            }
            // the work past a sampled range is not bounded by what the stages read of it:
            // the call is refused at that edge, as it was before the range answered
            (BooleanError::Exhausted { .. }, _) if !self.ranged.is_empty() => {
                self.ranged.first().map_or(e, |&(side, edge)| {
                    crate::geom::nurbs_at(edge, side, crate::error::NurbsSite::Ranged)
                })
            }
            (e, _) => e,
        }
    }
}

/// Stages 1 to 3 over `ops`, no facts given.
pub(crate) fn interfere(
    ops: Operands<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interference, BooleanError> {
    interfere_given(
        ops,
        &Given::NONE,
        &mut Sampling::new(Proofs::Prove),
        budget,
        stop,
    )
}

/// Stages 1 to 3 over `ops`, no facts given, over only the pairs of `a`'s face `only` when
/// one is named (a section scoped to one face).
pub(crate) fn interfere_only(
    ops: Operands<'_>,
    only: Option<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interference, BooleanError> {
    let mut pairs = face_pairs(ops, stop)?;
    if let Some(face) = only {
        pairs.retain(|&(fa, _)| fa == face);
    }
    let mut sampling = Sampling::new(Proofs::Prove);
    interfere_pairs(ops, pairs, &Given::NONE, &mut sampling, budget, stop)
}

/// Stages 1 to 3 over `ops`, the edge-face tests `given` covers read through it, stage 2's
/// decision sites under `sampling` ([`Sampling`]).
pub(crate) fn interfere_given(
    ops: Operands<'_>,
    given: &Given,
    sampling: &mut Sampling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interference, BooleanError> {
    let pairs = face_pairs(ops, stop)?;
    interfere_pairs(ops, pairs, given, sampling, budget, stop)
}

/// Stages 2 and 3 over `pairs` of `ops`.
pub(crate) fn interfere_pairs(
    ops: Operands<'_>,
    pairs: Vec<(FaceId, FaceId)>,
    given: &Given,
    sampling: &mut Sampling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interference, BooleanError> {
    let found = interferences(ops, &pairs, given, sampling, budget, stop)?;
    let feet = found.contacts.iter().flat_map(Contact::feet).collect();
    let ranged = found
        .spans
        .iter()
        .filter(|s| s.ranged)
        .map(|s| (s.side, s.edge))
        .collect();
    // Corners the pair stage decides one are one point from the start (PF1019).
    let mut contacts = found.contacts;
    let corners = coincident_corners(ops, &pairs, &found.touched, &contacts, budget, stop)?;
    contacts.extend(corners);
    // A crossing of two edges beside a corner that can only be that corner (PF7886).
    let contacts = without_corner_crossings(ops, contacts);
    // Where an edge meets one it hasn't left yet since a corner on it (issue 1088).
    let contacts = without_meetings_before_leaving(ops, contacts, budget, stop)?;
    // One touch of two edges, met from both sides at two places (PF8742).
    let contacts = without_twin_touches(ops, contacts, sampling)?;
    let merged = merge(ops, &found.touched, &contacts, budget, stop)?;
    let points = merged.points;
    let mut spans = found.spans;
    spans.sort_by(|p, q| {
        (p.side, p.edge, p.face)
            .cmp(&(q.side, q.edge, q.face))
            .then(p.t.min().total_cmp(&q.t.min()))
    });
    spans.dedup();
    Ok(Interference {
        cuts: Vec::new(),
        pairs,
        points,
        spans,
        apart: found.apart,
        touched: found.touched,
        feet,
        ranged,
        readings: found.readings,
        touches: found.touches,
        shortened: merged.shortened,
        shut: Vec::new(),
        tangent: Vec::new(),
        pinch: None,
        links: None,
    })
}

#[cfg(test)]
mod marked_tests {
    use super::{Named, failed};
    use crate::error::{BooleanError, BooleanRefusal};
    use scx_brep::{Entity, FaceId, Operand};

    /// A step's error between bodies built on the way names ids of those bodies: a face id
    /// that `a` and `b` also have (ids are per body) is not marked on them; the same error
    /// from the operands themselves is (t2 1218zzHC).
    #[test]
    fn a_steps_ids_are_not_marked_on_the_operands() {
        let f = FaceId::from_raw(2);
        let e = BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { faces: [f, f] });
        assert!(failed(e, Named::Steps).entities.is_empty());
        assert_eq!(
            failed(e, Named::Operands).entities,
            vec![
                (Operand::from_raw(0), Entity::Face(f)),
                (Operand::from_raw(1), Entity::Face(f))
            ]
        );
    }
}
