// Written for solidcorex. Apache-2.0.
//! [`boolean`]: the operation's signature, and the stages built so far.

use scx_brep::op::{Cx, Done, MergeFaces, Proofs, Report};
use std::collections::BTreeSet;

use scx_brep::{
    Brep, CrossProof, Document, Edge, EdgeId, Entity, Face, FaceId, Operand, Region, Shell, Vertex,
};
use scx_num::budget::{Budget, Stop};

use crate::build::build;
use crate::cells::{Labels, Rule};
use crate::classify::{Classes, classify};
use crate::contact::{Contact, Span, Touched, interferences};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::faceface::{FaceFace, face_face_sampled};
use crate::geom::{Operands, Side};
use crate::given::{Given, Incidences};
use crate::imprint::{Imprint, imprint};
use crate::pairs::face_pairs;
use crate::points::{Point, coincident_corners, merge};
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
    if core::ptr::eq(a, b) {
        return same_body(a, op, cx);
    }
    let done = combine_with(a, b, &Rule::of(op), across, cx)?;
    if done.body.faces().next().is_none() {
        refute_empty(a, b, op, &mut cx.budget(), cx.stop)?;
    }
    Ok(done)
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
    if core::ptr::eq(a, b) {
        let done = same_body(a, op, cx)?;
        let proof = CrossProof::new(&done.body, []);
        return Ok((done, proof));
    }
    let rule = Rule::of(op);
    let (done, proof) = crate::merge::merge_for(&[a, b], crate::mouth::Pinch::of(&rule), cx)?
        .into_select_proved(&rule, MergeFaces::KeepOperandEdges, inherit, cx)?;
    if done.body.faces().next().is_none() {
        refute_empty(a, b, op, &mut cx.budget(), cx.stop)?;
    }
    Ok((done, proof))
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

/// `a` combined with itself: the closed form, with no stage run (75 §7, BO20). A union or an
/// intersection of a body with itself is the body (ids kept, `changes` empty), and the
/// difference is the empty body, every entity of `a` removed. Only the same `&Brep` counts:
/// a copy is another operand and goes through the pipeline.
fn same_body(a: &Brep, op: BooleanOp, cx: &Cx<'_>) -> Result<Done<NoItems>, BooleanError> {
    if a.resolution() != cx.doc.resolution() {
        return Err(BooleanError::Refused(BooleanRefusal::OtherDocument {
            operand: Side::A.operand(),
        }));
    }
    let mut draft = a.edit();
    if op == BooleanOp::Subtract {
        let faces: Vec<_> = a.faces().map(Face::id).collect();
        let edges: Vec<_> = a.edges().map(Edge::id).collect();
        let vertices: Vec<_> = a.vertices().map(Vertex::id).collect();
        let shells: Vec<_> = a.shells().map(Shell::id).collect();
        let regions: Vec<_> = a.regions().map(Region::id).collect();
        for f in faces {
            draft.remove_face(f);
        }
        for e in edges {
            draft.remove_edge(e);
        }
        for v in vertices {
            draft.remove_vertex(v);
        }
        for s in shells {
            draft.remove_shell(s);
        }
        for r in regions {
            draft.remove_region(r);
        }
    }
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
    crate::merge::merge_for(&[a, b], crate::mouth::Pinch::of(rule), cx)?
        .into_select(rule, across, cx)
}

/// [`combine`] with `facts` stated ([`crate::boolean_given`]): no facts is [`combine`].
pub(crate) fn run(
    a: &Brep,
    b: &Brep,
    rule: &Rule<'_>,
    facts: &Incidences,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    staged(a, b, rule, facts, cx).map(|(done, _)| done)
}

/// [`run`] with what stages 1 to 4 found, for a caller that reads the meet as well as the
/// built body ([`section`](crate::section)).
pub(crate) fn staged(
    a: &Brep,
    b: &Brep,
    rule: &Rule<'_>,
    facts: &Incidences,
    cx: &mut Cx<'_>,
) -> Result<(Done<NoItems>, (Interference, FaceFace)), BooleanError> {
    for (side, body) in Side::BOTH.into_iter().zip([a, b]) {
        same_document(body, side.operand(), cx)?;
    }
    let mut budget = cx.budget();
    let ops = Operands { a, b };
    let (met, found) = meet(
        ops,
        facts,
        crate::mouth::Pinch::of(rule),
        *cx.doc,
        cx.settings.proofs,
        &mut budget,
        cx.stop,
    )?;
    let Meet {
        imprinted,
        classes,
        ff,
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
        *cx.doc,
        &mut budget,
        cx.stop,
    )?;
    Ok((
        Done::new(
            built.body,
            built.changes,
            Report::new(built.warnings, Vec::new(), built.raised, budget.used()),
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
}

/// Stages 1 to 6 over `ops`, with what stages 1 to 4 found.
pub(crate) fn meet(
    ops: Operands<'_>,
    facts: &Incidences,
    pinch: Option<crate::mouth::Pinch>,
    doc: Document,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Meet, Interference), BooleanError> {
    let given = Given::of(ops, facts)?;
    let mut found = interfere_given(ops, &given, budget, stop)?;
    given.judge_edges(ops, &found, budget, stop)?;
    found.tangent = given.tangent_pairs();
    found.pinch = pinch;
    let (mut ff, mut imprinted, mut classes) =
        stages_4_to_6(ops, &given, &mut found, doc, proofs, budget, stop)?;
    // PF3057: an exact line touch whose wall the mouth would open is kept at its tangent
    // answer on this pass (`ff.touching`). Its line is read on this arrangement: where it is
    // the sole link between the material either side (two posts meeting along it), it stays
    // the edge of four fins; every other is opened, stages 4 to 6 again with it.
    // perf: stages 4 to 6 twice, only where an exact line touch's wall is opened: a hole
    // tangent to a wall's end 12.24M to 14.23M instructions, a rod touching a block's top
    // from inside 14.01M to 14.79M (pin 97.7M, 115.7M; 88, PF3057). A sole link builds on
    // the first pass (the split refusals' 13-20M to 5.8-7.1M).
    if let Some(pinch) = pinch
        && !ff.touching.is_empty()
    {
        let links = crate::mouth::sole_links(ops, &ff, &imprinted, &classes, pinch)?;
        if links != ff.touching {
            found.links = Some(links);
            (ff, imprinted, classes) =
                stages_4_to_6(ops, &given, &mut found, doc, proofs, budget, stop)?;
        }
    }
    let met = Meet {
        imprinted,
        classes,
        ff,
        asked: found.pairs.clone(),
    };
    Ok((met, found))
}

/// Stages 4 to 6 over `ops`, after stages 1 to 3 found `found`.
fn stages_4_to_6(
    ops: Operands<'_>,
    given: &Given,
    found: &mut Interference,
    doc: Document,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(FaceFace, Imprint, Classes), BooleanError> {
    let mut ff = match face_face_sampled(ops, found, budget, stop) {
        Ok(ff) => ff,
        Err(e) => return Err(found.after_feet(e)),
    };
    crate::mouth::drop_lying(ops, &mut ff);
    given.judge_faces(&ff)?;
    let imprinted =
        imprint(ops, found, &ff, doc, proofs, budget, stop).map_err(|e| ff.after_feet(e))?;
    let classes = classify(ops, &ff, &imprinted, budget, stop).map_err(|e| ff.after_feet(e))?;
    Ok((ff, imprinted, classes))
}

/// Where the operands meet: stages 1 to 3, with what they read of the faces.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Interference {
    /// The face pairs whose boxes meet, by `a`'s id then `b`'s.
    pub(crate) pairs: Vec<(FaceId, FaceId)>,
    /// The merged points, in order.
    pub(crate) points: Vec<Point>,
    /// Where an edge lies on a face of the other operand, by side, edge, face, start.
    pub(crate) spans: Vec<Span>,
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
}

impl Interference {
    /// `e` from stage 4, refused as [`BooleanUnsupported::Nurbs`](crate::BooleanUnsupported::Nurbs)
    /// at the first curved NURBS edge a contact was placed on through its foot or a stretch of
    /// which lies on a face by a sampled range, where it is a defect: stage 4 does not yet
    /// read every such point, so a failure after one is that edge's (80 `BO23m`, as `BO23k`
    /// does for the later stages).
    pub(crate) fn after_feet(&self, e: BooleanError) -> BooleanError {
        match (e, self.feet.first().or_else(|| self.ranged.first())) {
            (BooleanError::Defect(_), Some(&(side, edge))) => {
                crate::geom::nurbs_at(edge, side, crate::error::NurbsSite::AfterFoot)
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
    interfere_given(ops, &Given::NONE, budget, stop)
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
    interfere_pairs(ops, pairs, &Given::NONE, budget, stop)
}

/// Stages 1 to 3 over `ops`, the edge-face tests `given` covers read through it.
pub(crate) fn interfere_given(
    ops: Operands<'_>,
    given: &Given,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interference, BooleanError> {
    let pairs = face_pairs(ops, stop)?;
    interfere_pairs(ops, pairs, given, budget, stop)
}

/// Stages 2 and 3 over `pairs` of `ops`.
pub(crate) fn interfere_pairs(
    ops: Operands<'_>,
    pairs: Vec<(FaceId, FaceId)>,
    given: &Given,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interference, BooleanError> {
    let found = interferences(ops, &pairs, given, budget, stop)?;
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
    let points = merge(ops, &found.touched, &contacts, budget, stop)?;
    let mut spans = found.spans;
    spans.sort_by(|p, q| {
        (p.side, p.edge, p.face)
            .cmp(&(q.side, q.edge, q.face))
            .then(p.t.min().total_cmp(&q.t.min()))
    });
    spans.dedup();
    Ok(Interference {
        pairs,
        points,
        spans,
        touched: found.touched,
        feet,
        ranged,
        readings: found.readings,
        tangent: Vec::new(),
        pinch: None,
        links: None,
    })
}
