// Written for solidcorex. Apache-2.0.
//! [`stop_at_bodies`] and [`stop_extension`]: walls, or a surface's extension, cut where they
//! first run into other bodies (research 86 §3.6, task FE2; the pin's ops `stop_at_bodies`
//! and `stop::stop_extension`). Shared by `scx_prismatic::to_next` (a surface extrude up to
//! the next bodies) and `scx_surfacing::law_up_to_body` (a law extension up to a body).
//!
//! The walls are a sheet whose generators run `along` from its start edges. Each body in the
//! way is imprinted on them. Walls take sections alone. An extension also stops at a
//! sheet's rim or join lying across it. A piece of the walls is kept
//! when it is reached from the start edges without crossing an edge a body cut. Every edge a
//! kept piece shares with a body must then be proved to have that piece behind it, against
//! `along` ([`side()`]): a piece that lies past a cut over any part of it runs on beside the
//! body, which a connected piece cannot express (the wall beside a partial body runs on, the
//! wall over it stops), so it is refused as [`StopCause::PartialShadow`] rather than kept
//! wrong. The stop computes no geometry (R18): the cuts are the imprint's, the pieces are
//! whole faces of it.
//!
//! A sheet that crosses only part of the walls' width cuts no piece off them: its section ends
//! inside a face and the imprint drops it. Where an imprint dropped one, the pieces kept are
//! imprinted once more with such sections as slits (`none_inside`), and a run of them that spans
//! more than the resolution across the way the walls run is the same refusal: the walls beside the
//! sheet run on, those at it do not.
//!
//! The pin's caps (10 000 bodies, 100 000 start points) are the budget here: one unit per
//! body and per start edge, the imprints' own work, and one per piece of an edge enclosed.
//!
//! [`stop_extension`] is the pin's own stop of an extension whose generators do not run one
//! way (a law strip off a turning edge): with no `along` to prove a side against, a kept
//! piece is checked at the pin's seven fractions of each cut edge against the original
//! surface's nearest point (Sampled, [`Owed::ExtensionSide`]).

mod side;

pub use side::{DEPTH, Side, TOUCH, Work, side};

#[cfg(test)]
mod tests;

use core::fmt;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Event, Report, settle};
use scx_brep::{
    Brep, Changes, Edge, EdgeId, EdgeShape, FaceId, Operand, Origin, RegionId, ShellId, UseGeom,
    VertexId,
};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{self, Budget, Exhausted, Stopped};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::rational::scale_by_pow2;
use scx_num::units::{Accuracy, coincident};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use crate::imprint_op::{Lines, imprint_telling, imprint_with_slits};
use crate::{BooleanError, NoItems};

/// Where the walls start and which way they run.
#[derive(Debug, Clone, Copy)]
pub struct Start<'a> {
    /// The walls' edges the generators start from (the profile's edges, or the edges of an
    /// extended surface it was not extended across). Each must be an edge of the walls with
    /// its faces past it.
    pub edges: &'a [EdgeId],
    /// The direction the generators run.
    pub along: Vec3<f64>,
}

/// What the walls are, which decides what a piece that reaches the walls' far end means.
#[derive(Debug, Clone, Copy)]
pub enum Reach<'a> {
    /// A surface extrude: a piece no body stops runs to the walls' end and stays.
    Walls,
    /// An extension of the sheet `original` (the walls before they were extended): the
    /// result is [`Stop::Clear`] when any kept piece reaches the far end (part of the
    /// extension never meets a body), and a body that cuts `original` itself is refused.
    Extension {
        /// The surface before it was extended.
        original: &'a Brep,
    },
}

/// What [`stop_at_bodies`] found.
#[derive(Debug, Clone)]
pub enum Stop {
    /// No body stops the walls: none cuts them, or (for an extension) part of the extension
    /// runs to its far end. `work` is the budget used.
    Clear {
        /// The budget used.
        work: u64,
    },
    /// The walls cut where they first meet a body: a sheet of the kept pieces, its changes
    /// against the walls (operand `k + 1` is `bodies[k]`) and the report.
    Stopped(Box<Done<NoItems>>),
}

/// Which part of a stop ran when it failed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Phase {
    /// Reading the inputs, before any body is touched.
    Params,
    /// Imprinting the bodies.
    Imprint,
    /// Choosing which pieces stay, and building them.
    Select,
}

/// Why [`stop_at_bodies`] or [`stop_extension`] gave no answer.
// Exhaustive on purpose: each caller maps every cause to its own.
#[derive(Debug, Clone, PartialEq)]
pub enum StopCause {
    /// `along` is zero or not finite.
    Direction,
    /// No start edge (or seed face) was given.
    NoStart,
    /// A start edge that is no edge of the walls.
    NotAStartEdge(EdgeId),
    /// A start edge with a face behind it (or one whose side was not proved): the walls do
    /// not run `along` from it.
    StartNotBehind(EdgeId),
    /// The imprint of `bodies[body]` (on the walls, or on the original for an extension).
    Imprint {
        /// Which body.
        body: usize,
        /// The imprint's error.
        cause: BooleanError,
    },
    /// A kept piece lies past this cut edge over part of it: the walls run on beside a body
    /// that stops only part of them, or a sheet crosses part of their width along it (PF10630).
    /// Splitting the walls along the generators there is not built (research 86, FE2 as built).
    PartialShadow(EdgeId),
    /// The side of a kept piece against this edge was not proved.
    SideUndecided(EdgeId),
    /// `bodies[body]` cuts the original surface of an extension.
    CutsOriginal {
        /// Which body.
        body: usize,
    },
    /// The kept pieces did not finish as a body.
    Build,
    /// [`stop_extension`]: a seed face that is no face of the extension, or a far edge that is
    /// no edge of it; [`faces_met_first`]: a point inside that is not finite, on no piece of
    /// the extension, or on a section between two.
    NotOfExtension,
    /// [`stop_extension`]: the original surface's nearest point to a sample of this cut edge
    /// was not found (a face the inversion does not take).
    NoFoot(EdgeId),
    /// The budget ran out.
    Exhausted,
    /// The caller's stop flag was set.
    Cancelled,
}

impl StopCause {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Direction | Self::NoStart | Self::NotAStartEdge(_) | Self::StartNotBehind(_) => {
                ErrorKind::Refused
            }
            Self::Imprint { cause, .. } => cause.kind(),
            Self::PartialShadow(_) | Self::SideUndecided(_) | Self::CutsOriginal { .. } => {
                ErrorKind::Unsupported
            }
            Self::Build => ErrorKind::Defect,
            Self::NotOfExtension => ErrorKind::Refused,
            Self::NoFoot(_) => ErrorKind::Unsupported,
            Self::Exhausted => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Direction => "direction",
            Self::NoStart => "no_start",
            Self::NotAStartEdge(_) => "not_a_start_edge",
            Self::StartNotBehind(_) => "start_not_behind",
            Self::Imprint { cause, .. } => cause.name(),
            Self::PartialShadow(_) => "partial_shadow",
            Self::SideUndecided(_) => "side_undecided",
            Self::CutsOriginal { .. } => "cuts_original",
            Self::Build => "build",
            Self::NotOfExtension => "not_of_extension",
            Self::NoFoot(_) => "no_foot",
            Self::Exhausted => "exhausted",
            Self::Cancelled => "cancelled",
        }
    }
}

/// A stop's failure: the phase it ran and why.
#[derive(Debug, Clone, PartialEq)]
pub struct StopError {
    /// The phase it failed in.
    pub phase: Phase,
    /// Why.
    pub cause: StopCause,
}

impl StopError {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        self.cause.kind()
    }
}

impl fmt::Display for StopError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let phase = match self.phase {
            Phase::Params => "reading the inputs",
            Phase::Imprint => "imprinting the bodies",
            Phase::Select => "choosing the pieces",
        };
        write!(f, "stop at bodies, {phase}: {}", self.cause.name())?;
        if let StopCause::Imprint { body, cause } = &self.cause {
            write!(f, " (body {body}: {cause})")?;
        }
        Ok(())
    }
}

impl std::error::Error for StopError {}

type Error = StopError;

const fn fail(phase: Phase, cause: StopCause) -> Error {
    StopError { phase, cause }
}

fn spent(phase: Phase) -> impl Fn(Exhausted) -> Error {
    move |_| fail(phase, StopCause::Exhausted)
}

fn halted(phase: Phase) -> impl Fn(Stopped) -> Error {
    move |_| fail(phase, StopCause::Cancelled)
}

/// Cuts `walls` (a sheet) where its generators, running `start.along` from `start.edges`,
/// first meet one of `bodies`, and keeps what lies before. The inputs are unchanged.
///
/// Returns [`Stop::Clear`] when nothing stops the walls (see [`Reach`]), else the kept
/// sheet. The result is a sheet, so it is a [`Done`], not a feature's proved solid:
/// the contract proves solids only (proposed ruling, research 86 FE2 as built).
///
/// # Errors
///
/// [`StopError`] with a [`StopCause`]: refusals of the parameters at
/// [`Phase::Params`], the imprints' errors at [`Phase::Imprint`], and the side proof's
/// refusals, the build and the budget at [`Phase::Select`].
pub fn stop_at_bodies(
    walls: &Brep,
    start: Start<'_>,
    reach: Reach<'_>,
    bodies: &[&Brep],
    cx: &mut Cx<'_>,
) -> Result<Stop, Error> {
    // the notes of the imprints, those read and set aside too, are the result's (PF3476)
    let mark = cx.scratch.owed_mark();
    let mut out =
        cx.own_budget(|budget, cx| stopped_at(walls, start, reach, bodies, budget, cx))?;
    if let Stop::Stopped(done) = &mut out {
        done.settle(cx.scratch, mark);
    }
    Ok(out)
}

/// [`stop_at_bodies`] on `budget`, before its notes are settled.
fn stopped_at(
    walls: &Brep,
    start: Start<'_>,
    reach: Reach<'_>,
    bodies: &[&Brep],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Stop, Error> {
    let along = scaled(start.along).ok_or_else(|| fail(Phase::Params, StopCause::Direction))?;
    if start.edges.is_empty() {
        return Err(fail(Phase::Params, StopCause::NoStart));
    }
    if let Some(&e) = start.edges.iter().find(|&&e| walls.edge(e).is_none()) {
        return Err(fail(Phase::Params, StopCause::NotAStartEdge(e)));
    }
    let units = u64::try_from(bodies.len() + start.edges.len()).unwrap_or(u64::MAX);
    budget.charge(units).map_err(spent(Phase::Params))?;
    match reach {
        Reach::Walls => {
            let from = (start.edges, along);
            stopped_by(walls, from, reach, bodies, Lines::Sections, budget, cx)
        }
        Reach::Extension { .. } => {
            let first: BTreeSet<EdgeId> = start.edges.iter().copied().collect();
            let made = sections_if_refused(walls, |of, before, lines| {
                if lines == Lines::Sections || before.is_some() {
                    cx.trace.event(Event::Phase("stop.again"));
                }
                let Some(c) = before else {
                    return stopped_by(of, (start.edges, along), reach, bodies, lines, budget, cx);
                };
                let mut starts = Vec::new();
                for e in of.edges().map(Edge::id) {
                    cx.stop.check().map_err(halted(Phase::Params))?;
                    budget.charge(1).map_err(spent(Phase::Params))?;
                    if piece_of(c, e, &first) {
                        starts.push(e);
                    }
                }
                stopped_by(of, (&starts, along), reach, bodies, lines, budget, cx)
            });
            made.map(|m| with_work(m, budget.used()))
        }
    }
}

/// `made`, its work what all the looks behind it spent together.
fn with_work(mut made: Stop, spent: u64) -> Stop {
    match &mut made {
        Stop::Clear { work } => *work = spent,
        Stop::Stopped(done) => done.report.work = spent,
    }
    made
}

/// Whether `e` is one of `of`, or a piece of one by `changes`.
fn piece_of(changes: &Changes, e: EdgeId, of: &BTreeSet<EdgeId>) -> bool {
    match changes.edges.origins(e) {
        None => of.contains(&e),
        Some(o) => {
            let mut from = o.as_slice().iter();
            from.any(|x| matches!(x, Origin::Edge(g) if of.contains(g)))
        }
    }
}

/// What `by` finds on `walls` with the edges of sheets counted. An edge that lies on the extension
/// without parting it (the rim of a tube standing on it, or an edge on the original itself) stops
/// nothing, but it refuses the cut: then the sections alone decide, also that nothing stops the
/// extension. Where they refuse it too, the first refusal stands.
///
/// An imprint that fails doesn't say whether an edge would have parted the extension, as where an
/// edge runs along a section of another sheet of the body. What the sections leave ends on that
/// section, so the edges are looked at once more on it: `by` takes a sheet and, for one already
/// cut, its changes. Only an edge that parts it, or a look that finds none, is an answer.
///
/// A look that runs out of budget or is stopped, also inside an imprint, ends the search.
fn sections_if_refused(
    walls: &Brep,
    mut by: impl FnMut(&Brep, Option<&Changes>, Lines) -> Result<Stop, Error>,
) -> Result<Stop, Error> {
    let ends = |e: &Error| matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled);
    let parts_not = |e: &Error| {
        matches!(
            e.cause,
            StopCause::PartialShadow(_) | StopCause::CutsOriginal { .. }
        )
    };
    let first = match by(walls, None, Lines::Extension) {
        Err(e) if ends(&e) => return Err(e),
        Err(e) if parts_not(&e) || matches!(e.cause, StopCause::Imprint { .. }) => e,
        found => return found,
    };
    let cut = match by(walls, None, Lines::Sections) {
        Ok(Stop::Stopped(cut)) if !parts_not(&first) => cut,
        Ok(found) if parts_not(&first) => return Ok(found),
        Err(second) if ends(&second) => return Err(second),
        _ => return Err(first),
    };
    match by(&cut.body, Some(&cut.changes), Lines::Extension) {
        Ok(Stop::Stopped(mut nearer)) => {
            nearer.changes = cut.changes.then(nearer.changes, &nearer.body, |op| op);
            Ok(Stop::Stopped(nearer))
        }
        Ok(Stop::Clear { .. }) => Ok(Stop::Stopped(cut)),
        Err(third) if parts_not(&third) => Ok(Stop::Stopped(cut)),
        Err(third) if ends(&third) => Err(third),
        Err(_) => Err(first),
    }
}

/// [`stopped_at`] by the `lines` the bodies write, from the edges `starts` along the unit-sized
/// `along`.
fn stopped_by(
    walls: &Brep,
    (starts, along): (&[EdgeId], Vec3<f64>),
    reach: Reach<'_>,
    bodies: &[&Brep],
    lines: Lines,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Stop, Error> {
    if let Reach::Extension { original } = reach {
        for (k, body) in bodies.iter().enumerate() {
            let (done, _) = imprint_telling(original, body, lines, budget, cx)
                .map_err(|cause| fail(Phase::Imprint, StopCause::Imprint { body: k, cause }))?;
            if done
                .changes
                .edges
                .created
                .iter()
                .any(|(_, o)| tool_made(o.as_slice()))
            {
                return Err(fail(Phase::Imprint, StopCause::CutsOriginal { body: k }));
            }
        }
    }

    // One imprint per body, chained; `changes` stays against `walls`.
    let mut cur = walls.clone();
    let mut changes: Option<Changes> = None;
    // The bodies a section of which ended inside a face, and so cut nothing.
    let mut ending: Vec<(usize, &Brep)> = Vec::new();
    for (k, &body) in bodies.iter().enumerate() {
        cx.stop.check().map_err(halted(Phase::Imprint))?;
        let (done, dropped) = imprint_telling(&cur, body, lines, budget, cx)
            .map_err(|cause| fail(Phase::Imprint, StopCause::Imprint { body: k, cause }))?;
        if dropped {
            ending.push((k, body));
        }
        if done.changes.is_empty() {
            continue;
        }
        let raw = u32::try_from(k + 1).unwrap_or(u32::MAX);
        changes = Some(match changes {
            None => renumber(done.changes, &done.body, raw),
            Some(c) => c.then(done.changes, &done.body, |op| {
                if op.raw() == 1 {
                    Operand::from_raw(raw)
                } else {
                    op
                }
            }),
        });
        cur = done.body;
    }
    let against = Against::Along(along);
    let before = match reach {
        Reach::Walls => None,
        Reach::Extension { original } => Some(original),
    };
    let mut work = Work::default();
    let Some(changes) = changes else {
        // Walls no body stops stay whole; an extension's caller asks what is met first.
        if matches!(reach, Reach::Walls) {
            none_inside(&cur, None, &ending, &against, budget, cx)?;
        }
        return Ok(Stop::Clear {
            work: budget.used(),
        });
    };

    // A wall edge is an edge of `walls` or a piece of one; every other edge is a section.
    let from_walls = |e: EdgeId| {
        changes
            .edges
            .origins(e)
            .is_none_or(|o| o.as_slice().iter().any(|x| matches!(x, Origin::Edge(_))))
    };
    let starts: BTreeSet<EdgeId> = starts.iter().copied().collect();
    let is_start = |e: EdgeId| {
        starts.contains(&e)
            || changes.edges.origins(e).is_some_and(|o| {
                o.as_slice()
                    .iter()
                    .any(|x| matches!(x, Origin::Edge(s) if starts.contains(s)))
            })
    };

    // Faces joined across uncut edges, and the start faces.
    let mut joined: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    let mut seeds = Vec::new();
    for edge in cur.edges() {
        let id = edge.id();
        let faces: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
        if is_start(id) {
            for (i, &f) in faces.iter().enumerate() {
                let s = side(edge, i, along, budget, &mut work).map_err(spent(Phase::Select))?;
                if s != Side::Past {
                    return Err(fail(Phase::Select, StopCause::StartNotBehind(id)));
                }
                seeds.push(f);
            }
        }
        if from_walls(id) {
            for &a in &faces {
                for &b in &faces {
                    if a != b {
                        joined.entry(a).or_default().push(b);
                    }
                }
            }
        }
    }
    let mut kept: BTreeSet<FaceId> = BTreeSet::new();
    while let Some(f) = seeds.pop() {
        if kept.insert(f) {
            seeds.extend(joined.get(&f).into_iter().flatten().copied());
        }
    }

    // Every cut a kept piece borders has it behind; an extension's kept piece must not
    // reach its far end.
    // An extension's kept piece that reaches its far end (a boundary edge with the piece
    // behind it) never meets a body: that is the answer, whatever the cuts say.
    if matches!(reach, Reach::Extension { .. }) {
        for edge in cur.edges() {
            let id = edge.id();
            if edge.uses().len() != 1 || !from_walls(id) || is_start(id) {
                continue;
            }
            for (i, u) in edge.uses().enumerate() {
                if !kept.contains(&u.face().id()) {
                    continue;
                }
                match side(edge, i, along, budget, &mut work).map_err(spent(Phase::Select))? {
                    Side::Past | Side::Along => {}
                    Side::Behind | Side::Mixed => {
                        return Ok(Stop::Clear {
                            work: budget.used(),
                        });
                    }
                    Side::Undecided => {
                        return Err(fail(Phase::Select, StopCause::SideUndecided(id)));
                    }
                }
            }
        }
    }
    for edge in cur.edges() {
        cx.stop.check().map_err(halted(Phase::Select))?;
        let id = edge.id();
        if from_walls(id) {
            continue;
        }
        held_back(
            edge,
            &|f| kept.contains(&f),
            &against,
            budget,
            &mut work,
            cx,
        )?;
    }

    let (body, last) =
        without(&cur, &kept, *cx.doc).ok_or_else(|| fail(Phase::Select, StopCause::Build))?;
    none_inside(&body, before, &ending, &against, budget, cx)?;
    let changes = changes.then(last, &body, |op| op);
    let report = Report::empty(budget.used());
    Ok(Stop::Stopped(Box::new(Done::new(body, changes, report))))
}

/// Whether origins name an entity of the tool (operand 1 of one imprint).
fn tool_made(origins: &[Origin]) -> bool {
    origins
        .iter()
        .any(|o| matches!(o, Origin::Operand(op, _) if op.raw() == 1))
}

/// `changes` with the tool's operand 1 renamed `raw`.
fn renumber(changes: Changes, body: &Brep, raw: u32) -> Changes {
    if raw == 1 {
        return changes;
    }
    // An empty first step, chained: `then` renames the second step's operands.
    let empty = Changes::default();
    empty.then(changes, body, |op| {
        if op.raw() == 1 {
            Operand::from_raw(raw)
        } else {
            op
        }
    })
}

/// `body` without the faces not in `kept`, and what it held only through them; `None` when
/// what is left does not finish.
pub fn without(
    body: &Brep,
    kept: &BTreeSet<FaceId>,
    doc: scx_brep::Document,
) -> Option<(Brep, Changes)> {
    without_draft(body, kept).finish(&doc).ok()
}

/// [`without`]'s draft, before it is finished.
pub(crate) fn without_draft(body: &Brep, kept: &BTreeSet<FaceId>) -> scx_brep::Draft {
    let mut draft = body.edit();
    let gone: Vec<FaceId> = body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !kept.contains(f))
        .collect();
    for f in gone {
        draft.remove_face(f);
    }
    let bare: Vec<EdgeId> = draft
        .edges()
        .filter(|e| e.fins().len() == 0)
        .map(Edge::id)
        .collect();
    for e in bare {
        draft.remove_edge(e);
    }
    let ends: BTreeSet<VertexId> = draft.edges().flat_map(|e| e.geometry().ends).collect();
    let lone: BTreeSet<VertexId> = draft
        .shells()
        .flat_map(|s| s.record().lone_vertices.clone())
        .collect();
    let loose: Vec<VertexId> = draft
        .vertices()
        .map(scx_brep::Vertex::id)
        .filter(|v| !ends.contains(v) && !lone.contains(v))
        .collect();
    for v in loose {
        draft.remove_vertex(v);
    }
    let used: BTreeSet<ShellId> = draft.faces().flat_map(|f| f.record().sides).collect();
    let empty: Vec<ShellId> = draft
        .shells()
        .filter(|s| {
            !used.contains(&s.id())
                && s.record().wires.is_empty()
                && s.record().lone_vertices.is_empty()
        })
        .map(scx_brep::Shell::id)
        .collect();
    for s in empty {
        draft.remove_shell(s);
    }
    let used: BTreeSet<RegionId> = draft.shells().map(|s| s.record().region).collect();
    let empty: Vec<RegionId> = draft
        .regions()
        .map(scx_brep::Region::id)
        .filter(|r| *r != RegionId::OUTSIDE && !used.contains(r))
        .collect();
    for r in empty {
        draft.remove_region(r);
    }
    draft
}

/// Where along each cut edge [`stop_extension`] looks at the side a kept piece lies on, as
/// fractions of the edge's interval (the pin's `SIDE_SAMPLES`).
pub const SIDE_SAMPLES: [f64; 7] = [0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875];

/// How far a kept piece may lead away from the original surface across a cut edge: the
/// cosine of the direction into it with the direction away from the surface (the pin's
/// `ON_PAST`).
pub const ON_PAST: f64 = 1e-6;

/// The extension `long` of the sheet `original`, cut where it first runs into `body`: the
/// body's faces exactly as they are, never extended (the pin's ops `stop::stop_extension`, for
/// an extension whose generators do not run one way, such as a law strip off a turning edge;
/// one whose generators run one way goes by [`stop_at_bodies`]'s [`Reach::Extension`], proved). The
/// pieces kept are those joined to the faces `seeds` (`long`'s faces that are `original`'s)
/// without crossing an edge the body cut. The inputs are unchanged.
///
/// Returns [`Stop::Clear`] when the body cuts nothing, or a kept piece holds one of the
/// `far` edges (`long`'s far end, or a piece of one): part of the extension never meets the
/// body.
///
/// Each kept piece must lie on the surface's side of every cut edge bounding it. Given
/// `along` (generators that run one way, such as a law strip off one straight edge of a
/// plane), the side is proved over the whole edge against it, as [`stop_at_bodies`] proves it.
/// Otherwise, at each of
/// [`SIDE_SAMPLES`] along the edge, the direction into the piece square to the edge
/// (`sense (N x T)`, unit) may lead away from `original`'s nearest point by no more than
/// [`ON_PAST`]. A sample on `original` itself decides nothing. Sampled: between the samples
/// nothing is checked ([`Owed::ExtensionSide`], owed on the result).
///
/// # Errors
///
/// [`StopError`] with a [`StopCause`]: [`StopCause::NoStart`] for no seed,
/// [`StopCause::NotOfExtension`] for a seed or far edge `long` lacks; the imprints' errors;
/// [`StopCause::CutsOriginal`] where the body cuts `original` (or a cut runs along it);
/// [`StopCause::PartialShadow`] for a kept piece leading away across a cut;
/// [`StopCause::SideUndecided`] where a sample can't be evaluated, [`StopCause::NoFoot`]
/// where the nearest point is not found; the build and the budget.
pub fn stop_extension(
    long: &Brep,
    original: &Brep,
    seeds: &[FaceId],
    far: &[EdgeId],
    along: Option<Vec3<f64>>,
    body: &Brep,
    cx: &mut Cx<'_>,
) -> Result<Stop, Error> {
    // the notes of every look are the result's, as in `stop_at_bodies`
    let mark = cx.scratch.owed_mark();
    let mut out = cx.own_budget(|budget, cx| {
        let made = sections_if_refused(long, |of, before, lines| {
            if lines == Lines::Sections || before.is_some() {
                cx.trace.event(Event::Phase("stop.again"));
            }
            cx.stop.check().map_err(halted(Phase::Params))?;
            let Some(c) = before else {
                return stop_extension_on(of, original, seeds, far, along, body, lines, budget, cx);
            };
            let read = u64::try_from(of.faces().len() + of.edges().len()).unwrap_or(u64::MAX);
            budget.charge(read).map_err(spent(Phase::Params))?;
            // Cut at the body, `long` ends at the section.
            let seeds: Vec<FaceId> = seeded(of, c, seeds);
            let far: Vec<EdgeId> = of
                .edges()
                .map(Edge::id)
                .filter(|&e| !of_long(c, e))
                .collect();
            stop_extension_on(of, original, &seeds, &far, along, body, lines, budget, cx)
        });
        made.map(|m| with_work(m, budget.used()))
    })?;
    if let Stop::Stopped(done) = &mut out {
        done.report.warnings = settle(&mut done.body, cx.scratch, mark);
    }
    Ok(out)
}

/// [`stop_extension`] by the `lines` the body writes, on `budget`, before its notes are settled.
#[allow(clippy::too_many_arguments)] // the public call's, and its budget
fn stop_extension_on(
    long: &Brep,
    original: &Brep,
    seeds: &[FaceId],
    far: &[EdgeId],
    along: Option<Vec3<f64>>,
    body: &Brep,
    lines: Lines,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Stop, Error> {
    let along = along
        .map(|a| scaled(a).ok_or_else(|| fail(Phase::Params, StopCause::Direction)))
        .transpose()?;
    if seeds.is_empty() {
        return Err(fail(Phase::Params, StopCause::NoStart));
    }
    if seeds.iter().any(|&f| long.face(f).is_none()) || far.iter().any(|&e| long.edge(e).is_none())
    {
        return Err(fail(Phase::Params, StopCause::NotOfExtension));
    }
    let units = u64::try_from(1 + seeds.len()).unwrap_or(u64::MAX);
    budget.charge(units).map_err(spent(Phase::Params))?;
    let (first, _) = imprint_telling(original, body, lines, budget, cx)
        .map_err(|cause| fail(Phase::Imprint, StopCause::Imprint { body: 0, cause }))?;
    if first
        .changes
        .edges
        .created
        .iter()
        .any(|(_, o)| tool_made(o.as_slice()))
    {
        return Err(fail(Phase::Imprint, StopCause::CutsOriginal { body: 0 }));
    }
    cx.stop.check().map_err(halted(Phase::Imprint))?;
    let Some(Imprinted {
        cur,
        changes,
        kept,
        dropped,
    }) = imprinted_kept(long, body, seeds, lines, budget, cx)?
    else {
        return Ok(Stop::Clear {
            work: budget.used(),
        });
    };
    // An edge of `long` or a piece of one names it; every other edge is a section.
    let piece_of = |e: EdgeId, of: &BTreeSet<EdgeId>| match changes.edges.origins(e) {
        None => of.contains(&e),
        Some(o) => o
            .as_slice()
            .iter()
            .any(|x| matches!(x, Origin::Edge(g) if of.contains(g))),
    };
    let from_long = |e: EdgeId| of_long(&changes, e);
    let far: BTreeSet<EdgeId> = far.iter().copied().collect();
    // A kept piece that holds the far end never meets the body there.
    let reached = cur
        .edges()
        .any(|e| piece_of(e.id(), &far) && e.uses().any(|u| kept.contains(&u.face().id())));
    if reached {
        return Ok(Stop::Clear {
            work: budget.used(),
        });
    }
    let faces: Vec<FaceId> = original.faces().map(scx_brep::Face::id).collect();
    let against = match along {
        Some(along) => Against::Along(along),
        None => Against::Nearest {
            original,
            faces: &faces,
        },
    };
    let mut work = Work::default();
    let mut sampled = false;
    for edge in cur.edges() {
        cx.stop.check().map_err(halted(Phase::Select))?;
        if !from_long(edge.id()) {
            sampled |= held_back(
                edge,
                &|f| kept.contains(&f),
                &against,
                budget,
                &mut work,
                cx,
            )?;
        }
    }
    let (out, last) =
        without(&cur, &kept, *cx.doc).ok_or_else(|| fail(Phase::Select, StopCause::Build))?;
    if dropped {
        sampled |= none_inside(&out, Some(original), &[(0, body)], &against, budget, cx)?;
    }
    if sampled {
        // Sampled: the side at the pin's seven fractions only (Owed doc).
        cx.scratch.owe(Owed::ExtensionSide, None);
    }
    let changes = changes.then(last, &out, |op| op);
    let report = Report::empty(budget.used());
    Ok(Stop::Stopped(Box::new(Done::new(out, changes, report))))
}

/// What a cut edge's side is read against ([`held_back`]).
enum Against<'a> {
    /// The way the generators run: proved over the whole edge ([`side()`]).
    Along(Vec3<f64>),
    /// The nearest point of a surface before it was extended, at [`SIDE_SAMPLES`] (Sampled,
    /// [`Owed::ExtensionSide`]).
    Nearest {
        /// The surface.
        original: &'a Brep,
        /// Its faces.
        faces: &'a [FaceId],
    },
}

/// Refuses the cut `edge` where a piece `kept` holds lies past it. Whether it was read at samples.
fn held_back(
    edge: Edge<'_>,
    kept: &dyn Fn(FaceId) -> bool,
    against: &Against<'_>,
    budget: &mut Budget,
    work: &mut Work,
    cx: &mut Cx<'_>,
) -> Result<bool, Error> {
    let id = edge.id();
    if !edge.uses().any(|u| kept(u.face().id())) {
        return Ok(false);
    }
    let (original, faces) = match *against {
        Against::Nearest { original, faces } => (original, faces),
        Against::Along(along) => {
            for (i, u) in edge.uses().enumerate() {
                if !kept(u.face().id()) {
                    continue;
                }
                match side(edge, i, along, budget, work).map_err(spent(Phase::Select))? {
                    Side::Behind | Side::Along => {}
                    Side::Past | Side::Mixed => {
                        return Err(fail(Phase::Select, StopCause::PartialShadow(id)));
                    }
                    Side::Undecided => {
                        return Err(fail(Phase::Select, StopCause::SideUndecided(id)));
                    }
                }
            }
            return Ok(false);
        }
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(fail(Phase::Select, StopCause::SideUndecided(id)));
    };
    let tol = accept(edge, cx);
    let mut sampled = false;
    for s in SIDE_SAMPLES {
        let t = interval.min() + s * (interval.max() - interval.min());
        let p = curve.point(t);
        let foot = foot_on(original, faces, (id, p), budget, cx)?;
        if foot.distance.mm() <= tol {
            // A cut through the original surface itself: it already meets the body.
            if edge.uses().len() > 1 {
                return Err(fail(Phase::Select, StopCause::CutsOriginal { body: 0 }));
            }
            continue;
        }
        let away = (p - foot.point) * (1.0 / foot.distance.mm());
        let tangent = curve.jet::<1>(t, Approach::Above).d[0];
        for u in edge.uses() {
            if !kept(u.face().id()) {
                continue;
            }
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                return Err(fail(Phase::Select, StopCause::SideUndecided(id)));
            };
            let n = u
                .face()
                .surface()
                .normal(pc.point(t), [Approach::Above; 2])
                .ok_or_else(|| fail(Phase::Select, StopCause::SideUndecided(id)))?;
            let into = n.as_vec().cross(tangent) * u.sense().sign();
            let len = into.length();
            if !(len.is_finite() && len > 0.0) {
                return Err(fail(Phase::Select, StopCause::SideUndecided(id)));
            }
            sampled = true;
            if into.dot(away) / len > ON_PAST {
                return Err(fail(Phase::Select, StopCause::PartialShadow(id)));
            }
        }
    }
    Ok(sampled)
}

/// A section of a body that ends inside a face of a sheet, as the imprint keeps it.
struct Slit<'a> {
    /// Which of the bodies looked at.
    body: usize,
    /// The slit's edge, with the sheet on both its sides.
    edge: Edge<'a>,
    /// Its ends.
    ends: [Point3; 2],
    /// How far it runs across the way the walls run ([`width_across`], [`width_sampled`]).
    width: f64,
    /// How far from the true section it is recorded to be drawn, where past the resolution
    /// ([`recorded`]).
    off: f64,
}

/// Refuses the kept sheet `out` where one of `bodies` (each with its place in the caller's
/// list) still crosses it: a section that ends inside a face, which the imprint that cut the
/// sheet dropped. Here it is a slit with `out` on both its sides, so one that spans any width has
/// the sheet running on past it: how steeply it leans is not asked. What the bodies cross beyond
/// the pieces kept is not looked at.
///
/// Two kinds stop nothing: a run of slits joined end to end, whichever bodies made them, that
/// together span no more than the document's resolution across the generators ([`wide`]), and a slit
/// that lies on `original`, the surface before it was extended, or its rim, over all its length
/// ([`Traces::hold`]), which the extension starts past. Whether a width was read at samples.
// perf: one more imprint of the kept sheet for each body that had a section dropped, and one of
// the original where a run has a width; none for any other body (PF10630).
fn none_inside(
    out: &Brep,
    original: Option<&Brep>,
    bodies: &[(usize, &Brep)],
    against: &Against<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, Error> {
    if bodies.is_empty() {
        return Ok(false);
    }
    cx.trace.event(Event::Phase("stop.slits"));
    let zone = cx.doc.resolution().zone().mm();
    let mut done = Vec::with_capacity(bodies.len());
    for &(k, body) in bodies {
        done.push(slit_by(out, (k, body), budget, cx)?);
    }
    let mut slits = Vec::new();
    for (i, d) in done.iter().enumerate() {
        for edge in d.body.edges() {
            cx.stop.check().map_err(halted(Phase::Select))?;
            budget.charge(1).map_err(spent(Phase::Select))?;
            if of_long(&d.changes, edge.id()) {
                continue;
            }
            let ends = ends_of(&d.body, edge)
                .ok_or_else(|| fail(Phase::Select, StopCause::SideUndecided(edge.id())))?;
            // no curve, no width told
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Err(fail(Phase::Select, StopCause::SideUndecided(edge.id())));
            };
            let drawn = Drawn {
                curve,
                interval,
                ends,
            };
            let off = recorded(edge, zone);
            let width = match *against {
                Against::Along(along) => width_across(&drawn, along, budget, cx.stop)?,
                Against::Nearest { original, faces } => {
                    width_sampled(edge, &drawn, (original, faces), budget, cx)?
                }
            };
            slits.push(Slit {
                body: i,
                edge,
                ends,
                width: added(width, 2.0 * off),
                off,
            });
        }
    }
    let sampled = matches!(against, Against::Nearest { .. }) && !slits.is_empty();
    let mut slits = wide(slits, zone, budget, cx)?;
    if let Some(original) = original
        && !slits.is_empty()
    {
        let mut left = Vec::with_capacity(slits.len());
        let mut on: BTreeMap<usize, Traces> = BTreeMap::new();
        for slit in slits {
            if let std::collections::btree_map::Entry::Vacant(e) = on.entry(slit.body)
                && let Some(&body) = bodies.get(slit.body)
            {
                e.insert(Traces::new(
                    slit_by(original, body, budget, cx)?.body,
                    budget,
                    cx,
                )?);
            }
            let held = match on.get(&slit.body) {
                Some(t) => t.hold(&slit, zone, budget, cx)?,
                None => false,
            };
            if !held {
                left.push(slit);
            }
        }
        slits = wide(left, zone, budget, cx)?;
    }
    match slits.first() {
        Some(s) => Err(fail(Phase::Select, StopCause::PartialShadow(s.edge.id()))),
        None => Ok(sampled),
    }
}

/// `sheet` imprinted by `body` (`bodies[k]` of the caller), a section that ends inside a face
/// kept as a slit.
fn slit_by(
    sheet: &Brep,
    (k, body): (usize, &Brep),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, Error> {
    cx.stop.check().map_err(halted(Phase::Select))?;
    imprint_with_slits(sheet, body, budget, cx)
        .map_err(|cause| fail(Phase::Imprint, StopCause::Imprint { body: k, cause }))
}

/// How far from the true section `edge` is recorded to be drawn, 0 where that is within `zone` and
/// where nothing is recorded, which bounds nothing: the width is then that of the drawn curve and of
/// the way between the edge's stored ends, not of a section nobody measured. A curved wall's section by a plane that leans a little is written as a ruling,
/// which runs across nothing itself (PF10709).
fn recorded(edge: Edge<'_>, zone: f64) -> f64 {
    let off = edge.accuracy().map_or(0.0, |r| r.acc.length().mm());
    if off <= zone { 0.0 } else { off }
}

/// The curve an edge is drawn as and the stored points it runs between.
struct Drawn<'a> {
    curve: &'a Curve,
    interval: &'a Extent1d,
    ends: [Point3; 2],
}

impl Drawn<'_> {
    /// The way from the first stored end to the second, enclosed.
    fn way(&self) -> Vec3<Ivl> {
        let ([p, q], i) = (self.ends, |x: f64| Ivl::from(x));
        Vec3::new(i(q.x) - i(p.x), i(q.y) - i(p.y), i(q.z) - i(p.z))
    }

    /// What that way has over the way from one end of the curve to the other: the part of the
    /// section's run the curve leaves out. The curve's points are enclosed about the first end, not
    /// rounded to the coordinates' own last places first: far from the origin that rounding can be
    /// the very difference asked for.
    fn left_out(&self) -> Vec3<Ivl> {
        let at = |t: f64| self.curve.point_about(Ivl::from(t), self.ends[0]);
        self.way() - (at(self.interval.max()) - at(self.interval.min()))
    }
}

/// `a + b`, no less than the exact sum: a run may have any number of terms.
fn added(a: f64, b: f64) -> f64 {
    (a + b).next_up()
}

/// The most of an enclosed vector's length.
fn most(v: Vec3<Ivl>) -> f64 {
    let m = |c: Ivl| c.lo.abs().max(c.hi.abs());
    Vec3::new(m(v.x), m(v.y), m(v.z)).length()
}

/// `v` as an enclosure of itself alone.
fn exact(v: Vec3<f64>) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

/// The most spans of a NURBS curve read between two looks at the stop flag.
const SPANS_AT_ONCE: usize = 256;

/// `read` over `[a, b]` of `curve` in stretches one after the other, each of at most
/// [`SPANS_AT_ONCE`] spans, repeated knots counted: before each the stop flag is read and its spans
/// are charged.
fn by_spans(
    curve: &Curve,
    (a, b): (f64, f64),
    budget: &mut Budget,
    stop: &budget::Stop,
    mut read: impl FnMut(f64, f64),
) -> Result<(), Error> {
    let mut from = a;
    loop {
        stop.check().map_err(halted(Phase::Select))?;
        let (mut spans, mut to) = (1, b);
        if let Curve::Nurbs(n) = curve {
            let knots = n.knots();
            let first = knots.partition_point(|&k| k <= from);
            let past = knots.partition_point(|&k| k < b).saturating_sub(first);
            spans = SPANS_AT_ONCE.min(past + 1);
            if past >= SPANS_AT_ONCE
                && let Some(&k) = knots.get(first + SPANS_AT_ONCE - 1)
            {
                to = k;
            }
        }
        budget
            .charge(u64::try_from(spans).unwrap_or(u64::MAX))
            .map_err(spent(Phase::Select))?;
        read(from, to);
        if to >= b {
            return Ok(());
        }
        from = to;
    }
}

/// A box around `curve` over `over`; its spans are charged ([`by_spans`]).
fn boxed(
    curve: &Curve,
    over: &Extent1d,
    budget: &mut Budget,
    stop: &budget::Stop,
) -> Result<Box3, Error> {
    let mut all: Option<Point3<Ivl>> = None;
    by_spans(curve, (over.min(), over.max()), budget, stop, |from, to| {
        let q = curve.enclose_over(from, to);
        all = Some(all.map_or(q, |a| {
            Point3::new(a.x.hull(q.x), a.y.hull(q.y), a.z.hull(q.z))
        }));
    })?;
    // no stretch read: a box that holds everything
    let q = all.unwrap_or_else(|| {
        let any = Ivl::new(f64::NEG_INFINITY, f64::INFINITY);
        Point3::new(any, any, any)
    });
    Ok([
        Point3::new(q.x.lo, q.y.lo, q.z.lo),
        Point3::new(q.x.hi, q.y.hi, q.z.hi),
    ])
}

/// The points an edge of `b` runs between.
fn ends_of(b: &Brep, e: Edge<'_>) -> Option<[Point3; 2]> {
    let [p, q] = e.ends().map(|v| b.vertex(v).map(scx_brep::Vertex::point));
    Some([p?, q?])
}

/// The coordinate `points` spread most along, to order them by.
fn widest(points: impl Iterator<Item = Point3>) -> fn(Point3) -> f64 {
    const AXES: [fn(Point3) -> f64; 3] = [|p| p.x, |p| p.y, |p| p.z];
    let mut span = [(f64::INFINITY, f64::NEG_INFINITY); 3];
    for p in points {
        for ((lo, hi), axis) in span.iter_mut().zip(AXES) {
            *lo = lo.min(axis(p));
            *hi = hi.max(axis(p));
        }
    }
    let [x, y, z] = span.map(|(lo, hi)| hi - lo);
    let [ax, ay, az] = AXES;
    if x >= y && x >= z {
        ax
    } else if y >= z {
        ay
    } else {
        az
    }
}

/// The least slit of the run slit `i` is in, by the links `of`.
fn root(of: &mut [usize], mut i: usize) -> usize {
    while let Some(&up) = of.get(i)
        && up != i
    {
        let next = of.get(up).copied().unwrap_or(up);
        if let Some(x) = of.get_mut(i) {
            *x = next;
        }
        i = next;
    }
    i
}

/// The slits in runs that span more than `zone`: those whose ends meet within it, and what
/// the two are recorded to be drawn off by, are one run, and its width is at most the sum of theirs. A section split at vertices is one section, whatever the
/// width of its pieces; slits apart from each other are judged apart.
fn wide<'a>(
    slits: Vec<Slit<'a>>,
    zone: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Slit<'a>>, Error> {
    if slits.iter().map(|s| s.width).fold(0.0, added) <= zone {
        return Ok(Vec::new());
    }
    let axis = widest(slits.iter().flat_map(|s| s.ends));
    let off: Vec<f64> = slits.iter().map(|s| s.off).collect();
    let off = |i: usize| off.get(i).copied().unwrap_or(0.0);
    let most = slits.iter().map(|s| s.off).fold(0.0, f64::max);
    let mut ends: Vec<(f64, Point3, usize)> = slits
        .iter()
        .enumerate()
        .flat_map(|(i, s)| s.ends.map(|p| (axis(p), p, i)))
        .collect();
    ends.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut of: Vec<usize> = (0..slits.len()).collect();
    for (n, &(at, p, i)) in ends.iter().enumerate() {
        cx.stop.check().map_err(halted(Phase::Select))?;
        for &(_, q, j) in ends
            .iter()
            .skip(n + 1)
            .take_while(|(x, _, _)| x - at <= zone + off(i) + most)
        {
            cx.stop.check().map_err(halted(Phase::Select))?;
            budget.charge(1).map_err(spent(Phase::Select))?;
            if (p - q).length() <= zone + off(i) + off(j) {
                let (a, b) = (root(&mut of, i), root(&mut of, j));
                if let Some(x) = of.get_mut(a.max(b)) {
                    *x = a.min(b);
                }
            }
        }
    }
    let mut widths: BTreeMap<usize, f64> = BTreeMap::new();
    let runs: Vec<usize> = (0..slits.len()).map(|i| root(&mut of, i)).collect();
    for (&r, s) in runs.iter().zip(&slits) {
        let w = widths.entry(r).or_default();
        *w = added(*w, s.width);
    }
    Ok(slits
        .into_iter()
        .zip(runs)
        // a width not told is no width within the zone
        .filter(|(_, r)| !widths.get(r).is_some_and(|w| *w <= zone))
        .map(|(s, _)| s)
        .collect())
}

/// A box: its least and greatest corner.
type Box3 = [Point3; 2];

/// Whether `p` is in `b` grown by `by`.
fn in_box(p: Point3, [lo, hi]: &Box3, by: f64) -> bool {
    [(p.x, lo.x, hi.x), (p.y, lo.y, hi.y), (p.z, lo.z, hi.z)]
        .iter()
        .all(|(x, lo, hi)| lo - by <= *x && *x <= hi + by)
}

/// The edges a body leaves on the original surface, each with a box around it.
struct Traces {
    /// The original with the body's sections on it, as slits where they end inside a face.
    body: Brep,
    /// The coordinate the boxes are ordered by.
    axis: fn(Point3) -> f64,
    /// The edges by where their boxes begin.
    edges: Vec<(f64, Box3, EdgeId)>,
}

/// Each edge that has a curve, in a box around it. One unit is charged and the stop flag read for an
/// edge that has none, and for one that has, as its spans are read ([`boxed`]).
fn boxes_of<'a>(
    edges: impl Iterator<Item = Edge<'a>>,
    budget: &mut Budget,
    stop: &budget::Stop,
) -> Result<Vec<(Box3, EdgeId)>, Error> {
    let mut all = Vec::new();
    for e in edges {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            all.push((boxed(curve, interval, budget, stop)?, e.id()));
        } else {
            stop.check().map_err(halted(Phase::Select))?;
            budget.charge(1).map_err(spent(Phase::Select))?;
        }
    }
    Ok(all)
}

impl Traces {
    fn new(body: Brep, budget: &mut Budget, cx: &Cx<'_>) -> Result<Self, Error> {
        let all = boxes_of(body.edges(), budget, cx.stop)?;
        let axis = widest(all.iter().flat_map(|(b, _)| *b));
        let mut edges: Vec<_> = all.into_iter().map(|(b, e)| (axis(b[0]), b, e)).collect();
        edges.sort_by(|a, b| a.0.total_cmp(&b.0));
        Ok(Self { body, axis, edges })
    }

    /// Whether all of `slit` is proved to lie within `zone` of one of these edges, a section on the
    /// original or its rim. One drawn farther than that from its section is not told; what the
    /// original's own edges record does not matter, as they are where it ends (a body scaled up
    /// records its scaled resolution on every edge).
    fn hold(
        &self,
        slit: &Slit<'_>,
        zone: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, Error> {
        let EdgeShape::Curve { curve, interval } = slit.edge.shape() else {
            return Ok(false);
        };
        if slit.off > 0.0 {
            return Ok(false);
        }
        let [p, q] = slit.ends;
        let on = [p, q, curve.point(interval.mid())];
        let first = (self.axis)(p).min((self.axis)(q));
        for (_, b, e) in self
            .edges
            .iter()
            .take_while(|(lo, _, _)| *lo <= first + zone)
        {
            cx.stop.check().map_err(halted(Phase::Select))?;
            budget.charge(1).map_err(spent(Phase::Select))?;
            if !on.iter().all(|&p| in_box(p, b, zone)) {
                continue;
            }
            let Some(EdgeShape::Curve {
                curve: other,
                interval: over,
            }) = self.body.edge(*e).map(Edge::shape)
            else {
                continue;
            };
            // what the proof reads of the two before its own charges
            by_spans(
                curve,
                (interval.min(), interval.max()),
                budget,
                cx.stop,
                |_, _| {},
            )?;
            by_spans(other, (over.min(), over.max()), budget, cx.stop, |_, _| {})?;
            let near = curve.proved_near(interval, other, over, zone, &[], budget, cx.stop);
            match near {
                Ok(true) => return Ok(true),
                Err(CurveError::Exhausted(_)) => {
                    return Err(fail(Phase::Select, StopCause::Exhausted));
                }
                Err(CurveError::Stopped) => {
                    return Err(fail(Phase::Select, StopCause::Cancelled));
                }
                // not proved
                Ok(false) | Err(_) => {}
            }
        }
        Ok(false)
    }
}

/// The power of two `2^k` that `x`, finite and above zero, is at least and less than twice.
fn binade(x: f64) -> i64 {
    let (x, lift) = if x < f64::MIN_POSITIVE {
        (x * 9_007_199_254_740_992.0, 53)
    } else {
        (x, 0)
    };
    i64::try_from((x.to_bits() >> 52) & 0x7ff).unwrap_or(0) - 1023 - lift
}

/// `v` times the power of two that brings its largest component to `[1, 2)`, so that neither its
/// length nor its products underflow or overflow; `None` where it is zero or not finite.
fn scaled(v: Vec3<f64>) -> Option<Vec3<f64>> {
    if !(v.x.is_finite() && v.y.is_finite() && v.z.is_finite()) {
        return None;
    }
    let most = v.x.abs().max(v.y.abs()).max(v.z.abs());
    (most > 0.0).then(|| {
        let by = -binade(most);
        Vec3::new(
            scale_by_pow2(v.x, by),
            scale_by_pow2(v.y, by),
            scale_by_pow2(v.z, by),
        )
    })
}

/// How many pieces [`width_across`] encloses an edge's derivative over.
const WIDTH_PIECES: u32 = 16;

/// What the plain interval sums of [`width_across`] may be off by for want of outward rounding, over
/// the product of the lengths (as [`side()`]'s margin).
const WIDTH_MARGIN: f64 = 1e-13;

/// An upper bound of how far an edge runs across `along` ([`scaled`]), the greater of two: the way
/// between its stored ends, across; and the length of its curve's tangent across, enclosed on
/// [`WIDTH_PIECES`] pieces or more ([`by_spans`]), each times its own length of parameter, with what
/// the curve leaves out of the run between the ends ([`Drawn::left_out`]). Infinite where it is not
/// told (a box that is not finite).
fn width_across(
    edge: &Drawn<'_>,
    along: Vec3<f64>,
    budget: &mut Budget,
    stop: &budget::Stop,
) -> Result<f64, Error> {
    let (len, a) = (along.length(), exact(along));
    let across = |v: Vec3<Ivl>| most(v.cross(a)) / len * (1.0 + WIDTH_MARGIN);
    let (lo, hi) = (edge.interval.min(), edge.interval.max());
    let mut sum = across(edge.left_out());
    let mut from = lo;
    for i in 1..=WIDTH_PIECES {
        // Consecutive stored parameters from one end to the other, whatever their rounding.
        let to = if i == WIDTH_PIECES {
            hi
        } else {
            (lo + (hi - lo) * (f64::from(i) / f64::from(WIDTH_PIECES))).clamp(from, hi)
        };
        by_spans(edge.curve, (from, to), budget, stop, |from, to| {
            let t = edge.curve.enclose_jet_over(from, to).d[0];
            sum = added(sum, run_across(t, a, len, to - from));
        })?;
        from = to;
    }
    Ok(told(sum, across(edge.way())))
}

/// The greater of two bounds; infinite where either is no number.
fn told(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::INFINITY
    } else {
        a.max(b)
    }
}

/// `by` times the most the enclosed tangent `t` has across `a`, of length `len`; infinite where `t`
/// is not finite.
fn run_across(t: Vec3<Ivl>, a: Vec3<Ivl>, len: f64, by: f64) -> f64 {
    let bound = |c: Ivl| c.lo.abs().max(c.hi.abs());
    let largest = bound(t.x).max(bound(t.y)).max(bound(t.z));
    if ![t.x, t.y, t.z]
        .iter()
        .all(|c| c.lo.is_finite() && c.hi.is_finite())
    {
        return f64::INFINITY;
    }
    if largest <= 0.0 {
        return 0.0;
    }
    let up = binade(largest);
    let down = |c: Ivl| Ivl {
        lo: scale_by_pow2(c.lo, -up),
        hi: scale_by_pow2(c.hi, -up),
    };
    let t = Vec3::new(down(t.x), down(t.y), down(t.z));
    scale_by_pow2((most(t.cross(a)) / len + WIDTH_MARGIN * most(t)) * by, up)
}

/// How far `edge` runs across the way `original` was extended, read at [`SIDE_SAMPLES`]: at each,
/// the part of the tangent square to the direction away from the nearest point of `original`; all
/// of the tangent at a sample on `original` itself, which has no such direction. The way
/// between the stored ends, and what the curve leaves out of it, count as in [`width_across`], across
/// the direction at the middle sample. Seven points say nothing of the curve between them: sampled
/// ([`Owed::ExtensionSide`]).
fn width_sampled(
    edge: Edge<'_>,
    drawn: &Drawn<'_>,
    (original, faces): (&Brep, &[FaceId]),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<f64, Error> {
    let id = edge.id();
    let (curve, interval) = (drawn.curve, drawn.interval);
    let tol = accept(edge, cx);
    let span = interval.max() - interval.min();
    let (mut sum, mut left, mut way) = (0.0, 0.0, 0.0);
    for (i, s) in SIDE_SAMPLES.into_iter().enumerate() {
        let t = interval.min() + s * span;
        let p = curve.point(t);
        let foot = foot_on(original, faces, (id, p), budget, cx)?;
        let across = |v: Vec3<Ivl>| {
            if foot.distance.mm() <= tol {
                most(v)
            } else {
                most(v.cross(exact(p - foot.point))) / foot.distance.mm()
            }
        };
        sum += across(exact(curve.jet::<1>(t, Approach::Above).d[0] * span));
        if 2 * i + 1 == SIDE_SAMPLES.len() {
            (left, way) = (across(drawn.left_out()), across(drawn.way()));
        }
    }
    Ok(told(left + sum * (1.0 / 7.0), way))
}

/// How near the original surface a point of `edge` counts as on it.
fn accept(edge: Edge<'_>, cx: &Cx<'_>) -> f64 {
    coincident(
        cx.doc.resolution(),
        edge.accuracy().map_or_else(Accuracy::default, |r| r.acc),
        Accuracy::default(),
    )
    .mm()
}

/// The nearest point of `original` to `p`, a point of the cut edge `id`.
fn foot_on(
    original: &Brep,
    faces: &[FaceId],
    (id, p): (EdgeId, Point3),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<scx_bodyq::Nearest, Error> {
    budget.charge(1).map_err(spent(Phase::Select))?;
    scx_bodyq::closest_to_point(original, faces, &[], p, budget, cx.stop)
        .map_err(|e| match e {
            scx_bodyq::BodyqError::Exhausted { .. } => fail(Phase::Select, StopCause::Exhausted),
            scx_bodyq::BodyqError::Cancelled => fail(Phase::Select, StopCause::Cancelled),
            _ => fail(Phase::Select, StopCause::NoFoot(id)),
        })?
        .ok_or_else(|| fail(Phase::Select, StopCause::NoFoot(id)))
}

/// Whether edge `e` of an imprint is an edge of the imprinted body or a piece of one (the rest
/// are sections, where the tool cut it).
fn of_long(changes: &Changes, e: EdgeId) -> bool {
    changes
        .edges
        .origins(e)
        .is_none_or(|o| o.as_slice().iter().any(|x| matches!(x, Origin::Edge(_))))
}

/// An extension imprinted by a body ([`imprinted_kept`]).
struct Imprinted {
    /// The extension with the body's sections on it.
    cur: Brep,
    /// The imprint's changes, over the extension.
    changes: Changes,
    /// The faces of `cur` joined to the seeds without crossing a section.
    kept: BTreeSet<FaceId>,
    /// Whether a section that ends inside a face was dropped.
    dropped: bool,
}

/// `long` imprinted by `body` (sections and sheet edges), its pieces joined to `seeds` (or
/// pieces of them) across `long`'s own edges, never across a section: the pin's imprint and
/// `regions_at` of `stop_extension` and `faces_met_first`. `None` where the imprint changes
/// nothing.
fn imprinted_kept(
    long: &Brep,
    body: &Brep,
    seeds: &[FaceId],
    lines: Lines,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Imprinted>, Error> {
    let (done, dropped) = imprint_telling(long, body, lines, budget, cx)
        .map_err(|cause| fail(Phase::Imprint, StopCause::Imprint { body: 0, cause }))?;
    if done.changes.is_empty() {
        return Ok(None);
    }
    let (cur, changes) = (done.body, done.changes);
    let starts = seeded(&cur, &changes, seeds);
    let kept = joined_to(&cur, &changes, starts);
    Ok(Some(Imprinted {
        cur,
        changes,
        kept,
        dropped,
    }))
}

/// The faces of `cur` that are `seeds`, or pieces of them by `changes`.
fn seeded(cur: &Brep, changes: &Changes, seeds: &[FaceId]) -> Vec<FaceId> {
    let seeds: BTreeSet<FaceId> = seeds.iter().copied().collect();
    cur.faces()
        .map(scx_brep::Face::id)
        .filter(|&id| match changes.faces.origins(id) {
            None => seeds.contains(&id),
            Some(o) => o
                .as_slice()
                .iter()
                .any(|x| matches!(x, Origin::Face(g) if seeds.contains(g))),
        })
        .collect()
}

/// The faces of `cur` (`long` imprinted, `changes`) joined to the faces `starts` across
/// `long`'s own edges, never across a section (the pin's `regions_at`).
fn joined_to(cur: &Brep, changes: &Changes, mut stack: Vec<FaceId>) -> BTreeSet<FaceId> {
    let mut joined: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for edge in cur.edges() {
        if of_long(changes, edge.id()) {
            let faces: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
            for &a in &faces {
                for &b in &faces {
                    if a != b {
                        joined.entry(a).or_default().push(b);
                    }
                }
            }
        }
    }
    let mut kept: BTreeSet<FaceId> = BTreeSet::new();
    while let Some(f) = stack.pop() {
        if kept.insert(f) {
            stack.extend(joined.get(&f).into_iter().flatten().copied());
        }
    }
    kept
}

/// A face of a body that an extension meets first ([`faces_met_first`]).
#[derive(Debug, Clone, PartialEq)]
pub struct MetFirst {
    /// The body's face.
    pub face: FaceId,
    /// Points along the sections where the extension meets it first, at [`SIDE_SAMPLES`] of
    /// each (inside the section): where a cut that stops the extension on this face must end.
    pub points: Vec<Point3>,
}

/// What [`faces_met_first`] found.
#[derive(Debug, Clone, PartialEq)]
pub struct MetFirsts {
    /// The faces met first, least first.
    pub faces: Vec<MetFirst>,
    /// [`Owed::ExtensionSide`] where a side was read at samples (the pin's seven fractions;
    /// between them nothing is checked), `None` where no section was sampled.
    pub owed: Option<Owed>,
}

/// The faces of `body` that `long`, the extension of the sheet `original`, first meets (the
/// pin's ops `stop::faces_met_first`, SolidCraft #31077): `body` imprinted on `long` as
/// [`stop_extension`] imprints it, the pieces joined to those the points `inside` (inside
/// `original`'s faces) lie on kept (the pin's `regions_at`: a piece of a face a section split
/// holds the point or not), and of the
/// sections that bound a kept piece, those the piece lies before somewhere: at one of
/// [`SIDE_SAMPLES`] along the section, the direction into the piece square to it
/// (`sense (N x T)`, unit) leads back toward `original`'s nearest point by more than
/// [`ON_PAST`]. Each such section lies on the face of `body` nearest its middle (within the
/// coincidence of its accuracy): those faces, each with points along its sections. The inputs
/// are unchanged.
///
/// A side of the body the extension runs along (the direction into the piece square to the
/// way back) and its far side (the piece runs on past it) are not met first; a slit a sheet
/// cuts inside the extension is, by the side that faces back. Where `body` is smaller than the
/// extension, so that [`stop_extension`] finds a kept piece holding the far end, these are
/// the faces whose surfaces, extended, may stop the rest: the caller cuts with them and checks
/// the cut ends on the points given.
///
/// Empty where the body cuts nothing, or nothing it meets from in front. A sample the side
/// can't be read at (no normal there) decides nothing, as in the pin. Sampled: between the
/// samples nothing is checked ([`Owed::ExtensionSide`], returned in [`MetFirsts::owed`]).
///
/// # Errors
///
/// [`StopError`] with a [`StopCause`]: [`StopCause::NoStart`] for no seed,
/// [`StopCause::NotOfExtension`] for a point inside that is not finite, on no piece of the
/// imprinted extension or between two; the imprint's errors;
/// [`StopCause::CutsOriginal`] where a section between two pieces runs on `original` itself;
/// [`StopCause::NoFoot`] where the nearest point is not found; the budget.
pub fn faces_met_first(
    long: &Brep,
    original: &Brep,
    inside: &[Point3],
    body: &Brep,
    cx: &mut Cx<'_>,
) -> Result<MetFirsts, Error> {
    cx.own_budget(|budget, cx| {
        let met = faces_met_first_on(long, original, inside, body, budget, cx)?;
        // Its answer has no report.
        cx.scratch.note_unreported(budget.used());
        Ok(met)
    })
}

/// [`faces_met_first`] on `budget`.
fn faces_met_first_on(
    long: &Brep,
    original: &Brep,
    inside: &[Point3],
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<MetFirsts, Error> {
    if inside.is_empty() {
        return Err(fail(Phase::Params, StopCause::NoStart));
    }
    if !inside
        .iter()
        .all(|p| p.x.is_finite() && p.y.is_finite() && p.z.is_finite())
    {
        return Err(fail(Phase::Params, StopCause::NotOfExtension));
    }
    let units = u64::try_from(1 + inside.len()).unwrap_or(u64::MAX);
    budget.charge(units).map_err(spent(Phase::Params))?;
    let none = MetFirsts {
        faces: Vec::new(),
        owed: None,
    };
    // A section that ends inside a face of `long` kept as a slit (the pin's `imprint_edges`).
    let done = imprint_with_slits(long, body, budget, cx)
        .map_err(|cause| fail(Phase::Imprint, StopCause::Imprint { body: 0, cause }))?;
    if done.changes.is_empty() {
        return Ok(none);
    }
    let (cur, changes) = (done.body, done.changes);
    let accept = |a: Option<&scx_num::cert::Recorded>| {
        coincident(
            cx.doc.resolution(),
            a.map_or_else(Accuracy::default, |r| r.acc),
            Accuracy::default(),
        )
        .mm()
    };
    // The pieces the points inside lie on (the pin's `regions_at`): a section splits one face
    // of `long` into pieces, and only those holding a point inside are the extension's start.
    let pieces: Vec<FaceId> = cur.faces().map(scx_brep::Face::id).collect();
    let mut starts: Vec<FaceId> = Vec::with_capacity(inside.len());
    for &p in inside {
        let at = scx_bodyq::closest_to_point(&cur, &pieces, &[], p, budget, cx.stop).map_err(
            |e| match e {
                scx_bodyq::BodyqError::Exhausted { .. } => {
                    fail(Phase::Params, StopCause::Exhausted)
                }
                scx_bodyq::BodyqError::Cancelled => fail(Phase::Params, StopCause::Cancelled),
                _ => fail(Phase::Params, StopCause::NotOfExtension),
            },
        )?;
        // A point on no piece, or on a section between two (equally near both), starts none.
        match at {
            Some(at) if at.distance.mm() <= accept(None) => match at.member {
                scx_brep::Entity::Face(f) => starts.push(f),
                _ => return Err(fail(Phase::Params, StopCause::NotOfExtension)),
            },
            _ => return Err(fail(Phase::Params, StopCause::NotOfExtension)),
        }
    }
    let kept = joined_to(&cur, &changes, starts);
    let faces: Vec<FaceId> = original.faces().map(scx_brep::Face::id).collect();
    let targets: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let no_foot = |id: EdgeId| {
        move |e: scx_bodyq::BodyqError| match e {
            scx_bodyq::BodyqError::Exhausted { .. } => fail(Phase::Select, StopCause::Exhausted),
            scx_bodyq::BodyqError::Cancelled => fail(Phase::Select, StopCause::Cancelled),
            _ => fail(Phase::Select, StopCause::NoFoot(id)),
        }
    };
    let mut sampled = false;
    let mut met: BTreeMap<FaceId, Vec<Point3>> = BTreeMap::new();
    for edge in cur.edges() {
        cx.stop.check().map_err(halted(Phase::Select))?;
        let id = edge.id();
        if of_long(&changes, id) || !edge.uses().any(|u| kept.contains(&u.face().id())) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let tol = accept(edge.accuracy());
        let at = |s: f64| interval.min() + s * (interval.max() - interval.min());
        let mut back = false;
        for s in SIDE_SAMPLES {
            budget.charge(1).map_err(spent(Phase::Select))?;
            let t = at(s);
            let p = curve.point(t);
            let foot = scx_bodyq::closest_to_point(original, &faces, &[], p, budget, cx.stop)
                .map_err(no_foot(id))?
                .ok_or_else(|| fail(Phase::Select, StopCause::NoFoot(id)))?;
            if foot.distance.mm() <= tol {
                // A section through the original surface itself: it already meets the body.
                if edge.uses().len() > 1 {
                    return Err(fail(Phase::Select, StopCause::CutsOriginal { body: 0 }));
                }
                continue;
            }
            let away = (p - foot.point) * (1.0 / foot.distance.mm());
            let tangent = curve.jet::<1>(t, Approach::Above).d[0];
            // Each side of the section on a kept piece: a slit has one on either side.
            for u in edge.uses().filter(|u| kept.contains(&u.face().id())) {
                let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                    continue;
                };
                let Some(n) = u.face().surface().normal(pc.point(t), [Approach::Above; 2]) else {
                    continue;
                };
                let into = n.as_vec().cross(tangent) * u.sense().sign();
                let len = into.length();
                if !(len.is_finite() && len > 0.0) {
                    continue;
                }
                sampled = true;
                back |= into.dot(away) / len < -ON_PAST;
            }
        }
        if !back {
            continue;
        }
        // The section lies on the body's face nearest its middle (the pin's `Body::face_at`).
        let middle = curve.point(at(0.5));
        let near = scx_bodyq::closest_to_point(body, &targets, &[], middle, budget, cx.stop)
            .map_err(no_foot(id))?;
        let Some(near) = near.filter(|n| n.distance.mm() <= tol) else {
            continue;
        };
        let scx_brep::Entity::Face(face) = near.member else {
            continue;
        };
        met.entry(face)
            .or_default()
            .extend(SIDE_SAMPLES.into_iter().map(|s| curve.point(at(s))));
    }
    Ok(MetFirsts {
        faces: met
            .into_iter()
            .map(|(face, points)| MetFirst { face, points })
            .collect(),
        // Sampled: the side at the pin's seven fractions only (Owed doc).
        owed: sampled.then_some(Owed::ExtensionSide),
    })
}

impl scx_brep::Located for StopCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotAStartEdge(c0)
            | Self::StartNotBehind(c0)
            | Self::PartialShadow(c0)
            | Self::SideUndecided(c0)
            | Self::NoFoot(c0) => c0.loci(),
            Self::Imprint { cause, .. } => cause.loci(),
            Self::Direction
            | Self::NoStart
            | Self::CutsOriginal { .. }
            | Self::Build
            | Self::NotOfExtension
            | Self::Exhausted
            | Self::Cancelled => Vec::new(),
        }
    }
}

impl scx_brep::Located for StopError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        self.cause.loci()
    }
}
