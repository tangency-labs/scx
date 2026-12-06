// Written for solidcorex. Apache-2.0.
//! [`stop_at_bodies`] and [`stop_extension`]: walls, or a surface's extension, cut where they
//! first run into other bodies (research 86 §3.6, task FE2; the pin's ops `stop_at_bodies`
//! and `stop::stop_extension`). Shared by `scx_prismatic::to_next` (a surface extrude up to
//! the next bodies) and `scx_surfacing::law_up_to_body` (a law extension up to a body).
//!
//! The walls are a sheet whose generators run `along` from its start edges. Each body in the
//! way is imprinted on them ([`imprint`], sections only), and a piece of the walls is kept
//! when it is reached from the start edges without crossing an edge a body cut. Every edge a
//! kept piece shares with a body must then be proved to have that piece behind it, against
//! `along` ([`side()`]): a piece that lies past a cut over any part of it runs on beside the
//! body, which a connected piece cannot express (the wall beside a partial body runs on, the
//! wall over it stops), so it is refused as [`StopCause::PartialShadow`] rather than kept
//! wrong. The stop computes no geometry (R18): the cuts are the imprint's, the pieces are
//! whole faces of it.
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

use core::fmt;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report, settle};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, FaceId, Operand, Origin, RegionId, ShellId, UseGeom, VertexId,
};
use scx_num::budget::{Exhausted, Stopped};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::units::{Accuracy, coincident};
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use crate::{BooleanError, Imprint, NoItems, imprint};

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
    /// that stops only part of them. Splitting the walls along the generators there is not
    /// built (research 86, FE2 as built).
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
    /// no edge of it.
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
        write!(
            f,
            "stop at bodies ({:?}): {}",
            self.phase,
            self.cause.name()
        )?;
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
    let along = start.along;
    let len = along.dot(along).sqrt();
    if !(len.is_finite() && len > 0.0) {
        return Err(fail(Phase::Params, StopCause::Direction));
    }
    if start.edges.is_empty() {
        return Err(fail(Phase::Params, StopCause::NoStart));
    }
    if let Some(&e) = start.edges.iter().find(|&&e| walls.edge(e).is_none()) {
        return Err(fail(Phase::Params, StopCause::NotAStartEdge(e)));
    }
    let mut budget = cx.budget();
    let units = u64::try_from(bodies.len() + start.edges.len()).unwrap_or(u64::MAX);
    budget.charge(units).map_err(spent(Phase::Params))?;

    if let Reach::Extension { original } = reach {
        for (k, body) in bodies.iter().enumerate() {
            let done = imprint(original, body, Imprint::Edges, cx)
                .map_err(|cause| fail(Phase::Imprint, StopCause::Imprint { body: k, cause }))?;
            budget
                .charge(done.report.work)
                .map_err(spent(Phase::Imprint))?;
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
    for (k, body) in bodies.iter().enumerate() {
        cx.stop.check().map_err(halted(Phase::Imprint))?;
        let done = imprint(&cur, body, Imprint::Edges, cx)
            .map_err(|cause| fail(Phase::Imprint, StopCause::Imprint { body: k, cause }))?;
        budget
            .charge(done.report.work)
            .map_err(spent(Phase::Imprint))?;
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
    let Some(changes) = changes else {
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
    let starts: BTreeSet<EdgeId> = start.edges.iter().copied().collect();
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
    let mut work = Work::default();
    for edge in cur.edges() {
        let id = edge.id();
        let faces: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
        if is_start(id) {
            for (i, &f) in faces.iter().enumerate() {
                let s =
                    side(edge, i, along, &mut budget, &mut work).map_err(spent(Phase::Select))?;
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
                match side(edge, i, along, &mut budget, &mut work).map_err(spent(Phase::Select))? {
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
        for (i, u) in edge.uses().enumerate() {
            if !kept.contains(&u.face().id()) {
                continue;
            }
            match side(edge, i, along, &mut budget, &mut work).map_err(spent(Phase::Select))? {
                Side::Behind | Side::Along => {}
                Side::Past | Side::Mixed => {
                    return Err(fail(Phase::Select, StopCause::PartialShadow(id)));
                }
                Side::Undecided => {
                    return Err(fail(Phase::Select, StopCause::SideUndecided(id)));
                }
            }
        }
    }

    let (body, last) =
        without(&cur, &kept, *cx.doc).ok_or_else(|| fail(Phase::Select, StopCause::Build))?;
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
        .map(scx_brep::Edge::id)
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
    draft.finish(&doc).ok()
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
    if let Some(a) = along {
        let len = a.dot(a).sqrt();
        if !(len.is_finite() && len > 0.0) {
            return Err(fail(Phase::Params, StopCause::Direction));
        }
    }
    if seeds.is_empty() {
        return Err(fail(Phase::Params, StopCause::NoStart));
    }
    if seeds.iter().any(|&f| long.face(f).is_none()) || far.iter().any(|&e| long.edge(e).is_none())
    {
        return Err(fail(Phase::Params, StopCause::NotOfExtension));
    }
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let units = u64::try_from(1 + seeds.len()).unwrap_or(u64::MAX);
    budget.charge(units).map_err(spent(Phase::Params))?;
    let first = imprint(original, body, Imprint::Edges, cx)
        .map_err(|cause| fail(Phase::Imprint, StopCause::Imprint { body: 0, cause }))?;
    budget
        .charge(first.report.work)
        .map_err(spent(Phase::Imprint))?;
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
    let done = imprint(long, body, Imprint::Edges, cx)
        .map_err(|cause| fail(Phase::Imprint, StopCause::Imprint { body: 0, cause }))?;
    budget
        .charge(done.report.work)
        .map_err(spent(Phase::Imprint))?;
    if done.changes.is_empty() {
        return Ok(Stop::Clear {
            work: budget.used(),
        });
    }
    let (cur, changes) = (done.body, done.changes);
    // An edge of `long` or a piece of one names it; every other edge is a section.
    let piece_of = |e: EdgeId, of: &BTreeSet<EdgeId>| match changes.edges.origins(e) {
        None => of.contains(&e),
        Some(o) => o
            .as_slice()
            .iter()
            .any(|x| matches!(x, Origin::Edge(g) if of.contains(g))),
    };
    let from_long = |e: EdgeId| {
        changes
            .edges
            .origins(e)
            .is_none_or(|o| o.as_slice().iter().any(|x| matches!(x, Origin::Edge(_))))
    };
    let seeded: BTreeSet<FaceId> = seeds.iter().copied().collect();
    let far: BTreeSet<EdgeId> = far.iter().copied().collect();
    let mut joined: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    let mut stack: Vec<FaceId> = Vec::new();
    for f in cur.faces() {
        let id = f.id();
        let seed = match changes.faces.origins(id) {
            None => seeded.contains(&id),
            Some(o) => o
                .as_slice()
                .iter()
                .any(|x| matches!(x, Origin::Face(g) if seeded.contains(g))),
        };
        if seed {
            stack.push(id);
        }
    }
    for edge in cur.edges() {
        if from_long(edge.id()) {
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
    // A kept piece that holds the far end never meets the body there.
    let reached = cur
        .edges()
        .any(|e| piece_of(e.id(), &far) && e.uses().any(|u| kept.contains(&u.face().id())));
    if reached {
        return Ok(Stop::Clear {
            work: budget.used(),
        });
    }
    let accept = |a: Option<&scx_num::cert::Recorded>| {
        coincident(
            cx.doc.resolution(),
            a.map_or_else(Accuracy::default, |r| r.acc),
            Accuracy::default(),
        )
        .mm()
    };
    if let Some(along) = along {
        // Generators that run one way: the side proved over each whole cut edge, as
        // [`stop_at_bodies`] proves it (the pin's `runs_on_past`).
        let mut work = Work::default();
        for edge in cur.edges() {
            cx.stop.check().map_err(halted(Phase::Select))?;
            let id = edge.id();
            if from_long(id) {
                continue;
            }
            for (i, u) in edge.uses().enumerate() {
                if !kept.contains(&u.face().id()) {
                    continue;
                }
                match side(edge, i, along, &mut budget, &mut work).map_err(spent(Phase::Select))? {
                    Side::Behind | Side::Along => {}
                    Side::Past | Side::Mixed => {
                        return Err(fail(Phase::Select, StopCause::PartialShadow(id)));
                    }
                    Side::Undecided => {
                        return Err(fail(Phase::Select, StopCause::SideUndecided(id)));
                    }
                }
            }
        }
    }
    let faces: Vec<FaceId> = original.faces().map(scx_brep::Face::id).collect();
    let mut sampled = false;
    for edge in cur.edges().filter(|_| along.is_none()) {
        cx.stop.check().map_err(halted(Phase::Select))?;
        let id = edge.id();
        if from_long(id) || !edge.uses().any(|u| kept.contains(&u.face().id())) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Err(fail(Phase::Select, StopCause::SideUndecided(id)));
        };
        let tol = accept(edge.accuracy());
        for s in SIDE_SAMPLES {
            budget.charge(1).map_err(spent(Phase::Select))?;
            let t = interval.min() + s * (interval.max() - interval.min());
            let p = curve.point(t);
            let foot = scx_bodyq::closest_to_point(original, &faces, &[], p, &mut budget, cx.stop)
                .map_err(|e| match e {
                    scx_bodyq::BodyqError::Exhausted { .. } => {
                        fail(Phase::Select, StopCause::Exhausted)
                    }
                    scx_bodyq::BodyqError::Cancelled => fail(Phase::Select, StopCause::Cancelled),
                    _ => fail(Phase::Select, StopCause::NoFoot(id)),
                })?
                .ok_or_else(|| fail(Phase::Select, StopCause::NoFoot(id)))?;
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
                if !kept.contains(&u.face().id()) {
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
    }
    let (mut out, last) =
        without(&cur, &kept, *cx.doc).ok_or_else(|| fail(Phase::Select, StopCause::Build))?;
    if sampled {
        // Sampled: the side at the pin's seven fractions only (Owed doc).
        cx.scratch.owe(Owed::ExtensionSide, None);
    }
    let warnings = settle(&mut out, cx.scratch, mark);
    let changes = changes.then(last, &out, |op| op);
    let report = Report::new(warnings, Vec::new(), Vec::new(), budget.used());
    Ok(Stop::Stopped(Box::new(Done::new(out, changes, report))))
}
