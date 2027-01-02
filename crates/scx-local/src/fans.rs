// Written for solidcorex. Apache-2.0.
//! A vertex where the body touches itself split into one vertex per fan of faces, and two
//! such vertices joined again (the pin's `vertex_fans::split_vertex_by_fans` and
//! `join_vertex_fans`, the fork's `SmBrep::SplitVertexByFans` / `JoinVertexFans`).
//!
//! - [`split_vertex_fans`]: the fans are those of the parting of a touch ([`crate::part`],
//!   `PF741`): the edge ends at the vertex, joined through the corners of the faces they
//!   bound. Every fan but the first (the one holding the lowest edge's first end there) gets a
//!   vertex of its own at the vertex's point, with its accuracy, made from it in the
//!   lineage. A vertex with one fan, with a wire edge ending there, or whose fans share an
//!   edge (a closed edge's two ends in two fans) is left as it is, as the pin leaves it.
//! - [`join_vertex_fans`]: the inverse. The other vertex's edge ends move to the survivor and
//!   the other vertex is merged into it. The two must be within the larger of their reaches
//!   (the zone, or a recorded accuracy past it) and share no edge. Where the survivor does not
//!   reach the edge ends it takes on, which the other may have reached by its accuracy alone, its
//!   own is raised to what they measure, and the report says so.
//!
//! The split changes no geometry, so the body's volume and area are as they were.
//!
//! Differences from the pin. A face whose loop passes the vertex more than once (a face that
//! touches itself there) has its loop cut into one loop per fan, as the pin's
//! `split_pinched_loops` does after a split. The pin's split leaves that loop running through
//! the two new vertices. Here the face's corners in each fan are joined within the fan, so
//! each loop runs through one vertex. A loop through the vertex twice is cut only into loops
//! the face can have, as the pin's `cut_pinched_loop` reads them (one outer and one inner
//! from an outer loop, two inner from an inner one); two lobes of a face meeting at the
//! vertex, or pieces whose turning is not decided, keep the loop whole and join the fans
//! through it. A face not on a plane whose outer loop would be cut into several with none
//! read as the outer one is [`FanUnsupported::CurvedOuter`], and passes that do not pair up
//! within the fans are [`FanUnsupported::Unpaired`]. Both are decided before anything is
//! written.

use core::fmt;
use std::borrow::Cow;
use std::collections::BTreeMap;
use std::collections::btree_map::Entry;
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Outcome, Raise, Report, Warning, WarningKind, rewrite};
use scx_brep::{Absent, Brep, Changes, Entity, VertexId};
use scx_num::budget::Budget;
use scx_num::cert::Recorded;
use scx_num::units::{Accuracy, Length};
use scx_stitch::{StitchError, ends_off};

use crate::error::{LocalDefect, LocalError};
use crate::part::{AtVertices, Pay, Ring, fans, halted, split_ends, write_ends};
use crate::remove::NoItems;
use crate::runs_on::Meter;

/// Why a vertex is not split or joined.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FanRefusal {
    /// The body has no such vertex.
    NoVertex,
    /// The same vertex was named twice.
    SameVertex,
    /// The two vertices are farther apart than the larger of their reaches.
    Apart,
    /// The two vertices are the two ends of one edge.
    ShareEdge,
    /// The edges to be joined along a touch ([`crate::join_touching_edges`]) are not on one curve.
    Curves,
    /// An order a join along a touch rests on is not proved: of the faces about the joined edge, or
    /// along the curve, of ends that stand within the resolution of one another.
    Order,
    /// An operation took one side's edge of a touch whole, and the two sides still run within the
    /// resolution of one another along the line.
    Grazes,
}

impl fmt::Display for FanRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NoVertex => "no such vertex in the body",
            Self::SameVertex => "the same vertex was named twice",
            Self::Apart => "the two vertices are not at one point",
            Self::ShareEdge => "the two vertices bound one edge",
            Self::Curves => "the edges of the touch are not on one curve",
            Self::Grazes => "the parts still touch along a line where one has no edge left",
            Self::Order => "the order of the faces about the edge of the touch, or of the edges' ends along it, is not proved",
        })
    }
}

/// A split this build does not do yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FanUnsupported {
    /// A face passes the vertex in more than one fan, and its passes do not pair up within
    /// the fans.
    Unpaired,
    /// A face not on a plane would have its outer loop cut into more than one loop, none of
    /// them read as the outer one (a vertex it passes three times or more).
    CurvedOuter,
}

impl fmt::Display for FanUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Unpaired => "a face passes the vertex in ways its fans do not pair",
            Self::CurvedOuter => "a curved face's outer loop would be cut into several",
        })
    }
}

/// The body with a vertex split by its fans, and the vertices made.
#[derive(Debug, Clone)]
pub struct FansSplit {
    /// The body, what changed and the work done.
    pub done: Done<NoItems>,
    /// The new vertices, one for each fan past the first; empty when the vertex was left.
    pub made: Vec<VertexId>,
}

impl Outcome for FansSplit {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn warnings(&self) -> Cow<'_, [Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// `vertex` of `body` split into one vertex per fan of faces (module docs), built in
/// `body.edit()`.
///
/// # Errors
///
/// - [`FanRefusal::NoVertex`] (as [`LocalRefusal::Fans`]).
/// - [`FanUnsupported`] (as [`LocalCause::Fans`]): a face's passes that do not pair, a
///   curved face's outer loop cut up.
/// - An error of the kind `Exhausted` where `cx`'s budget ran out over the faces at the vertex,
///   [`LocalError::Stopped`] where its stop was set by then.
/// - [`LocalDefect::Finish`]: the split body did not finish.
pub fn split_vertex_fans(
    body: &Brep,
    vertex: VertexId,
    cx: &mut Cx<'_>,
) -> Result<FansSplit, LocalError> {
    cx.own_budget(|budget, cx| {
        let made = split(body, vertex, budget, cx);
        cx.scratch.note_charged(budget.used());
        made
    })
}

/// [`split_vertex_fans`], its work taken from `budget`.
fn split(
    body: &Brep,
    vertex: VertexId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<FansSplit, LocalError> {
    let Some(v) = body.vertex(vertex) else {
        return Err(FanRefusal::NoVertex.into());
    };
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let left = |work: u64| FansSplit {
        done: Done::new(body.clone(), Changes::default(), Report::empty(work)),
        made: Vec::new(),
    };
    let none = BTreeMap::new();
    let mut ends = BTreeMap::new();
    let mut rings: BTreeMap<_, Ring> = BTreeMap::new();
    for e in v.edges() {
        if e.fins().len() == 0 {
            // A wire edge: not a vertex of faces only.
            return Ok(left(0));
        }
        ends.insert(e.id(), e.geometry().ends);
        for fin in e.fins() {
            if let Entry::Vacant(slot) = rings.entry(fin.face) {
                let face = body.face(fin.face).ok_or_else(|| absent(fin.face.into()))?;
                slot.insert(Ring::of(face.record(), fin.face, &none));
            }
        }
    }
    let mut meter = Meter::new(budget, cx.stop);
    let pay: &mut Pay<'_> = &mut |units| meter.spend(units);
    let stands = AtVertices::of(&ends, &rings, pay)?;
    let fans = halted(fans(body, vertex, &stands, &mut rings, true, pay))?
        .ok_or(FanUnsupported::Unpaired)?;
    let work = meter.used();
    if fans.len() < 2 {
        return Ok(left(work));
    }
    // Fans sharing an edge: both ends of a closed edge, in two fans.
    let fan_of: BTreeMap<_, usize> = fans
        .iter()
        .enumerate()
        .flat_map(|(i, fan)| fan.iter().map(move |&(e, _)| (e, i)))
        .collect();
    if fans
        .iter()
        .enumerate()
        .any(|(i, fan)| fan.iter().any(|&(e, _)| fan_of.get(&e) != Some(&i)))
    {
        return Ok(left(work));
    }
    let mut draft = body.edit();
    let made = split_ends(body, &mut draft, vertex, &fans, &mut ends)?;
    write_ends(&mut draft, &ends).ok_or_else(|| absent(vertex.into()))?;
    for (&f, ring) in &rings {
        ring.write(body, &mut draft, f)
            .ok_or(FanUnsupported::CurvedOuter)?;
    }
    let (out, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalError::Defect(LocalDefect::Finish(u.cause)))?;
    Ok(FansSplit {
        done: Done::new(out, changes, Report::empty(work)),
        made,
    })
}

/// `other`'s edge ends moved onto `survivor` and `other` merged into it (module docs), built
/// in `body.edit()`.
///
/// # Errors
///
/// - [`FanRefusal`] (as [`LocalRefusal::Fans`]): a vertex not in the body, the same vertex
///   twice, vertices apart or bounding one edge.
/// - [`LocalError::Stitch`] where `cx`'s budget ran out over `other`'s edges, [`LocalError::Stopped`] where its
///   stop was set by then.
/// - [`LocalDefect::Finish`]: the joined body did not finish.
pub fn join_vertex_fans(
    body: &Brep,
    survivor: VertexId,
    other: VertexId,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, LocalError> {
    cx.own_budget(|budget, cx| {
        let made = joined(body, survivor, other, budget, cx);
        cx.scratch.note_charged(budget.used());
        made
    })
}

/// [`join_vertex_fans`], its work taken from `budget`.
fn joined(
    body: &Brep,
    survivor: VertexId,
    other: VertexId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Done<NoItems>, LocalError> {
    let (Some(a), Some(b)) = (body.vertex(survivor), body.vertex(other)) else {
        return Err(FanRefusal::NoVertex.into());
    };
    if survivor == other {
        return Err(FanRefusal::SameVertex.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let zone = body.resolution().zone().mm();
    let reach = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm().max(zone));
    if a.point().distance(b.point()) > reach(a.accuracy()).max(reach(b.accuracy())) {
        return Err(FanRefusal::Apart.into());
    }
    // perf: a unit an edge at `other` here, one for it and each of its uses as they are measured, and one as
    // its end is moved; then what the merge of the vertices reads
    let pay = |budget: &mut Budget| {
        budget.charge(1).map_err(|e| LocalError::Stitch(e.into()))?;
        cx.stop.check().map_err(|_| LocalError::Stopped)
    };
    for e in b.edges() {
        pay(budget)?;
        if e.geometry().ends.contains(&survivor) {
            return Err(FanRefusal::ShareEdge.into());
        }
    }
    let far = ends_off(b, a.point(), budget, cx.stop).map_err(|e| match e {
        StitchError::Cancelled => LocalError::Stopped,
        e => LocalError::Stitch(e),
    })?;
    let mut report = Report::empty(0);
    let mut draft = body.edit();
    if far > reach(a.accuracy())
        && let Some(after) = Recorded::measured(Length::from_mm(far))
        && let Some(kept) = draft.vertex_mut(survivor)
    {
        let entity = Entity::Vertex(survivor);
        report.raised.push(Raise {
            entity,
            before: a.accuracy().map_or(Accuracy::ZERO, |r| r.acc),
            after: after.acc,
        });
        report.warnings.push(Warning {
            entity,
            kind: WarningKind::AccuracyRaised,
        });
        rewrite(&mut kept.accuracy, Some(Arc::new(after)));
    }
    for e in b.edges() {
        pay(budget)?;
        let mut to = e.geometry().ends;
        for end in &mut to {
            if *end == other {
                *end = survivor;
            }
        }
        if let Some(geom) = draft.edge_mut(e.id()) {
            geom.ends = to;
        }
    }
    draft
        .merge_vertex_pairs(&[(other, survivor)], &mut || pay(budget))?
        .ok_or_else(|| absent(other.into()))?;
    let (out, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalError::Defect(LocalDefect::Finish(u.cause)))?;
    report.work = budget.used();
    Ok(Done::new(out, changes, report))
}

/// The entity a draft or body read does not hold.
const fn absent(entity: Entity) -> LocalDefect {
    LocalDefect::Absent(Absent { entity })
}
