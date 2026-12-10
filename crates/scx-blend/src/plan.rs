// Written for solidcorex. Apache-2.0.
//! The plan (row `BL8a`; research 80 §4.5): a read of `&Brep` that says, before anything is
//! built, which chains the asked edges form, how each is traced, where its rails leave their
//! faces, and what happens at every vertex a blend reaches. It is the only step of a blend
//! that may say no; it holds no session state and writes nothing.
//!
//! | pin (`fillet_executive/`) | here |
//! |---|---|
//! | `filleted_vertices`: vertices in the order the solvers load, `create_fillet_corners_*` in that order | [`Plan::corners`]: each vertex once, in the order the chains reach it |
//! | `process_smooth_edge_sequences` / `collect_tangent_edge_sequence`: walk back, then on, through the corners' tangent solvers | the chains: asked edges linked where exactly two meet, tangentially, of one convexity and one ask's size and section; walked back from the first asked edge, then on |
//! | `FilletCorner::create_noting_roll_overs`: a switch on the edge uses at a vertex, `Option<FilletCorner>` with `None` for "not implemented" | [`CornerKind`]: the event read from the vertex's geometry, total; which builder takes it is row `BL9`'s `classify` |
//! | `overflow_first`, `OVERFLOW_GOES_FIRST`: rounds that overflow built first on a copy | [`Overflow`]: each rail that leaves its face away from its corner, from the `Leave` records; the build order is row `BL16`'s |
//!
//! **Chains.** An asked edge is linked to another at a vertex where they are the only asked
//! edges, run on into each other without turning ([`crate::Chain::new`]'s test), are of one
//! convexity and were asked with the same size and section. Nothing is propagated to edges not
//! asked: the app's tangent-chain query is row `BL18`'s. A chain starts at the first asked edge
//! (in the order of the asks, then of each ask's edges) not yet in a chain, walked back to its
//! start and then on; chains are in that order.
//!
//! **Convexity** of an edge is the knife-edge rule's side of each face ([`crate::sides`], at
//! the edge's middle) against the side of that face its material is on: convex where the ball
//! lies in the material on both faces, concave where it lies in it on neither.
//!
//! **Corners.** At each vertex an asked edge ends, `n` asked edges meet (a closed edge once)
//! among others not asked:
//!
//! - `n = 1`, the edge closed: the chain closes on itself, a [`CornerKind::Join`].
//! - `n = 1`, open: an [`CornerKind::End`]: [`EndKind::AtSmooth`] where the edge runs on
//!   without turning into an edge not asked of its convexity, along a face of both (a fact of
//!   the body, so first),
//!   else [`EndKind::RunsOut`] where a rail runs out there, else [`EndKind::OnEndFace`]; an
//!   [`EndKind::Open`] first where an edge there is a sheet's free edge.
//! - `n = 2`: linked, a [`CornerKind::Join`]; of opposite convexity, [`CornerKind::Mixed`]; of
//!   one convexity running on into each other but asked with different sizes or sections,
//!   [`JoinKind::Unequal`]; else a [`CornerKind::Turn`]. Edges running on into each other are
//!   neither linked nor unequal, but turn, where the one other edge there is sharp.
//! - `n >= 3`: a [`CornerKind::Meet`], with the convexity they share if they do.
//!
//! A join is [`JoinKind::Plain`] where every edge not asked there is smooth (its faces
//! continue each other), and [`JoinKind::Cliff`] where one is sharp.
//!
//! **Overflow.** A rail that leaves its face onto a face that does not hold the vertex at that
//! end of its edge leaves before its corner: an [`Overflow::Leaves`]. A rail whose first foot
//! is off its face ([`TraceError::StartsOutside`]) is an [`Overflow::Off`], and its chain has
//! no trace. A run whose leaves cannot be certified (a rail meeting its face's boundary
//! without a clean crossing, as across a smooth edge) is an [`Overflow::Unsettled`]; a smooth
//! edge the ball rolls on past onto a face of the chain's next link is settled, as one of the
//! run's [`Leave`]s ([`onto_links`], row `PF528`).

use core::fmt;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::fmath;
use scx_num::units::Length;
use scx_surface::blend::{Section, Side};

use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::chain::{curve_of, read, rolls_on, runs_on};
use crate::retried::Retried;
use crate::trace::{
    Crossing, Toward, roll_on_chained, roll_on_next, trace_on_rims, trace_tried, traced_past,
};
use crate::{Chain, Leave, Run, Size, Trace, TraceEnd, TraceError};

use crate::error::PlanError;

/// Edges to blend with one size and section.
#[derive(Debug, Clone, PartialEq)]
pub struct BlendAsk {
    /// The edges, in any order.
    pub edges: Vec<EdgeId>,
    /// The size: a ball's radius, a chord's width or a chamfer's distances (row BL17).
    pub size: Size,
    /// The cross-section.
    pub section: Section,
}

/// Whether an edge's faces meet at less (convex) or more (concave) than 180 degrees inside
/// the material.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Bend {
    /// The ball lies in the material: the round takes material away.
    Convex,
    /// The ball lies outside it: the round adds material.
    Concave,
}

/// How a chain ends at a vertex.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum EndKind {
    /// On the faces across the vertex (the pin's Nx1 corner).
    OnEndFace,
    /// A rail runs out of its reach there (WR-609; the pin's degenerate corner).
    RunsOut,
    /// The edge runs on without turning into `edge`, not asked, of its convexity, along a face
    /// of both (the pin's `end_at_smooth_vertex`).
    AtSmooth {
        /// The edge run on into.
        edge: EdgeId,
    },
    /// The faces meet tangentially at the vertex: each round run there vanishes, its rails
    /// meeting at the vertex ([`TraceEnd::Vanishes`], research 80 `BL52d`).
    Vanishes,
    /// An edge not asked at the vertex is a sheet's free edge (one face): the round stops
    /// open there, its section the free edge between its rails' ends (the pin's open
    /// corner, `#24959`).
    Open,
    /// The edge runs on into a round an earlier pass of the mixed blend (row `BL11`) built:
    /// the second pass's end of a 3x2 corner whose two rounds fell in different passes (row
    /// `PF2005`), where the round `round` is re-trimmed by the corner's patch
    /// ([`crate::mixed::three_two`]). Set only by that pass, never read off a body.
    OnRound {
        /// The finished round's face.
        round: FaceId,
    },
}

impl fmt::Display for EndKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::OnEndFace => "a chain ending on the faces across the vertex",
            Self::RunsOut => "a chain whose rail runs out of its reach",
            Self::AtSmooth { .. } => "a chain ending where its edge runs on smoothly",
            Self::Vanishes => "a chain whose round vanishes where the faces meet tangentially",
            Self::Open => "a chain ending open at a sheet's free edge",
            Self::OnRound { .. } => "a chain ending on a round an earlier pass built",
        })
    }
}

/// How two rounds of one convexity meet tangentially.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum JoinKind {
    /// Every edge not asked at the vertex is smooth: one section is shared.
    Plain,
    /// An edge not asked at the vertex is sharp: the shared section ends on a cliff.
    Cliff,
    /// The edges run on into each other, but were asked with different sizes or sections:
    /// two chains, not linked.
    Unequal,
}

impl fmt::Display for JoinKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Plain => "a plain join of two rounds",
            Self::Cliff => "a join of two rounds ending on a cliff",
            Self::Unequal => "a join of two rounds of unequal sizes",
        })
    }
}

/// What happens at a vertex an asked edge ends at (the module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CornerKind {
    /// One chain ends.
    End(EndKind),
    /// Two rounds of one convexity run on into each other.
    Join(JoinKind),
    /// Two rounds of one convexity meet at an angle.
    Turn,
    /// A convex and a concave round meet.
    Mixed,
    /// Three or more rounds meet.
    Meet {
        /// Their convexity, where they share one.
        bend: Option<Bend>,
    },
    /// A chain's round runs into a corner cylinder tighter than its ball, bridged by one
    /// patch to the arc's other end (row `PF102`; the `tight` module docs).
    Bridge,
}

impl fmt::Display for CornerKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::End(end) => write!(f, "{end}"),
            Self::Join(join) => write!(f, "{join}"),
            Self::Turn => f.write_str("a turn of two rounds"),
            Self::Mixed => f.write_str("a meeting of a convex and a concave round"),
            Self::Meet { .. } => f.write_str("a meeting of three or more rounds"),
            Self::Bridge => f.write_str("a round running into a tighter corner cylinder"),
        }
    }
}

/// The event at one vertex.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Corner {
    vertex: VertexId,
    kind: CornerKind,
    blended: Vec<EdgeId>,
    others: Vec<EdgeId>,
    /// At an [`EndKind::OnEndFace`] end of one round between two end faces (row `BL14h`'s
    /// corner): each support, with whether its side edge at the vertex is the same
    /// ([`same_sides`]).
    sides: Option<[(FaceId, bool); 2]>,
    /// At a closed edge's Join: the seams that lie inside the round's band, taken out of
    /// [`Corner::others`] (the pin's `seams_short_of_rails`, [`crate::short_seam`]).
    short_seams: Vec<crate::short_seam::ShortSeam>,
}

impl Corner {
    /// The vertex.
    #[must_use]
    pub const fn vertex(&self) -> VertexId {
        self.vertex
    }

    /// The event.
    #[must_use]
    pub const fn kind(&self) -> CornerKind {
        self.kind
    }

    /// The asked edges that end at the vertex, in the order they were asked.
    #[must_use]
    pub fn blended(&self) -> &[EdgeId] {
        &self.blended
    }

    /// The vertex's other edges, in the body's order.
    #[must_use]
    pub fn others(&self) -> &[EdgeId] {
        &self.others
    }

    /// The seams at a closed edge's Join that lie inside the round's band and go with it,
    /// not among [`Corner::others`] ([`crate::short_seam`]).
    pub(crate) fn short_seams(&self) -> &[crate::short_seam::ShortSeam] {
        &self.short_seams
    }

    /// Whether the side edge of `support` at an end between two end faces bends as the
    /// round's edge does, a smooth one counting as if it did ([`same_sides`]); `None` at any
    /// other corner, or where that was not read.
    pub(crate) fn same_side(&self, support: FaceId) -> Option<bool> {
        self.sides?
            .iter()
            .find_map(|&(f, same)| (f == support).then_some(same))
    }

    /// Whether both supports' side edges are the same ([`Corner::same_side`]): the round ends
    /// on the cut of both end faces, as the pin's (row `PF982`).
    pub(crate) fn both_sides_same(&self) -> bool {
        self.sides.is_some_and(|s| s.iter().all(|&(_, same)| same))
    }
}

/// A round that leaves its face before its corner.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Overflow {
    /// Rail [`Leave::rail`] of the chain's run `run` leaves its face onto [`Leave::onto`],
    /// which does not hold the vertex at that end of the run's edge.
    Leaves {
        /// The chain's index in [`Plan::chains`].
        chain: usize,
        /// The run's index in the chain's trace.
        run: usize,
        /// Where the rail leaves.
        leave: Leave,
    },
    /// The rail on `face` has its first foot at `edge`'s middle off the face: the round is
    /// wider than the face all across there.
    Off {
        /// The chain's index in [`Plan::chains`].
        chain: usize,
        /// The edge.
        edge: EdgeId,
        /// The face.
        face: FaceId,
    },
    /// The leaves of the chain's run `run` could not be certified: a rail meets its face's
    /// boundary without a clean crossing ([`TraceError::NoCrossing`] or
    /// [`TraceError::Grazing`]), as where a rail runs across a smooth edge onto a tangent
    /// face that no next link of the chain borders ([`onto_links`]). The run's other ends keep
    /// their leaves; settling it is the overflow rows' work.
    Unsettled {
        /// The chain's index in [`Plan::chains`].
        chain: usize,
        /// The run's index in the chain's trace.
        run: usize,
        /// Why the leaves were not certified.
        cause: TraceError,
        /// The run's end vertices where a rail has no certified crossing, at each end of the
        /// run's edge (`None` at an end whose crossings are read): the overflow is at those
        /// ends, and the run's other ends keep their leaves.
        open: [Option<VertexId>; 2],
    },
    /// The section the chain ends on at `vertex` does not lie on its end face: the face's
    /// boundary meets it, or stands in the corner it cuts off (row `PF819`). Not in a
    /// [`Plan`]: found once the ends are solved.
    End {
        /// The chain's index in [`Plan::chains`].
        chain: usize,
        /// The vertex.
        vertex: VertexId,
        /// The end face.
        face: FaceId,
        /// The edge of the end face the section meets; `None` where a whole loop of the face
        /// stands in the corner cut off.
        met: Option<EdgeId>,
    },
}

impl fmt::Display for Overflow {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Leaves { .. } => f.write_str(
                "a rail leaves its face onto a face that does not hold the vertex at the end of the run",
            ),
            Self::Off { .. } => f.write_str(
                "the round is wider than its face all across the first foot of the rail",
            ),
            Self::Unsettled { cause, .. } => {
                write!(f, "the leaves of a run are not certified: {cause}")
            }
            Self::End { .. } => {
                f.write_str("the section a blend ends on does not lie on its end face")
            }
        }
    }
}

/// One chain of the plan: the asked edges in order, the ask they came from, their convexity,
/// and the trace with its leaves.
#[derive(Debug, Clone, PartialEq)]
pub struct Planned {
    chain: Chain,
    ask: usize,
    bend: Bend,
    trace: Option<Trace>,
    leaves: Vec<Vec<Leave>>,
    seams: Vec<Seam>,
    /// Runs that end at a smooth crossing where the next link already joins (row `PF1029`):
    /// the run's index and the crossing, its section the join's; no piece rolls on from it.
    joined: Vec<(usize, Crossing)>,
    rolled: Vec<Run>,
    past_end: Option<PastEnd>,
    /// The leaves of each of `rolled` that runs to a free end (row `PF953`), where its rails
    /// leave their faces for the end faces' cut; none for the others.
    rolled_leaves: Vec<Vec<Leave>>,
    /// Row `PF2402`: the runs whose rail crosses a split of its own support on the way to a
    /// free end, the face across the same stored surface with the same side out. No piece
    /// rolls on there: the run is built whole and its rail is split at the crossing.
    split_crosses: Vec<SplitCross>,
}

/// Row `PF2402`: run `run`'s rail `rail` crosses the seam `seam`, a split of its support,
/// at the spine's `t` on its way to the free end `end` (the edge's vertex `vertex` there),
/// onto the face `onto` that holds the same stored surface as the support, with the same
/// side out (the pin's support is the face set, so its rail only gains a vertex there).
/// The run runs on whole to its end, its leave there read on `onto`; insert splits the
/// rail's edge at the crossing and puts the part past it in `onto`'s loop.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct SplitCross {
    pub(crate) run: usize,
    pub(crate) rail: usize,
    pub(crate) end: usize,
    pub(crate) t: f64,
    pub(crate) vertex: VertexId,
    pub(crate) seam: EdgeId,
    pub(crate) onto: FaceId,
}

/// An end of a run at a smooth crossing ([`Planned::seam_ends`]): the join vertex, the
/// crossing's spine parameter, and whether the next link joins there itself (row `PF1029`,
/// no piece: the end is the chain's join, on the crossing's section).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct SeamEnd {
    pub(crate) vertex: VertexId,
    pub(crate) t: f64,
    pub(crate) joined: bool,
}

/// Where a run rolls on across a smooth seam (row `BL47b`): run `run` ends at the crossing
/// `at`, and the piece (face `piece`, after the chain's runs) goes on from there to the join
/// on run `next`'s supports, or (no `next`, [`Toward::End`], row `PF1002`) to the run's own
/// end past the vertex, where the chain ends. The two share the section at the crossing. The piece is traced
/// with the chain's faces ([`crate::faces`]), after the runs', so a chain refused at one of
/// its own faces never traces it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Seam {
    pub(crate) run: usize,
    pub(crate) next: Option<usize>,
    pub(crate) piece: usize,
    pub(crate) at: Crossing,
    pub(crate) boundary: EdgeId,
    pub(crate) scale: f64,
    /// A chained roll-on's piece (row `BL16u`), traced with the plan to find where it rolls
    /// on again: its index in the chain's [`Planned::rolled`].
    pub(crate) traced: Option<usize>,
}

impl Planned {
    /// The chain.
    #[must_use]
    pub const fn chain(&self) -> &Chain {
        &self.chain
    }

    /// The index of the ask its edges came from.
    #[must_use]
    pub const fn ask(&self) -> usize {
        self.ask
    }

    /// The convexity of its edges.
    #[must_use]
    pub const fn bend(&self) -> Bend {
        self.bend
    }

    /// The trace; none where the round is off a face from the start ([`Overflow::Off`]).
    #[must_use]
    pub const fn trace(&self) -> Option<&Trace> {
        self.trace.as_ref()
    }

    /// Where each run's rails leave their faces, one list per run of the trace.
    #[must_use]
    pub fn leaves(&self) -> &[Vec<Leave>] {
        &self.leaves
    }

    /// Row `PF997`: the chain's end link traced past the chain's end, both its rails on their
    /// supports continued, where the run before it leaves across its supports' side edges at
    /// that end.
    pub(crate) const fn past_end(&self) -> Option<PastEnd> {
        self.past_end
    }

    /// Each end of run `i` that is a roll-on's section at a smooth seam (row `BL47b`): the
    /// join vertex it is made at and the crossing's spine parameter.
    pub(crate) fn seam_ends(&self, i: usize) -> [Option<SeamEnd>; 2] {
        let mut out = [None; 2];
        for s in &self.seams {
            let end = match i {
                _ if i == s.run => s.at.end,
                _ if i == s.piece => 1 - s.at.end,
                _ => continue,
            };
            if let Some(slot) = out.get_mut(end) {
                *slot = Some(SeamEnd {
                    vertex: s.at.vertex,
                    t: s.at.t,
                    joined: false,
                });
            }
        }
        for (run, at) in &self.joined {
            if *run == i
                && let Some(slot) = out.get_mut(at.end)
            {
                *slot = Some(SeamEnd {
                    vertex: at.vertex,
                    t: at.t,
                    joined: true,
                });
            }
        }
        out
    }

    /// The chain's roll-ons past smooth seams (row `BL47b`).
    pub(crate) fn seams(&self) -> &[Seam] {
        &self.seams
    }

    /// Drops the roll-ons to the End at `vertex` (row `PF1002`, [`Toward::End`]), for
    /// [`Plan::end_on_round`]: each run that rolled on there ends at its crossing, and the
    /// later pieces' faces move down one each.
    fn drop_end_rolls(&mut self, vertex: VertexId) {
        while let Some(i) = self
            .seams
            .iter()
            .position(|s| s.next.is_none() && s.at.vertex == vertex && s.at.to == Toward::End)
        {
            let gone = self.seams.remove(i).piece;
            for s in &mut self.seams {
                if s.piece > gone {
                    s.piece -= 1;
                }
            }
        }
    }

    /// The run of `e` that ends at `v`, and the seam it rolled on over to get there: a
    /// roll-on's piece to the run's own end there ([`Toward::End`], row `PF1002`), else the
    /// chain's run of `e`, with none.
    pub(crate) fn run_ending(&self, e: EdgeId, v: VertexId) -> Option<(&Run, Option<EdgeId>)> {
        for s in &self.seams {
            if s.next.is_none()
                && s.at.vertex == v
                && let Some(r) = s.traced.and_then(|i| self.rolled.get(i))
                && r.edge() == e
            {
                return Some((r, Some(s.boundary)));
            }
        }
        let run = self.trace()?.runs().iter().find(|r| r.edge() == e)?;
        Some((run, None))
    }

    /// The pieces of chained roll-ons (row `BL16u`), traced with the plan.
    pub(crate) fn rolled(&self) -> &[Run] {
        &self.rolled
    }

    /// The seam a roll-on piece crossed to the free end at `v` (row `PF953`): the split of
    /// the support it rolled on over.
    pub(crate) fn free_seam_at(&self, v: VertexId) -> Option<EdgeId> {
        self.seams
            .iter()
            .find(|s| {
                s.next.is_none()
                    && s.at.vertex == v
                    && s.traced.is_some_and(|i| !self.rolled_leaves(i).is_empty())
            })
            .map(|s| s.boundary)
            // row PF2402: a run's rail crossed the split on its way to the free end
            .or_else(|| {
                self.split_crosses
                    .iter()
                    .find(|c| c.vertex == v)
                    .map(|c| c.seam)
            })
    }

    /// Row `PF2402`: the crossing of a split of one surface on rail `rail` of the run of
    /// `edge`, if the run's rail crosses one ([`SplitCross`]).
    pub(crate) fn split_cross(&self, edge: EdgeId, rail: usize) -> Option<&SplitCross> {
        let runs = self.trace()?.runs();
        self.split_crosses
            .iter()
            .find(|c| c.rail == rail && runs.get(c.run).is_some_and(|r| r.edge() == edge))
    }

    /// The leaves of roll-on piece `i` of [`Self::rolled`] (row `PF953`), none where it does
    /// not run to a free end.
    pub(crate) fn rolled_leaves(&self, i: usize) -> &[Leave] {
        self.rolled_leaves.get(i).map_or(&[][..], Vec::as_slice)
    }
}

/// The edge at `vertex`, traced by no run of `runs`, that `edge` runs on into smoothly
/// ([`runs_on`]), if any.
fn unasked_run_on(
    body: &Brep,
    runs: &[Run],
    edge: EdgeId,
    vertex: VertexId,
) -> Result<Option<EdgeId>, TraceError> {
    let Some(v) = body.vertex(vertex) else {
        return Ok(None);
    };
    for e in v.edges() {
        let n = e.id();
        if n == edge || runs.iter().any(|r| r.edge() == n) {
            continue;
        }
        if runs_on(body, edge, n, vertex)? {
            return Ok(Some(n));
        }
    }
    Ok(None)
}

/// The roll-on past the smooth leave `l` of run `k` of `t` (row `BL47b`) toward `to`: its
/// seam, its piece to be face `piece`, else [`TraceError::RollOn`] by name where no link of the chain
/// runs on from the join on the face across the seam. Where none does but the piece rolls
/// on again across the next smooth seam of its face (row `BL16u`, [`crate::trace`]'s
/// chained roll-on), one seam for each piece, the pieces traced into `rolled`.
#[allow(clippy::too_many_arguments)]
fn roll_on(
    body: &Brep,
    t: &Trace,
    k: usize,
    l: &Leave,
    piece: usize,
    scale: f64,
    tol: f64,
    chain_on: bool,
    round_closed: bool,
    to_end: Option<Run>,
    tried: &mut bool,
    rolled: &mut Vec<Run>,
    joined: &mut Vec<(usize, Crossing)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Seam>, TraceError> {
    let refused = |edge| TraceError::RollOn {
        edge,
        boundary: l.edge(),
        face: l.onto(),
    };
    let edge = t
        .runs()
        .get(k)
        .map(Run::edge)
        .ok_or(TraceError::EmptyChain)?;
    let ends = body.edge(edge).ok_or(TraceError::NoEdge { edge })?.ends();
    let vertex = *ends.get(l.end()).ok_or_else(|| refused(edge))?;
    // row PF2075: round a closed chain, the crossing over a slight crease within the zone
    let swing = match (round_closed, t.runs().get(k)) {
        (true, Some(run)) => rolls_over_crease(body, run, l, scale, budget, stop)?.unwrap_or(0.0),
        _ => 0.0,
    };
    let [a, b] = l.t();
    let to = if to_end.is_some() {
        Toward::End
    } else {
        Toward::Join
    };
    let at = Crossing {
        t: 0.5 * (a + b),
        end: l.end(),
        vertex,
        onto: l.onto(),
        rail: l.rail(),
        to,
        swing,
    };
    // a piece to the run's own end, traced with the plan ([`onto_ends`]): its cap is cut on it
    if let Some(traced) = to_end {
        rolled.push(traced);
        return Ok(vec![Seam {
            run: k,
            next: None,
            piece,
            at,
            boundary: l.edge(),
            scale,
            traced: Some(rolled.len() - 1),
        }]);
    }
    if let Some(next) = roll_on_next(body, t.runs(), k, at) {
        // the next link already joins at the crossing (row PF1029, ruling 12-05): the run
        // ends there, on the join's section, and no piece rolls over ground the link covers
        if crate::trace::roll_on_joins_at_crossing(t.runs(), k, next, at, tol) {
            joined.push((k, at));
            return Ok(Vec::new());
        }
        // row PF1929 (the pin's #26014): both of the run's faces end at smooth seams at the
        // join, so the next link shares neither (and did not roll over onto `at.onto` whole,
        // row PF1495): each rail crosses its seam before the join, one piece for each, chained
        if across_both(body, t.runs(), k, next, at)
            && let Some((pieces, next)) = roll_on_chained(
                body,
                t.runs(),
                k,
                at,
                l.edge(),
                true,
                false,
                tol,
                scale,
                budget,
                stop,
            )?
        {
            return Ok(chained_seams(pieces, next, k, piece, scale, rolled));
        }
        // anywhere else (and an across roll-on that is not built: its one piece is refused
        // by name as before, `GeomError::RollOn`) the piece runs on the next link's supports
        return Ok(vec![Seam {
            run: k,
            next: Some(next),
            piece,
            at,
            boundary: l.edge(),
            scale,
            traced: None,
        }]);
    }
    // a piece not built where the chain's edge runs on smoothly past the crossing's vertex
    // into an edge no run traces: the ball would run on along it, which no ask names (1207)
    let unbuilt = |edge| match unasked_run_on(body, t.runs(), edge, vertex) {
        Ok(Some(next)) => TraceError::ContinuesTangentially {
            edge,
            boundary: l.edge(),
            next,
        },
        Ok(None) => refused(edge),
        Err(e) => e,
    };
    // row PF2075: a closed chain's rail rolling over a slight crease mid-run rolls on round
    // the chain to the run's own end
    if !chain_on && !round_closed {
        return Err(unbuilt(edge));
    }
    *tried |= chain_on;
    let (pieces, next) = roll_on_chained(
        body,
        t.runs(),
        k,
        at,
        l.edge(),
        false,
        round_closed,
        tol,
        scale,
        budget,
        stop,
    )?
    .ok_or_else(|| unbuilt(edge))?;
    Ok(chained_seams(pieces, next, k, piece, scale, rolled))
}

/// Row `PF1929`: whether the roll-on of `runs[k]` past `at` onto `runs[next]` is across both
/// seams at the join: the next link shares neither of the run's faces, and its own edge lies
/// on `at.onto` (it did not roll over onto it whole, row `PF1495`).
fn across_both(body: &Brep, runs: &[Run], k: usize, next: usize, at: Crossing) -> bool {
    let (Some(run), Some(nx)) = (runs.get(k), runs.get(next)) else {
        return false;
    };
    let shares = nx.faces().iter().any(|f| run.faces().contains(f));
    let on_onto = body
        .edge(nx.edge())
        .is_some_and(|x| x.fins().any(|fin| fin.face == at.onto));
    !shares && on_onto
}

/// Row `PF2075` (ruled 12-08, option (a)): whether the leave `l` of a rail of `run`, a slight
/// crease, is a roll-on crossing: the ball of size `size` swings over it by no more than the
/// body's zone ([`crease_on_closed`]). The swing where it is, else `None`.
pub(crate) fn rolls_over_crease(
    body: &Brep,
    run: &Run,
    l: &Leave,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TraceError> {
    if !l.slight || l.smooth() {
        return Ok(None);
    }
    Ok(match crease_on_closed(body, run, l, size, budget, stop)? {
        TraceError::CreaseOnClosed { gap, zone, .. } if gap <= zone => Some(gap),
        _ => None,
    })
}

/// Row `PF2075`: the refusal of `run`'s rail leaving its closed chain's face across the slight
/// crease of `l`: the ball of size `size` swings over it by `size` times the angle between the
/// faces' normals at the crossing, read against the body's zone.
fn crease_on_closed(
    body: &Brep,
    run: &Run,
    l: &Leave,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<TraceError, TraceError> {
    let r = read(body, l.edge(), l.at(), budget, stop)?;
    let [a, b] = r.n;
    let turn = fmath::atan2(a.cross(b).length(), a.dot(b));
    Ok(TraceError::CreaseOnClosed {
        edge: run.edge(),
        boundary: l.edge(),
        face: l.onto(),
        gap: size * turn,
        zone: body.resolution().zone().mm(),
    })
}

/// The seams of a chained roll-on's `pieces` past run `k` (rows `BL16u`, `PF1929`), the first
/// piece face `piece`, each traced into `rolled`, the last onto run `next` at the join.
fn chained_seams(
    pieces: Vec<(Crossing, EdgeId, Run)>,
    next: usize,
    k: usize,
    piece: usize,
    scale: f64,
    rolled: &mut Vec<Run>,
) -> Vec<Seam> {
    let mut seams = Vec::with_capacity(pieces.len());
    let mut from = k;
    for (i, (at, boundary, run)) in pieces.into_iter().enumerate() {
        seams.push(Seam {
            run: from,
            next: Some(next),
            piece: piece + i,
            at,
            boundary,
            scale,
            traced: Some(rolled.len()),
        });
        rolled.push(run);
        from = piece + i;
    }
    seams
}

/// Row `PF2402` (ruled 12-09, option (a)): the smooth leave `l` of run `k` of `t`, whose
/// piece `piece` was traced on to the run's free end ([`onto_ends`]), as a crossing of a
/// split of one surface: the face the rail leaves and `l.onto()` hold equal stored surface
/// records with the same side out (exact identity, not closeness), and the piece's rail
/// leaves `l.onto()` at that end for the end faces' cut. The crossing and that leave, which
/// the run takes for its own there; `None` elsewhere (a roll-on as before).
fn split_cross(
    body: &Brep,
    t: &Trace,
    k: usize,
    l: &Leave,
    piece: &Run,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(SplitCross, Leave)>, TraceError> {
    let Some(run) = t.runs().get(k) else {
        return Ok(None);
    };
    let Some(&from) = run.faces().get(l.rail()) else {
        return Ok(None);
    };
    let (Some(a), Some(b)) = (body.face(from), body.face(l.onto())) else {
        return Ok(None);
    };
    if a.surface() != b.surface() || a.record().sides != b.record().sides {
        return Ok(None);
    }
    // the piece runs to a free end there: its rail leaves the face across for the cut
    let free = piece
        .ends()
        .get(l.rail())
        .and_then(|e| e.get(l.end()))
        .is_some_and(|e| matches!(e, TraceEnd::Boundary { .. }));
    if !free {
        return Ok(None);
    }
    let got = crate::leave::leaves_read(body, piece, true, [false; 2], budget, stop)?;
    if got.unsettled.is_some() {
        return Ok(None);
    }
    let Some(on) = got
        .read
        .into_iter()
        .find(|m| m.rail() == l.rail() && m.end() == l.end())
    else {
        return Ok(None);
    };
    let edge = body
        .edge(run.edge())
        .ok_or_else(|| TraceError::NoEdge { edge: run.edge() })?;
    let vertex = if l.end() == 0 {
        edge.start().id()
    } else {
        edge.end().id()
    };
    let [lo, hi] = l.t();
    Ok(Some((
        SplitCross {
            run: k,
            rail: l.rail(),
            end: l.end(),
            t: 0.5 * (lo + hi),
            vertex,
            seam: l.edge(),
            onto: l.onto(),
        },
        on,
    )))
}

/// The crossings of smooth seams read at the ends of run `k` of `t` that are in `open`, where
/// every such end meets no other link (row `PF1002`): the chain ends there, and the rail with
/// no crossing left its face across a seam it rolls on over before the end's cap (the pin's
/// `ProcessRollOver` past a tangent edge, traced again to the End), or across a split of its
/// support at a free end the pin merges ([`free_end_at`], row `PF953`). One smooth crossing
/// for each rail with none, with its piece traced to the end ([`Toward::End`]); a rollover the
/// march cannot build is refused by name ([`TraceError::RollOn`]). The others' ends are not
/// read.
#[allow(clippy::too_many_arguments)]
fn onto_ends(
    body: &Brep,
    ask: usize,
    t: &Trace,
    k: usize,
    bridged: [bool; 2],
    open: [bool; 2],
    read: &[Leave],
    (tol, scale): (f64, f64),
    bend_of: &BTreeMap<EdgeId, Bend>,
    rims: &crate::closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Vec<(Leave, Run)>>, PlanError> {
    let Some(run) = t.runs().get(k) else {
        return Ok(Retried::clean(Vec::new()));
    };
    let vertices = ends(body, run.edge())?;
    for (v, open) in vertices.into_iter().zip(open) {
        if !open {
            continue;
        }
        for (j, other) in t.runs().iter().enumerate() {
            if j != k && ends(body, other.edge())?.contains(&v) {
                return Ok(Retried::clean(Vec::new()));
            }
        }
    }
    // only an open end that is an End at a smooth vertex is read again: elsewhere no rail
    // rolls on toward the run's end, and the run stays unsettled without the read
    // (or, row PF953, a free end the pin merges, where a rail rolls on over its support's split)
    let mut smooth = [false, false];
    let mut free = [false, false];
    let mut retried = None;
    for (end, (&v, &o)) in vertices.iter().zip(&open).enumerate() {
        if !o || bridged.get(end).copied().unwrap_or(false) {
            continue;
        }
        let at_smooth = rims.rolls_to_end(run.edge(), v);
        let at_free = free_end_at(body, run, v, scale, bend_of, budget, stop)?.owing(&mut retried);
        if let (Some(s), Some(f)) = (smooth.get_mut(end), free.get_mut(end)) {
            (*s, *f) = (at_smooth, at_free);
        }
    }
    // row PF1157: any other open end where the chain ends: a rail that crosses a smooth
    // seam of its face part way along the link (not at the end's vertex), short of the End's
    // plane, rolls on over it to the end (the pin's recovery after the trace,
    // `Recovery::segments`, splits the rail at its tangent hit and retraces on the face
    // beyond)
    let mut mid = [false, false];
    for (end, &o) in open.iter().enumerate() {
        let bridged_here = bridged.get(end).copied().unwrap_or(false);
        if o && !bridged_here
            && smooth.get(end) != Some(&true)
            && free.get(end) != Some(&true)
            && let Some(slot) = mid.get_mut(end)
        {
            *slot = true;
        }
    }
    let skip = [0, 1].map(|end| {
        smooth.get(end) != Some(&true)
            && free.get(end) != Some(&true)
            && mid.get(end) != Some(&true)
    });
    if skip == [true, true] {
        return Ok(Retried {
            value: Vec::new(),
            retried,
        });
    }
    let ls = match crate::leave::leaves_in(body, run, true, skip, budget, stop) {
        Ok(ls) => ls,
        Err(TraceError::Exhausted(e)) => return Err(PlanError::Exhausted(e)),
        Err(TraceError::Stopped) => return Err(PlanError::Stopped),
        Err(_) => {
            return Ok(Retried {
                value: Vec::new(),
                retried,
            });
        }
    };
    let mut more = Vec::new();
    // the rails that leave their faces exactly at an End's plane (the pin's
    // #2406 bottom End): the cap cuts them where they reach their seam, nothing rolls on;
    // and those that leave only past the End's plane (a run on the centre curve marched past
    // the end, row `PF1087`): the cap cuts them before they leave
    let mut capped = Vec::new();
    for l in ls {
        if l.smooth()
            && smooth.get(l.end()) == Some(&true)
            && let Some(&v) = vertices.get(l.end())
            && (at_cap(body, run, v, &l) || past_end_plane(body, run, v, &l))
        {
            capped.push((l.end(), l.rail()));
        }
        let fresh = l.smooth()
            && skip.get(l.end()) == Some(&false)
            && !read
                .iter()
                .any(|r| r.rail() == l.rail() && r.end() == l.end());
        let rolls = |end: usize, gate: &[bool; 2]| gate.get(end) == Some(&true);
        if fresh
            && let Some(&v) = vertices.get(l.end())
            && ((rolls(l.end(), &smooth) && before_cap(body, run, v, &l))
                || (rolls(l.end(), &free) && splits(body, run, v, &l))
                || (rolls(l.end(), &mid)
                    && mid_link(body, run, v, &l)
                    && holds_ball(body, &l, scale, bend_of.get(&run.edge()), budget, stop)))
        {
            more.push(l);
        }
    }
    // each rail that left its face at an open end crossed: read before or here
    let crossed = |end: usize, rail: usize| {
        read.iter()
            .chain(&more)
            .any(|l| l.end() == end && l.rail() == rail)
            || capped.contains(&(end, rail))
    };
    let left = |end: usize, rail: usize| {
        run.ends()
            .get(rail)
            .and_then(|e| e.get(end))
            .is_some_and(|e| matches!(e, TraceEnd::Boundary { .. }))
    };
    let whole = !more.is_empty()
        && (0..2).all(|end| {
            open.get(end) != Some(&true) || (0..2).all(|r| !left(end, r) || crossed(end, r))
        });
    if !whole {
        return Ok(Retried {
            value: Vec::new(),
            retried,
        });
    }
    let mut out = Vec::with_capacity(more.len());
    for l in more {
        let Some(&vertex) = vertices.get(l.end()) else {
            return Ok(Retried {
                value: Vec::new(),
                retried,
            });
        };
        let [a, b] = l.t();
        let at = Crossing {
            t: 0.5 * (a + b),
            end: l.end(),
            vertex,
            onto: l.onto(),
            rail: l.rail(),
            to: Toward::End,
            swing: 0.0,
        };
        // the gate above holds: the ball rolls on over the seam, and a piece the march does
        // not build is refused by name, as a join's is
        let refused = TraceError::RollOn {
            edge: run.edge(),
            boundary: l.edge(),
            face: l.onto(),
        };
        let piece = crate::trace::roll_on_to_end(body, run, at, l.edge(), tol, scale, budget, stop)
            .and_then(|p| p.ok_or(refused))
            .map_err(|cause| PlanError::trace(ask, cause))?;
        out.push((l, piece));
    }
    Ok(Retried {
        value: out,
        retried,
    })
}

/// Row `PF1157`: the smooth crossings the march read itself on run `k` of `t` part way along
/// its link, at an end of the run no other link meets (the chain ends there), each with its
/// piece rolled on over the seam to the run's end ([`Toward::End`]): the same roll-on as
/// [`onto_ends`]' for a rail whose crossing the march left unread (the pin's recovery after
/// the trace, `Recovery::segments`, does not ask which). The pieces the march does not build
/// whole are left to [`roll_on`] as before.
#[allow(clippy::too_many_arguments)]
fn read_onto_ends(
    body: &Brep,
    ask: usize,
    t: &Trace,
    k: usize,
    ls: &[Leave],
    (tol, scale): (f64, f64),
    bend_of: &BTreeMap<EdgeId, Bend>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Leave, Run)>, PlanError> {
    let Some(run) = t.runs().get(k) else {
        return Ok(Vec::new());
    };
    let vertices = ends(body, run.edge())?;
    let mut out = Vec::new();
    for l in ls.iter().filter(|l| l.smooth()) {
        let Some(&vertex) = vertices.get(l.end()) else {
            continue;
        };
        let mut met = false;
        for (j, other) in t.runs().iter().enumerate() {
            met |= j != k && ends(body, other.edge())?.contains(&vertex);
        }
        if met
            || !mid_link(body, run, vertex, l)
            || !holds_ball(body, l, scale, bend_of.get(&run.edge()), budget, stop)
        {
            continue;
        }
        let [a, b] = l.t();
        let at = Crossing {
            t: 0.5 * (a + b),
            end: l.end(),
            vertex,
            onto: l.onto(),
            rail: l.rail(),
            to: Toward::End,
            swing: 0.0,
        };
        if let Some(piece) =
            crate::trace::roll_on_to_end(body, run, at, l.edge(), tol, scale, budget, stop)
                .map_err(|cause| PlanError::trace(ask, cause))?
        {
            out.push((*l, piece));
        }
    }
    Ok(out)
}

/// Row `PF953`: whether the chain of the round of `run` ends at `v` as a free end the pin
/// merges: no other asked edge there, an edge at `v` splits one of the round's supports (its
/// two faces on one surface), and the pin's corner reading gives the global merge
/// ([`EndSides::merges`]): the round is cut by the faces round the vertex, the split's face
/// among them being the support a rail rolls on to ([`splits`]). The structural tests come
/// before the corner's reading.
#[allow(clippy::too_many_arguments)]
fn free_end_at(
    body: &Brep,
    run: &Run,
    v: VertexId,
    size: f64,
    bend_of: &BTreeMap<EdgeId, Bend>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let e = run.edge();
    let Some(&mine) = bend_of.get(&e) else {
        return Ok(Retried::clean(false));
    };
    let others = others_at(body, v, &[e])?;
    let support = |x: EdgeId| {
        body.edge(x)
            .is_some_and(|g| g.fins().any(|fin| run.faces().contains(&fin.face)))
    };
    let split = others.iter().any(|&o| one_surface(body, o) && support(o));
    if !split || others.iter().any(|o| bend_of.contains_key(o)) {
        return Ok(Retried::clean(false));
    }
    let sides = same_sides(body, v, e, &others, mine, size, budget, stop)?;
    Ok(Retried {
        value: sides.value.is_some_and(|s| s.merges),
        retried: sides.retried,
    })
}

/// Row `PF953`: whether the smooth crossing `l` of a rail of `run`, at an end
/// [`free_end_at`] holds for, is its roll-on to that free end at `v`: the seam crossed is an
/// edge at `v` that splits the rail's support, the face across on the support's own surface.
fn splits(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> bool {
    let at_v = body.edge(l.edge()).is_some_and(|g| g.ends().contains(&v));
    let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    let own = run.faces().get(l.rail()).copied();
    at_v && own.is_some_and(|f| surface(f) == surface(l.onto())) && one_surface(body, l.edge())
}

/// Whether the smooth crossing `l` of a rail of `run` is the pin's rollover before an End at
/// the smooth vertex `v` (`end_past_tangent_edge`, `end_awaits_rollover`), an end
/// [`at_smooth_end`] holds for: the seam crossed is an edge at `v` between two surfaces, and
/// the crossing lies short of the End's plane through `v` square to the edge, so the rail
/// leaves its support's surface before the cap would cut it.
fn before_cap(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> bool {
    let at_v = |x: EdgeId| body.edge(x).is_some_and(|g| g.ends().contains(&v));
    if !at_v(l.edge()) {
        return false;
    }
    // a seam of one surface (a cylinder in two faces) is no rollover: the rail runs on along
    // the surface it is on, and the cap cuts it there
    let from = run.faces().get(l.rail()).and_then(|&f| body.face(f));
    if from.is_some_and(|f| {
        body.face(l.onto())
            .is_some_and(|g| g.surface() == f.surface())
    }) {
        return false;
    }
    ahead_of_cap(body, run, v, l).is_some_and(|ahead| ahead > body.resolution().approx().mm())
}

/// Row `PF1157`: whether the smooth crossing `l` of a rail of `run` is a roll-on part way
/// along the link toward its open end `v` (the pin's `Recovery::segments`): the seam crossed
/// is not at `v`, it lies between two surfaces (a seam of one surface is no roll-on), and the
/// crossing lies short of the End's plane through `v`, so the ball rolls on over it onto the
/// face beyond before the cap.
fn mid_link(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> bool {
    if body.edge(l.edge()).is_none_or(|g| g.ends().contains(&v)) {
        return false;
    }
    let from = run.faces().get(l.rail()).and_then(|&f| body.face(f));
    if from.is_none_or(|f| {
        body.face(l.onto())
            .is_none_or(|g| g.surface() == f.surface())
    }) {
        return false;
    }
    ahead_of_cap(body, run, v, l).is_some_and(|ahead| ahead > body.resolution().approx().mm())
}

/// Whether the face the crossing `l` rolls onto holds a ball of radius `scale` there: it
/// curves no tighter than the ball on the ball's side (inside the material for a convex
/// edge, outside for a concave one; the trace's focal test, [`TraceError::TooTight`]). Where
/// it does not, the part-way roll is not planned and the round is refused past its fit as
/// the pin does (row `PF1143`, `run_out` `a_rail_leaving_partway_onto_a_round_is_too_large`).
fn holds_ball(
    body: &Brep,
    l: &Leave,
    scale: f64,
    bend: Option<&Bend>,
    budget: &mut Budget,
    stop: &Stop,
) -> bool {
    let (Some(face), Some(&bend)) = (body.face(l.onto()), bend) else {
        return false;
    };
    let s = face.surface();
    if budget.charge(1).is_err() {
        return false;
    }
    let Ok(inv) = s.invert(l.point(), None, None, budget, stop) else {
        return false;
    };
    let uv = inv.foot().at;
    let j = s.jet::<1>(uv, [Approach::Above, Approach::Above]);
    let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
        return false;
    };
    let Some(n) = su.cross(sv).normalized() else {
        return false;
    };
    let out = if face.shell(FaceSide::Front).region().is_solid() {
        -*n
    } else {
        *n
    };
    let to = if bend == Bend::Convex { -out } else { out };
    1.0 - scale * crate::trace::curvature_toward(s, uv, to) >= -crate::trace::FOCAL
}

/// Whether the smooth crossing `l` of a rail of `run` lies on the End's plane at the smooth
/// vertex `v`, within the approximation tolerance: the rail reaches the seam,
/// an edge at `v`, just where the cap cuts the round (the pin's #2406 plate, whose middle
/// edge's bottom End is the plane of the front round's seam with the front face). The cap
/// ends the rail there; it does not roll on.
fn at_cap(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> bool {
    let at_v = |x: EdgeId| body.edge(x).is_some_and(|g| g.ends().contains(&v));
    at_v(l.edge())
        && ahead_of_cap(body, run, v, l)
            .is_some_and(|ahead| ahead.abs() <= body.resolution().approx().mm())
}

/// Row PF2414: whether the smooth crossing `l` of a rail of `run` is cut by the cap at `v`,
/// where the chain ends (no other run's edge meets `v`): the crossing lies on the End's plane
/// ([`at_cap`]), so the rail reaches its seam just where the cap cuts the round and nothing
/// rolls on, whatever the edge beyond `v` does. The pin's End at a smooth vertex finds the
/// rail's end on the End's plane on its own face (#2406, `end_awaits_rollover`) and caps
/// there: a line rounded alone into a hollow arc builds the capped closed form
/// `V - (1 - pi / 4) r^2 L`, and the elliptic quarter's rim rounded alone builds its cap.
/// Not where the edge beyond `v` turns into the face it shares with the run, toward the
/// round's side ([`run_on_leaves`]: an earlier round's end arc, the face across that round):
/// there the ball rolls over onto it and the cap does not hold (the pin rounds a box's side
/// edge after its front edge's round by rolling over, and refuses the curvature-continuous
/// round there, `every-fillet-after-fillet-curvature-front-then-side-r3-partial-chain`).
fn capped_at_end(
    body: &Brep,
    runs: &[Run],
    run: &Run,
    v: VertexId,
    l: &Leave,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    if !at_cap(body, run, v, l) {
        return Ok(false);
    }
    for other in runs {
        if other.edge() != run.edge() && ends(body, other.edge())?.contains(&v) {
            return Ok(false);
        }
    }
    let e = run.edge();
    for o in others_at(body, v, &[e])? {
        if continues_at(body, e, o, v) && run_on_leaves(body, v, e, o, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether edge `o`, run on into at `v`, runs on smoothly at its other end into an asked
/// edge of `bend_of`: a link between two asked chains (row PF2410, BL32's wrapped arc).
fn links_asked(body: &Brep, o: EdgeId, v: VertexId, bend_of: &BTreeMap<EdgeId, Bend>) -> bool {
    let Some(w) = body
        .edge(o)
        .and_then(|x| x.ends().into_iter().find(|&w| w != v))
    else {
        return false;
    };
    body.vertex(w).is_some_and(|x| {
        x.edges().any(|g| {
            g.id() != o && bend_of.contains_key(&g.id()) && continues_at(body, o, g.id(), w)
        })
    })
}

/// Row PF117: whether the smooth crossing `l` of a rail of `run`, read with the run (a
/// fence's, [`crate::leave`]), is cut by the round's section end at the smooth vertex `v`
/// (the pin's WR-674 open end, `FilletCorner::drop_end_rib` with `runs_on_past_fillet`): an
/// End the plan rolls to ([`at_smooth_end`]), the crossing on the End's plane or past it, and
/// the edge the round's edge runs on into there straight and longer than the round is wide
/// at `v` (its rails' ends' farthest distance from `v`). The rail runs alongside that edge and
/// never meets it, so the round is cut by its section through `v` and nothing rolls on, as
/// [`onto_ends`] caps a crossing read only there. A curved continuation bends away from the
/// round (the pin's WR-303), which runs on past it: not cut here. A crossing on the End's
/// plane ([`at_cap`]) is cut where the edge beyond links two asked chains (row PF2410).
#[allow(clippy::too_many_arguments)]
fn section_end(
    body: &Brep,
    run: &Run,
    l: &Leave,
    v: VertexId,
    size: f64,
    (bend_of, earlier): (&BTreeMap<EdgeId, Bend>, &[FaceId]),
    rims: &crate::closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let e = run.edge();
    if !rims.rolls_to_end(e, v) || !(at_cap(body, run, v, l) || past_end_plane(body, run, v, l)) {
        return Ok(Retried::clean(false));
    }
    let others = others_at(body, v, &[e])?;
    let found = at_smooth(body, v, e, &others, size, (bend_of, earlier), budget, stop)?;
    let retried = found.retried;
    let Some(o) = found.value else {
        return Ok(Retried {
            value: false,
            retried,
        });
    };
    let (Some(edge), Some(vertex)) = (body.edge(o), body.vertex(v)) else {
        return Ok(Retried {
            value: false,
            retried,
        });
    };
    // row PF2410: a crossing on the End's plane where the edge beyond is a link between two
    // asked chains (a concave round's arc between two convex rims, which BL32 wraps after
    // this plan): the cap cuts the rail where it reaches its seam. Where the chain ends at
    // `v` instead, [`capped_at_end`] cuts it first (row PF2414)
    if at_cap(body, run, v, l) && links_asked(body, o, v, bend_of) {
        return Ok(Retried {
            value: true,
            retried,
        });
    }
    let at = vertex.point();
    let Some(far) = edge
        .ends()
        .into_iter()
        .find(|&w| w != v)
        .and_then(|w| body.vertex(w))
    else {
        return Ok(Retried {
            value: false,
            retried,
        });
    };
    let length = (far.point() - at).length();
    let Ok((curve, [a, b])) = curve_of(body, o) else {
        return Ok(Retried {
            value: false,
            retried,
        });
    };
    let tol = body.resolution().approx().mm();
    // the edge's own span of its curve (one curve may carry a whole closed profile)
    let straight = scx_num::extent1d::Extent1d::new(a, b).and_then(|span| {
        let piece = curve.restrict(span).ok()?;
        crate::flat::line_of(&piece, span, tol)
    });
    if straight.is_none() {
        return Ok(Retried {
            value: false,
            retried,
        });
    }
    // the round's width at `v`: its rails' ends there
    let end = usize::from(
        body.edge(e)
            .is_some_and(|x| x.end().id() == v && x.start().id() != v),
    );
    let mut width: f64 = 0.0;
    for (j, s) in run.blend().supports().iter().enumerate() {
        let Some(t) = run.rails().get(j).and_then(|r| r.get(end)).copied() else {
            return Ok(Retried {
                value: false,
                retried,
            });
        };
        width = width.max((s.surface().point(s.rail().point(t)) - at).length());
    }
    Ok(Retried {
        value: length > width,
        retried,
    })
}

/// Whether the smooth crossing `l` of a rail of `run` over a seam at the smooth vertex `v`
/// lies past the End's plane there, by more than the approximation tolerance: the cap cuts
/// the rail before it leaves its face (row `PF1087`).
fn past_end_plane(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> bool {
    let at_v = |x: EdgeId| body.edge(x).is_some_and(|g| g.ends().contains(&v));
    at_v(l.edge())
        && ahead_of_cap(body, run, v, l)
            .is_some_and(|ahead| ahead < -body.resolution().approx().mm())
}

/// How far the crossing `l` of a rail of `run` lies ahead of the End's plane at `v`, square
/// to the edge there, back along the run; `None` without the vertex or the edge's tangent.
fn ahead_of_cap(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> Option<f64> {
    let vertex = body.vertex(v)?;
    // the edge leaving `v` points back along the run
    let into = crate::runout::leaving(body, run.edge(), v)?;
    Some((l.point() - vertex.point()).dot(into))
}

/// Whether the chain of `e` ends at `v` as an End at a smooth vertex, as the corner reads it
/// ([`at_smooth`]): no other asked edge there, and `e` runs on into one that is not asked
/// and stays in the part. A cheap test that `e` runs on smoothly into any edge there comes
/// first.
#[allow(clippy::too_many_arguments)]
fn at_smooth_end(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    size: f64,
    (bend_of, earlier): (&BTreeMap<EdgeId, Bend>, &[FaceId]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let others = others_at(body, v, &[e])?;
    let mut smooth = false;
    for &g in &others {
        smooth |= continues_at(body, e, g, v);
    }
    if !smooth || others.iter().any(|o| bend_of.contains_key(o)) {
        return Ok(Retried::clean(false));
    }
    let found = at_smooth(body, v, e, &others, size, (bend_of, earlier), budget, stop)?;
    Ok(Retried {
        value: found.value.is_some(),
        retried: found.retried,
    })
}

/// Whether `chain` is one closed link (row `PF2381`): its edge ends at the vertex it
/// starts at, so a roll-on round it comes back to that vertex from both ends.
fn one_closed(chain: &Chain) -> bool {
    chain.is_closed() && chain.links().len() == 1
}

/// Row `PF2381`: where the roll-ons `seams` round a closed chain of one link (`t`'s one
/// run, the pieces traced into `rolled`) reach the edge's vertex from the run's two ends on
/// different faces, the refusal of the last piece that does: the two halves would not meet
/// there. `None` where they meet, or no piece rolls round the chain.
fn round_unmet(t: &Trace, seams: &[Seam], rolled: &[Run]) -> Option<TraceError> {
    let run = t.runs().first()?;
    // per end, the last piece toward the vertex and the faces it is on
    let last = |end: usize| {
        seams
            .iter()
            .filter(|s| s.next.is_some() && s.at.end == end)
            .max_by_key(|s| s.piece)
    };
    let faces = |s: Option<&Seam>| match s.and_then(|s| s.traced) {
        Some(i) => rolled.get(i).map(Run::faces),
        None => Some(run.faces()),
    };
    let (a, b) = (last(0), last(1));
    if a.is_none() && b.is_none() {
        return None;
    }
    if faces(a)? == faces(b)? {
        return None;
    }
    let s = a.or(b)?;
    Some(TraceError::RollOn {
        edge: run.edge(),
        boundary: s.boundary,
        face: s.at.onto,
    })
}

/// Row `PF2381`: the leaves of the run of a closed chain of one link ([`one_closed`]) with
/// the crossings of smooth seams read too ([`crate::leave::leaves_in`]), where a rail had
/// no crossing without them: each such crossing rolls on round the chain to the edge's
/// vertex ([`roll_on`]). `None` where they do not settle or none is smooth.
fn round_closed_leaves(
    body: &Brep,
    run: &Run,
    bridged: [bool; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Leave>>, PlanError> {
    match crate::leave::leaves_in(body, run, true, bridged, budget, stop) {
        Ok(ls) => Ok(ls.iter().any(Leave::smooth).then_some(ls)),
        Err(TraceError::Exhausted(e)) => Err(PlanError::Exhausted(e)),
        Err(TraceError::Stopped) => Err(PlanError::Stopped),
        Err(_) => Ok(None),
    }
}

/// The leaves of run `k` of `t` with the crossings of smooth seams onto analytic faces read
/// too ([`crate::leave`]'s fences, as [`plan_across_seams`]), where the ball rolls on past
/// each such crossing onto a face of the chain's next link ([`roll_on_next`]); `None` where
/// one of them has no next link, as at an end in `open` (those with a rail no crossing was read
/// for) where the chain ends, or they do not settle (row `PF528`: at an oblique join a rail
/// crosses the smooth edge between its support and the next link's before the links meet, as
/// the pin's `OnExtendEdge` pieces). The run's own trace is kept: only
/// the read of its ends is widened.
fn onto_links(
    body: &Brep,
    t: &Trace,
    k: usize,
    bridged: [bool; 2],
    open: [bool; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Leave>>, PlanError> {
    let Some(run) = t.runs().get(k) else {
        return Ok(None);
    };
    let vertices = ends(body, run.edge())?;
    // an end with no link at its vertex has none to roll on to: nothing is read again
    for (v, open) in vertices.into_iter().zip(open) {
        if !open {
            continue;
        }
        let mut link = false;
        for (j, other) in t.runs().iter().enumerate() {
            link |= j != k && ends(body, other.edge())?.contains(&v);
        }
        if !link {
            return Ok(None);
        }
    }
    let ls = match crate::leave::leaves_in(body, run, true, bridged, budget, stop) {
        Ok(ls) => ls,
        Err(TraceError::Exhausted(e)) => return Err(PlanError::Exhausted(e)),
        Err(TraceError::Stopped) => return Err(PlanError::Stopped),
        Err(_) => return Ok(None),
    };
    let linked = |l: &Leave| {
        let [a, b] = l.t();
        vertices.get(l.end()).is_some_and(|&vertex| {
            let at = Crossing {
                t: 0.5 * (a + b),
                end: l.end(),
                vertex,
                onto: l.onto(),
                rail: l.rail(),
                to: Toward::Join,
                swing: 0.0,
            };
            roll_on_next(body, t.runs(), k, at).is_some()
        })
    };
    Ok(ls.iter().filter(|l| l.smooth()).all(linked).then_some(ls))
}

/// The crossings of smooth seams read at the ends of run `k` of `t` that are in `open` and
/// meet another link, where another end in `open` meets none (row `PF973`): there
/// [`onto_links`] reads nothing again, the run ending at a cap beside a tangent edge, yet at
/// the join the rail rolls on past the seam onto the next link's face as there. Only those
/// [`roll_on_next`] takes, and not already in `read`; none for any other run.
#[allow(clippy::too_many_arguments)]
fn joins_read(
    body: &Brep,
    t: &Trace,
    k: usize,
    bridged: [bool; 2],
    open: [bool; 2],
    read: &[Leave],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Leave>, PlanError> {
    let Some(run) = t.runs().get(k) else {
        return Ok(Vec::new());
    };
    let vertices = ends(body, run.edge())?;
    let mut linked = [false; 2];
    for (end, (v, open)) in vertices.into_iter().zip(open).enumerate() {
        if !open {
            continue;
        }
        let mut link = false;
        for (j, other) in t.runs().iter().enumerate() {
            link |= j != k && ends(body, other.edge())?.contains(&v);
        }
        if let Some(l) = linked.get_mut(end) {
            *l = link;
        }
    }
    let unlinked = open.iter().zip(linked).any(|(&o, l)| o && !l);
    if !unlinked || !linked.iter().any(|&l| l) {
        return Ok(Vec::new());
    }
    // only the linked ends are read: the others take nothing
    let skip = [0, 1].map(|end| {
        bridged.get(end).copied().unwrap_or(false) || !linked.get(end).copied().unwrap_or(false)
    });
    let ls = match crate::leave::leaves_in(body, run, true, skip, budget, stop) {
        Ok(ls) => ls,
        Err(TraceError::Exhausted(e)) => return Err(PlanError::Exhausted(e)),
        Err(TraceError::Stopped) => return Err(PlanError::Stopped),
        Err(_) => return Ok(Vec::new()),
    };
    let takes = |l: &Leave| {
        let [a, b] = l.t();
        linked.get(l.end()).copied().unwrap_or(false)
            && l.smooth()
            && !read
                .iter()
                .any(|r| r.rail() == l.rail() && r.end() == l.end())
            && vertices.get(l.end()).is_some_and(|&vertex| {
                let at = Crossing {
                    t: 0.5 * (a + b),
                    end: l.end(),
                    vertex,
                    onto: l.onto(),
                    rail: l.rail(),
                    to: Toward::Join,
                    swing: 0.0,
                };
                roll_on_next(body, t.runs(), k, at).is_some()
            })
    };
    Ok(ls.into_iter().filter(takes).collect())
}

/// The plan of a blend (the module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct Plan {
    chains: Vec<Planned>,
    corners: Vec<Corner>,
    overflows: Vec<Overflow>,
    /// Row `BL23`: the leaves (chain, run, leave) past their planar end face
    /// ([`past_end_face`]), overflows here, run out in [`plan_run_out`]'s plan.
    beyond: Vec<(usize, usize, Leave)>,
    /// Row `BL16u`: whether a run lies off its edge's own faces (on a smooth neighbour) or a
    /// roll-on rolls on again, which the insert does not take yet.
    neighbours: bool,
    /// Row `PF102`: the arcs bridged, each out of the chains.
    bridges: Vec<crate::tight::Bridge>,
    /// Row `PF80`: the asked edges' sides that roll over onto the face beyond, traced there
    /// ([`crate::tangent_roll`]).
    rolled_over: Vec<crate::tangent_roll::RolledOver>,
    /// Row `PF80`: the sides whose ball is off its face past a smooth far edge onto a face
    /// beyond that does not carry it ([`crate::tangent_roll::Decided::folded`]).
    folded: Vec<crate::tangent_roll::RolledOver>,
    /// The analytic surfaces the NURBS and offset faces beside the asked edges stand for
    /// ([`crate::stand_in`]), read once.
    analytic: BTreeMap<FaceId, Arc<Surface>>,
    /// The proof owed where a read the plan made took a refusal as the pin takes it, as
    /// "none" ([`crate::retried`]): a recognition ([`crate::stand_in`], RD14) or a roll-over's
    /// far edge ([`crate::tangent_roll::decide`], RD15), a contact ([`crate::trace::contact`],
    /// RD11). A chain's trace carries its own ([`crate::trace::Trace::retried`], RD16). The
    /// blend that builds from the plan notes it on its operation.
    retried: Option<scx_num::cert::Owed>,
}

impl Plan {
    /// The proof owed for a refusal the plan's reads, or its chains' traces, took as the pin
    /// takes it (the field's docs); `None` where none was.
    pub(crate) fn retried(&self) -> Option<scx_num::cert::Owed> {
        if self.retried.is_some() {
            return self.retried;
        }
        self.chains
            .iter()
            .find_map(|c| c.trace().and_then(Trace::retried))
    }

    /// The proofs owed for retries its chains' runs took ([`Trace::runs_retried`]), each
    /// kind once: [`scx_num::cert::Owed::ScxRetry`] for row `PF1616`'s fallback.
    pub(crate) fn runs_retried(&self) -> Vec<scx_num::cert::Owed> {
        let mut seen: Vec<scx_num::cert::Owed> = self
            .chains
            .iter()
            .filter_map(|c| c.trace())
            .flat_map(Trace::runs_retried)
            .collect();
        seen.sort();
        seen.dedup();
        seen
    }

    /// The analytic surface `face` stands for, where it is a NURBS or offset face beside an
    /// asked edge read as one ([`crate::stand_in`]); its own surface otherwise.
    pub(crate) fn surface_of<'s>(&'s self, face: FaceId, own: &'s Surface) -> &'s Surface {
        self.analytic.get(&face).map_or(own, |s| s)
    }

    /// Row `BL16u`: whether a run of the plan lies on a smooth neighbour of its edge's face
    /// or a roll-on piece rolls on again; only [`plan_across_seams`] plans either.
    #[must_use]
    pub fn on_neighbours(&self) -> bool {
        self.neighbours
    }

    /// Row `PF102`: the arcs bridged.
    pub(crate) fn bridges(&self) -> &[crate::tight::Bridge] {
        &self.bridges
    }

    /// Row `PF80`: the sides rolled over onto the face beyond.
    pub(crate) fn rolled_over(&self) -> &[crate::tangent_roll::RolledOver] {
        &self.rolled_over
    }

    /// Row `PF80`: the face beyond a smooth far edge of `off` that does not carry the ball of
    /// asked edge `edge` (its offset by the ball folds), where the ball is off `off` there.
    pub(crate) fn folded_onto(&self, edge: EdgeId, off: FaceId) -> Option<FaceId> {
        self.folded
            .iter()
            .find(|r| r.edge == edge && r.off == off)
            .map(|r| r.onto)
    }

    /// The chains, in the order of their first asked edge.
    #[must_use]
    pub fn chains(&self) -> &[Planned] {
        &self.chains
    }

    /// The corners, each vertex once, in the order the chains reach them.
    #[must_use]
    pub fn corners(&self) -> &[Corner] {
        &self.corners
    }

    /// Makes the [`EndKind::AtSmooth`] end at `vertex` an [`EndKind::OnRound`] end on
    /// `round` (row `PF2005`); `false` where the end there is not a smooth vertex's. The
    /// second pass's 3x2 corner there ([`crate::mixed::three_two::after`]) ends the round at
    /// its rib from where its rail on `T` crosses the first pass's round, so a rail that left
    /// `T` over that round's rail short of the vertex ends at its crossing: the piece the plan
    /// rolled on over it to the End (row `PF1002`) is dropped, the corner's patch covering
    /// the ground it rolled over (the pin blends the corner in one pass, with no roll-on).
    pub(crate) fn end_on_round(&mut self, vertex: VertexId, round: FaceId) -> bool {
        match self.corners.iter_mut().find(|c| c.vertex == vertex) {
            Some(c) if matches!(c.kind, CornerKind::End(EndKind::AtSmooth { .. })) => {
                c.kind = CornerKind::End(EndKind::OnRound { round });
                for planned in &mut self.chains {
                    planned.drop_end_rolls(vertex);
                }
                true
            }
            _ => false,
        }
    }

    /// The corner at `vertex`, if an asked edge ends there.
    #[must_use]
    pub fn corner(&self, vertex: VertexId) -> Option<&Corner> {
        self.corners.iter().find(|c| c.vertex == vertex)
    }

    /// The other edges round `vertex` its end faces are read from: the corner's, less a
    /// split of the support a roll-on piece crossed to this free end (row `PF953`), which
    /// bounds the round, not its cut (as [`crate::corner`]'s cap leaves it out at a capped
    /// end, row `PF1002`).
    pub(crate) fn end_others(&self, vertex: VertexId) -> Option<Vec<EdgeId>> {
        let seam = self.chains.iter().find_map(|p| p.free_seam_at(vertex));
        self.corner(vertex).map(|c| {
            c.others()
                .iter()
                .copied()
                .filter(|&x| Some(x) != seam)
                .collect()
        })
    }

    /// The overflows, in chain order and then run order.
    #[must_use]
    pub fn overflows(&self) -> &[Overflow] {
        &self.overflows
    }

    /// The plan without the leaves `drop` (chain, run, leave): each one's
    /// [`Overflow::Leaves`] and its entry in its chain's [`Planned::leaves`] (row `PF2594`, a
    /// leave read past a join whose turn ends the rails short of it).
    #[must_use]
    pub(crate) fn without_leaves(mut self, drop: &[(usize, usize, Leave)]) -> Self {
        self.overflows.retain(|o| match *o {
            Overflow::Leaves { chain, run, leave } => !drop.contains(&(chain, run, leave)),
            _ => true,
        });
        for &(chain, run, leave) in drop {
            if let Some(read) = self
                .chains
                .get_mut(chain)
                .and_then(|c| c.leaves.get_mut(run))
            {
                read.retain(|l| *l != leave);
            }
        }
        self
    }

    /// Row `BL23`: whether `leave` of run `run` of chain `chain` is past its planar end face,
    /// so [`plan_run_out`] runs it out there.
    pub(crate) fn beyond(&self, chain: usize, run: usize, leave: &Leave) -> bool {
        self.beyond.contains(&(chain, run, *leave))
    }

    /// Row `PF1204`: whether any leave is past its planar end face ([`Plan::beyond`]).
    pub(crate) fn has_beyond(&self) -> bool {
        !self.beyond.is_empty()
    }
}

/// An edge not asked at a corner: smooth (its faces continue each other, or it is a seam of
/// one face) or sharp with a convexity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Character {
    Smooth,
    Sharp(Bend),
}

/// The plan of blending `asks` on `body`, each chain traced to `tolerance` (the module docs).
/// Each work unit is one edge read, or the trace's and the intersector's.
///
/// # Errors
///
/// [`PlanError::NoEdges`] for an ask with no edges, [`PlanError::Twice`] for an edge asked
/// twice, [`PlanError::NoBend`] for an asked edge whose ball lies in the material on one face
/// only, [`PlanError::Read`] where an edge at a corner is not read, [`PlanError::Trace`] where a
/// chain is not formed, traced or left (other than off its face from the start), the budget's
/// and the stop's.
pub fn plan(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        false,
        false,
        TracePast::No,
        None,
        &[],
    )
    .0
}

/// [`plan`] for a later pass of one blend (row `PF2368`, the pin's `overflow_first` second
/// pass, `Pass::earlier`): `earlier` are the faces the earlier pass made, whose edges no
/// asked edge ends at smoothly into ([`at_smooth`]): the rounds meet as one blend's corner.
///
/// # Errors
///
/// As [`plan`].
pub(crate) fn plan_after(
    body: &Brep,
    asks: &[BlendAsk],
    earlier: &[FaceId],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        false,
        false,
        TracePast::No,
        None,
        earlier,
    )
    .0
}

/// Row `BL63c`: [`plan`] with each chain off its face from the start ([`Overflow::Off`])
/// traced with [`crate::trace_past`], its rails on that face marched on the face's support
/// continued past it.
pub(crate) fn plan_past(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        false,
        false,
        TracePast::Off,
        None,
        &[],
    )
    .0
}

/// Row `PT17`: [`plan`] with every rail on either of `faces` traced on its support continued
/// past the face from the start (`trace::traced_past`), whether or not the rail starts off
/// it: the plan of a round on a cone wall (`RollWhy::ConeWall`), whose rail on the cone
/// leaves it partway or is off it, for the solid its sheet bounds ([`crate::cone_wall`]).
pub(crate) fn plan_continuing(
    body: &Brep,
    asks: &[BlendAsk],
    faces: [FaceId; 2],
    to: [Option<f64>; 2],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        false,
        false,
        TracePast::Faces(faces, to),
        None,
        &[],
    )
    .0
}

/// Which faces a plan traces past ([`plan_ends`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum TracePast {
    /// None: a rail ends where it leaves its face.
    No,
    /// The face a chain starts off ([`plan_past`]).
    Off,
    /// These faces, from the start, each run's march past its open ends stopped at the
    /// given stations ([`plan_continuing`]).
    Faces([FaceId; 2], [Option<f64>; 2]),
}

/// The face [`plan_past`] continues for a chain whose trace starts off `face`: the one its
/// links all border (the crease trim's scope), which need not be the one the first failing
/// link is off; `face` itself where there is no such face.
fn along_the_chain(body: &Brep, chain: &Chain, face: FaceId) -> FaceId {
    let along = |f: FaceId| crate::insert::along_every_link(body, chain, f);
    if along(face) {
        return face;
    }
    let first = chain.links().first().and_then(|l| body.edge(l.edge()));
    first
        .and_then(|e| e.fins().map(|f| f.face).find(|&f| along(f)))
        .unwrap_or(face)
}

/// Row `BL16u`: [`plan`] across smooth seams. Each chain is traced with
/// [`crate::trace_across_seams`]; each run's leaves also read the crossings of a smooth (G1)
/// seam onto an analytic face (a double root of the face's form, read across the seam's
/// fence) and of a cylinder support's ruling; and a roll-on piece that leaves its face across
/// another smooth seam rolls on again ([`Plan::on_neighbours`] says the plan has either). The
/// insert does not splice those yet, so [`crate::blend`] plans with [`plan`], and takes this
/// plan only where [`plan`] leaves a crossing unsettled and this one settles every crossing
/// with neither (row `BL63b`).
///
/// # Errors
///
/// [`plan`]'s.
pub fn plan_across_seams(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        false,
        true,
        TracePast::No,
        None,
        &[],
    )
    .0
}

/// [`plan_across_seams`] after `before`, [`plan`]'s plan of the same asks: a chain whose
/// trace there is the trace across seams ([`crate::Trace::across_seams`], row `PF22-e`) is
/// not traced again.
pub(crate) fn plan_across_seams_after(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    before: &Plan,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        false,
        true,
        TracePast::No,
        Some(before),
        &[],
    )
    .0
}

/// Row `BL23`: [`plan`] with each leave past its planar end face ([`Plan::beyond`]) run out
/// at the end face (row `BL35`'s end) instead of an overflow. Asked only where the overflow's
/// roll or crease would refuse, decided up front (row `PF1204`, `insert.rs` `runs_out_first`),
/// so a blend the roll builds keeps its route and its work. `before`
/// is that plan, of the same asks: a chain it traced on its own faces,
/// each link from its middle, is not traced again (row `PF840`).
pub(crate) fn plan_run_out(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    before: &Plan,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        true,
        false,
        TracePast::No,
        Some(before),
        &[],
    )
    .0
}

#[allow(clippy::too_many_arguments)]
fn plan_ends(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
    run_out: bool,
    neighbours: bool,
    past: TracePast,
    before: Option<&Plan>,
    earlier: &[FaceId],
) -> (Result<Plan, PlanError>, bool) {
    let mut tried = false;
    let plan = plan_body(
        body, asks, tolerance, budget, stop, run_out, neighbours, past, before, earlier, &mut tried,
    );
    (plan, tried)
}

/// [`plan_ends`]'s plan, setting `tried` once a run lies off its edge's own faces or a
/// roll-on piece rolls on again.
#[allow(clippy::too_many_arguments)]
fn plan_body(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
    run_out: bool,
    neighbours: bool,
    past: TracePast,
    before: Option<&Plan>,
    earlier: &[FaceId],
    tried: &mut bool,
) -> Result<Plan, PlanError> {
    // The asked edges in first-appearance order, each with its ask and convexity.
    let mut order = Vec::new();
    let mut ask_of = BTreeMap::new();
    for (i, ask) in asks.iter().enumerate() {
        if ask.edges.is_empty() {
            return Err(PlanError::NoEdges { ask: i });
        }
        for &e in &ask.edges {
            if ask_of.insert(e, i).is_some() {
                return Err(PlanError::Twice { edge: e });
            }
            order.push(e);
        }
    }
    let mut bend_of = BTreeMap::new();
    for &e in &order {
        stop.check()?;
        let ask = ask_of.get(&e).copied().unwrap_or(0);
        let radius = asks.get(ask).map_or(0.0, |a| a.size.scale().mm());
        let read = character(body, e, radius, budget, stop);
        // a constant round whose faces touch at the edge's middle may fade to nothing there
        // (the pin's `sector_fades`, #22694): named, in place of the middle's cause
        // perf: only a round already refused here reads its edge at up to six more points
        let touches = matches!(
            read,
            Ok(Character::Smooth)
                | Err(PlanError::Read {
                    cause: TraceError::Osculating { .. },
                    ..
                })
        );
        if touches && matches!(asks.get(ask).map(|a| &a.size), Some(Size::Radius(_))) {
            let at = crate::chain::fades(body, e, radius, budget, stop).map_err(|c| match c {
                TraceError::Exhausted(x) => PlanError::Exhausted(x),
                TraceError::Stopped => PlanError::Stopped,
                cause => PlanError::Read { edge: e, cause },
            })?;
            if let Some(at) = at {
                return Err(PlanError::Read {
                    edge: e,
                    cause: TraceError::RoundFades { edge: e, at },
                });
            }
        }
        let Character::Sharp(bend) = read? else {
            return Err(PlanError::Read {
                edge: e,
                cause: TraceError::Smooth { edge: e },
            });
        };
        bend_of.insert(e, bend);
    }

    // The asked edges at each vertex, in first-appearance order, a closed edge once.
    let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for &e in &order {
        for v in ends(body, e)? {
            let list = at.entry(v).or_default();
            if !list.contains(&e) {
                list.push(e);
            }
        }
    }

    // Links: two asked edges, the only ones at the vertex, open, of one convexity and one
    // ask's size and section, running on into each other with no sharp side edge between
    // them ([`side_at`]).
    let same_ask = |a: EdgeId, b: EdgeId| {
        let (Some(&i), Some(&j)) = (ask_of.get(&a), ask_of.get(&b)) else {
            return false;
        };
        match (asks.get(i), asks.get(j)) {
            (Some(x), Some(y)) => {
                x.section == y.section
                    && (x.size == y.size || one_side(body, [a, b], [&x.size, &y.size]))
            }
            _ => false,
        }
    };
    let size_of = |e: EdgeId| {
        ask_of
            .get(&e)
            .and_then(|&i| asks.get(i))
            .map(|a| a.size.scale())
    };
    let mut links: BTreeMap<VertexId, [EdgeId; 2]> = BTreeMap::new();
    // the wedges an equal chamfer's chain may be measured at, found when a join first asks
    let mut spans = crate::join_gap::Spans::new(asks, &ask_of);
    // The links whose one side edge is sharp, joined across it all the same (row `PF1613`,
    // [`crate::join_gap`]): their corners are plain Joins, not cliffs.
    let mut across: BTreeSet<VertexId> = BTreeSet::new();
    // those joined by the first-order bound, whose second link runs on past the vertex
    let mut behind: BTreeSet<VertexId> = BTreeSet::new();
    for (&v, list) in &at {
        let &[a, b] = list.as_slice() else {
            continue;
        };
        if is_closed(body, a)? || is_closed(body, b)? {
            continue;
        }
        if bend_of.get(&a) == bend_of.get(&b)
            && same_ask(a, b)
            && rolls_on(body, a, b, v, size_of(a))
                .map_err(|cause| PlanError::Read { edge: a, cause })?
        {
            let size = ask_of.get(&a).and_then(|&i| asks.get(i));
            let size = size.map_or(0.0, |a| a.size.scale().mm());
            let others = others_at(body, v, &[a, b])?;
            let pair = crate::join_gap::asked([a, b], asks, &ask_of);
            match side_at(body, v, pair, &others, size, &mut spans, budget, stop)? {
                SideAt::Turns => {}
                SideAt::Smooth => {
                    links.insert(v, [a, b]);
                }
                SideAt::JoinsAcross(by) => {
                    links.insert(v, [a, b]);
                    across.insert(v);
                    if by == crate::join_gap::Across::Behind {
                        behind.insert(v);
                    }
                }
            }
        }
    }
    // Row PF102: an asked arc of a corner cylinder tighter than its round, linked to both
    // its flanks, is bridged: the ball's march along it would refuse (`TooTight`), so the
    // arc leaves the chains and each flank ends there (the `tight` module docs).
    // The faces beside the asked edges read as the quadrics they stand for (a NURBS or offset
    // face), once, for the bridges here and the rims and corners below.
    let stood = crate::stand_in::of_edges(body, &order, budget, stop)?;
    let mut retried = stood.retried;
    let analytic = stood.value;
    let bridges = bridges_in(body, &order, &ask_of, asks, &links, &analytic, tolerance);
    for b in &bridges {
        for v in b.vertices {
            links.remove(&v);
        }
    }
    let partner = |v: VertexId, e: EdgeId| -> Option<EdgeId> {
        let [a, b] = *links.get(&v)?;
        if a == e {
            Some(b)
        } else if b == e {
            Some(a)
        } else {
            None
        }
    };

    // The chains, walked back from the first asked edge not yet in one, then on.
    let mut placed: BTreeSet<EdgeId> = bridges.iter().map(|b| b.edge).collect();
    let mut chains = Vec::new();
    let mut overflows = Vec::new();
    let mut beyond = Vec::new();
    // every face's edges, listed once for all the chains (`closed` module docs)
    // Row PF80: the sides of the asked edges that roll over a smooth far edge onto the face
    // beyond (the `tangent_roll` module docs); the trace puts their supports there.
    let (mut rolled_over, mut folded) = (Vec::new(), Vec::new());
    for &e in &order {
        let Some(a) = ask_of.get(&e).and_then(|&i| asks.get(i)) else {
            continue;
        };
        let decided =
            crate::tangent_roll::decide(body, e, &a.size, a.section, tolerance, budget, stop)?;
        retried = retried.or(decided.retried);
        rolled_over.extend(decided.rolled);
        folded.extend(decided.folded);
    }
    // Row PF1002: the ends the plan settles by its roll-on to an End, an End at a smooth
    // vertex, decided before the trace: a march that stalls toward one after a rail left
    // its face runs out there (the pin's #2406), and the roll-on reads it ([`onto_ends`])
    let mut to_ends = Vec::new();
    if !neighbours {
        for &e in &order {
            let size = ask_of
                .get(&e)
                .and_then(|&i| asks.get(i))
                .map_or(0.0, |a| a.size.scale().mm());
            for v in ends(body, e)? {
                if at_smooth_end(body, e, v, size, (&bend_of, earlier), budget, stop)?
                    .owing(&mut retried)
                {
                    to_ends.push((e, v));
                }
            }
        }
    }
    let rims = crate::closed::Rims::new(body)
        .standing(analytic.clone())
        .asked(&order)
        .rolled(rolled_over.clone())
        .rolling_to(to_ends)
        .settling_stalls();
    for &first in &order {
        if placed.contains(&first) {
            continue;
        }
        let [start, end] = ends(body, first)?;
        let mut edges = std::collections::VecDeque::from([first]);
        let mut closed = false;
        let (mut v, mut cur) = (start, first);
        while let Some(p) = partner(v, cur) {
            if p == first {
                closed = true;
                break;
            }
            edges.push_front(p);
            v = other_end(body, p, v)?;
            cur = p;
        }
        if closed {
            // A loop: from `first` on, in its own direction.
            edges.clear();
            edges.push_back(first);
            let (mut v, mut cur) = (end, first);
            while let Some(p) = partner(v, cur) {
                if p == first {
                    break;
                }
                edges.push_back(p);
                v = other_end(body, p, v)?;
                cur = p;
            }
        } else {
            let (mut v, mut cur) = (end, first);
            while let Some(p) = partner(v, cur) {
                edges.push_back(p);
                v = other_end(body, p, v)?;
                cur = p;
            }
        }
        let edges: Vec<EdgeId> = edges.into_iter().collect();
        placed.extend(edges.iter().copied());
        let ask = ask_of.get(&first).copied().unwrap_or(0);
        let index = chains.len();
        // a loop of two or more edges is closed only where its links close it: a single
        // closed edge is its own loop
        let open = !closed && edges.len() > 1;
        let mut chain = Chain::rolled(body, &edges, size_of(first), open)
            .map_err(|cause| PlanError::trace(ask, cause))?
            .joined_across(&across, &behind)
            .cornered(!closed && edges.len() == 1 && at_a_corner(body, asks, first));
        let bend = bend_of.get(&first).copied().unwrap_or(Bend::Convex);
        let Some(a) = asks.get(ask) else {
            return Err(PlanError::NoEdges { ask });
        };
        let mut seams = Vec::new();
        let mut joined = Vec::new();
        let mut rolled = Vec::new();
        let mut split_crosses = Vec::new();
        let traced_before = before
            .and_then(|b| b.chains.get(index))
            .filter(|b| b.chain == chain)
            .and_then(|b| b.trace.as_ref());
        // row PF22-e: the plan before traced this chain as across seams; row PF840: or, for a
        // plan not across seams, on its own faces as this one would
        let same = traced_before.filter(|t| t.across_seams() && (neighbours || !t.off(body)));
        let traced = if let Some(t) = same {
            *tried |= t.off(body);
            Ok(t.clone())
        } else if let TracePast::Faces(faces, to) = past {
            crate::trace::traced_past_to(
                body, &chain, &a.size, a.section, tolerance, &faces, to, &rims, budget, stop,
            )
        } else if neighbours {
            let (t, off) = trace_tried(
                body,
                &chain,
                &a.size,
                a.section,
                tolerance,
                traced_before,
                &rims,
                budget,
                stop,
            );
            *tried |= off;
            t
        } else {
            trace_on_rims(
                body, &chain, &a.size, a.section, tolerance, &rims, budget, stop,
            )
        };
        // row PF2602: a lone edge traced from a quarter in (its middle's foot off its face)
        // keeps that trace only where each rail leaves onto a plane end face at its end (the
        // end face cuts the round there, as the pin's trace from the end sections does);
        // any other leave stays off its face, for the roll, the crease
        // trim and the traces past the face, as before
        // perf: on a lone edge at a corner that stays off, the quarter's run is traced, then
        // dropped
        let traced = match traced {
            Ok(t)
                if let Some((edge, face)) = t.lone_off()
                    && !lone_on_end_faces(body, &t, &bridges, neighbours, budget, stop)
                        .map_err(|cause| PlanError::trace(ask, cause))? =>
            {
                Err(TraceError::StartsOutside { edge, face })
            }
            t => t,
        };
        // row PF830: a trace stops at the first link whose foot starts off its face, so an open
        // chain walked from one end stops at that end's link where that is off; the other
        // end's link may be off a face of every link, which the plan past the face continues.
        // The walk is the first given edge's; the answer must not be. The pin judges each edge
        // on its own, so it reads both ends. Row PF987: where this walk's first link is off a
        // face not of every link, the other end's link is read at its first station only
        // ([`crate::trace::first_link_off`]), and where that is off a face of every link the
        // chain is walked from that end and is off that face
        let traced = match traced {
            Err(TraceError::StartsOutside { face, .. })
                if same.is_none()
                    && !chain.is_closed()
                    && chain.links().len() > 1
                    && !crate::insert::along_every_link(body, &chain, face) =>
            {
                let back: Vec<EdgeId> = edges.iter().rev().copied().collect();
                let other =
                    Chain::new(body, &back).map_err(|cause| PlanError::trace(ask, cause))?;
                match crate::trace::first_link_off(
                    body, &other, &a.size, a.section, tolerance, neighbours, &rims, budget, stop,
                ) {
                    Ok(off) => {
                        retried = retried.or(off.retried);
                        match off.value {
                            Some((edge, f)) if crate::insert::along_every_link(body, &other, f) => {
                                chain = other;
                                Err(TraceError::StartsOutside { edge, face: f })
                            }
                            _ => traced,
                        }
                    }
                    Err(cause) => Err(cause),
                }
            }
            t => t,
        };
        // row PF997: an end link off its face from the start is traced past the chain's end
        // where the run before it leaves across its supports' side edges at that end
        let mut past_end = None;
        let traced = match traced {
            Err(TraceError::StartsOutside { edge, face })
                if past == TracePast::No
                    && !neighbours
                    && same.is_none()
                    && bend == Bend::Concave =>
            {
                match beyond_the_end(body, &chain, edge, a, tolerance, &rims, budget, stop)? {
                    Some((t, at)) => {
                        past_end = Some(at);
                        Ok(t)
                    }
                    None => Err(TraceError::StartsOutside { edge, face }),
                }
            }
            t => t,
        };
        // row PF1160: a concave round of one link off a plane face from the start, its other
        // support curved (a revolved end cap closing to a cusp against a plane end face, beside
        // a ring's round band), is traced with that face's plane continued: the pin's rail past
        // the face, which the end face then cuts. A round between two planes stays with the
        // analytic roll and the crease trim (`crate::overflow`, `crate::crease`)
        let plane = |f: FaceId| {
            body.face(f)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        };
        let off_plane = |face: FaceId| {
            bend == Bend::Concave
                && !neighbours
                && same.is_none()
                && !chain.is_closed()
                && plane(face)
                && match chain.links() {
                    [l] => body
                        .edge(l.edge())
                        .is_some_and(|x| x.fins().any(|fin| fin.face != face && !plane(fin.face))),
                    _ => false,
                }
        };
        let traced = match traced {
            Err(TraceError::StartsOutside { edge, face })
                if past == TracePast::Off
                    || (off_plane(face)
                        // row PF1953: not a chain the edge roll takes (its far edge sharp and
                        // convex, the ball on it): the pin decides that (`sharp`) before its
                        // trace, and the chain stays off its face for `crate::on_edge`
                        && !crate::on_edge::takes(
                            body,
                            edge,
                            face,
                            a,
                            tolerance.mm(),
                            budget,
                            stop,
                        )) =>
            {
                traced_past(
                    body,
                    &chain,
                    &a.size,
                    a.section,
                    tolerance,
                    &[along_the_chain(body, &chain, face)],
                    &rims,
                    budget,
                    stop,
                )
            }
            t => t,
        };
        let (traced, left) = match traced {
            Ok(mut t) => {
                let mut left = Vec::with_capacity(t.runs().len());
                let mut rolls = Vec::new();
                let mut ran_out = Vec::new();
                let mut ends_to: Vec<(usize, Leave, Run)> = Vec::new();
                for (k, run) in t.runs().iter().enumerate() {
                    let ev = ends(body, run.edge())?;
                    // an open end's rails stop at its section, no crossing read (the free
                    // edge has no face across)
                    let bridged = ev.map(|v| {
                        bridges.iter().any(|b| b.vertices.contains(&v)) || open_at(body, v)
                    });
                    let crate::leave::Leaves {
                        read: mut ls,
                        unsettled,
                        open,
                    } = crate::leave::leaves_read(body, run, neighbours, bridged, budget, stop)
                        .map_err(|cause| PlanError::trace(ask, cause))?;
                    let rolled = if !neighbours
                        && matches!(unsettled, Some(TraceError::NoCrossing { .. }))
                    {
                        onto_links(body, &t, k, bridged, open, budget, stop)?
                    } else {
                        None
                    };
                    // row PF2381: round a closed chain of one link, a rail that crosses a
                    // smooth seam part way round rolls on over it round the chain to the
                    // edge's vertex, as over a slight crease (row PF2075; the pin's rollover,
                    // `re_calc_fillet_geom_through`)
                    let rolled = match rolled {
                        None if !neighbours
                            && one_closed(&chain)
                            && matches!(unsettled, Some(TraceError::NoCrossing { .. })) =>
                        {
                            round_closed_leaves(body, run, bridged, budget, stop)?
                        }
                        r => r,
                    };
                    // row PF1002: a run whose open ends are the chain's, each rail rolling on
                    // over a smooth seam before it, settles there with those crossings
                    let to_ends = match (&rolled, &unsettled) {
                        (None, Some(TraceError::NoCrossing { .. })) if !neighbours => {
                            let at = (tolerance.mm(), a.size.scale().mm());
                            let b = &bend_of;
                            let r = &rims;
                            onto_ends(body, ask, &t, k, bridged, open, &ls, at, b, r, budget, stop)?
                                .owing(&mut retried)
                        }
                        // row PF2489: across seams too, where a run on a smooth neighbour
                        // crosses back onto its edge's own face part way to the chain's end
                        // (18823's slope link, on the round at its middle)
                        (None, None) => {
                            let at = (tolerance.mm(), a.size.scale().mm());
                            read_onto_ends(body, ask, &t, k, &ls, at, &bend_of, budget, stop)?
                        }
                        _ => Vec::new(),
                    };
                    // a march that ran out stalled toward an end the plan gave its roll-on to
                    // an End (`Rims::to_ends`) is refused where that roll-on does not build;
                    // row PF1602: one toward a join, where a rail rolls on past a smooth seam
                    // there onto the next link's face ([`onto_links`]), is settled by that
                    // roll-on's piece, marched from the crossing to the join on the face
                    // beyond ([`crate::trace::roll_on`]), which refuses by name where it does
                    // not reach it
                    for end in 0..2 {
                        let rolls_on = rolled
                            .as_ref()
                            .is_some_and(|on| on.iter().any(|l| l.end() == end && l.smooth()));
                        if let Some(stalled) = run.stall(end)
                            && !to_ends.iter().any(|(l, _)| l.end() == end)
                            && !rolls_on
                        {
                            return Err(PlanError::trace(ask, stalled));
                        }
                    }
                    let unsettled = if to_ends.is_empty() {
                        unsettled
                    } else {
                        for (l, _) in &to_ends {
                            if !ls.contains(l) {
                                ls.push(*l);
                            }
                        }
                        ends_to.extend(to_ends.into_iter().map(|(l, p)| (k, l, p)));
                        None
                    };
                    if let Some(on) = rolled {
                        ls = on;
                    } else if let Some(cause) = unsettled {
                        if !neighbours && matches!(cause, TraceError::NoCrossing { .. }) {
                            let more = joins_read(body, &t, k, bridged, open, &ls, budget, stop)?;
                            ls.extend(more);
                        }
                        overflows.push(Overflow::Unsettled {
                            chain: index,
                            run: k,
                            cause,
                            open: [0, 1]
                                .map(|x| ev.get(x).copied().filter(|_| open.get(x) == Some(&true))),
                        });
                        // an end one of whose rails has no crossing is not known to run past
                        // the corner's faces by the other's: it is left open whole
                        ls.retain(|l| {
                            open.get(l.end()) != Some(&true)
                                || ev
                                    .get(l.end())
                                    .is_some_and(|&v| face_holds(body, l.onto(), v))
                        });
                    }
                    // row BL23: a rail that leaves only past its end face's plane, the end
                    // face cutting it first, runs out there (row BL35's end) on the retry;
                    // row PF1160: one past a tangent seam's continuation at once, as no roll
                    // or crease reaches past a face that only touches its support
                    let mut pasts = Vec::with_capacity(ls.len());
                    for l in &ls {
                        let v = ev.get(l.end()).copied();
                        pasts.push(
                            match v.filter(|&v| !l.smooth() && !face_holds(body, l.onto(), v)) {
                                Some(v) => past_end_face(
                                    body,
                                    &rolled_over,
                                    run,
                                    l,
                                    v,
                                    tolerance.mm(),
                                    budget,
                                    stop,
                                )?
                                .owing(&mut retried),
                                None => None,
                            },
                        );
                    }
                    // `retain` visits each leave once, in order: `pasts` lines up with `ls`
                    let mut pasts = pasts.into_iter();
                    ls.retain(|l| {
                        let Some(past) = pasts.next().flatten() else {
                            return true;
                        };
                        if past == Past::Plane {
                            beyond.push((index, k, *l));
                        }
                        if !run_out && past == Past::Plane {
                            return true;
                        }
                        // the last parameter on the face: the bracket's end nearer the edge
                        let [lo, hi] = l.t();
                        let inside = if l.end() == 0 { hi } else { lo };
                        ran_out.push((k, l.rail(), l.end(), inside));
                        false
                    });
                    let size = a.size.scale().mm();
                    for l in ls.iter().filter(|l| l.smooth()) {
                        let cut = cut_at_seam(body, &ls, l, tolerance, budget, stop)?
                            || match ev.get(l.end()) {
                                Some(&v) => {
                                    capped_at_end(body, t.runs(), run, v, l, budget, stop)?
                                        || section_end(
                                            body,
                                            run,
                                            l,
                                            v,
                                            size,
                                            (&bend_of, earlier),
                                            &rims,
                                            budget,
                                            stop,
                                        )?
                                        .owing(&mut retried)
                                        || ends_past_bend(
                                            body, run, l, v, size, &bend_of, budget, stop,
                                        )?
                                        .owing(&mut retried)
                                }
                                None => false,
                            };
                        if !cut {
                            rolls.push((k, *l));
                        }
                    }
                    for slot in 0..ls.len() {
                        let Some(&l) = ls.get(slot) else {
                            continue;
                        };
                        let l = &l;
                        // row BL16-cove: a rail run past its end face onto the face beyond
                        // ends on that face, the end faces' cut crossing it too
                        // row PF1157: a rail rolled on part way along to the end (its
                        // piece traced there) ends with that piece, not here
                        let rolled_on = ends_to.iter().any(|(j, m, _)| *j == k && m == l);
                        // row PF2489: across seams, a smooth crossing onto the face the next
                        // link's run at that end lies on (a smooth neighbour of the link's
                        // own face, so the face does not hold the join) rolls on to that run
                        // ([`roll_on`]'s piece to the join), as onto a face that holds it
                        let onto_next = neighbours
                            && l.smooth()
                            && ev.get(l.end()).is_some_and(|&v| {
                                crate::trace::roll_on_next_on(body, t.runs(), k, l.onto(), v)
                                    .is_some()
                            });
                        let ends_there = match ev.get(l.end()).copied() {
                            Some(v) => {
                                rolled_on
                                    || onto_next
                                    || face_holds(body, l.onto(), v)
                                    || end_face_corner(body, run, l, v).is_some()
                                    || past_end.is_some_and(|p: PastEnd| p.takes(body, run, l, v))
                                    || past_end_faces(body, run, &ls, l, v, budget, stop)?
                                    || rolled_back(body, &rolled_over, run, l, v, budget, stop)?
                                    || joins_rolled_link(body, &t, k, &rolled_over, l, v)?
                                    || match beyond_end_section(body, run, l, v, budget, stop)? {
                                        // row PF1144: the End trims the rail where it meets
                                        // its side edge past the section, where no face past
                                        // the end takes it
                                        // (a meeting at the leave itself is no trim: the
                                        // leave stays an overflow, as on main)
                                        Some(met)
                                            if (met.point() - l.point()).length()
                                                > tolerance.mm() =>
                                        {
                                            if let Some(s) = ls.get_mut(slot) {
                                                *s = met;
                                            }
                                            true
                                        }
                                        Some(_) | None => false,
                                    }
                            }
                            None => false,
                        };
                        // row PF2075 (ruled 12-08, option (a)): a rail of a closed chain that
                        // leaves partway across a slight crease rolls over it: within the zone
                        // the crossing is a roll-on round the chain ([`roll_on`]); past it the
                        // ball's piece on the crease edge (PF2115) is not built, refused by name
                        if !ends_there && chain.is_closed() && l.slight && !l.smooth() {
                            let size = a.size.scale().mm();
                            let swing = crease_on_closed(body, run, l, size, budget, stop)
                                .map_err(|cause| PlanError::trace(ask, cause))?;
                            if !matches!(swing, TraceError::CreaseOnClosed { gap, zone, .. } if gap <= zone)
                            {
                                return Err(PlanError::trace(ask, swing));
                            }
                            rolls.push((k, *l));
                            continue;
                        }
                        // row PF2381: round a closed chain of one link, a smooth seam's
                        // crossing rolls on round the chain (taken above), no overflow
                        if !ends_there
                            && one_closed(&chain)
                            && !neighbours
                            && l.smooth()
                            && rolls.iter().any(|(j, m)| *j == k && m == l)
                        {
                            continue;
                        }
                        if !ends_there {
                            overflows.push(Overflow::Leaves {
                                chain: index,
                                run: k,
                                leave: *l,
                            });
                        }
                    }
                    left.push(ls);
                }
                for (k, rail, end, inside) in ran_out {
                    t.run_out(k, rail, end, inside);
                }
                let scale = a.size.scale().mm();
                // row PF1929: at each end of a run its crossings in the order the run meets
                // them toward that end, so a roll-on across both seams starts at the first
                // and its chain takes the other rail's crossing, which then has no roll-on of
                // its own
                rolls.sort_by(|(j, a), (m, b)| {
                    let toward = |l: &Leave| {
                        let [lo, hi] = l.t();
                        if l.end() == 1 { lo + hi } else { -(lo + hi) }
                    };
                    (j, a.end())
                        .cmp(&(m, b.end()))
                        .then(toward(a).total_cmp(&toward(b)))
                });
                let mut crossed: Vec<(usize, usize, usize)> = Vec::new();
                for (k, l) in rolls {
                    if crossed.contains(&(k, l.end(), l.rail())) {
                        continue;
                    }
                    let piece = t.runs().len() + seams.len();
                    let to_end = ends_to
                        .iter()
                        .find(|(j, m, _)| *j == k && *m == l)
                        .map(|(.., p)| p.clone());
                    // row PF2402: across a split of one surface to a free end, no roll-on
                    if let Some(p) = &to_end
                        && let Some(cross) = split_cross(body, &t, k, &l, p, budget, stop)
                            .map_err(|cause| PlanError::trace(ask, cause))?
                    {
                        if let Some(ls) = left.get_mut(k) {
                            for m in ls.iter_mut() {
                                if *m == l {
                                    *m = cross.1;
                                }
                            }
                        }
                        split_crosses.push(cross.0);
                        continue;
                    }
                    let made = roll_on(
                        body,
                        &t,
                        k,
                        &l,
                        piece,
                        scale,
                        tolerance.mm(),
                        neighbours,
                        (chain.is_closed() && l.slight && !l.smooth())
                            || (one_closed(&chain) && l.smooth() && !neighbours),
                        to_end,
                        tried,
                        &mut rolled,
                        &mut joined,
                        budget,
                        stop,
                    )
                    .map_err(|cause| PlanError::trace(ask, cause))?;
                    // the run's crossings its chain took past `l` (row PF1929): the other
                    // rail's at the same end
                    for s in made.iter().skip(1) {
                        if s.at.rail != l.rail() && s.at.end == l.end() {
                            crossed.push((k, l.end(), s.at.rail));
                        }
                    }
                    seams.extend(made);
                }
                // row PF2381: round a closed chain of one link the pieces from its run's two
                // ends meet past the edge's vertex, on the same faces there
                if one_closed(&chain)
                    && let Some(cause) = round_unmet(&t, &seams, &rolled)
                {
                    return Err(PlanError::trace(ask, cause));
                }
                (Some(t), left)
            }
            Err(TraceError::StartsOutside { edge, face }) => {
                overflows.push(Overflow::Off {
                    chain: index,
                    edge,
                    face,
                });
                (None, Vec::new())
            }
            Err(cause) => return Err(PlanError::trace(ask, cause)),
        };
        // a piece to a free end (row PF953) left its faces where the end's cut takes it
        let mut rolled_leaves = Vec::with_capacity(rolled.len());
        for (i, piece) in rolled.iter().enumerate() {
            let free = seams
                .iter()
                .any(|s| s.next.is_none() && s.traced == Some(i))
                && piece
                    .ends()
                    .iter()
                    .flatten()
                    .any(|e| matches!(e, TraceEnd::Boundary { .. }));
            if !free {
                rolled_leaves.push(Vec::new());
                continue;
            }
            // a rail can leave across a smooth seam there too (the cove's tangent front)
            let got = crate::leave::leaves_read(body, piece, true, [false; 2], budget, stop)
                .map_err(|cause| PlanError::trace(ask, cause))?;
            if let Some(cause) = got.unsettled {
                return Err(PlanError::trace(ask, cause));
            }
            rolled_leaves.push(got.read);
        }
        chains.push(Planned {
            chain,
            ask,
            bend,
            trace: traced,
            leaves: left,
            seams,
            joined,
            rolled,
            past_end,
            rolled_leaves,
            split_crosses,
        });
    }

    // The corners, each vertex once, in the order the chains reach them.
    let mut seen = BTreeSet::new();
    let mut corners = Vec::new();
    for planned in &chains {
        for link in planned.chain.links() {
            let [s, t] = ends(body, link.edge())?;
            let (entry, exit) = if link.is_forward() { (s, t) } else { (t, s) };
            for v in [entry, exit] {
                if !seen.insert(v) {
                    continue;
                }
                stop.check()?;
                let blended = at.get(&v).cloned().unwrap_or_default();
                if bridges.iter().any(|b| b.vertices.contains(&v)) {
                    let vertex = body.vertex(v).ok_or(PlanError::NoVertex { vertex: v })?;
                    let others = vertex
                        .edges()
                        .map(scx_brep::Edge::id)
                        .filter(|e| !blended.contains(e))
                        .collect();
                    corners.push(Corner {
                        vertex: v,
                        kind: CornerKind::Bridge,
                        blended,
                        others,
                        sides: None,
                        short_seams: Vec::new(),
                    });
                    continue;
                }
                let corner = corner_at(
                    body,
                    v,
                    blended,
                    &Ctx {
                        chains: &chains,
                        bend_of: &bend_of,
                        links: &links,
                        across: &across,
                        asks,
                        ask_of: &ask_of,
                        earlier,
                    },
                    &mut spans,
                    budget,
                    stop,
                )?
                .owing(&mut retried);
                corners.push(corner);
            }
        }
    }

    if *tried {
        for c in &chains {
            rolled_over.extend(rolled_onto_neighbours(body, c));
        }
    }
    Ok(Plan {
        chains,
        corners,
        overflows,
        beyond,
        neighbours: *tried,
        bridges,
        rolled_over,
        folded,
        analytic,
        retried,
    })
}

/// Row `PF2489`: each run of a plan across seams that lies wholly on a smooth neighbour of
/// its edge's face, rolled over whole off that face onto the neighbour across their seam.
fn rolled_onto_neighbours(body: &Brep, planned: &Planned) -> Vec<crate::tangent_roll::RolledOver> {
    let Some(trace) = planned.trace() else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for (i, run) in trace.runs().iter().enumerate() {
        if planned.seams().iter().any(|s| s.run == i || s.piece == i) {
            continue;
        }
        let Some(edge) = body.edge(run.edge()) else {
            continue;
        };
        let own: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let faces = run.faces();
        let (Some(&off), Some(&onto)) = (
            own.iter().find(|f| !faces.contains(f)),
            faces.iter().find(|f| !own.contains(f)),
        ) else {
            continue;
        };
        let seams: Vec<EdgeId> = body
            .edges()
            .filter(|x| {
                let fs: Vec<FaceId> = x.fins().map(|f| f.face).collect();
                fs.contains(&off) && fs.contains(&onto)
            })
            .map(scx_brep::Edge::id)
            .collect();
        if let [far] = seams[..] {
            out.push(crate::tangent_roll::RolledOver {
                edge: run.edge(),
                off,
                onto,
                far,
            });
        }
    }
    out
}

/// Row `PF102`: the asked arcs [`crate::tight::bridge_at`] bridges, each linked at both ends
/// to its flank, asked with it as a ball's circular round.
fn bridges_in(
    body: &Brep,
    order: &[EdgeId],
    ask_of: &BTreeMap<EdgeId, usize>,
    asks: &[BlendAsk],
    links: &BTreeMap<VertexId, [EdgeId; 2]>,
    stands: &BTreeMap<FaceId, Arc<Surface>>,
    tolerance: Length,
) -> Vec<crate::tight::Bridge> {
    let mut out = Vec::new();
    for &e in order {
        let Some(ask) = ask_of.get(&e).and_then(|&i| asks.get(i)) else {
            continue;
        };
        let (Size::Radius(big), Section::Circle) = (&ask.size, ask.section) else {
            continue;
        };
        let big = big.mm();
        // the cheap test first: an arc tighter than the ball
        let tight = body.edge(e).is_some_and(|x| {
            matches!(x.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. } if c.radius().mm() < big)
        });
        if !tight {
            continue;
        }
        let Some(b) = crate::tight::bridge_at(body, stands, e, big, tolerance.mm()) else {
            continue;
        };
        let linked = b.vertices.iter().zip(b.flanks).all(|(v, f)| {
            links
                .get(v)
                .is_some_and(|l| l.contains(&e) && l.contains(&f))
        });
        if linked {
            out.push(b);
        }
    }
    out
}

/// What a corner reads from the plan so far.
struct Ctx<'a> {
    chains: &'a [Planned],
    bend_of: &'a BTreeMap<EdgeId, Bend>,
    links: &'a BTreeMap<VertexId, [EdgeId; 2]>,
    /// The linked vertices joined across a sharp side edge ([`SideAt::JoinsAcross`]).
    across: &'a BTreeSet<VertexId>,
    asks: &'a [BlendAsk],
    ask_of: &'a BTreeMap<EdgeId, usize>,
    /// The faces an earlier pass of the same blend made ([`plan_after`]).
    earlier: &'a [FaceId],
}

fn corner_at(
    body: &Brep,
    v: VertexId,
    blended: Vec<EdgeId>,
    ctx: &Ctx<'_>,
    spans: &mut crate::join_gap::Spans<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Corner>, PlanError> {
    let others = others_at(body, v, &blended)?;
    let size = blended
        .first()
        .and_then(|e| ctx.ask_of.get(e))
        .and_then(|&i| ctx.asks.get(i))
        .map_or(0.0, |a| a.size.scale().mm());
    let bend = |e: &EdgeId| ctx.bend_of.get(e).copied();
    let join = |spans: &mut crate::join_gap::Spans<'_>,
                budget: &mut Budget|
     -> Result<CornerKind, PlanError> {
        if ctx.across.contains(&v) {
            return Ok(CornerKind::Join(JoinKind::Plain));
        }
        // the rounds at `v`, where every blended edge has its ask
        let asked: Vec<(EdgeId, &BlendAsk)> = blended
            .iter()
            .map(|e| {
                ctx.ask_of
                    .get(e)
                    .and_then(|&i| ctx.asks.get(i))
                    .map(|a| (*e, a))
            })
            .collect::<Option<_>>()
            .unwrap_or_default();
        let mut reach: Option<Option<f64>> = None;
        for &o in &others {
            // the side edges between the two rounds' other faces, read along their whole
            // length as `joins_across` reads them: the shared section ends on a cliff
            // wherever one stands
            let r = if crease_seen(body, v, o, size, &asked, budget, stop)? {
                None
            } else if let Some(r) = reach {
                r
            } else {
                let r = rounds_reach(body, v, &asked, spans, budget, stop)?;
                reach = Some(r);
                r
            };
            let r = shared(body, v, o, r, budget, stop)?;
            let at = match r {
                Some(_) => crate::chain::along(body, o).unwrap_or_default(),
                None => Vec::new(),
            };
            let across = r.map(|(r, ways)| (at.as_slice(), r, ways));
            if side_character(body, o, size, across, budget, stop)? != Character::Smooth {
                return Ok(CornerKind::Join(JoinKind::Cliff));
            }
        }
        Ok(CornerKind::Join(JoinKind::Plain))
    };
    let mut retried = None;
    let kind = match blended.as_slice() {
        _ if vanishes_at(v, &blended, ctx) => CornerKind::End(EndKind::Vanishes),
        [e] if is_closed(body, *e)? => join(spans, budget)?,
        [e] => end_at(body, v, *e, &others, size, ctx, budget, stop)?.owing(&mut retried),
        [a, b] => {
            let linked = ctx.links.get(&v).is_some();
            if linked {
                join(spans, budget)?
            } else if bend(a) != bend(b) {
                CornerKind::Mixed
            } else if rolls_on(body, *a, *b, v, Some(Length::from_mm(size)))
                .map_err(|cause| PlanError::Read { edge: *a, cause })?
                && side_at(
                    body,
                    v,
                    crate::join_gap::asked([*a, *b], ctx.asks, ctx.ask_of),
                    &others,
                    size,
                    spans,
                    budget,
                    stop,
                )? != SideAt::Turns
            {
                CornerKind::Join(JoinKind::Unequal)
            } else {
                CornerKind::Turn
            }
        }
        _ => {
            let first = blended.first().and_then(bend);
            let shared = blended.iter().all(|e| bend(e) == first);
            CornerKind::Meet {
                bend: if shared { first } else { None },
            }
        }
    };
    // a closed round's seam inside its band goes with it (row PF1, the pin's
    // `seams_short_of_rails`): a closed edge's, or a closed chain's whose links meet there
    // (a rim split into two edges, row PF1599)
    let whole = match (kind, blended.as_slice()) {
        (CornerKind::Join(_), [e]) if is_closed(body, *e)? => Some(*e),
        (CornerKind::Join(_), [a, b]) if one_closed_chain(ctx, *a, *b) => Some(*a),
        _ => None,
    };
    let short_seams = match whole.map(|e| (e, bend(&e), ctx.ask_of.get(&e))) {
        Some((e, Some(b), Some(&i))) => match ctx.asks.get(i).map(|a| &a.size) {
            Some(Size::Radius(r)) => crate::short_seam::short_seams(body, v, e, &others, b, r.mm()),
            _ => Vec::new(),
        },
        _ => Vec::new(),
    };
    let others: Vec<EdgeId> = others
        .into_iter()
        .filter(|o| !short_seams.iter().any(|s| s.seam == *o))
        .collect();
    let sides = match (kind, blended.as_slice()) {
        (CornerKind::End(EndKind::OnEndFace), [e]) => match bend(e) {
            Some(mine) => same_sides(body, v, *e, &others, mine, size, budget, stop)?
                .owing(&mut retried)
                .map(|s| s.sides),
            None => None,
        },
        _ => None,
    };
    Ok(Retried {
        value: Corner {
            vertex: v,
            kind,
            blended,
            others,
            sides,
            short_seams,
        },
        retried,
    })
}

/// What the pin reads of an End's side edges at its vertex (`make_nx1_corner_topology`):
/// each support with whether its side edge bends as the round's edge does, and whether the
/// end is the pin's global merge (`do_global_merge`: no Nx1 end, the round cut by the faces
/// round the vertex).
pub(crate) struct EndSides {
    pub(crate) sides: [(FaceId, bool); 2],
    /// `!mixed && corner_total > 3` (row `PF953`). The pin's walk past a tangent or G1 side
    /// edge, which lowers `corner_total`, runs only where the other side is not the same and
    /// sets only the walked side's, so it never turns a mixed corner into a merge; and a
    /// round closing onto its vertex (`closes_onto_vertex`) is an End that vanishes there,
    /// read before this one ([`EndKind::Vanishes`]).
    pub(crate) merges: bool,
}

/// At the end `v` of the round of `e` (of bend `mine`) between two end faces (row `BL14h`'s
/// corner, [`crate::corner::two_end_faces`]): each support, with whether its side edge at `v`
/// bends as `e` does, a side edge whose faces meet tangentially there counting as if it did
/// (the pin's same sides in `make_nx1_corner_topology`, WR-600). With both the same the pin
/// cuts the round by both end faces (row `PF982`); with one cliff it closes the round on the
/// cliff's end face (row `PF923`). The corner has four edges, so with both the same it is
/// the pin's global merge ([`EndSides::merges`]), unless a tangent side edge is between two
/// surfaces: the pin may read that one as a tangent seam (`is_tangent_seam_at_vertex`), whose
/// side is then not the same, and its normal curvatures across it are not compared here.
/// `None` at any other end, or where a side edge is not read.
#[allow(clippy::too_many_arguments)]
fn same_sides(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    mine: Bend,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<EndSides>>, PlanError> {
    let none = Ok(Retried::clean(None));
    let Some(edge) = body.edge(e) else {
        return none;
    };
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let Ok(supports) = <[FaceId; 2]>::try_from(faces) else {
        return none;
    };
    if crate::corner::two_end_faces(body, others, supports).is_none() {
        return none;
    }
    let mut sides = supports.map(|f| (f, false));
    let mut seam = false;
    let mut retried = None;
    for (face, same) in &mut sides {
        // the support's one side edge at `v` (`two_end_faces` holds it to one)
        let Some(&side) = others.iter().find(|&&o| {
            body.edge(o)
                .is_some_and(|x| x.fins().any(|fin| fin.face == *face))
        }) else {
            return Ok(Retried {
                value: None,
                retried,
            });
        };
        let tangent = match crate::corner::tangent_at(body, side, v, budget, stop) {
            Ok(t) => t.owing(&mut retried),
            Err(TraceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
            Err(_) => return Err(PlanError::Stopped),
        };
        *same = if tangent {
            seam |= !one_surface(body, side);
            true
        } else {
            match character(body, side, size, budget, stop) {
                Ok(c) => c == Character::Sharp(mine),
                Err(x @ (PlanError::Exhausted(_) | PlanError::Stopped)) => return Err(x),
                Err(_) => {
                    return Ok(Retried {
                        value: None,
                        retried,
                    });
                }
            }
        };
    }
    let merges = sides.iter().all(|&(_, same)| same) && !seam && others.len() + 1 > 3;
    Ok(Retried {
        value: Some(EndSides { sides, merges }),
        retried,
    })
}

/// Whether edge `x`'s two faces lie on one surface: a split of it.
fn one_surface(body: &Brep, x: EdgeId) -> bool {
    let Some(edge) = body.edge(x) else {
        return false;
    };
    let surfaces: Vec<&Surface> = edge
        .fins()
        .filter_map(|f| body.face(f.face).map(scx_brep::Face::surface))
        .collect();
    matches!(surfaces.as_slice(), [a, b] if a == b)
}

/// Whether an edge at vertex `v` is a sheet's free edge: one fin, on one face, and a curve
/// (a pole's collapsed edge bounds no side of its face).
pub(crate) fn open_at(body: &Brep, v: VertexId) -> bool {
    body.vertex(v).is_some_and(|x| {
        x.edges()
            .any(|e| e.fins().nth(1).is_none() && matches!(e.shape(), EdgeShape::Curve { .. }))
    })
}

/// The edges at `v` besides the `blended` ones, each once. A collapsed edge (a pole of a
/// sphere the rim runs through, which a record's body gains on import) is a point: it stands
/// between no side faces, so it is not one of them (PF1369; the pin's body has no such edge).
fn others_at(body: &Brep, v: VertexId, blended: &[EdgeId]) -> Result<Vec<EdgeId>, PlanError> {
    let vertex = body.vertex(v).ok_or(PlanError::NoVertex { vertex: v })?;
    let mut others = Vec::new();
    for e in vertex.edges() {
        let id = e.id();
        if matches!(e.shape(), EdgeShape::Collapsed) {
            continue;
        }
        if !blended.contains(&id) && !others.contains(&id) {
            others.push(id);
        }
    }
    Ok(others)
}

/// How two blends whose edges run on into each other at a vertex meet across the edges
/// standing between their side faces there ([`side_at`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SideAt {
    /// One sharp side edge they turn at (mitred on their crossing).
    Turns,
    /// No sharp side edge between them: one smooth edge, or two or more others (the shared
    /// section ends on a cliff, [`JoinKind::Cliff`], which the pin builds by its overflow).
    Smooth,
    /// One sharp side edge whose faces meet within the join angle at the vertex, so the two
    /// blends share one section all the same ([`crate::join_gap::joins_across`], row `PF1613`),
    /// and how.
    JoinsAcross(crate::join_gap::Across),
}

/// Whether two rounds whose edges run on into each other turn there all the same (the pin's
/// `blend_corner::classify`, `side_edges_tangent`): the one other edge at the vertex (in
/// `others`) is sharp. It stands between the rounds' side faces, and their balls where the
/// rails cross it stand a radius off each, so they are one only where those faces are tangent
/// along it, within the join angle at the vertex ([`crate::join_gap`]: #16627's first-order
/// bound, or the tangency tolerance where the shared section lies over the other blend,
/// #13911). The rounds are mitred on their crossing, even where the side faces are tangent at
/// the vertex itself (a ruled loft's side edge at its circular rim).
///
/// With two or more other edges a face stands between the side faces, or none is shared: the
/// shared section ends on a cliff ([`JoinKind::Cliff`]), which the pin builds by its overflow.
///
/// `pair` is the two blended edges with their asks (`None` where one has none: they turn).
///
/// # Errors
///
/// [`PlanError::Read`] where the side edge does not read where the join rule reads it (the
/// 12-06 `PF1613` ruling: the pin's `side_edges_tangent` answers false there, `or_false`,
/// `binormal_ignoring_status`, a failing default; scx refuses by name), a spent budget or a
/// stop.
fn side_at(
    body: &Brep,
    v: VertexId,
    pair: Option<[(EdgeId, &BlendAsk); 2]>,
    others: &[EdgeId],
    size: f64,
    spans: &mut crate::join_gap::Spans<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SideAt, PlanError> {
    let &[o] = others else {
        return Ok(SideAt::Smooth);
    };
    // the side edge read along its whole length, as `joins_across` and the Cliff test read
    // it, with the rounds' reach at `v` (a pair without both asks reads it as before): at `v`
    // alone a side edge whose walls touch only there (a loft's quarter point) reads smooth
    let asked = pair.map_or_else(Vec::new, |p| p.to_vec());
    let reach = if crease_seen(body, v, o, size, &asked, budget, stop)? {
        None
    } else {
        rounds_reach(body, v, &asked, spans, budget, stop)?
    };
    let reach = shared(body, v, o, reach, budget, stop)?;
    let at = match reach {
        Some(_) => crate::chain::along(body, o).unwrap_or_default(),
        None => Vec::new(),
    };
    let across = reach.map(|(r, ways)| (at.as_slice(), r, ways));
    if side_character(body, o, size, across, budget, stop)? == Character::Smooth {
        return Ok(SideAt::Smooth);
    }
    let Some(pair) = pair else {
        return Ok(SideAt::Turns);
    };
    match crate::join_gap::joins_across(body, v, pair, o, spans, budget, stop) {
        Ok(Some(by)) => Ok(SideAt::JoinsAcross(by)),
        Ok(None) => Ok(SideAt::Turns),
        Err(TraceError::Exhausted(x)) => Err(PlanError::Exhausted(x)),
        Err(TraceError::Stopped) => Err(PlanError::Stopped),
        Err(cause) => Err(PlanError::Read { edge: o, cause }),
    }
}

/// Whether every run of the `blended` edges at `v` vanishes there, both rails
/// ([`TraceEnd::Vanishes`]).
fn vanishes_at(v: VertexId, blended: &[EdgeId], ctx: &Ctx<'_>) -> bool {
    let runs: Vec<&Run> = ctx
        .chains
        .iter()
        .filter_map(|p| p.trace.as_ref())
        .flat_map(Trace::runs)
        .filter(|r| blended.contains(&r.edge()))
        .collect();
    let at_v = |r: &Run| {
        r.ends().iter().all(|rail| {
            rail.iter()
                .any(|x| matches!(x, TraceEnd::Vanishes { vertex } if *vertex == v))
        })
    };
    !runs.is_empty() && runs.len() == blended.len() && runs.into_iter().all(at_v)
}

/// The end of the chain holding `e` at its open end `v`.
#[allow(clippy::too_many_arguments)]
fn end_at(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    size: f64,
    ctx: &Ctx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<CornerKind>, PlanError> {
    // A sheet's free edge at the vertex leaves the round open there (the pin's open corner,
    // #24959): no face across it ends the round, and none of the other ends' tests reads it
    if open_at(body, v) {
        return Ok(Retried::clean(CornerKind::End(EndKind::Open)));
    }
    // A tangent continuation into an unasked sharp edge of the same bend comes first: it
    // is a fact of the body, where a rail running out is a fact of the trace (the spine
    // past the open end), and the round meeting a tangent edge is what the end is. Only an
    // edge along a face of `e` is one (the pin's `continuing_edges`, `along_its_face`): where
    // it runs on between two other faces both supports end at `v`, and the round ends on the
    // faces there as at any other vertex (row `PF982`).
    let mut retried = None;
    if let Some(o) = at_smooth(
        body,
        v,
        e,
        others,
        size,
        (ctx.bend_of, ctx.earlier),
        budget,
        stop,
    )?
    .owing(&mut retried)
    {
        return Ok(Retried {
            value: CornerKind::End(EndKind::AtSmooth { edge: o }),
            retried,
        });
    }
    // A blend run on past this end into the part refuses before anything is built: only
    // where it runs on past the vertex at all ([`runs_on_past`]), the cap at a smooth vertex
    // having ended it otherwise.
    if runs_on_past(body, v, e, others, size, ctx.bend_of, budget, stop)?.owing(&mut retried)
        && let Some((vertex, fits)) = into_the_part(body, v, e, size, ctx, budget, stop)?
    {
        return Err(PlanError::IntoThePart {
            edge: e,
            vertex,
            fits,
        });
    }
    // A rail that runs out at this end of its run.
    let [s, _] = ends(body, e)?;
    let side = usize::from(s != v);
    // a link past the chain's end (row PF997) runs on to the march's limit: its End is the
    // end face's
    let runs_out = ctx
        .chains
        .iter()
        .filter(|p| p.past_end.is_none_or(|at| at.link != e))
        .filter_map(|p| p.trace.as_ref())
        .flat_map(Trace::runs)
        .find(|r| r.edge() == e)
        .is_some_and(|r| {
            r.ends()
                .iter()
                .any(|rail| matches!(rail.get(side), Some(TraceEnd::RunsOut { .. })))
        });
    if runs_out {
        return Ok(Retried {
            value: CornerKind::End(EndKind::RunsOut),
            retried,
        });
    }
    Ok(Retried {
        value: CornerKind::End(EndKind::OnEndFace),
        retried,
    })
}

/// How many of the edges' tolerances, on the ball, a blend run on into the part keeps
/// short of its bound ([`into_the_part`]), as the pin's fit margin (#24528).
pub(crate) const FIT_MARGIN: f64 = 1000.0;

/// The pin's run on into the part (#24528), at the end `v` of convex asked edge `e`, a
/// line between planes: a face `F` of `e` whose side runs on smoothly from `e` at `v`
/// ([`runout::side_chain`]) to a corner `P`, not on `e`'s other face `G`, where `F`'s next
/// edge is concave and leaves `P` deeper into `F`. The blend's contact line on `F` is `e`'s
/// line moved its setback `s` into `F`; past `v` it runs on along `F` until it meets the
/// side. Where the side is proved no deeper than `P` from `e`'s line
/// ([`runout::no_deeper`], within the tolerance) and `s` reaches `P`'s depth `h`, the line
/// misses the side and runs past `P` into the part behind the concave edge: no such blend.
/// The largest that fits is the ask's size scaled to `h`; a setback short of `h` by less
/// than [`FIT_MARGIN`] tolerances on the ball (`s` times its offset over its setback) is
/// that open bound's, and names `h` less the margin. Returns `P` and that size, in mm.
#[allow(clippy::too_many_arguments)]
fn into_the_part(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    size: f64,
    ctx: &Ctx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(VertexId, f64)>, PlanError> {
    let read_err = |cause: TraceError| match cause {
        TraceError::Exhausted(x) => PlanError::Exhausted(x),
        TraceError::Stopped => PlanError::Stopped,
        cause => PlanError::Read { edge: e, cause },
    };
    let ask = ctx.ask_of.get(&e).and_then(|&i| ctx.asks.get(i));
    let (Some(ask), Some(Bend::Convex)) = (ask, ctx.bend_of.get(&e).copied()) else {
        return Ok(None);
    };
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve {
        curve: Curve::Line(_),
        ..
    } = edge.shape()
    else {
        return Ok(None);
    };
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let plane = |f: FaceId| {
        body.face(f)
            .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
    };
    let &[f0, f1] = faces.as_slice() else {
        return Ok(None);
    };
    if f0 == f1 || !plane(f0) || !plane(f1) {
        return Ok(None);
    }
    let zone = body.resolution().zone().mm();
    let tolerance = |x: EdgeId| {
        body.edge(x)
            .map_or(zone, |x| crate::chain::accuracy(body, x))
    };
    for (f, g) in [(f0, f1), (f1, f0)] {
        let Some(side) = crate::runout::side_chain(body, v, e, f).map_err(read_err)? else {
            continue;
        };
        let Some(corner) = body.vertex(side.corner) else {
            continue;
        };
        let on_g = corner.edges().any(|x| x.fins().any(|fin| fin.face == g));
        if on_g
            || character(body, side.next, size, budget, stop)? != Character::Sharp(Bend::Concave)
        {
            continue;
        }
        let (_, [t0, t1]) = curve_of(body, e).map_err(read_err)?;
        let at_v = if edge.start().id() == v { t0 } else { t1 };
        let reading = read(body, e, at_v, budget, stop).map_err(read_err)?;
        // whether `f` is the reading's first face
        let first = match reading.faces {
            [a, _] if a == f => true,
            [_, b] if b == f => false,
            _ => continue,
        };
        let [ia, ib] = reading.into;
        let (o, m) = (reading.p, if first { ia } else { ib });
        let wedge = fmath::acos(ia.dot(ib).clamp(-1.0, 1.0));
        let Ok(at) = ask.size.at_wedge(e, reading.faces, wedge, ask.section) else {
            continue;
        };
        let ([sa, sb], [ba, bb]) = (at.setbacks, at.offsets);
        let (s, ball) = if first { (sa, ba) } else { (sb, bb) };
        let depth = (corner.point() - o).dot(m);
        let tol = side
            .edges
            .iter()
            .copied()
            .map(tolerance)
            .fold(tolerance(e), f64::max);
        let margin = FIT_MARGIN * tol * s / ball;
        if !(depth > margin && s > depth - margin) {
            continue;
        }
        let deeper =
            crate::runout::leaving(body, side.next, side.corner).is_some_and(|d| d.dot(m) > 0.0);
        if !deeper
            || !crate::runout::no_deeper(body, &side.edges, o, m, depth + tol, budget)
                .map_err(read_err)?
        {
            continue;
        }
        let bound = if s >= depth { depth } else { depth - margin };
        return Ok(Some((side.corner, ask.size.scale().mm() * bound / s)));
    }
    Ok(None)
}

/// Whether edge `e` is a convex sharp edge ([`character`]); a smooth one is not.
pub(crate) fn convex(
    body: &Brep,
    e: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    Ok(character(body, e, size, budget, stop)? == Character::Sharp(Bend::Convex))
}

/// The edge's convexity, or smooth.
pub(crate) fn character(
    body: &Brep,
    e: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Character, PlanError> {
    character_by(body, e, size, None, budget, stop)
}

/// [`character`] of a side edge beside a round of `size`, read by
/// [`crate::chain::sides_across`]: smooth also where `across` names the edge's parameters the
/// round meets it at, the round's reach there and how many ways the bound is split
/// ([`crate::chain::share`]), and its faces fold there by less than the round resolves (row
/// `PF2725`, 12-10 ruling).
fn side_character(
    body: &Brep,
    e: EdgeId,
    size: f64,
    across: Option<(&[f64], f64, f64)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Character, PlanError> {
    character_by(body, e, size, across, budget, stop)
}

/// Whether side edge `o`'s crease at `v` is seen by the rounds `asked` there before their
/// offsets are read: none is asked, or the crease is resolved at `v` even at the size's scale
/// `size`, which is at most their reach ([`crate::join_gap::reach_at`]: twice a radius or a
/// chamfer's offsets, an equal chamfer's distance and offset), so it is resolved at their
/// reach too. One reading at `v`; the offsets, and an equal chamfer's wedge span, are read
/// only for a crease that may be unseen ([`rounds_reach`]).
#[allow(clippy::too_many_arguments)]
fn crease_seen(
    body: &Brep,
    v: VertexId,
    o: EdgeId,
    size: f64,
    asked: &[(EdgeId, &BlendAsk)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    if asked.is_empty() {
        return Ok(true);
    }
    let Ok((t, _, _)) = crate::join_gap::end_at(body, o, v) else {
        return Ok(true);
    };
    let unseen = crate::chain::unseen_at(body, o, &[t], size, 1.0, budget, stop)
        .map_err(|cause| plan_read(o, cause))?;
    Ok(!unseen)
}

/// The rounds' reach at `v` and how many ways side edge `o`'s unseen bound is split there
/// between it and the other creases of its faces near ([`crate::chain::share`]); `None`
/// (read as before) where `reach` is, `v` does not read, or a near crease is not unseen.
fn shared(
    body: &Brep,
    v: VertexId,
    o: EdgeId,
    reach: Option<f64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, PlanError> {
    let (Some(r), Some(x)) = (reach, body.vertex(v)) else {
        return Ok(None);
    };
    let ways = crate::chain::share(body, o, x.point(), r, budget, stop)
        .map_err(|cause| plan_read(o, cause))?;
    Ok(ways.map(|w| (r, w)))
}

/// The reach at `v` of the rounds `asked` ([`crate::join_gap::reach_at`]).
fn rounds_reach(
    body: &Brep,
    v: VertexId,
    asked: &[(EdgeId, &BlendAsk)],
    spans: &mut crate::join_gap::Spans<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, PlanError> {
    match crate::join_gap::reach_at(body, v, asked, spans, budget, stop) {
        Ok(reach) => Ok(reach),
        Err(TraceError::Exhausted(x)) => Err(PlanError::Exhausted(x)),
        Err(TraceError::Stopped) => Err(PlanError::Stopped),
        // a blended edge that does not read at `v` gives no reach: the side edge is read as
        // before
        Err(_) => Ok(None),
    }
}

/// A reading's cause as a plan's: a spent budget and a stop as themselves, any other as
/// `edge`'s read.
fn plan_read(edge: EdgeId, cause: TraceError) -> PlanError {
    match cause {
        TraceError::Exhausted(x) => PlanError::Exhausted(x),
        TraceError::Stopped => PlanError::Stopped,
        cause => PlanError::Read { edge, cause },
    }
}

/// [`character`], the sides read as a side edge's ([`crate::chain::sides_across`]): as
/// [`crate::chain::sides`] where `across` is `None`.
fn character_by(
    body: &Brep,
    e: EdgeId,
    size: f64,
    across: Option<(&[f64], f64, f64)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Character, PlanError> {
    let edge = body.edge(e).ok_or(PlanError::Read {
        edge: e,
        cause: TraceError::NoEdge { edge: e },
    })?;
    let fins: Vec<_> = edge.fins().collect();
    if let [a, b] = fins.as_slice()
        && a.face == b.face
    {
        // a seam: one face on both sides
        return Ok(Character::Smooth);
    }
    let read = crate::chain::sides_across(body, e, size, across, budget, stop);
    let side = match read {
        Ok(s) => s,
        Err(TraceError::Smooth { .. }) => return Ok(Character::Smooth),
        Err(TraceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(TraceError::Stopped) => return Err(PlanError::Stopped),
        Err(cause) => return Err(PlanError::Read { edge: e, cause }),
    };
    let mut inside = [false; 2];
    for ((slot, fin), s) in inside.iter_mut().zip(&fins).zip(side) {
        let face = body.face(fin.face).ok_or(PlanError::Read {
            edge: e,
            cause: TraceError::NotTwoFaces { edge: e },
        })?;
        let solid_front = face.shell(FaceSide::Front).region().is_solid();
        *slot = (s == Side::Front) == solid_front;
    }
    match inside {
        [true, true] => Ok(Character::Sharp(Bend::Convex)),
        [false, false] => Ok(Character::Sharp(Bend::Concave)),
        _ => Err(PlanError::NoBend { edge: e }),
    }
}

fn ends(body: &Brep, e: EdgeId) -> Result<[VertexId; 2], PlanError> {
    let edge = body.edge(e).ok_or(PlanError::Read {
        edge: e,
        cause: TraceError::NoEdge { edge: e },
    })?;
    Ok([edge.start().id(), edge.end().id()])
}

/// The edge of `others` at `v` that `e` runs on into there as an [`EndKind::AtSmooth`] end
/// ([`end_at`]'s rule): not asked, along a face of `e` (row `PF982`), tangent, sharp in `e`'s
/// bend, and not running out of the part ([`run_on_leaves`]).
#[allow(clippy::too_many_arguments)]
fn at_smooth(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    size: f64,
    (bend_of, earlier): (&BTreeMap<EdgeId, Bend>, &[FaceId]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<EdgeId>>, PlanError> {
    let Some(&mine) = bend_of.get(&e) else {
        return Ok(Retried::clean(None));
    };
    let mut retried = None;
    for &o in others {
        // an edge of a round an earlier pass of this blend made (the rounds that overflow go
        // first, row PF2368) is the other round of one blend: the two meet as the corner of
        // both, never with an End and its cap between them (the pin's `continuing_edges`,
        // `earlier_pass_faces`, the fork's 9822462)
        if !earlier.is_empty()
            && body
                .edge(o)
                .is_some_and(|x| x.fins().any(|f| earlier.contains(&f.face)))
        {
            continue;
        }
        if shares_face(body, e, o)
            && bend_runs_on(body, v, e, o, mine, size, budget, stop)?.owing(&mut retried)
            && !run_on_leaves(body, v, e, o, budget, stop)?
        {
            return Ok(Retried {
                value: Some(o),
                retried,
            });
        }
    }
    Ok(Retried {
        value: None,
        retried,
    })
}

/// Whether the blend of `e` runs on past its end `v` (the pin's `blend_runs_out_past_vertex`,
/// asked where [`at_smooth`] found no edge): an edge of `others` continues `e` there along
/// one of its faces ([`shares_face`], [`bend_runs_on`]), every such edge being one the blend
/// run on runs out of the part past ([`run_on_leaves`]). Where none continues it, or one keeps
/// the part ([`at_smooth`]'s cap), nothing runs on into the part ([`into_the_part`]).
#[allow(clippy::too_many_arguments)]
fn runs_on_past(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    size: f64,
    bend_of: &BTreeMap<EdgeId, Bend>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let Some(&mine) = bend_of.get(&e) else {
        return Ok(Retried::clean(false));
    };
    let mut retried = None;
    for &o in others {
        if shares_face(body, e, o)
            && bend_runs_on(body, v, e, o, mine, size, budget, stop)?.owing(&mut retried)
        {
            return Ok(Retried {
                value: true,
                retried,
            });
        }
    }
    Ok(Retried {
        value: false,
        retried,
    })
}

/// Whether a face lies on both `e` and `o`.
fn shares_face(body: &Brep, e: EdgeId, o: EdgeId) -> bool {
    let (Some(e), Some(o)) = (body.edge(e), body.edge(o)) else {
        return false;
    };
    e.fins().any(|f| o.fins().any(|g| g.face == f.face))
}

/// Whether `a` and `b` are links of one closed chain, asked as one.
fn one_closed_chain(ctx: &Ctx<'_>, a: EdgeId, b: EdgeId) -> bool {
    ctx.ask_of.get(&a).is_some()
        && ctx.ask_of.get(&a) == ctx.ask_of.get(&b)
        && ctx.chains.iter().any(|p| {
            let links = p.chain().links();
            p.chain().is_closed()
                && links.iter().any(|l| l.edge() == a)
                && links.iter().any(|l| l.edge() == b)
        })
}

fn is_closed(body: &Brep, e: EdgeId) -> Result<bool, PlanError> {
    let [s, t] = ends(body, e)?;
    Ok(s == t)
}

fn other_end(body: &Brep, e: EdgeId, v: VertexId) -> Result<VertexId, PlanError> {
    let [s, t] = ends(body, e)?;
    Ok(if s == v { t } else { s })
}

/// Whether edge `o` continues `e` (of bend `mine`) at their vertex `v`: tangent there, open,
/// and of its convexity. An edge whose own faces meet tangentially at `v` (a flat side running
/// onto a round end, a shallow crease) has no convexity and continues nothing (the pin's
/// `continuing_edges`, its `check_tangential_edgeuse_at_vertex` test).
#[allow(clippy::too_many_arguments)]
fn bend_runs_on(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    o: EdgeId,
    mine: Bend,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    if is_closed(body, o)? || !continues_at(body, e, o, v) {
        return Ok(Retried::clean(false));
    }
    let tangent =
        crate::corner::tangent_at(body, o, v, budget, stop).map_err(|cause| match cause {
            TraceError::Exhausted(x) => PlanError::Exhausted(x),
            _ => PlanError::Stopped,
        })?;
    if tangent.value {
        return Ok(Retried::clean(false));
    }
    Ok(Retried {
        value: character(body, o, size, budget, stop)? == Character::Sharp(mine),
        retried: tangent.retried,
    })
}

/// Whether `o` runs on from `e` at their vertex `v`: it leaves `v` opposite to `e` within the
/// pin's fillet tangency, 10 degrees (`continuing_edges`, the fork's `EndAtSmoothVertex`
/// test: `leave_e . leave_o < -cos(tangency)`). Two edges leaving the same way meet in a
/// cusp, which nothing continues; a closed edge or one with no tangent there leaves no way.
pub(crate) fn continues_at(body: &Brep, e: EdgeId, o: EdgeId, v: VertexId) -> bool {
    let closed = |x: EdgeId| body.edge(x).is_none_or(|x| x.start().id() == x.end().id());
    if closed(e) || closed(o) {
        return false;
    }
    let sin = crate::corner::PIN_TANGENCY_SIN;
    let cos = (1.0 - sin * sin).sqrt();
    match (
        crate::runout::leaving(body, e, v),
        crate::runout::leaving(body, o, v),
    ) {
        (Some(a), Some(b)) => a.dot(b) < -cos,
        _ => false,
    }
}

/// Whether the blend of `run` ends at `seam`, a rail's crossing of a smooth seam, where the
/// other rail runs out (row `PF936`): at the open end `v` an edge that is not asked continues
/// the run's edge and turns into the face they share, so the blend runs out of the part
/// ([`run_on_leaves`]), and the seam is the vertex's other edge, both between a support and
/// the one face `seam` crosses onto ([`crate::runout::end_face`]'s corner). That face cuts
/// the blend from the crossing to where the other rail meets the continuing edge. The
/// crossing is certified ([`Leave::smooth`]); anywhere else the ball rolls on onto the face.
#[allow(clippy::too_many_arguments)]
fn ends_past_bend(
    body: &Brep,
    run: &Run,
    seam: &Leave,
    v: VertexId,
    size: f64,
    bend_of: &BTreeMap<EdgeId, Bend>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let e = run.edge();
    let other_runs_out = run.ends().iter().enumerate().any(|(j, rail)| {
        j != seam.rail() && matches!(rail.get(seam.end()), Some(TraceEnd::RunsOut { .. }))
    });
    if !other_runs_out
        || crate::runout::runs_out_onto(body, v, e, &run.faces()) != Some(seam.onto())
    {
        return Ok(Retried::clean(false));
    }
    let Some(&mine) = bend_of.get(&e) else {
        return Ok(Retried::clean(false));
    };
    let others = others_at(body, v, &[e])?;
    if others.iter().any(|o| bend_of.contains_key(o)) {
        return Ok(Retried::clean(false));
    }
    let mut retried = None;
    for o in others {
        if bend_runs_on(body, v, e, o, mine, size, budget, stop)?.owing(&mut retried)
            && run_on_leaves(body, v, e, o, budget, stop)?
        {
            return Ok(Retried {
                value: true,
                retried,
            });
        }
    }
    Ok(Retried {
        value: false,
        retried,
    })
}

/// Whether the round of `e`, run on past `v` along `o` (an edge not asked that continues `e`
/// tangentially there, of its convexity), runs out of the part (row `BL41`): `o` turns into
/// the face `A` the two share, away from `e` continued and toward the round's side (an
/// earlier round's end arc does). The part then falls away from the round run on, which
/// takes off (concave: fills) what is left of its corner and runs out of the part: the
/// rolling ball's run-on, built as an end on the faces past `v`. Otherwise (`o` straight past
/// a curved `e`, `o` along `e` continued, one face round `v`) the round would follow `o`, and
/// the cap at the smooth vertex holds.
///
/// The two curves are compared as heights `c1 x + c2 x^2 + c3 x^3` over the distance `x`
/// past `v` along `e`'s tangent, in `A`'s direction into itself square to `e` at `v`, from
/// their derivatives there, over the shorter of the two edges' chords from `v`, against the
/// resolution: first the bend (`o` leaving under `e` continued, deeper than the tolerance,
/// keeps the part across the run-on and the cap), then the second orders where they differ
/// more than both third orders, else `o`'s third order.
pub(crate) fn run_on_leaves(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    o: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let read_err = |edge: EdgeId| move |cause: TraceError| PlanError::Read { edge, cause };
    let faces = |x: EdgeId| -> Result<Vec<FaceId>, PlanError> {
        let edge = body.edge(x).ok_or(PlanError::Read {
            edge: x,
            cause: TraceError::NoEdge { edge: x },
        })?;
        Ok(edge.fins().map(|f| f.face).collect())
    };
    let (fe, fo) = (faces(e)?, faces(o)?);
    // one face round the vertex: the round run on would follow the edge
    if fe.iter().all(|f| fo.contains(f)) {
        return Ok(false);
    }
    let shared: Vec<FaceId> = fe.iter().copied().filter(|f| fo.contains(f)).collect();
    let [a] = shared.as_slice() else {
        return Ok(false);
    };
    let (ce, [e0, e1]) = curve_of(body, e).map_err(read_err(e))?;
    let (co, [o0, o1]) = curve_of(body, o).map_err(read_err(o))?;
    let [es, _] = ends(body, e)?;
    let [os, _] = ends(body, o)?;
    let (te, e_start) = if es == v { (e0, true) } else { (e1, false) };
    let (to, o_start) = if os == v { (o0, true) } else { (o1, false) };
    let reading = read(body, e, te, budget, stop).map_err(read_err(e))?;
    let Some(d) = reading
        .faces
        .iter()
        .zip(reading.into)
        .find_map(|(f, into)| (f == a).then_some(into))
    else {
        return Ok(false);
    };
    // past v along e's tangent (e continued), which o leaves v along
    let side = |start: bool| {
        if start {
            Approach::Above
        } else {
            Approach::Below
        }
    };
    let je = ce.jet::<3>(te, side(e_start));
    let along = if e_start { -je.d[0] } else { je.d[0] };
    let len = along.length();
    if len.is_nan() || len <= 0.0 {
        return Ok(false);
    }
    let along = along / len;
    // (c1, c2, c3): the height over the distance past v, differentiated by the distance
    let heights = |d1: Vec3, d2: Vec3, d3: Vec3| -> Option<[f64; 3]> {
        let (d1, d3) = if d1.dot(along) < 0.0 {
            (-d1, -d3)
        } else {
            (d1, d3)
        };
        let x1 = d1.dot(along);
        if x1.is_nan() || x1 <= 0.0 {
            return None;
        }
        let (x2, x3) = (d2.dot(along), d3.dot(along));
        let (h1, h2, h3) = (d1.dot(d), d2.dot(d), d3.dot(d));
        let turn = h2 * x1 - h1 * x2;
        Some([
            h1 / x1,
            turn / (2.0 * x1 * x1 * x1),
            ((h3 * x1 - h1 * x3) * x1 - 3.0 * x2 * turn) / (6.0 * (x1 * x1 * x1 * x1 * x1)),
        ])
    };
    let jo = co.jet::<3>(to, side(o_start));
    let (Some([e1c, e2c, e3c]), Some([o1c, o2c, o3c])) = (
        heights(je.d[0], je.d[1], je.d[2]),
        heights(jo.d[0], jo.d[1], jo.d[2]),
    ) else {
        return Ok(false);
    };
    // over the shorter of the two edges' chords from v
    let at = body
        .vertex(v)
        .ok_or(PlanError::Read {
            edge: e,
            cause: TraceError::NoEdge { edge: e },
        })?
        .point();
    let mut span = f64::INFINITY;
    for x in [e, o] {
        let far = other_end(body, x, v)?;
        if far != v
            && let Some(p) = body.vertex(far)
        {
            span = span.min((p.point() - at).length());
        }
    }
    if !(span > 0.0 && span.is_finite()) {
        return Ok(false);
    }
    let tol = body.resolution().approx().mm();
    // the bend: o leaving under e continued, deeper than the tolerance, keeps the part
    // across the round run on
    if depth_under(o1c - e1c, o2c - e2c, span) > tol {
        return Ok(false);
    }
    let second = (o2c - e2c) * span * span;
    if second.abs() > (o3c.abs() + e3c.abs()) * span * span * span {
        return Ok(second > tol);
    }
    let third = o3c * span * span * span;
    if third.abs() > tol {
        return Ok(third > tol);
    }
    // o flat to its third order at v: the edge of a Gⁿ round, which meets its support with
    // contact of order n + 1 (a G2 front round's end profile, row PF2002). The first higher
    // order at which it stands off e continued by more than the tolerance over the span says
    // where it turns, as the orders above do; none (o along e continued to every order read,
    // as one circle's two arcs), and the cap stays
    let series = |c: &Curve, t: f64, start: bool| {
        height_series(&c.jet::<HIGHEST_ORDER>(t, side(start)).d, along, d)
    };
    let (Some(co_k), Some(ce_k)) = (series(co, to, o_start), series(ce, te, e_start)) else {
        return Ok(false);
    };
    let mut reach = span * span * span;
    for (ok, ek) in co_k.iter().zip(ce_k).skip(4) {
        reach *= span;
        let term = (ok - ek) * reach;
        if term.abs() > tol {
            return Ok(term > tol);
        }
    }
    Ok(false)
}

/// The highest order [`run_on_leaves`] reads an edge's height to: a G4 round's edge, the
/// highest order of [`scx_surface::blend::SmoothOrder`], meets its support with contact of
/// order 5, so its height's first term that does not vanish is of order 6.
const HIGHEST_ORDER: usize = 6;

/// The Taylor coefficients `c[k]` of a curve's height `h = Σ c[k] x^k` over the distance `x`
/// past its point along the unit `along`, in the unit direction `d` (square to `along`),
/// from its derivatives `d1[k] = C^(k+1)(t)` there ([`run_on_leaves`]): the series of `x(s)`
/// and `h(s)` in the parameter step `s` (turned to run along `along`), `s(x)` by reversion
/// and `h(s(x))` composed, all truncated at order [`HIGHEST_ORDER`]. `None` where the curve
/// does not leave along `along` (`x'` not positive) or a coefficient is not finite.
fn height_series(
    d1: &[Vec3; HIGHEST_ORDER],
    along: Vec3,
    d: Vec3,
) -> Option<[f64; HIGHEST_ORDER + 1]> {
    const N: usize = HIGHEST_ORDER + 1;
    let mul = |a: &[f64; N], b: &[f64; N]| {
        let mut out = [0.0; N];
        for (i, ai) in a.iter().enumerate() {
            for (j, bj) in b.iter().enumerate().take(N - i) {
                if let Some(o) = out.get_mut(i + j) {
                    *o += ai * bj;
                }
            }
        }
        out
    };
    // x(s) and h(s): coefficient k is C^(k) . along / k! (and . d)
    let (mut xs, mut hs) = ([0.0; N], [0.0; N]);
    let mut fact = 1.0;
    for (k, dk) in d1.iter().enumerate() {
        fact *= (k + 1) as f64;
        if let (Some(x), Some(h)) = (xs.get_mut(k + 1), hs.get_mut(k + 1)) {
            *x = dk.dot(along) / fact;
            *h = dk.dot(d) / fact;
        }
    }
    // the parameter turned to run past the point along `along`: the odd orders change sign
    if xs.get(1).is_some_and(|&x| x < 0.0) {
        for (k, (x, h)) in xs.iter_mut().zip(hs.iter_mut()).enumerate() {
            if k % 2 == 1 {
                *x = -*x;
                *h = -*h;
            }
        }
    }
    let x1 = xs.get(1).copied().filter(|x| *x > 0.0)?;
    let unit = {
        let mut u = [0.0; N];
        if let Some(one) = u.get_mut(1) {
            *one = 1.0;
        }
        u
    };
    // s(x) = (x - Σ_{k>=2} xs[k] s^k) / x1, each pass right to one more order
    let mut sx = unit.map(|v| v / x1);
    for _ in 1..N {
        let mut next = unit;
        let mut pow = sx;
        for xk in xs.iter().skip(2) {
            pow = mul(&pow, &sx);
            for (n, p) in next.iter_mut().zip(pow) {
                *n -= xk * p;
            }
        }
        sx = next.map(|v| v / x1);
    }
    // h(s(x))
    let mut out = [0.0; N];
    let mut pow = [0.0; N];
    if let Some(one) = pow.first_mut() {
        *one = 1.0;
    }
    for hk in hs.iter().skip(1) {
        pow = mul(&pow, &sx);
        for (o, p) in out.iter_mut().zip(pow) {
            *o += hk * p;
        }
    }
    out.iter().all(|c| c.is_finite()).then_some(out)
}

/// How deep the bend at the vertex takes the continuing edge under the asked edge continued
/// ([`run_on_leaves`]): it stands `first x + second x^2` over it at `x` past the vertex, over
/// `0 < x <= span`. Zero where it leaves on the round's side or along the edge continued.
fn depth_under(first: f64, second: f64, span: f64) -> f64 {
    if first >= 0.0 {
        return 0.0;
    }
    if second > 0.0 {
        let x = (-first / (2.0 * second)).min(span);
        -first * x - second * x * x
    } else {
        -first * span
    }
}

/// Whether the blend ends at `seam`, a rail's crossing of a smooth seam (row `BL47`): the
/// other rail leaves at the same end of the run onto an end face (across a transversal
/// edge) whose surface passes through the crossing, within its bound and `tolerance`. The
/// end face then cuts the blend at the seam and the ball does not roll on past it (the
/// half cylinder ending square on a round's tangent line, `11991-*`); anywhere else the
/// ball rolls on onto the face across the seam ([`TraceError::RollOn`]). One inversion per
/// leave tested.
fn cut_at_seam(
    body: &Brep,
    leaves: &[Leave],
    seam: &Leave,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let reach = seam.bound() + tolerance.mm();
    for m in leaves
        .iter()
        .filter(|m| m.end() == seam.end() && m.rail() != seam.rail() && !m.smooth())
    {
        let Some(face) = body.face(m.onto()) else {
            continue;
        };
        budget.charge(1)?;
        match face
            .surface()
            .invert(seam.point(), None, None, budget, stop)
        {
            Ok(inv) if inv.foot().distance <= reach => return Ok(true),
            Err(scx_surface::SurfaceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
            Err(scx_surface::SurfaceError::Stopped) => return Err(PlanError::Stopped),
            // too far, or no foot: not shown to pass through the crossing
            Ok(_) | Err(_) => {}
        }
    }
    Ok(false)
}

/// Row `BL23`: whether rail leave `l` of `run` at its edge's end vertex `v` lies past the
/// vertex and past the plane of the one end face there, so the end face cuts the rail before
/// it leaves. The pin's full round whose rails meet along part of one of them (#19502): a
/// round ending on a plate's side runs on along its other support, which the plate's end
/// shares, and leaves it only at the plate's far edge. The end is the end face's shape of
/// [`crate::runout::end_face`]: `v` has two other edges, each between one support and one
/// face `F` that is no support, the same for both. `F` is a plane: the leave's point is past it
/// (on the side away from the edge's middle) by more than its bound and `tol`, and the edge's
/// middle is off it by more than `tol`, so the rail, on its face from the vertex to the leave,
/// crosses the plane first. Closed form; no solve. Else, row `PF1160`, where it lies past
/// the continuation of a tangent seam between its support and `F` ([`past_tangent_seam`]).
/// `None` where neither.
///
/// # Errors
///
/// [`PlanError::Exhausted`] or [`PlanError::Stopped`] where the seam's test runs out
/// ([`past_tangent_seam`]).
#[allow(clippy::too_many_arguments)]
fn past_end_face(
    body: &Brep,
    rolled: &[crate::tangent_roll::RolledOver],
    run: &Run,
    l: &Leave,
    v: VertexId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<Past>>, PlanError> {
    let Some(edge) = body.edge(run.edge()) else {
        return Ok(Retried::clean(None));
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(Retried::clean(None));
    };
    // past the vertex along the spine
    let [lo, hi] = l.t();
    let past = match l.end() {
        0 => hi < interval.min(),
        _ => lo > interval.max(),
    };
    if !past {
        return Ok(Retried::clean(None));
    }
    let Some(vertex) = body.vertex(v) else {
        return Ok(Retried::clean(None));
    };
    let others: Vec<EdgeId> = vertex
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&x| x != run.edge())
        .collect();
    let supports = run.faces();
    // a face the round rolled off stands for the support beyond (row PF1186)
    let support = |x| crate::tangent_roll::support_of(rolled, run.edge(), &supports, x);
    let off = |x: EdgeId| -> Option<(FaceId, FaceId)> {
        let fs: Vec<FaceId> = body.edge(x)?.fins().map(|f| f.face).collect();
        match fs.as_slice() {
            [p, q] => match [support(*p), support(*q)] {
                [Some(s), None] => Some((s, *q)),
                [None, Some(s)] => Some((s, *p)),
                _ => None,
            },
            _ => None,
        }
    };
    let [a, b] = others.as_slice() else {
        return Ok(Retried::clean(None));
    };
    let (Some((sa, f)), Some((sb, g))) = (off(*a), off(*b)) else {
        return Ok(Retried::clean(None));
    };
    if f != g || sa == sb {
        return Ok(Retried::clean(None));
    }
    let plane_first = match body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(plane)) => {
            let n = Vec3::from(plane.normal(Point2::ORIGIN));
            let at = vertex.point();
            let side = |p: Point3| n.dot(p - at);
            let mid = side(curve.point(interval.mid()));
            let out = side(l.point());
            mid.abs() > tol && out.abs() > l.bound() + tol && (mid > 0.0) != (out > 0.0)
        }
        _ => false,
    };
    if plane_first {
        return Ok(Retried::clean(Some(Past::Plane)));
    }
    let sides = [(sa, *a), (sb, *b)];
    let seam = past_tangent_seam(body, run, l, (v, interval.mid()), sides, tol, budget, stop)?;
    Ok(Retried {
        value: seam.value.then_some(Past::Seam),
        retried: seam.retried,
    })
}

/// How a leave lies past its end face ([`past_end_face`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Past {
    /// Past the end face's plane (row `BL23`).
    Plane,
    /// Past a tangent seam's continuation on its support ([`past_tangent_seam`], row `PF1160`).
    Seam,
}

/// Row `PF1160` (tangency-labs/solidcraft#17715, the pin's
/// `run_tangent_seam_on_in_its_surface`): whether leave `l` lies past the continuation of its
/// support's side edge at `v`, so its end face cuts the rail there first. That side edge `x`
/// (of `sides`, each a support and its edge on the end face) is a tangent seam: its faces
/// meet at `v` within the pin's tangency ([`crate::corner::tangent_at`]), so the end face's
/// surface touches the support along it and never crosses the rail (the plane test of
/// [`past_end_face`] does not hold). Its curve continues as itself (a line, a circle or an
/// ellipse), and that continuation from `v` to the leave's foot is certified on the support
/// within the approximation tolerance, as the pin's run-on lies on the surface itself. The
/// rail's point at the run's edge's middle (`mid`) and the leave's point lie on opposite sides of it on
/// the support, by more than `tol` and the leave's bound past `tol`. A concave round between
/// a revolved end cap and a ring's round band, the cap closing to a cusp against a flat side
/// running tangent into the band: the band's rail crosses the seam's circle continued at the
/// cusp and would run on over the band to its rim.
///
/// `false` only on a decided answer (row `PF1266`): a test that runs out of `budget` or is
/// stopped is that, not a "no".
///
/// # Errors
///
/// [`PlanError::Exhausted`] or [`PlanError::Stopped`] where a test runs out or is stopped.
#[allow(clippy::too_many_arguments)]
fn past_tangent_seam(
    body: &Brep,
    run: &Run,
    l: &Leave,
    (v, mid): (VertexId, f64),
    sides: [(FaceId, EdgeId); 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let j = l.rail();
    let (Some(&s), Some(support)) = (run.faces().get(j), run.blend().supports().get(j)) else {
        return Ok(Retried::clean(false));
    };
    let Some(&(_, x)) = sides.iter().find(|(t, _)| *t == s) else {
        return Ok(Retried::clean(false));
    };
    let tangent = match crate::corner::tangent_at(body, x, v, budget, stop) {
        Ok(t) => t,
        Err(TraceError::Exhausted(e)) => return Err(PlanError::Exhausted(e)),
        Err(_) => return Err(PlanError::Stopped),
    };
    if !tangent.value {
        return Ok(tangent);
    }
    let Some(edge) = body.edge(x) else {
        return Ok(Retried::clean(false));
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(Retried::clean(false));
    };
    let approx = body.resolution().approx();
    let Some((curve, interval)) = crate::runout::seam_continued(curve, *interval, approx.mm())
    else {
        return Ok(Retried::clean(false));
    };
    let (curve, interval) = (curve.as_ref(), &interval);
    let periodic = !matches!(curve, Curve::Line(_));
    let near = if edge.start().id() == v {
        interval.min()
    } else {
        interval.max()
    };
    let curve_out = |e: scx_curve::CurveError| match e {
        scx_curve::CurveError::Exhausted(x) => Some(PlanError::Exhausted(x)),
        scx_curve::CurveError::Stopped => Some(PlanError::Stopped),
        _ => None,
    };
    let found = match curve.invert_within(l.point(), None, budget, stop) {
        Ok(found) => found,
        Err(e) => return curve_out(e).map_or(Ok(Retried::clean(false)), Err),
    };
    let mut to = found.foot().at;
    if periodic {
        let tau = core::f64::consts::TAU;
        to += tau * ((near - to) / tau).round();
    }
    // the foot past the vertex end, off the edge itself
    if interval.contains_value(to, 0.0) {
        return Ok(Retried::clean(false));
    }
    let surface = support.surface();
    let Some(over) = scx_num::extent1d::Extent1d::new(near.min(to), near.max(to)) else {
        return Ok(Retried::clean(false));
    };
    let gap = scx_surface::curve_surface_gap(
        curve,
        &over,
        surface,
        // a straddle within `NEAR` of the tolerance is not on (PF1895)
        scx_surface::Aim::near(approx.mm()),
        budget,
        stop,
    );
    let on = match gap {
        Ok(g) => g.upper() <= approx.mm(),
        Err(scx_surface::GapError::Undecided {
            why: scx_surface::Short::Exhausted(x),
            ..
        }) => return Err(PlanError::Exhausted(x)),
        Err(scx_surface::GapError::Undecided {
            why: scx_surface::Short::Stopped,
            ..
        }) => return Err(PlanError::Stopped),
        Err(_) => false,
    };
    if !on {
        return Ok(Retried::clean(false));
    }
    // the side of the seam's curve on the support a point lies on: `None` where a foot is
    // decided missing
    let mut side = |p: Point3| -> Result<Option<f64>, PlanError> {
        // an undecided foot is none, any other failure the step's refusal (row `PF1555`)
        let Some(i) = crate::foot::on_surface(surface.invert(p, None, None, budget, stop))? else {
            return Ok(None);
        };
        let uv = i.into_foot().at;
        let Some(n) = surface.normal(uv, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let at = match curve.invert_within(p, None, budget, stop) {
            Ok(i) => i.foot().at,
            Err(e) => return curve_out(e).map_or(Ok(None), Err),
        };
        let Some(tau) = curve.tangent_dir(at, Approach::Above) else {
            return Ok(None);
        };
        let (n, tau) = (Vec3::from(n), Vec3::from(tau));
        Ok(Some((p - curve.point(at)).dot(n.cross(tau))))
    };
    let mid = side(surface.point(support.rail().point(mid)))?;
    let out = side(l.point())?;
    Ok(Retried::clean(matches!((mid, out), (Some(m), Some(o))
        if m.abs() > tol && o.abs() > l.bound() + tol && (m > 0.0) != (o > 0.0))))
}

/// The pin's second test of `leaves_past_an_end` (`beyond_end_section`,
/// `fillet_solver/p5/rails_fit.rs`) and the End's rail vertex after it (`calc_rail_int_edgeuse`,
/// `fillet_geom/p2.rs`): where leave `l` of `run`'s rail lies on or beyond the cross section
/// of the edge at its end vertex `v` (the edge point nearest the leave is that end: its foot
/// within the approximation tolerance of the end, or the end nearer the leave than the foot
/// by more than it, the pin's #16654 guard), the End trims the rail where it meets its face's
/// side edge at `v`, not where it leaves the face. That meeting, found on the rail past the
/// section, is the leave returned: across the side edge onto the face beyond it, which holds
/// `v`. `None` where the leave is not past the section, or the rail past it never comes
/// within the tolerance of the side edge (the pin's side-edge solve fails there too): the
/// leave stays an overflow and refuses.
///
/// Row `PF1144`: the box ∩ torus's single round at 0.1, whose rail on the x plane touches the
/// bottom edge past the end (the ball's centre path dips to z = r - 0.1 there) and runs on
/// above it to leave across the face's far side.
///
/// Sampled, owed [`scx_num::cert::Owed::RailEnd`] (the pin's `calc_rail_x_edge_with_ops`): the meeting is the
/// least of the rail's distances to the side edge at samples past the section, refined by
/// golden section, within the tolerance; a tangent meeting has no change of side to bisect,
/// and no proof that it is the only one is made.
/// Bisections of a stretch of the rail: to the spine's rounding from any start.
const BISECTIONS: u32 = 60;

/// Samples of the rail's distance from a side edge past an end's section, before the golden
/// section refines the least.
const TOUCH_SAMPLES: usize = 32;

/// The golden section's ratio, for the least distance to the side edge.
const PHI: f64 = 0.618_033_988_749_894_8;

fn beyond_end_section(
    body: &Brep,
    run: &Run,
    l: &Leave,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Leave>, PlanError> {
    let (Some(edge), Some(vertex)) = (body.edge(run.edge()), body.vertex(v)) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let tol = body.resolution().approx().mm();
    let end = vertex.point();
    // the edge's end whose cross section `p` lies on or beyond, if any
    let past_end = |p: Point3, budget: &mut Budget| -> Result<Option<f64>, PlanError> {
        // a failed inversion is the step's refusal, not no foot (row `PF1555`; the pin
        // refuses it too, `LeavePointDoesNotDropOnEdge`)
        let (scx_curve::Inversion::Inside(f) | scx_curve::Inversion::Outside(f)) =
            crate::foot::on_curve(curve.invert_within(p, Some(interval), budget, stop))?;
        let foot = f;
        let at = curve.point(foot.at);
        let reach = (at - p).length();
        let [e0, e1] = [interval.min(), interval.max()].map(|t| (curve.point(t) - p).length());
        let nearer = |away: f64| away < reach - tol;
        Ok(if nearer(e0) || nearer(e1) {
            Some(if e0 <= e1 {
                interval.min()
            } else {
                interval.max()
            })
        } else if (at - curve.point(interval.min())).length() <= tol {
            Some(interval.min())
        } else if (at - curve.point(interval.max())).length() <= tol {
            Some(interval.max())
        } else {
            None
        })
    };
    let at_v = |t: Option<f64>| t.is_some_and(|t| (curve.point(t) - end).length() <= tol);
    if !at_v(past_end(l.point(), budget)?) {
        return Ok(None);
    }
    // the side edge: the rail's face's other edge at `v`, and the face across it
    let Some(face) = run.faces().get(l.rail()).copied() else {
        return Ok(None);
    };
    let side = vertex.edges().find_map(|x| {
        if x.id() == run.edge() || !x.fins().any(|f| f.face == face) {
            return None;
        }
        let onto = x.fins().map(|f| f.face).find(|&f| f != face)?;
        let EdgeShape::Curve { curve, interval } = x.shape() else {
            return None;
        };
        Some((x.id(), curve.clone(), *interval, onto))
    });
    let Some((side, side_curve, side_interval, onto)) = side else {
        return Ok(None);
    };
    let Some(support) = run.blend().supports().get(l.rail()) else {
        return Ok(None);
    };
    let rail = |t: f64| support.surface().point(support.rail().point(t));
    // the rail's stretch past the section: from where its nearest edge point becomes the end
    // (bisected from the rail's other end) to the leave
    let [lo, hi] = run.rails().get(l.rail()).copied().unwrap_or([0.0; 2]);
    let [a, b] = l.t();
    let out = 0.5 * (a + b);
    let mut inside = if l.end() == 0 { hi } else { lo };
    let mut past = out;
    if at_v(past_end(rail(inside), budget)?) {
        return Ok(None);
    }
    for _ in 0..BISECTIONS {
        budget.charge(1)?;
        let mid = 0.5 * (inside + past);
        if at_v(past_end(rail(mid), budget)?) {
            past = mid;
        } else {
            inside = mid;
        }
    }
    // the rail's least distance from the side edge over that stretch
    let gap = |t: f64, budget: &mut Budget| -> Result<Option<(f64, f64, Point3)>, PlanError> {
        let p = rail(t);
        match side_curve.invert_within(p, Some(&side_interval), budget, stop) {
            Ok(scx_curve::Inversion::Inside(f) | scx_curve::Inversion::Outside(f)) => {
                let q = side_curve.point(f.at);
                Ok(Some(((q - p).length(), f.at, q)))
            }
            Err(scx_curve::CurveError::Exhausted(x)) => Err(PlanError::Exhausted(x)),
            Err(scx_curve::CurveError::Stopped) => Err(PlanError::Stopped),
            Err(_) => Ok(None),
        }
    };
    let ts: Vec<f64> = (0..=TOUCH_SAMPLES)
        .map(|i| past + (out - past) * i as f64 / TOUCH_SAMPLES as f64)
        .collect();
    let mut best: Option<(usize, f64)> = None;
    for (i, &t) in ts.iter().enumerate() {
        budget.charge(1)?;
        if let Some((d, ..)) = gap(t, budget)?
            && best.is_none_or(|(_, b)| d < b)
        {
            best = Some((i, d));
        }
    }
    let Some((i, _)) = best else {
        return Ok(None);
    };
    // golden section on the bracket about the least sample
    let (Some(&lo), Some(&hi)) = (
        ts.get(i.saturating_sub(1)),
        ts.get(i + 1).or_else(|| ts.last()),
    ) else {
        return Ok(None);
    };
    let (mut x0, mut x1) = (lo, hi);
    for _ in 0..BISECTIONS {
        budget.charge(1)?;
        let m0 = x1 - PHI * (x1 - x0);
        let m1 = x0 + PHI * (x1 - x0);
        let d0 = gap(m0, budget)?.map_or(f64::INFINITY, |g| g.0);
        let d1 = gap(m1, budget)?.map_or(f64::INFINITY, |g| g.0);
        if d0 <= d1 {
            x1 = m1;
        } else {
            x0 = m0;
        }
    }
    let t = 0.5 * (x0 + x1);
    let Some((d, at, on_edge)) = gap(t, budget)? else {
        return Ok(None);
    };
    if d.is_nan() || d > tol {
        return Ok(None);
    }
    Ok(Some(Leave {
        rail: l.rail(),
        end: l.end(),
        t: [t, t],
        point: rail(t),
        bound: d,
        edge: side,
        at,
        on_edge,
        gap: d,
        onto,
        vertex: None,
        smooth: false,
        slight: false,
        owed: Some(scx_num::cert::Owed::RailEnd),
    }))
}

/// Rows `BL16-cove` and `PF953`: whether leave `l`, at end vertex `v`, is its rail's run past
/// its end face onto the face beyond, the other rail's leave (of `ls`) onto its own end face
/// ([`crate::corner::end_chain`], the end faces one or more). With two end faces (three
/// other edges, row `BL16-cove`) topology only. Otherwise the face beyond must also continue
/// its end face smoothly across the edge they share, to the pin's tangency (its walk past
/// tangent edges round the vertex, `make_nx1_corner_topology`): the end face's surface runs on
/// into it and still cuts the round there. Across a crease the rail leaves its face before the
/// end, an overflow. A face beyond on the end face's own surface is a split of it (row
/// `PF953` B's roll-on), not this end.
fn past_end_faces(
    body: &Brep,
    run: &Run,
    ls: &[Leave],
    l: &Leave,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let Some(other) = ls
        .iter()
        .find(|o| o.end() == l.end() && o.rail() != l.rail())
    else {
        return Ok(false);
    };
    let Some(vertex) = body.vertex(v) else {
        return Ok(false);
    };
    let others: Vec<EdgeId> = vertex
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&x| x != run.edge())
        .collect();
    let mut onto = [l.onto(); 2];
    if let Some(slot) = onto.get_mut(other.rail()) {
        *slot = other.onto();
    }
    let Some((faces, edges)) = crate::corner::end_chain(body, &others, run.faces(), onto) else {
        return Ok(false);
    };
    if others.len() == 3 {
        return Ok(true);
    }
    // the edge between the face beyond and its end face: the chain's first or last
    let across = if faces.first() == Some(&l.onto()) {
        edges.first()
    } else {
        edges.last()
    };
    let Some(&x) = across else {
        return Ok(false);
    };
    // a face beyond on the end face's own surface is a split of it, not a face that cuts
    let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    let near = if faces.first() == Some(&l.onto()) {
        faces.get(1)
    } else {
        faces.iter().rev().nth(1)
    };
    if near.is_none_or(|&f| surface(f) == surface(l.onto())) {
        return Ok(false);
    }
    let Some(EdgeShape::Curve { interval, .. }) = body.edge(x).map(scx_brep::Edge::shape) else {
        return Ok(false);
    };
    match read(body, x, interval.mid(), budget, stop) {
        Ok(r) => {
            let ([n0, n1], [b0, b1]) = (r.n, r.into);
            let sin = crate::corner::PIN_TANGENCY_SIN * n0.length() * n1.length();
            Ok(n0.cross(n1).length() <= sin && b0.dot(b1) <= 0.0)
        }
        Err(TraceError::Exhausted(e)) => Err(PlanError::Exhausted(e)),
        Err(TraceError::Stopped) => Err(PlanError::Stopped),
        Err(_) => Ok(false),
    }
}

/// The pin's #15767 case 1 (`rolled_rail_turns_back`): whether leave `l` of `run`, at its
/// edge's end vertex `v`, is of a rail rolled onto the face beyond its support where the end
/// face's edge on that face turns back at the rolled-over edge's vertex
/// ([`crate::turned_back::rolled_turns_back`]), and the rail crosses the end face's surface
/// before it leaves: the end face cuts it there, inside the face rolled onto, and the part
/// past the cut, with its leave, is never built.
fn rolled_back(
    body: &Brep,
    rolled: &[crate::tangent_roll::RolledOver],
    run: &Run,
    l: &Leave,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let k = l.rail();
    let Some(onto) = run.faces().get(k).copied() else {
        return Ok(false);
    };
    let Some(rb) = crate::turned_back::rolled_turns_back(body, rolled, run.edge(), onto, v) else {
        return Ok(false);
    };
    let Some(&[lo, hi]) = run.rails().get(k) else {
        return Ok(false);
    };
    // from the rail's other end to the leave's bracket end nearer the edge
    let [a, b] = l.t();
    let span = if l.end() == 0 { [hi, b] } else { [lo, a] };
    match crate::runout::end_surface_crossing(run, k, body, rb.end_face, span, budget, stop) {
        Ok(found) => Ok(found.is_some()),
        Err(crate::runout::Missed::Exhausted(x)) => Err(PlanError::Exhausted(x)),
        Err(crate::runout::Missed::Stopped) => Err(PlanError::Stopped),
        Err(_) => Ok(false),
    }
}

/// Row `PF1495` (the pin's #15767 case 2): whether the rail of run `k` of `t` leaving at its
/// end vertex `v` onto `l`'s face ends there because another link of the chain at `v` rolled
/// over whole ([`crate::tangent_roll::decide`]) from this rail's face onto that same face:
/// that link's rail lies on the face rolled onto, so the piece rolled on from the crossing
/// joins it at `v`'s section, as on the next link's own face. The pin's rails meet there
/// (`fillet_corner/topology/join.rs::rolled_sides`).
fn joins_rolled_link(
    body: &Brep,
    t: &Trace,
    k: usize,
    rolled: &[crate::tangent_roll::RolledOver],
    l: &Leave,
    v: VertexId,
) -> Result<bool, PlanError> {
    let Some(run) = t.runs().get(k) else {
        return Ok(false);
    };
    let Some(&from) = run.faces().get(l.rail()) else {
        return Ok(false);
    };
    for (j, other) in t.runs().iter().enumerate() {
        if j == k || !ends(body, other.edge())?.contains(&v) {
            continue;
        }
        // row PF2363: or, this rail rolled over too, off the other piece of the surface this
        // rail rolled off, the two meeting along a split at `v` (one kept along that
        // surface's seam, as the pin keeps it): both rails rolled on meet across the split
        let off_split = |off: FaceId| {
            rolled
                .iter()
                .filter(|r| r.edge == run.edge() && r.onto == from)
                .any(|own| {
                    crate::split_support::splits_at(body, v).any(|e| {
                        let mut fins = e.fins().map(|f| f.face);
                        matches!((fins.next(), fins.next()), (Some(a), Some(b))
                            if (a == own.off && b == off) || (a == off && b == own.off))
                    })
                })
        };
        if rolled.iter().any(|r| {
            r.edge == other.edge() && (r.off == from || off_split(r.off)) && r.onto == l.onto()
        }) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Row `PF997`: an end link of a chain traced past the chain's end ([`beyond_the_end`]): the
/// link, the vertex it joins the run before it at, and the chain's end vertex.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct PastEnd {
    pub(crate) link: EdgeId,
    pub(crate) join: VertexId,
    pub(crate) end: VertexId,
    /// The end face rail 0 of the run before leaves onto.
    pub(crate) face: FaceId,
}

impl PastEnd {
    /// Whether leave `l` of `run`, at its edge's end vertex `v`, crosses its support's side
    /// edge at the chain's end ([`side_crossing`]).
    fn takes(self, body: &Brep, run: &Run, l: &Leave, v: VertexId) -> bool {
        side_crossing(body, run, l, v, self.link, self.join, self.end)
    }
}

/// Row `PF997`: whether leave `l` of `run`, at its edge's end vertex `v`, is at `join`, where
/// `run` meets the chain's end link `link`, and crosses its support's side edge at the chain's
/// end `end`: the edge at that end, other than the end link, along the support (the pin's
/// `side_edge_ends` through `leaves_past_an_end`, read for the run before the link past the
/// end).
fn side_crossing(
    body: &Brep,
    run: &Run,
    l: &Leave,
    v: VertexId,
    link: EdgeId,
    join: VertexId,
    end: VertexId,
) -> bool {
    if v != join || run.edge() == link || l.edge() == link {
        return false;
    }
    let Some(support) = run.faces().get(l.rail()).copied() else {
        return false;
    };
    body.edge(l.edge())
        .is_some_and(|x| x.ends().contains(&end) && x.fins().any(|f| f.face == support))
}

/// Row `PF997`: where `link`, an end link of the open chain `chain` of more than one link, is
/// off its face from its first station (the trace's [`TraceError::StartsOutside`]), the
/// chain traced with that link's rails on their supports continued
/// ([`crate::trace::trace_past_end`]), where every rail of the run before it leaves at their
/// join across its support's side edge at the chain's end ([`PastEnd::takes`]): the pin's rail
/// past the end, which the end trims (`leaves_past_an_end`, `side_edge_ends`, solidcore-blend
/// `fillet_solver/p5/rails_fit.rs`). `None` where the link is no such end link, the trace
/// past it does not finish, or a rail of the run before stays on its face to the join, so
/// the chain is off its face as before ([`Overflow::Off`]).
#[allow(clippy::too_many_arguments)]
fn beyond_the_end(
    body: &Brep,
    chain: &Chain,
    link: EdgeId,
    ask: &BlendAsk,
    tolerance: Length,
    rims: &crate::closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Trace, PastEnd)>, PlanError> {
    let links = chain.links();
    if chain.is_closed() || links.len() < 2 {
        return Ok(None);
    }
    let (first, last) = (links.first(), links.last());
    let k = if first.is_some_and(|l| l.edge() == link) {
        1
    } else if last.is_some_and(|l| l.edge() == link) {
        links.len() - 2
    } else {
        return Ok(None);
    };
    let Some(&before) = links.get(k) else {
        return Ok(None);
    };
    // the end link's vertices: the join with the link before, and the chain's end
    let [s, t] = ends(body, link)?;
    let join = if ends(body, before.edge())?.contains(&s) {
        s
    } else {
        t
    };
    let end = if join == s { t } else { s };
    let trace = match crate::trace::trace_past_end(
        body,
        chain,
        &ask.size,
        ask.section,
        tolerance,
        link,
        rims,
        budget,
        stop,
    ) {
        Ok(t) => t,
        Err(TraceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(TraceError::Stopped) => return Err(PlanError::Stopped),
        Err(_) => return Ok(None),
    };
    // a run stalled toward an end no roll-on to an End settles (row PF1602's run-out, which
    // only the chain's own trace settles) is the stall this trace was refused with before
    if trace
        .runs()
        .iter()
        .any(|r| (0..2).any(|end| r.stall(end).is_some() && !r.rolls_on(end)))
    {
        return Ok(None);
    }
    let Some(run) = trace.runs().iter().find(|r| r.edge() == before.edge()) else {
        return Ok(None);
    };
    // the end of the run before at the join
    let end_at = usize::from(ends(body, run.edge())?[1] == join);
    let ls = match crate::leave::leaves(body, run, budget, stop) {
        Ok(ls) => ls,
        Err(TraceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(TraceError::Stopped) => return Err(PlanError::Stopped),
        Err(_) => return Ok(None),
    };
    let crossing = |rail: usize| {
        ls.iter().find(|l| {
            l.rail() == rail
                && l.end() == end_at
                && side_crossing(body, run, l, join, link, join, end)
        })
    };
    let (Some(l0), Some(_)) = (crossing(0), crossing(1)) else {
        return Ok(None);
    };
    let at = PastEnd {
        link,
        join,
        end,
        face: l0.onto(),
    };
    Ok(Some((trace, at)))
}

/// The end face leave `l` of `run` ends on, at its run's end vertex `v`, where the rail ends
/// on that face's own corner: the rail leaves its face through a vertex `w` (row `PF1007`'s
/// tie, read as onto the face beyond) where an edge `x` of its face joins `v` to `w`: the end
/// face across `x` holds both, its surface `w` too, so the end face cuts the rail at the leave
/// itself and nothing of the round reaches past it. Either the rail runs on across its face
/// past `v` and meets `x` there (the equal chamfer after an earlier one at its far corner: pin
/// #3184's top edge built alone), or it meets `x` before the end's station (an L prism's top
/// edge after its inner neighbour's chamfer: that chamfer is the end face, and the rail on the
/// wall leaves at the chamfer's lower corner). At the station itself only where the end
/// face is a plane holding the end's whole section ([`holds_section`], row `PF2359`):
/// elsewhere a rail through `w` there may run along the face beyond's edge, the tie row
/// `PF1007` reads as an overflow. Topology and the leave's bracket, and at the station the
/// certified station's closed-form distances.
pub(crate) fn end_face_corner(body: &Brep, run: &Run, l: &Leave, v: VertexId) -> Option<FaceId> {
    let (Some(w), Some(&face)) = (l.vertex(), run.faces().get(l.rail())) else {
        return None;
    };
    let Some(EdgeShape::Curve { interval, .. }) = body.edge(run.edge()).map(scx_brep::Edge::shape)
    else {
        return None;
    };
    let [lo, hi] = l.t();
    let station = if l.end() == 0 {
        interval.min()
    } else {
        interval.max()
    };
    if w == v {
        return None;
    }
    let at_station = lo.min(hi) <= station && station <= lo.max(hi);
    let at = body.vertex(v)?;
    let x = at.edges().find(|x| {
        let ends = [x.start().id(), x.end().id()];
        x.id() != run.edge() && ends.contains(&w) && x.fins().any(|f| f.face == face)
    })?;
    let mut across = x.fins().map(|f| f.face).filter(|&f| f != face);
    let beyond = across.next()?;
    if across.next().is_some() {
        return None;
    }
    // row PF2359: at the station itself the end face ends the rail there only where its
    // plane holds the end's whole section
    if at_station
        && !(exits_at_corner(body, run.edge(), face, x.id(), w, v)
            && holds_section(body, run, beyond, station, crate::chain::accuracy(body, x)))
    {
        return None;
    }
    Some(beyond)
}

/// Row `PF2359`: whether a rail on the plane face `face`, running past the end station of
/// `edge` at its end vertex `v` through the face's corner `w` (edge `x` joining `w` to `v`),
/// leaves the face there: the face's two edges at `w` bound its sector at `w`, and the
/// direction past the station (the edge's own, laid in the face's plane: a straight edge's
/// rail on a plane runs along it) lies in the other sector from the direction the rail came
/// in by. A corner the face turns round (13706's octahedron, the chamfered face's corner on
/// the earlier chamfer) is left; a reflex one the rail passes through stays inside the face
/// (row `PF1007`'s leaning wall's foot, the front face running on up the wall), the tie's
/// overflow. A direction along either edge decides nothing (no exit). Closed form.
fn exits_at_corner(
    body: &Brep,
    edge: EdgeId,
    face: FaceId,
    x: EdgeId,
    w: VertexId,
    v: VertexId,
) -> bool {
    let Some(Surface::Plane(p)) = body.face(face).map(scx_brep::Face::surface) else {
        return false;
    };
    let mut others = body.face(face).into_iter().flat_map(|f| {
        f.uses()
            .map(|u| u.record().edge)
            .filter(|&y| y != x && body.edge(y).is_some_and(|e| e.ends().contains(&w)))
            .collect::<Vec<_>>()
    });
    let (Some(y), None) = (others.next(), others.next()) else {
        return false;
    };
    let leave = |e: EdgeId, at: VertexId| crate::runout::leaving(body, e, at);
    let (Some(a), Some(b), Some(into)) = (leave(x, w), leave(y, w), leave(edge, v)) else {
        return false;
    };
    let n: Vec3 = p.frame().z().into();
    let flat = |u: Vec3| u - n * n.dot(u);
    let e1 = flat(a);
    let e2 = n.cross(e1);
    let turn = |u: Vec3| {
        let u = flat(u);
        let t = fmath::atan2(u.dot(e2), u.dot(e1));
        if t < 0.0 {
            t + core::f64::consts::TAU
        } else {
            t
        }
    };
    // past the station the edge runs on away from its run; the rail came in the other way
    let (tb, past, came) = (turn(b), turn(-into), turn(into));
    let off = |t: f64| t > 0.0 && t != tb && t < core::f64::consts::TAU;
    off(past) && off(came) && (past < tb) != (came < tb)
}

/// Row `PF2359` (13706's octahedron chamfered edge after edge, mitred): whether the plane of
/// face `g` holds the section of `run` at its edge's end station `t`: both feet within the
/// station's bound, the run's bound there and `reach` (the edge's accuracy), and, for any
/// section but the chord between the feet, the ball's centre too, since every other section
/// lies in the plane of the feet and the centre. There a rail through the end face's corner
/// `w` at the station ends on that face with the whole end: the end face is the section's
/// own plane, a mitre made by an earlier chamfer square to this edge, and nothing of the
/// round reaches past it. Elsewhere (a section leaning out of the end face, the leaning
/// wall's foot of row `PF1007`) the rail through `w` stays the tie's overflow. Closed form
/// on the certified station; a station not solved is no such end.
fn holds_section(body: &Brep, run: &Run, g: FaceId, t: f64, reach: f64) -> bool {
    let Some(Surface::Plane(p)) = body.face(g).map(scx_brep::Face::surface) else {
        return false;
    };
    let blend = run.blend();
    let Ok(s) = blend.station_in(t, &mut scx_surface::blend::StationCache::new()) else {
        return false;
    };
    let n: Vec3 = p.frame().z().into();
    let o = p.frame().origin();
    let within = s.bound() + run.bound_at(t) + reach;
    let on = |q: Point3| n.dot(q - o).abs() <= within;
    s.feet().into_iter().all(on) && (matches!(blend.section(), Section::Chord) || on(s.centre()))
}

/// Row `PF2602`: whether every rail of a lone edge's run leaves onto a plane face holding the
/// vertex at that end (an end face, which cuts the round there). A leave not settled is the
/// plan's [`Overflow::Unsettled`] as on any run.
///
/// # Errors
///
/// Those of reading the run's leaves ([`crate::leave::leaves_read`]).
fn lone_on_end_faces(
    body: &Brep,
    t: &Trace,
    bridges: &[crate::tight::Bridge],
    neighbours: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let [run] = t.runs() else {
        return Ok(false);
    };
    let Some(edge) = body.edge(run.edge()) else {
        return Ok(false);
    };
    let ev = [edge.start().id(), edge.end().id()];
    let bridged = ev.map(|v| bridges.iter().any(|b| b.vertices.contains(&v)) || open_at(body, v));
    let got = crate::leave::leaves_read(body, run, neighbours, bridged, budget, stop)?;
    Ok(got.read.iter().all(|l| {
        ev.get(l.end())
            .is_some_and(|&v| face_holds(body, l.onto(), v))
            && body
                .face(l.onto())
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    }))
}

/// Row `PF2602`: whether edge `e` ends at a vertex where another edge asked in `asks` ends (a
/// corner of the blend).
fn at_a_corner(body: &Brep, asks: &[BlendAsk], e: EdgeId) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    [edge.start(), edge.end()].iter().any(|v| {
        v.edges()
            .any(|o| o.id() != e && asks.iter().any(|a| a.edges.contains(&o.id())))
    })
}

/// Whether a loop of `face` passes through `v`.
fn face_holds(body: &Brep, face: FaceId, v: VertexId) -> bool {
    body.face(face)
        .is_some_and(|f| f.uses().any(|u| u.start().id() == v))
}

impl From<Exhausted> for PlanError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for PlanError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

/// Whether the chamfers `sizes` of the edges `edges`, linked at a vertex, are one size there
/// though their first faces differ (#24995, the pin's `sides_kept_along_chains`): the same
/// distances (or distance and angle), the first along the same side of the link, where the
/// two edges' first faces are one face or their other faces are. A chamfer asked edge by edge
/// along a tangent chain names each edge's own face on the side it keeps.
fn one_side(body: &Brep, edges: [EdgeId; 2], sizes: [&Size; 2]) -> bool {
    use crate::Chamfer;
    let [Size::Chamfer(x), Size::Chamfer(y)] = sizes else {
        return false;
    };
    let (along, other_along) = match (x, y) {
        (
            Chamfer::Distances {
                first,
                second,
                along,
            },
            Chamfer::Distances {
                first: f,
                second: s,
                along: a,
            },
        ) if first == f && second == s => (*along, *a),
        (
            Chamfer::Offsets {
                first,
                second,
                along,
            },
            Chamfer::Offsets {
                first: f,
                second: s,
                along: a,
            },
        ) if first == f && second == s => (*along, *a),
        (
            Chamfer::DistanceAngle {
                distance,
                angle,
                along,
            },
            Chamfer::DistanceAngle {
                distance: d,
                angle: g,
                along: a,
            },
        ) if distance == d && angle == g => (*along, *a),
        _ => return false,
    };
    // the edge's face that is not `along`, where `along` is one of its two
    let other = |e: EdgeId, along: FaceId| -> Option<FaceId> {
        let edge = body.edge(e)?;
        let mut faces = edge.fins().map(|f| f.face);
        match [faces.next()?, faces.next()?] {
            [f, g] if f == along && g != along => Some(g),
            [f, g] if g == along && f != along => Some(f),
            _ => None,
        }
    };
    let [a, b] = edges;
    match (other(a, along), other(b, other_along)) {
        (Some(p), Some(q)) => along == other_along || p == q,
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::{HIGHEST_ORDER, height_series};
    use scx_num::vector3d::Vec3;

    /// A circle of radius `r` through the origin, tangent to x there, centre at (0, r): its
    /// height over x is `r - sqrt(r^2 - x^2) = x^2/(2r) + x^4/(8r^3) + x^6/(16 r^5)`, read
    /// from the angle parameter's derivatives (`(r sin t, r - r cos t)` at t = 0), and from
    /// the reversed parameter too.
    #[test]
    fn a_circle_s_height_series_is_its_closed_form() {
        let r = 4.0;
        for sign in [1.0, -1.0] {
            // the k-th derivative of (r sin(s t), r - r cos(s t)) at t = 0
            let d: [Vec3; HIGHEST_ORDER] = core::array::from_fn(|i| {
                let k = i + 1;
                let sk = if k % 2 == 1 { sign } else { 1.0 };
                let (sx, cy) = match k % 4 {
                    1 => (1.0, 0.0),
                    2 => (0.0, 1.0),
                    3 => (-1.0, 0.0),
                    _ => (0.0, -1.0),
                };
                Vec3::new(r * sx * sk, r * cy * sk, 0.0)
            });
            let c = height_series(&d, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0))
                .expect("a series");
            let want = [
                0.0,
                0.0,
                1.0 / (2.0 * r),
                0.0,
                1.0 / (8.0 * r * r * r),
                0.0,
                1.0 / (16.0 * r * r * r * r * r),
            ];
            for (k, (got, want)) in c.iter().zip(want).enumerate() {
                assert!(
                    (got - want).abs() <= 1e-15,
                    "{sign} order {k}: {got} vs {want}"
                );
            }
        }
    }

    /// `(t + t^2, t^4)`: flat to its third order, the height over `x = t + t^2` is
    /// `x^4 - 4 x^5 + 14 x^6 + ...` (`t = x - x^2 + 2 x^3 - 5 x^4 + ...`).
    #[test]
    fn a_curve_flat_to_its_third_order_reads_its_fourth() {
        let d = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(2.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 24.0, 0.0),
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 0.0),
        ];
        let c = height_series(&d, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0))
            .expect("a series");
        let want = [0.0, 0.0, 0.0, 0.0, 1.0, -4.0, 14.0];
        for (k, (got, want)) in c.iter().zip(want).enumerate() {
            assert!((got - want).abs() <= 1e-12, "order {k}: {got} vs {want}");
        }
    }
}
