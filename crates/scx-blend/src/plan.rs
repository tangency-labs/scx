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
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{DecisionSite, Owed, Proofs};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::tol::within_contact_tol;
use scx_num::units::{Accuracy, Length};
use scx_surface::blend::{Section, SectionWall, Side};

use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{StandIn, Surface};

use crate::chain::{curve_of, read, rolls_on, runs_on};
use crate::flat::Halt;
use crate::foot_on_foot::Beside;
use crate::retried::Retried;
use crate::rim_beside_edge::RimBesideEdge;
use crate::trace::{
    Crossing, NextRuns, Toward, roll_on_chained, roll_on_next, trace_on_rims, trace_tried,
    traced_past,
};
use crate::turn_first::{BallTurn, Turned};
use crate::{Chain, Leave, Run, Size, SurfaceExtension, Trace, TraceEnd, TraceError};

#[cfg(test)]
mod met_backs;
mod over;
mod rolls;
mod sampled;

use crate::earlier_cut::CutEdges;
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
    /// The balls' own seams that end at the vertex, which are no edges of the corner, taken out
    /// of [`Corner::others`] ([`crate::ball_seam`], rows `PF7447`, `PF7490`).
    own_seams: Vec<crate::ball_seam::BallSeam>,
    /// At a [`CornerKind::Turn`]: the seams of the support both blends run along (both fins on
    /// it), taken out of [`Corner::others`] (row `PF4882`). The pin's corner ring counts such a
    /// seam as one more edge and classifies the Turn the same (`total_eus` 3 or 4,
    /// `blend_corner::classify`); it stands between no two of the corner's faces, so the turn
    /// is mitred across the one sharp edge, and the seam is re-ended where the rails meet it.
    /// Kept as a side edge where it is the only one (a teardrop prism's tip: the crease itself).
    turn_seams: Vec<EdgeId>,
    /// At a [`CornerKind::Turn`] across one of [`Corner::turn_seams`]: whether its rib is the
    /// line on both rounds ([`crate::turn::slight`], row `PF7802`). Decided once, here, as the
    /// two rounds' rails may then reach the split as far apart as the pin's corner tolerance.
    /// So too across a crease that opens from nothing at the vertex (row `PF12088`).
    slight: bool,
    /// At an [`EndKind::OnEndFace`] end of one round: an edge not asked continues the round's
    /// tangentially along one of its faces, the round run on past the vertex running out of
    /// the part there ([`runs_on_past`]; [`at_smooth`] took every one that keeps it): the
    /// pin's End on the end face then runs the blend on (tangency-labs/solidcore#2656).
    runs_out: bool,
    /// At an [`EndKind::OnEndFace`] end of one round between two cliffs: the curved end face
    /// whose surface holds the other side edge ([`crate::free_cap::end_hold`]).
    hold: Option<crate::free_cap::EndHold>,
}

impl Corner {
    /// Pays `walk` for a copy of the corner: its lists and those in them.
    ///
    /// # Errors
    ///
    /// `walk`'s.
    fn walked(&self, walk: &mut crate::room::Meter<'_>) -> Result<(), crate::InsertError> {
        let edges = self.blended.len() + self.others.len() + self.turn_seams.len();
        walk.walk(1 + edges + self.short_seams.len() + self.own_seams.len())?;
        for s in &self.short_seams {
            let edges = s.more.len() + s.collapsed.len() + s.touches.len();
            walk.walk(edges + s.joints.len() + s.mouths.len())?;
        }
        for s in &self.own_seams {
            walk.walk(s.collapsed.len() + s.here.as_ref().map_or(0, Vec::len))?;
        }
        Ok(())
    }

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

    /// At an [`EndKind::OnEndFace`] end of one round, whether the round run on past the
    /// vertex runs out of the part along an edge continuing it there (the field's docs).
    pub(crate) const fn runs_out(&self) -> bool {
        self.runs_out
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

    /// The balls' own seams at the vertex, not among [`Corner::others`]: each goes, and is laid
    /// again to the face's new boundary ([`crate::ball_seam`]).
    pub(crate) fn own_seams(&self) -> &[crate::ball_seam::BallSeam] {
        &self.own_seams
    }

    /// The seams at a Turn of the support both blends run along, not among
    /// [`Corner::others`] (the field's docs): re-ended with them.
    pub(crate) fn turn_seams(&self) -> &[EdgeId] {
        &self.turn_seams
    }

    /// Whether the turn is [`crate::turn::slight`]'s (the field's docs).
    pub(crate) const fn slight(&self) -> bool {
        self.slight
    }

    /// Whether the side edge of `support` at an end between two end faces bends as the
    /// round's edge does, a smooth one counting as if it did ([`same_sides`]); `None` at any
    /// other corner, or where that was not read.
    pub(crate) fn same_side(&self, support: FaceId) -> Option<bool> {
        self.sides?
            .iter()
            .find_map(|&(f, same)| (f == support).then_some(same))
    }

    /// The curved end face that closes the round's end, read once as the plan is made (the
    /// field's docs).
    pub(crate) const fn hold(&self) -> Option<crate::free_cap::EndHold> {
        self.hold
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
    /// A rail of the chain's round crosses a rail of chain `other`'s round on `face`, a
    /// support both share, at `at`, short of free ends of both rounds' edges (row `PF3120`):
    /// each round's band covers what the other keeps there, so the two are taken away from the
    /// body at once by the crease trim, the body less both rounds' regions (the joint request
    /// is the intersection of the two single rounds, ruling `PF2689`). Not in a [`Plan`]:
    /// found once the rails are solved.
    Crosses {
        /// The chain's index in [`Plan::chains`].
        chain: usize,
        /// The other chain's index in [`Plan::chains`].
        other: usize,
        /// The support both rails lie on.
        face: FaceId,
        /// Where they cross.
        at: Point3,
    },
    /// The chain's round along an arc of a circle leaves nothing of `edge`, the straight edge
    /// between that arc and the next one of the same circle, which is not asked (row
    /// `PF6404`): no end is left to cut the round at. Or the rounds of `edge`'s two neighbours
    /// in a flat face's outline meet over it (row `PF11098`). Not in a [`Plan`]: read from the
    /// geometry when the plan is inserted.
    UsesUp {
        /// The chain's index in [`Plan::chains`].
        chain: usize,
        /// The straight edge.
        edge: EdgeId,
    },
    /// The chain's round along a circle runs into a round along another circle at `vertex`,
    /// where the two circles touch and no edge lies between them (row `PF6404`). Not in a
    /// [`Plan`]: read from the arcs at the vertex when the plan is inserted.
    Touches {
        /// The chain's index in [`Plan::chains`].
        chain: usize,
        /// Where the circles touch.
        vertex: VertexId,
    },
    /// The chain's blend crosses the next edge's over `vertex`, where a hollow arc of a flat
    /// face's outline and its neighbour come back along each other and the corner stands off one
    /// of them (row `PF11098`). Not in a [`Plan`]: read from the outline when the plan is inserted.
    Cusp {
        /// The chain's index in [`Plan::chains`].
        chain: usize,
        /// The corner.
        vertex: VertexId,
    },
}

impl Overflow {
    /// The same overflow with the edges it names as `to` gives them: those of a body made for the
    /// blend as the picked edges they are pieces of.
    #[must_use]
    pub(crate) fn on(mut self, to: &dyn Fn(EdgeId) -> EdgeId) -> Self {
        match &mut self {
            Self::Off { edge, .. }
            | Self::UsesUp { edge, .. }
            | Self::End {
                met: Some(edge), ..
            } => *edge = to(*edge),
            Self::Unsettled { cause, .. } => *cause = cause.on(to),
            _ => {}
        }
        self
    }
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
                write!(f, "where a run leaves its faces is not found: {cause}")
            }
            Self::End { .. } => {
                f.write_str("the section a blend ends on does not lie on its end face")
            }
            Self::Crosses { .. } => f.write_str(
                "the rails of two rounds cross on a face they share, short of free ends of both edges",
            ),
            Self::UsesUp { .. } => f.write_str(
                "the blend uses up a straight edge at the end of its own",
            ),
            Self::Touches { .. } => f.write_str(
                "the blend runs into another circle's at the point where the two circles touch",
            ),
            Self::Cusp { .. } => f.write_str(
                "two edges come back along each other at a corner that stands off one of them, and their blends cross over it",
            ),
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
    /// The way of the seams' pieces, read off them once.
    rolls: rolls::Rolls,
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
    /// Row `PF4478`: the piece meets the piece of link `next` at the join, both rolled over
    /// onto the same round before it (`trace::roll_on::meets_at`), not `next`'s run.
    pub(crate) meets: bool,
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
            // a piece to the End starts on its own spine's first station: the crossing's,
            // or (row PF2076) its seam ball's plane, where the run's own end is
            let t = match s.traced.and_then(|r| self.rolled.get(r)) {
                Some(piece) if i == s.piece && s.at.to == Toward::End => piece
                    .rails()
                    .get(s.at.rail)
                    .and_then(|r| r.get(end))
                    .copied()
                    .unwrap_or(s.at.t),
                _ => s.at.t,
            };
            if let Some(slot) = out.get_mut(end) {
                *slot = Some(SeamEnd {
                    vertex: s.at.vertex,
                    t,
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

    /// Each run that meets the next link at a smooth seam's crossing with no piece between,
    /// and that crossing.
    pub(crate) fn joined(&self) -> &[(usize, Crossing)] {
        &self.joined
    }

    /// The chain's roll-ons past smooth seams (row `BL47b`).
    pub(crate) fn seams(&self) -> &[Seam] {
        &self.seams
    }

    /// Row `PF4306`: each roll-on off a run's own face and back onto it mid-link, round a
    /// closed chain of several links ([`back_on`]): the run's edge, the seam crossed there and
    /// back, the face rolled off and the face rolled onto. Its first piece is the one whose
    /// seam's run is the run it comes back to. The same where the stretch rolled over holds a join
    /// of two links on that face (a seam of it ends there), each link's own piece past its crossing
    /// meeting the other's at the join ([`Seam::meets`]): the two that name each other's run there.
    /// Where more than two do, which of them meet is not told, and none is taken.
    ///
    /// # Errors
    ///
    /// The one `pay` gives, asked before each roll-on is read.
    pub(crate) fn backs<E>(
        &self,
        body: &Brep,
        pay: &mut impl FnMut() -> Result<(), E>,
    ) -> Result<Vec<Back>, E> {
        let mut out: Vec<Back> = Vec::new();
        let Some(runs) = self.trace().map(Trace::runs) else {
            return Ok(out);
        };
        if one_closed(&self.chain) {
            return Ok(out);
        }
        let closed = self.chain.is_closed();
        let back = |s: &Seam, run: &Run, other: &Run| {
            let next = self.rolls.on(s.piece).and_then(|n| self.seams.get(n));
            Some(Back {
                edges: [run.lead(), other.lead()],
                boundary: s.boundary,
                again: next.map_or(s.boundary, |n| n.boundary),
                off: *run.faces().get(s.at.rail)?,
                onto: s.at.onto,
                kept: (run.faces().get(1 - s.at.rail).copied()).filter(|_| closed),
            })
        };
        // the pieces that meet at a join over one edge, by the two runs, each run's apart; and the
        // keys in the order their second piece comes
        let mut meet: BTreeMap<_, [Vec<(usize, &Seam)>; 2]> = BTreeMap::new();
        let mut met = Vec::new();
        for (i, s) in self.seams.iter().enumerate() {
            pay()?;
            let run = runs.get(self.rolled_off(s)).filter(|_| self.comes_back(s));
            out.extend(run.and_then(|run| back(s, run, run)));
            let Some(next) = s.next.filter(|_| s.meets && closed) else {
                continue;
            };
            let runs = [s.run.min(next), s.run.max(next)];
            let key = (runs, s.at.vertex, s.boundary, s.at.onto);
            let sides = meet.entry(key).or_default();
            let [low, high] = &mut *sides;
            if s.run <= next {
                low.push((i, s));
            } else {
                high.push((i, s));
            }
            if let [[_], [_]] = [low.as_slice(), high.as_slice()] {
                met.push(key);
            }
        }
        for key in met {
            let Some([low, high]) = meet.get(&key) else {
                continue;
            };
            let ([a], [b]) = (low.as_slice(), high.as_slice()) else {
                continue;
            };
            let (s, o) = if a.0 < b.0 { (a.1, b.1) } else { (b.1, a.1) };
            // each link on its own edge's face, and the crossed seam clear of the join
            let own = |b: &Back| {
                (b.edges.iter().filter_map(|e| body.edge(*e)))
                    .all(|e| e.fins().any(|f| f.face == b.off))
                    && (body.edge(b.boundary)).is_some_and(|e| !e.ends().contains(&s.at.vertex))
            };
            let runs = runs.get(s.run).zip(runs.get(o.run));
            out.extend(
                runs.and_then(|(run, other)| back(s, run, other))
                    .filter(own),
            );
        }
        Ok(out)
    }

    /// The run whose roll-on `s` is one of: the run it starts at, or the one the pieces before it
    /// started at.
    pub(crate) fn rolled_off(&self, s: &Seam) -> usize {
        self.rolls.off(s.run)
    }

    /// Whether no piece rolls on from the one past `s`.
    fn is_last(&self, s: &Seam) -> bool {
        self.rolls.on(s.piece).is_none()
    }

    /// The faces of the chain's face `i`: a run's, or a roll-on piece's.
    fn faces_of(&self, i: usize) -> Option<[FaceId; 2]> {
        if let Some(run) = self.trace().and_then(|t| t.runs().get(i)) {
            return Some(run.faces());
        }
        let s = self.seams.get(self.rolls.start(i)?)?;
        self.rolled.get(s.traced?).map(Run::faces)
    }

    /// Whether the crossing `s` is one off a run's face and back onto it ([`back_on`]): toward a
    /// join the run's own first crossing, its pieces ending on the run (row `PF4306`); toward the
    /// chain's end (row `PF12016`) each crossing off the run's faces whose next piece is on them
    /// again.
    pub(crate) fn comes_back(&self, s: &Seam) -> bool {
        if s.next.is_some() {
            return s.next == Some(s.run);
        }
        let own = self.faces_of(self.rolled_off(s));
        own.is_some()
            && self.faces_of(s.run) == own
            && (self.rolls.on(s.piece).and_then(|n| self.seams.get(n)))
                .is_some_and(|n| self.faces_of(n.piece) == own)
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
        let read = rolls::Rolls::of(
            steps(&self.seams),
            || Ok::<(), std::convert::Infallible>(()),
        );
        let Ok(rolls) = read;
        self.rolls = rolls;
    }

    /// The run of `e` that ends at `v`, and the seam it rolled on over to get there: a
    /// roll-on's piece to the run's own end there ([`Toward::End`], row `PF1002`), else the
    /// chain's run of `e`, with none.
    pub(crate) fn run_ending(&self, e: EdgeId, v: VertexId) -> Option<(&Run, Option<EdgeId>)> {
        let Ok(run) = self.run_ending_paid(e, v, |_| Ok::<(), std::convert::Infallible>(()));
        run
    }

    /// [`Self::run_ending`], `pay` asked for the edges of each seam's piece and of each run before
    /// they are read.
    ///
    /// # Errors
    ///
    /// What `pay` answers.
    pub(crate) fn run_ending_paid<X>(
        &self,
        e: EdgeId,
        v: VertexId,
        mut pay: impl FnMut(usize) -> Result<(), X>,
    ) -> Result<Option<(&Run, Option<EdgeId>)>, X> {
        for s in &self.seams {
            pay(1)?;
            if s.next.is_none()
                && s.at.vertex == v
                && self.is_last(s)
                && let Some(r) = s.traced.and_then(|i| self.rolled.get(i))
            {
                pay(r.pieces().count())?;
                if r.covers(e) {
                    // back on the run's own faces it ends as the run would have (row PF12016)
                    let onto = self.faces_of(s.piece) != self.faces_of(self.rolled_off(s));
                    return Ok(Some((r, onto.then_some(s.boundary))));
                }
            }
        }
        for run in self.trace().map_or(&[][..], |t| t.runs()) {
            pay(run.pieces().count())?;
            if run.covers(e) {
                return Ok(Some((run, None)));
            }
        }
        Ok(None)
    }

    /// The piece of the run of `e` rolled on to its end at `v` ([`Self::run_ending`]), with its
    /// leaves; `None` where the run itself reaches that end.
    pub(crate) fn piece_ending(&self, e: EdgeId, v: VertexId) -> Option<(&Run, &[Leave])> {
        self.seams
            .iter()
            .filter(|s| s.next.is_none() && s.at.vertex == v && s.at.to == Toward::End)
            .filter(|s| self.is_last(s))
            .find_map(|s| {
                let i = s.traced?;
                let run = self.rolled.get(i).filter(|r| r.covers(e))?;
                Some((run, self.rolled_leaves(i)))
            })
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
                    // a piece back on the run's own faces ends there as the run would have
                    // (row PF12016)
                    && self.faces_of(s.piece) != self.faces_of(self.rolled_off(s))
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
            .find(|c| c.rail == rail && runs.get(c.run).is_some_and(|r| r.covers(edge)))
    }

    /// The leaves of roll-on piece `i` of [`Self::rolled`] (row `PF953`), none where it does
    /// not run to a free end.
    pub(crate) fn rolled_leaves(&self, i: usize) -> &[Leave] {
        self.rolled_leaves.get(i).map_or(&[][..], Vec::as_slice)
    }
}

/// The edge at `vertex`, traced by no run of `runs`, that `edge` runs on into smoothly
/// ([`runs_on`]), if any: a crease the ball would run on along. A smooth seam (its faces
/// continue each other, [`crate::chain::smooth_seam`]) is none, whatever its direction at
/// `vertex`: it has no crease to run along (row `PF5626`, a setback patch's joins to the
/// walls leaving the cusp where the sharp edge set back ends), nor is a collapsed edge (a
/// patch's end at that cusp, row `PF8521`).
fn unasked_run_on(
    body: &Brep,
    runs: &[Run],
    edge: EdgeId,
    vertex: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, TraceError> {
    let Some(v) = body.vertex(vertex) else {
        return Ok(None);
    };
    for e in v.edges() {
        let n = e.id();
        if matches!(e.shape(), EdgeShape::Collapsed)
            || n == edge
            || runs.iter().any(|r| r.covers(n))
        {
            continue;
        }
        if runs_on(body, edge, n, vertex)? && !crate::chain::smooth_seam(body, n, budget, stop)? {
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
    next_runs: &mut NextRuns<'_>,
    k: usize,
    l: &Leave,
    piece: usize,
    scale: f64,
    tol: f64,
    chain_on: bool,
    round_closed: bool,
    to_end: Option<Run>,
    seams: &[Seam],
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
    let along = t.runs().get(k).ok_or(TraceError::EmptyChain)?.along(body)?;
    let (edge, ends) = (along.named(), along.ends(body)?);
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
        beyond: None,
        capped: false,
        cut: None,
        owed: l.owed_along(),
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
            meets: false,
        }]);
    }
    if let Some(next) = roll_on_next(next_runs, k, at, budget, stop)? {
        // row PF4306: where the next link's run rolled off its faces and back onto them before
        // the join, the piece back on them is its end there
        let back = seams
            .iter()
            .filter(|s| s.next == Some(next) && s.at.vertex == vertex)
            .filter_map(|s| s.traced.and_then(|i| rolled.get(i)))
            .find(|p| t.runs().get(next).is_some_and(|n| n.faces() == p.faces()));
        let joins = match (back, t.runs().get(k)) {
            (Some(p), Some(run)) => crate::trace::roll_on_joins_at_crossing_on(run, p, at, tol),
            _ => crate::trace::roll_on_joins_at_crossing(t.runs(), k, next, at, tol),
        };
        // the next link already joins at the crossing (row PF1029, ruling 12-05): the run
        // ends there, on the join's section, and no piece rolls over ground the link covers
        if joins {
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
                next_runs,
                true,
                false,
                tol,
                scale,
                budget,
                stop,
            )?
        {
            // row PF8642: the link rolls onto the run's kept face itself, crosswise
            let meets = match (pieces.last(), t.runs().get(next)) {
                (Some((at, _, p)), Some(n)) => crate::trace::roll_on_meets_across(body, n, p, *at),
                _ => false,
            };
            return Ok(chained_seams(pieces, next, k, piece, scale, meets, rolled));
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
            meets: false,
        }]);
    }
    // a piece not built where the chain's edge runs on smoothly past the crossing's vertex
    // into an edge no run traces: the ball would run on along it, which no ask names (1207)
    let unbuilt = |edge, budget: &mut Budget| match unasked_run_on(
        body,
        t.runs(),
        edge,
        vertex,
        budget,
        stop,
    ) {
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
        return Err(unbuilt(edge, budget));
    }
    *tried |= chain_on;
    let Some((pieces, next)) = roll_on_chained(
        body,
        t.runs(),
        k,
        at,
        l.edge(),
        next_runs,
        false,
        round_closed,
        tol,
        scale,
        budget,
        stop,
    )?
    else {
        return Err(unbuilt(edge, budget));
    };
    // row PF4478: at this site the link found is on the last piece's faces (or is the run
    // itself round a closed chain), except where the piece meets that link's own piece
    let meets = next != k
        && pieces
            .last()
            .zip(t.runs().get(next))
            .is_some_and(|(p, n)| p.2.faces() != n.faces());
    Ok(chained_seams(pieces, next, k, piece, scale, meets, rolled))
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
        // a pair's faces are the same on both its edges
        .edge(nx.lead())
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
    Ok(TraceError::CreaseOnClosed {
        edge: run.lead(),
        boundary: l.edge(),
        face: l.onto(),
        gap: swing_over(body, l, size, budget, stop)?,
        zone: body.resolution().zone().mm(),
    })
}

/// How far a ball of radius `size` swings over the edge a rail leaves its face across at `l`: its
/// radius times the angle between the faces' normals there.
pub(crate) fn swing_over(
    body: &Brep,
    l: &Leave,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, TraceError> {
    swing_at(body, (l.edge(), l.at()), size, budget, stop)
}

/// [`swing_over`] at the parameter `t` of `edge`.
pub(crate) fn swing_at(
    body: &Brep,
    (edge, t): (EdgeId, f64),
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, TraceError> {
    let [a, b] = read(body, edge, t, budget, stop)?.n;
    Ok(size * fmath::atan2(a.cross(b).length(), a.dot(b)))
}

/// The seams of a chained roll-on's `pieces` past run `k` (rows `BL16u`, `PF1929`), the first
/// piece face `piece`, each traced into `rolled`, the last onto run `next` at the join (or,
/// where `meets`, onto `next`'s own piece there, row `PF4478`).
#[allow(clippy::too_many_arguments)]
fn chained_seams(
    pieces: Vec<(Crossing, EdgeId, Run)>,
    next: usize,
    k: usize,
    piece: usize,
    scale: f64,
    meets: bool,
    rolled: &mut Vec<Run>,
) -> Vec<Seam> {
    let count = pieces.len();
    let mut seams = Vec::with_capacity(count);
    let mut from = k;
    for (i, (at, boundary, run)) in pieces.into_iter().enumerate() {
        seams.push(Seam {
            run: from,
            // toward the chain's end no link goes on (row PF12016)
            next: (at.to == Toward::Join).then_some(next),
            piece: piece + i,
            at,
            boundary,
            scale,
            traced: Some(rolled.len()),
            meets: meets && i + 1 == count,
        });
        rolled.push(run);
        from = piece + i;
    }
    seams
}

/// Row `PF5210`: whether the smooth leave `l` of `run` at its end's vertex `v` crosses the
/// split of the support it shares with another asked edge's round there, a link of another
/// chain (the two turn at `v`; a link of `runs`' own chain joins there and rolls on as
/// before): `l`'s seam ends at `v` between `run`'s face on the leaving
/// rail and `l.onto()`, which that edge runs along and `run` does not. The pin's supports are
/// its surfaces: its turn (`calc_nx2_vert_fillet_x_fillet`) crosses the two rails on the
/// split support, and its global merge cuts the faces there, so the rail ends at the split
/// where the turn's mitre takes it, and no piece rolls on past it.
fn split_turn(
    body: &Brep,
    ask_of: &BTreeMap<EdgeId, usize>,
    runs: &[Run],
    run: &Run,
    l: &Leave,
    v: VertexId,
) -> bool {
    let Some(&from) = run.faces().get(l.rail()) else {
        return false;
    };
    let onto = l.onto();
    let faces = |e: EdgeId| -> Vec<FaceId> {
        body.edge(e)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let on_seam = faces(l.edge());
    if from == onto
        || run.faces().contains(&onto)
        || !(on_seam.contains(&from) && on_seam.contains(&onto))
        || !body.edge(l.edge()).is_some_and(|x| x.ends().contains(&v))
    {
        return false;
    }
    let mut round = body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges);
    round.any(|x| {
        let e = x.id();
        let on = |f: FaceId| x.fins().any(|fin| fin.face == f);
        ask_of.contains_key(&e)
            && on(onto)
            && !on(from)
            && !run.covers(e)
            && !runs.iter().any(|r| r.covers(e))
    })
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
    let [start, end] = run.along(body)?.ends(body)?;
    let vertex = if l.end() == 0 { start } else { end };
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
    let vertices = stretch_ends(body, run.pieces())?;
    for (v, open) in vertices.into_iter().zip(open) {
        if !open {
            continue;
        }
        for (j, other) in t.runs().iter().enumerate() {
            if j != k && stretch_ends(body, other.pieces())?.contains(&v) {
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
        let at_smooth = rims.rolls_to_end(run.at_vertex(body, v), v);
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
            && (cap_cuts(body, run, v, &l) || cap_cuts_short_of(body, run, v, &l))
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
                || (rolls(l.end(), &free)
                    && splits(body, run, v, &l)
                    && !(run.stops() && cap_cuts(body, run, v, &l)))
                || (rolls(l.end(), &mid)
                    && mid_link(body, run, v, &l, budget, stop)?
                    && holds_ball(body, run, &l, scale, bend_of, budget, stop)?))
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
            beyond: end_reach(body, run, vertex, &l, scale, budget, stop)?,
            capped: rims.rolls_to_end(run.at_vertex(body, vertex), vertex),
            cut: end_cut(body, run, vertex, rims),
            owed: l.owed_along(),
        };
        // the gate above holds: the ball rolls on over the seam, and a piece the march does
        // not build is refused by name, as a join's is
        let refused = TraceError::RollOn {
            edge: run.lead(),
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

/// Whether face `f` lies on a net.
fn on_net(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)))
}

/// Row `PF1157`: the smooth crossings the march read itself on run `k` of `t` part way along
/// its link, at an end of the run no other link meets (the chain ends there), each with its
/// piece rolled on over the seam to the run's end ([`Toward::End`]): the same roll-on as
/// [`onto_ends`]' for a rail whose crossing the march left unread (the pin's recovery after
/// the trace, `Recovery::segments`, does not ask which). The pieces the march does not build
/// whole are left to [`roll_on`] as before. Row `PF8645`: so does the crossing of a seam at the
/// end's vertex before the cap of an End at a smooth vertex ([`before_cap`]), where the march
/// read it (the rolled-onto face a net). `touch_owed` is set where such a piece, refused
/// before, lies on a net ([`Plan::touch_owed`]).
#[allow(clippy::too_many_arguments)]
fn read_onto_ends(
    body: &Brep,
    ask: usize,
    t: &Trace,
    k: usize,
    ls: &[Leave],
    (tol, scale): (f64, f64),
    bend_of: &BTreeMap<EdgeId, Bend>,
    rims: &crate::closed::Rims<'_>,
    touch_owed: &mut bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Leave, Run)>, PlanError> {
    let Some(run) = t.runs().get(k) else {
        return Ok(Vec::new());
    };
    let vertices = stretch_ends(body, run.pieces())?;
    let mut out = Vec::new();
    for l in ls.iter().filter(|l| l.smooth()) {
        let Some(&vertex) = vertices.get(l.end()) else {
            continue;
        };
        let mut met = false;
        for (j, other) in t.runs().iter().enumerate() {
            met |= j != k && stretch_ends(body, other.pieces())?.contains(&vertex);
        }
        if met {
            continue;
        }
        // row PF8645: the rollover before the cap of an End at a smooth vertex, where the
        // march read the crossing itself (the foot's round a net): [`onto_ends`]' first gate
        let to_cap = rims.rolls_to_end(run.at_vertex(body, vertex), vertex)
            && before_cap(body, run, vertex, l);
        let held = mid_link(body, run, vertex, l, budget, stop)?
            && holds_ball(body, run, l, scale, bend_of, budget, stop)?;
        if !to_cap && !held {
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
            beyond: end_reach(body, run, vertex, l, scale, budget, stop)?,
            capped: rims.rolls_to_end(run.at_vertex(body, vertex), vertex),
            cut: end_cut(body, run, vertex, rims),
            owed: l.owed_along(),
        };
        if let Some(piece) =
            crate::trace::roll_on_to_end(body, run, at, l.edge(), tol, scale, budget, stop)
                .map_err(|cause| PlanError::trace(ask, cause))?
        {
            *touch_owed |= !held && on_net(body, l.onto());
            out.push((*l, piece));
        }
    }
    Ok(out)
}

/// Row `PF953`: whether the chain of the round of `run` ends at `v` as a free end the pin
/// merges: no other asked edge there, an edge at `v` splits one of the round's supports (its
/// two faces on one surface), and the pin's corner reading gives the global merge
/// ([`EndSides::merges`]): the round is cut by the faces round the vertex, the split's face
/// among them being the support a rail rolls on to ([`splits`]). Where the rail meets the split
/// no sooner than on the edge's last section (row `PF9234`: the split runs in that section, as
/// the step's does across the cove's edge), nothing of the edge is left to roll on over it: the
/// face across is an end face there, cut along the rail's own curve run on
/// (`geom::Ctx::runs_on_rail`). The structural tests come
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
    let e = run.at_vertex(body, v);
    let Some(&mine) = bend_of.get(&e) else {
        return Ok(Retried::clean(false));
    };
    let others = others_at(body, v, &[(e, Reach::of_run(run))])?;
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
    ahead_of_cap(body, run, v, l).is_some_and(|ahead| ahead.lo > body.resolution().approx().mm())
}

/// Row `PF1157`: whether the smooth crossing `l` of a rail of `run` is a roll-on part way
/// along the link toward its open end `v` (the pin's `Recovery::segments`): the seam crossed
/// is not at `v`, it lies between two surfaces (a seam of one surface is no roll-on), and the
/// crossing lies short of the End's plane through `v`, so the ball rolls on over it onto the
/// face beyond before the cap.
fn mid_link(
    body: &Brep,
    run: &Run,
    v: VertexId,
    l: &Leave,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    if body.edge(l.edge()).is_none_or(|g| g.ends().contains(&v)) {
        return Ok(false);
    }
    let from = run.faces().get(l.rail()).and_then(|&f| body.face(f));
    if from.is_none_or(|f| {
        body.face(l.onto())
            .is_none_or(|g| g.surface() == f.surface())
    }) {
        return Ok(false);
    }
    let tol = body.resolution().approx().mm();
    Ok(
        ahead_of_cap(body, run, v, l).is_some_and(|ahead| ahead.lo > tol)
            || inside_end_faces(body, run, v, l, tol, budget, stop)?,
    )
}

/// Rows `PF4360` (the pin's #31876, `support_plan`), `PF11516`: whether the smooth crossing `l`
/// of a rail of `run` lies short of the end faces at `v` where the end faces cut the round there:
/// the faces at `v` other than the run's own, each a plane or a cylinder with the crossing on its
/// material side by more than `tol`, and the run coming to it from that side. An end face slanted
/// to the edge leaves a rail's crossing behind the End's plane square to the edge
/// ([`ahead_of_cap`]) while the ball still rolls on over the seam before the end face cuts it. A
/// NURBS face is the plane or cylinder all of it is proved to be ([`crate::flat::whole_wall`]),
/// held `tol` farther off.
///
/// The run comes to an end face from its material side where the edge's enclosed direction back
/// along the run is against every normal the face itself has at `v`. A wall the run stands on it
/// comes to from outside: a crossing behind that wall is past the round's end, not short of it.
/// Where the side is not shown, the crossing is not held.
///
/// Every section between the run's end and the crossing must be on that side too
/// ([`section_clear`]): a run carried on past a hole's wall leaves the material there and is
/// outside the hole again beyond it, where the wall no longer cuts it short.
#[allow(clippy::too_many_arguments)]
fn inside_end_faces(
    body: &Brep,
    run: &Run,
    v: VertexId,
    l: &Leave,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let (Some(into), Some(at), Some(acc)) = (
        crate::end_tight::into_run(body, run.at_vertex(body, v), v),
        body.vertex(v).map(|x| lifted(x.point())),
        Accuracy::new(Length::from_mm(tol)),
    ) else {
        return Ok(false);
    };
    let Some(cut) = end_faces(body, run, v, l, budget, stop)? else {
        return Ok(false);
    };
    let from_inside = |out: Vec3<Ivl>| out.dot(into).hi < 0.0;
    for (f, inward) in cut {
        let Some(face) = body.face(f) else {
            return Ok(false);
        };
        let net = matches!(face.surface(), Surface::Nurbs(_));
        crate::flat::pay_wall(face, budget, stop)?;
        // the net's own normal: the plane's or cylinder's is only near it
        if net
            && !crate::flat::normal_at(face, v, budget, stop)?
                .is_some_and(|n| from_inside(if inward { -n } else { n }))
        {
            return Ok(false);
        }
        let Some(surface) = crate::flat::whole_wall(face, acc, budget, stop)? else {
            return Ok(false);
        };
        let clear = if net { 2.0 * tol } else { tol };
        let p = lifted(l.point());
        let wall = match &surface {
            Surface::Plane(_) => EndPlane::of(&surface, inward)
                .filter(|end| {
                    from_inside(end.normal) && end.is_past(p, stands_within(run, l), clear)
                })
                .map(|end| SectionWall::Plane {
                    origin: end.origin,
                    out: end.normal,
                }),
            Surface::Cylinder(c) => {
                let (origin, axis) = (c.frame().origin(), (*c.frame().z()).map(Ivl::from));
                let radius = c.radius().mm();
                // the surface's normal is out of the material but where the face looks inward
                let within = (c.sense() == Sense::Forward) != inward;
                let off =
                    (p - lifted(origin)).cross(axis).norm() / axis.norm() + stands_within(run, l);
                let short = if within {
                    (off + Ivl::from(clear)).hi < radius
                } else {
                    (off - Ivl::from(clear)).lo > radius
                };
                // square to the axis and away from it, of any length
                let away = axis.cross((at - lifted(origin)).cross(axis));
                (short && from_inside(if within { away } else { -away })).then_some(
                    SectionWall::Cylinder {
                        origin,
                        axis,
                        radius,
                        within,
                    },
                )
            }
            _ => None,
        };
        let Some(wall) = wall else {
            return Ok(false);
        };
        if !section_clear(body, run, l, &wall, clear, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The way back into `run` at the crossing `l`, of any length: every value the spine's first
/// derivative has over the crossing's stretch, turned from the end `l` is past.
fn back_along(run: &Run, l: &Leave) -> Vec3<Ivl> {
    let [a, b] = l.t();
    let spine = run.blend().spine();
    let [d] = spine
        .jet_over::<1>(Ivl::new(a.min(b), a.max(b)), Approach::Above)
        .d;
    if l.end() == 1 { -d } else { d }
}

/// The half space a section on the material's side of `wall` must be in to be on the side the
/// run comes to it from, by the way `back` into the run: behind the plane itself, or on the one
/// side of a cylinder's axis, where the distance from it falls into the run (the wall is outside of
/// the material) or grows (it is a hole's). A point carried along a line crosses either wall's
/// height once each way, so this tells the near side of a hole from the far one there. `None`
/// where the way is not against the plane.
fn near_side(wall: &SectionWall, back: Vec3<Ivl>) -> Option<SectionWall> {
    match *wall {
        SectionWall::Plane { out, .. } => (out.dot(back).hi < 0.0).then_some(*wall),
        SectionWall::Cylinder {
            origin,
            axis,
            within,
            ..
        } => {
            let square = axis.cross(back.cross(axis));
            Some(SectionWall::Plane {
                origin,
                out: if within { square } else { -square },
            })
        }
    }
}

/// The plane of an end face, as [`end_planes`] reads it.
struct EndPlane {
    /// A point the face's plane goes through.
    origin: Point3,
    /// The frame's axis out of the material: square to the face within rounding only, which
    /// far from the origin is a distance.
    out: Vec3,
    /// Out of the material and square to the plane the face's points are on (row `PF7319`):
    /// the cross product of its stored axes, enclosed, of about unit length.
    normal: Vec3<Ivl>,
}

impl EndPlane {
    /// The plane of `surface`, its normal turned round where `flip`; `None` for any other kind.
    fn of(surface: &Surface, flip: bool) -> Option<Self> {
        let Surface::Plane(plane) = surface else {
            return None;
        };
        // a plane has one normal: any place gives it
        let normal = surface.normal_over(Extent2d::from_point(Point2::ORIGIN)?)?;
        let out = *plane.normal(Point2::ORIGIN);
        Some(Self {
            origin: plane.frame().origin(),
            out: if flip { -out } else { out },
            normal: if flip { -normal } else { normal },
        })
    }

    /// Whether the plane lies past every place within `stands` of `p` along it, by more than
    /// `tol`: the distances are taken times the normal's length.
    fn is_past(&self, p: Vec3<Ivl>, stands: Ivl, tol: f64) -> bool {
        let height = (p - lifted(self.origin)).dot(self.normal);
        (height + (stands + Ivl::from(tol)) * self.normal.norm()).hi < 0.0
    }
}

/// The end faces at `v` of `run`, as [`inside_end_faces`] reads them: the faces there other
/// than the run's own and the one `l` rolls onto, each with whether its surface's normal points
/// into the material; `None` where there are none.
fn end_faces(
    body: &Brep,
    run: &Run,
    v: VertexId,
    l: &Leave,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(FaceId, bool)>>, PlanError> {
    let [a, b] = run.faces();
    faces_round(body, v, [a, b, l.onto()], budget, stop)
}

/// The faces at `v` but `skip`, each once in the order its edges give them, with whether its
/// surface's normal points into the material; `None` where there are none.
// perf: PF11516: one unit for each edge at the vertex and each of its fins, before it is read
fn faces_round(
    body: &Brep,
    v: VertexId,
    skip: [FaceId; 3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(FaceId, bool)>>, PlanError> {
    let mut step = || -> Result<(), PlanError> {
        budget.charge(1)?;
        Ok(stop.check()?)
    };
    let (mut cut, mut seen) = (Vec::new(), BTreeSet::from(skip));
    for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
        step()?;
        for fin in e.fins() {
            step()?;
            if !seen.insert(fin.face) {
                continue;
            }
            let Some(face) = body.face(fin.face) else {
                return Ok(None);
            };
            let inward = face.shell(FaceSide::Front).region().is_solid();
            cut.push((fin.face, inward));
        }
    }
    Ok((!cut.is_empty()).then_some(cut))
}

/// The plane face `f` is all over: its own, or the one a net is proved within the body's tolerance
/// of ([`crate::flat::whole_wall`]), so a spline copy of a part is read as the part is (row
/// `PF14411`); `None` for any other face. With it how far the face may stand off it. Beside a chamfer
/// by setbacks only a face that is a plane as it is counts: with the reach, such a chamfer over a small
/// bevel is refused on plain faces, and on a spline copy it builds without.
fn plane_of(
    body: &Brep,
    run: &Run,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, f64)>, PlanError> {
    let tol = body.resolution().approx().mm();
    let (Some(face), Some(acc)) = (body.face(f), Accuracy::new(Length::from_mm(tol))) else {
        return Ok(None);
    };
    let net = matches!(face.surface(), Surface::Nurbs(_));
    if net && run.blend().size().from_edge() {
        return Ok(None);
    }
    let off = if net { tol } else { 0.0 };
    crate::flat::pay_wall(face, budget, stop)?;
    let wall = crate::flat::whole_wall(face, acc, budget, stop)?;
    Ok(wall
        .filter(|s| matches!(s, Surface::Plane(_)))
        .map(|s| (s, off)))
}

/// [`end_faces`]' planes, each with how far its face may stand off it; `None` where one is not a
/// plane ([`plane_of`]).
fn end_planes(
    body: &Brep,
    run: &Run,
    v: VertexId,
    l: &Leave,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(EndPlane, f64)>>, PlanError> {
    let Some(cut) = end_faces(body, run, v, l, budget, stop)? else {
        return Ok(None);
    };
    let mut planes = Vec::with_capacity(cut.len());
    for (f, inward) in cut {
        let Some((surface, off)) = plane_of(body, run, f, budget, stop)? else {
            return Ok(None);
        };
        let Some(plane) = EndPlane::of(&surface, inward) else {
            return Ok(None);
        };
        planes.push((plane, off));
    }
    Ok(Some(planes))
}

/// Row `PF4949` (the pin's #29742): the one end face that cuts the round of `run` at its end
/// `v` ([`crate::runout::runs_out_onto`]: the vertex's two other edges, each between a face
/// of the run and that face). A piece rolled on toward such an end runs on past the vertex as
/// far as the run did, until its rolled-on rail leaves the face beyond across the end face:
/// where that face leans to the edge, the ball at the edge's end touches it short of the end
/// face. The piece is judged once its leaves are read ([`cut_short`]). `None` at an End at a
/// smooth vertex, whose cap ends both rails on its own plane, and at a closed edge's vertex.
fn end_cut(body: &Brep, run: &Run, v: VertexId, rims: &crate::closed::Rims<'_>) -> Option<FaceId> {
    // a closed edge has no end of its own at `v`
    if rims.rolls_to_end(run.at_vertex(body, v), v)
        || crate::runout::end_at(body, run.at_vertex(body, v), v).is_none()
    {
        return None;
    }
    crate::runout::runs_out_onto(body, v, run.at_vertex(body, v), &run.faces())
}

/// Row `PF4949`: whether `piece`, rolled on over seam `s` toward an end that end face `f` cuts
/// ([`end_cut`]) and ended where its rolled-on rail left its face, with leaves `read`, is the
/// whole piece to that end. The march counts it whole on that exit alone, wherever it is and
/// whether the ball then ran on or stalled; here the exit is read: it must be onto `f` (or
/// through `f`'s own corner, [`end_face_corner`]), and the kept rail must meet `f` on the
/// traced interval ([`crate::runout::cut_on_trace`]).
///
/// A piece whose kept rail left its face there too is whole by that: it is a free end's (row
/// `PF953`), which the march ends only once both rails are off, and is not judged here.
///
/// # Errors
///
/// [`TraceError::RollOn`] where it is not: at the seam the rail left across where that is
/// another smooth one (the ball would roll on once more), else at `s`'s own, whose piece leaves
/// a face or stops short of the end; the budget's and the stop's.
#[allow(clippy::too_many_arguments)]
fn cut_short(
    body: &Brep,
    piece: &Run,
    read: &[Leave],
    s: &Seam,
    f: FaceId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TraceError> {
    let (v, end) = (s.at.vertex, s.at.end);
    let kept = 1 - s.at.rail;
    let kept_end = piece.ends().get(kept).and_then(|e| e.get(end)).copied();
    if matches!(kept_end, Some(TraceEnd::Boundary { .. })) {
        return Ok(());
    }
    let refused = |boundary, face| TraceError::RollOn {
        edge: piece.lead(),
        boundary,
        face,
    };
    let Some(l) = read
        .iter()
        .find(|l| l.rail() == s.at.rail && l.end() == end)
    else {
        return Ok(());
    };
    if end_face_corner(body, piece, l, v).unwrap_or_else(|| l.onto()) != f {
        return Err(if l.smooth() {
            refused(l.edge(), l.onto())
        } else {
            refused(s.boundary, s.at.onto)
        });
    }
    if crate::runout::cut_on_trace(body, piece, kept, (f, v, end), tol, budget, stop)? {
        Ok(())
    } else {
        Err(refused(s.boundary, s.at.onto))
    }
}

/// Row `PF4360` (the pin's #31876, `support_plan`'s walk past a transfer): where the piece
/// past the smooth crossing `l` of `run` toward its end `v` stands on two planes (the face
/// the run keeps and the face `l` rolls onto) and every end face there is a plane
/// ([`end_planes`]), the piece's centre line (the planes' offsets' intersection, forward
/// toward `v`) and how far along it from the run's ball at the crossing the ball stands past
/// every end plane by its size and the tolerance: the pin's last piece runs on to the section
/// a radius past the bound. `None` elsewhere, or where the line never passes an end plane.
fn end_reach(
    body: &Brep,
    run: &Run,
    v: VertexId,
    l: &Leave,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Vec3)>, PlanError> {
    let Some(planes) = end_planes(body, run, v, l, budget, stop)? else {
        return Ok(None);
    };
    let Some(&kept) = run.faces().get(1 - l.rail().min(1)) else {
        return Ok(None);
    };
    let (Some((kept, _)), Some((onto, _))) = (
        plane_of(body, run, kept, budget, stop)?,
        plane_of(body, run, l.onto(), budget, stop)?,
    ) else {
        return Ok(None);
    };
    Ok(reach_on(body, run, &planes, [&kept, &onto], l, scale))
}

/// [`end_reach`] with the planes read: the piece stands on `walls`.
fn reach_on(
    body: &Brep,
    run: &Run,
    planes: &[(EndPlane, f64)],
    walls: [&Surface; 2],
    l: &Leave,
    scale: f64,
) -> Option<(f64, Vec3)> {
    let tol = body.resolution().approx().mm();
    let [kept, onto] = walls.map(|s| match s {
        Surface::Plane(p) => Some(*p.normal(Point2::new(0.0, 0.0))),
        _ => None,
    });
    let line = kept?.cross(onto?);
    let blend = run.blend();
    let [a, b] = l.t();
    let t0 = 0.5 * (a + b);
    let [r0, r1] = blend.supports();
    let station = blend
        .station_from(t0, [r0.rail().point(t0), r1.rail().point(t0)])
        .ok()?;
    let ahead =
        blend.spine().jet::<1>(t0, Approach::Above).d[0] * if l.end() == 1 { 1.0 } else { -1.0 };
    let d = *line.normalized()?;
    let d = if d.dot(ahead) < 0.0 { -d } else { d };
    let c0 = station.centre();
    let mut length: f64 = 0.0;
    for (EndPlane { origin: o, out, .. }, off) in planes {
        let rate = d.dot(*out);
        if rate <= 0.0 {
            return None;
        }
        length = length.max((scale + tol + off - (c0 - *o).dot(*out)) / rate);
    }
    (length > 0.0).then_some((length, d))
}

/// How many times [`section_clear`] halves a stretch between two breaks of the spine. The sections
/// are nearest the wall at one end of it, the crossing, so only the pieces there are halved often;
/// [`CLEAR_PIECES`] bounds the work.
const CLEAR_HALVINGS: usize = 20;

/// The most pieces [`section_clear`] tries to enclose in all; the spine's breaks are listed before.
const CLEAR_PIECES: usize = 256;

/// How many steps from the end to the crossing [`section_clear`] reads under `Proofs::Sample`.
const CLEAR_STEPS: usize = 8;

/// Row `PF4360` (the pin's `seam_cut`, its G6 and run-out gates): whether every section of
/// `run` from its edge's end to the crossing `l` lies wholly on the material's side of the end
/// face's `wall` by more than `tol`. An end face that cuts one of them, or passes within the
/// tolerance of it, ends the round before its ball rolls on over the seam, and nothing is
/// rolled on. That holds for a spine of any kind: the sections between are one family, so where
/// none reaches the wall none has passed it (row `PF11516`).
///
/// The section is the run's own, of any kind, in the plane it lies in: the feet's radii, which
/// need not be square to the spine ([`scx_surface::blend::Blend::section_behind_over`]).
///
/// The decision site [`Owed::EndReads`]: shown over the whole stretch on one branch of
/// stations, piece by piece, and `false` where a piece is not enclosed after
/// [`CLEAR_HALVINGS`] or the whole takes more than [`CLEAR_PIECES`]; under `Proofs::Sample` read at [`CLEAR_STEPS`] steps and at the crossing's
/// middle, where the way into the run must be from the wall's near side too ([`near_side`]).
// perf: PF11516: one unit a section or a piece tried, before it is, at most `CLEAR_PIECES` pieces. The list of
// the spine's breaks is made first, its pieces and knots counted in blocks as they are read; only for a
// crossing past the end's plane that every cheaper test has let through
fn section_clear(
    body: &Brep,
    run: &Run,
    l: &Leave,
    wall: &SectionWall,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let blend = run.blend();
    let Ok((_, over)) = run.along(body).and_then(|e| e.curve(body)) else {
        return Ok(false);
    };
    let end = if l.end() == 1 { over[1] } else { over[0] };
    let [a, b] = l.t();
    let (lo, hi) = (a.min(b).min(end), a.max(b).max(end));
    let mut paid = |n: usize| crate::flat::pay(n as u64, budget, stop);
    if ends_read(run.proofs()).is_some() {
        paid(1)?;
        let clear = station_at(blend, 0.5 * (a + b)).is_some_and(|mid| {
            blend.section_behind(&mid, wall, tol)
                && near_side(wall, back_along(run, l))
                    .is_some_and(|near| blend.section_behind(&mid, &near, 0.0))
        });
        if !clear {
            return Ok(false);
        }
        for i in 0..=CLEAR_STEPS {
            paid(1)?;
            let t = lo + (hi - lo) * (i as f64 / CLEAR_STEPS as f64);
            if !station_at(blend, t).is_some_and(|s| blend.section_behind(&s, wall, tol)) {
                return Ok(false);
            }
        }
        return Ok(true);
    }
    clear_over(blend, [lo, hi], wall, tol, budget, stop)
}

/// The station of `blend` at `t` its rails' own points lead to.
fn station_at(blend: &scx_surface::blend::Blend, t: f64) -> Option<scx_surface::blend::Station> {
    let [r0, r1] = blend.supports();
    blend
        .station_from(t, [r0.rail().point(t), r1.rail().point(t)])
        .ok()
}

/// Whether every section of `blend` over `[lo, hi]` is shown on the material's side of `wall` by
/// more than `tol` ([`section_clear`]'s proof).
fn clear_over(
    blend: &scx_surface::blend::Blend,
    [lo, hi]: [f64; 2],
    wall: &SectionWall,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let mut paid = |n: usize| crate::flat::pay(n as u64, budget, stop);
    // a stretch of one value is widened: the enclosure is over a stretch
    let (lo, hi) = if lo < hi {
        (lo, hi)
    } else {
        (lo.next_down(), hi.next_up())
    };
    let mut from = lo;
    let mut pieces = Vec::new();
    let breaks = blend.spine().breaks_walked(lo, hi, &mut paid)?;
    if breaks.len() >= CLEAR_PIECES {
        return Ok(false);
    }
    for t in breaks.into_iter().chain([hi]) {
        pieces.push(([from, t], CLEAR_HALVINGS));
        from = t;
    }
    let mut left = CLEAR_PIECES;
    while let Some(([a, b], halvings)) = pieces.pop() {
        if left == 0 {
            return Ok(false);
        }
        left -= 1;
        paid(1)?;
        let m = 0.5 * (a + b);
        let (Some(first), Some(mid), Some(last)) = (
            station_at(blend, a),
            station_at(blend, m),
            station_at(blend, b),
        ) else {
            return Ok(false);
        };
        // a section that is not behind the wall in `f64` is not shown to be by halving
        if ![&first, &mid, &last]
            .into_iter()
            .all(|s| blend.section_behind(s, wall, tol))
        {
            return Ok(false);
        }
        if blend.section_behind_over([a, b], &mid, [&first, &last], wall, tol) {
            continue;
        }
        if halvings == 0 || !(a < m && m < b) {
            return Ok(false);
        }
        pieces.extend([([a, m], halvings - 1), ([m, b], halvings - 1)]);
    }
    Ok(true)
}

/// Whether the face the crossing `l` rolls onto holds a ball of radius `scale` there: it
/// curves no tighter than the ball on the ball's side (inside the material for a convex
/// edge, outside for a concave one). A round of the ball's own radius holds it in one place only,
/// where nothing rolls. Where it does not, the part-way roll is not planned: two rounds trim each
/// other ([`crate::crease::over_round`], row `PF12262`, `run_out`
/// `a_rail_leaving_partway_onto_a_smaller_round_is_trimmed_by_it`), any other is refused past its fit as the pin does (row `PF1143`).
///
/// The decision site [`Owed::EndReads`] (row `PF7319`): shown everywhere the crossing may be
/// ([`crate::end_tight::holds_ball`]), and not held where it is not shown; under
/// `Proofs::Sample` read in `f64` at one foot, as the pin reads it. A face that reading finds
/// too tight is not held in any mode: the answer that permits nothing needs no proof.
fn holds_ball(
    body: &Brep,
    run: &Run,
    l: &Leave,
    scale: f64,
    bend_of: &BTreeMap<EdgeId, Bend>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let bend = bend_of.get(&run.lead());
    let (Some(face), Some(&bend)) = (body.face(l.onto()), bend) else {
        return Ok(false);
    };
    let s = face.surface();
    budget.charge(1)?;
    let inv = match s.invert(l.point(), None, None, budget, stop) {
        Ok(inv) => inv,
        Err(scx_surface::SurfaceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(scx_surface::SurfaceError::Stopped) => return Err(PlanError::Stopped),
        // no foot: not shown to hold the ball
        Err(_) => return Ok(false),
    };
    let uv = inv.foot().at;
    let j = s.jet::<1>(uv, [Approach::Above, Approach::Above]);
    let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
        return Ok(false);
    };
    let Some(n) = su.cross(sv).normalized() else {
        return Ok(false);
    };
    let to = if crate::end_tight::ball_along(&face, bend) {
        *n
    } else {
        -*n
    };
    let bends = crate::trace::curvature_toward(s, uv, to);
    let held = bends <= 0.0 || 1.0 / bends - scale > body.resolution().approx().mm();
    // perf: the answer `false` permits nothing, so the proof, which would halve
    // cells to its limit there, is asked only where the read says it holds
    if !held || ends_read(run.proofs()).is_some() {
        return Ok(held);
    }
    Ok(crate::end_tight::holds_ball(
        body,
        l,
        scale,
        Some(&bend),
        budget,
    )?)
}

/// Whether the smooth crossing `l` of a rail of `run` lies on the End's plane at the smooth
/// vertex `v`, within the approximation tolerance: the rail reaches the seam,
/// an edge at `v`, just where the cap cuts the round (the pin's #2406 plate, whose middle
/// edge's bottom End is the plane of the front round's seam with the front face). The cap
/// ends the rail there; it does not roll on.
fn at_cap(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> bool {
    let at_v = |x: EdgeId| body.edge(x).is_some_and(|g| g.ends().contains(&v));
    at_v(l.edge()) && on_the_cap(body, run, v, l)
}

/// Whether the leave `l` of a rail of `run` lies on the plane through `v` square to the run's
/// edge, within the approximation tolerance.
fn on_the_cap(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> bool {
    ahead_of_cap(body, run, v, l)
        .is_some_and(|ahead| ahead.mag() <= body.resolution().approx().mm())
}

/// Row PF4311: whether the stall of `run`'s march toward its end `end` at the vertex `v`
/// ([`crate::trace::Run::stall`]) lies past the End's cap there, every rail that left its
/// face toward that end having left it on the End's cap or past it: not before the held
/// cap's plane, or the plane square to the edge at `v` where the cap is square
/// ([`within_cap`], to the approximation tolerance) across an edge at `v`,
/// onto a face that holds `v`, read in `ls`. The End's cap through the vertex and those
/// leaves cuts the round there, so the march past it is not part of the round and its stall
/// settles nothing: the pin's End caps the round there and drops its trace past the cap
/// (F21's rounds on F20's chamfers: each chamfer-side rail reaches the seam with the next
/// chamfer at the square plane through the rim's corner (E134), or 0.0245 mm before it
/// (E130 at V92, where the held cap passes through that leave), the pin's triangular cap
/// through the vertex, `make_end_at_smooth_vertex` / `create_end_cap_patch`).
fn stall_capped(body: &Brep, run: &Run, ls: &[Leave], end: usize, v: VertexId) -> bool {
    let Some(stall) = run.stall(end) else {
        return false;
    };
    let TraceError::Stalled { t: at, .. } = stall else {
        return false;
    };
    let tol = body.resolution().approx().mm();
    let outward = if end == 0 { -1.0 } else { 1.0 };
    let Some(point) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return false;
    };
    // the held cap's normal out through the vertex: a leave before the square plane counts
    // only as far back as the held plane, which passes through the rails' ends; a read whose
    // foot was refused (a pin retry) settles nothing
    let Some(held) = crate::corner::held_out(body, run, v) else {
        return false;
    };
    let mut left = 0;
    for rail in 0..2 {
        let boundary = run
            .ends()
            .get(rail)
            .and_then(|e| e.get(end))
            .is_some_and(|e| matches!(e, TraceEnd::Boundary { .. }));
        if !boundary {
            continue;
        }
        left += 1;
        let on_plane = ls.iter().any(|l| {
            l.rail() == rail
                && l.end() == end
                && body.edge(l.edge()).is_some_and(|g| g.ends().contains(&v))
                && face_holds(body, l.onto(), v)
                && ahead_of_cap(body, run, v, l).is_some_and(|ahead| {
                    let held = held.map(|m| past_held(run, l, point, m));
                    within_cap(ahead, held, tol)
                })
                && l.t().iter().all(|&t| (at - t) * outward > 0.0)
        });
        if !on_plane {
            return false;
        }
    }
    left > 0
}

/// Row PF4311, in the pin's order: whether ask `ask`'s asked ball on `run`'s edge is refused
/// too large before any run is traced, an End's rail running past its side edge's far end at
/// that ball (the pin's `fit_of_end_past_side_edges`, asked in `refuse_irregular_balls`
/// before the corners are built; scx's decision site `StallFit` names a stalled trace by it,
/// [`crate::insert::ends_past_side_before_trace`]). The pin sizes that End before it caps
/// anything, so a stall such a fit names is not settled by the End's cap ([`stall_capped`]):
/// it is refused, and named, as the stall it is (pt-2ed1184276428415, until row PF7410 left
/// its link's end undecided before any march).
///
/// perf: the fit is read only for a stall [`stall_capped`] would settle; F21's two (not
/// measured apart).
fn stall_named_too_large(
    body: &Brep,
    asks: &[BlendAsk],
    ask: usize,
    run: &Run,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    for e in run.pieces().iter() {
        match crate::insert::ends_past_side_before_trace(body, asks, ask, e, budget, stop) {
            Ok(None) => {}
            Ok(Some(_)) => return Ok(true),
            Err(crate::InsertError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
            Err(crate::InsertError::Stopped) => return Err(PlanError::Stopped),
            // a fit not read names nothing: the cap stands
            Err(_) => return Ok(false),
        }
    }
    Ok(false)
}

/// Row `PF7178`: whether run `k`'s rails leave toward its end `end` at `v`, every smooth
/// crossing there onto a face the next link's run at `v` lies on: each rolls on to that run
/// ([`roll_on`]'s piece from the crossing to the join, refused by name where it does not reach
/// it), so a stall of the march past them is no part of the round.
///
/// # Errors
///
/// The budget's and the stop's ([`NextRuns::apart`]).
fn all_onto_next(
    next_runs: &mut NextRuns<'_>,
    k: usize,
    ls: &[Leave],
    end: usize,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let mut any = false;
    for l in ls.iter().filter(|l| l.end() == end) {
        if !l.smooth() || (next_runs.apart(k, l.onto(), v, |_, _| true, budget, stop)?).is_none() {
            return Ok(false);
        }
        any = true;
    }
    Ok(any)
}

/// Row PF2414: whether the smooth crossing `l` of a rail of `run` is cut by the cap at `v`,
/// where the chain ends (no other run's edge meets `v`): the crossing lies on the End's plane
/// ([`at_cap`]), so the rail reaches its seam just where the cap cuts the round and nothing
/// rolls on, whatever the edge beyond `v` does. The pin's End at a smooth vertex finds the
/// rail's end on the End's plane on its own face (#2406, `end_awaits_rollover`) and caps
/// there: a line rounded alone into a hollow arc builds the capped closed form
/// `V - (1 - pi / 4) r^2 L`, and the elliptic quarter's rim rounded alone builds its cap.
/// So too where the edge beyond `v` turns into the face it shares with the run (Brett D166, row
/// `PF9234`) of a blend that stops at its edge's end ([`Run::stops`]). By the rule before it not there,
/// where that edge turns toward the round's side ([`run_on_leaves`]: an earlier round's end arc, the
/// face across that round): there the ball rolls over onto it and the cap does not hold (the pin
/// rounds a box's side edge after its front edge's round by rolling over, and refuses the
/// curvature-continuous round there,
/// `every-fillet-after-fillet-curvature-front-then-side-r3-partial-chain`).
fn capped_at_end(
    body: &Brep,
    runs: &[Run],
    run: &Run,
    v: VertexId,
    l: &Leave,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    Ok(at_cap(body, run, v, l) && cap_holds(body, runs, run, v, budget, stop)?)
}

/// Whether the chain ends at `v` (no other run's edge meets it) and the End's cap there, the
/// plane square to the edge of `run`, holds: no edge beyond `v` turns the round out of the
/// part. That is shown of each edge there, which turns away from `run`'s or keeps the round in
/// the part ([`run_on_shown`]): one of which neither is shown permits no cap (the site
/// [`Owed::EndReads`]; its Sample arm reads both in `f64`).
fn cap_holds(
    body: &Brep,
    runs: &[Run],
    run: &Run,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    for other in runs {
        if !run.pieces().meets(other.pieces()) && stretch_ends(body, other.pieces())?.contains(&v) {
            return Ok(false);
        }
    }
    if run.stops() {
        // a blend stops at the end of the edge picked, whatever the edges beyond do (Brett D166)
        return Ok(true);
    }
    let e = run.at_vertex(body, v);
    let sin = crate::corner::PIN_TANGENCY_SIN;
    let read = ends_read(run.proofs()).is_some();
    for o in others_at(body, v, &[(e, Reach::of_run(run))])? {
        // an edge that turns away takes no round on
        let turns = if read {
            !continues_at(body, e, o, v)
        } else {
            is_closed(body, o)? || crate::end_tight::turns_at(body, e, o, v, sin)
        };
        if !turns && run_on_shown(body, v, (e, o), run, budget, stop)? != Some(false) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Row `PF7176`: whether the smooth crossing `l` of a rail of `run` lies past the End's cap at
/// `v`: the End there is the one at a smooth vertex, as the corner decides it ([`end_at`]:
/// no free edge at `v`, then [`at_smooth_end`] on the whole ask, `size` the ask's), so the
/// round is cut by the plane square to its edge before its rail reaches the seam: the rail
/// stays on its face to the End, whichever face the march past the End crosses onto. The pin's
/// End drops its trace past the cap (`make_end_at_smooth_vertex`). At any other end the end
/// faces cut the round, which can be past that plane, and the crossing is the rail's own. Nor
/// is this asked of a crossing onto a round the same blend's first pass made ([`plan_beside`]):
/// the ball rolls on round it. Not
/// where the cap is held off that plane by a leaning crease and the crossing is not past it
/// too, or the hold is not read ([`crate::corner::held_out`]).
#[allow(clippy::too_many_arguments)]
fn past_the_cap(
    body: &Brep,
    run: &Run,
    l: &Leave,
    v: VertexId,
    size: (f64, Reach),
    (bend_of, earlier): (&BTreeMap<EdgeId, Bend>, Earlier<'_>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let tol = body.resolution().approx().mm();
    let past = ahead_of_cap(body, run, v, l).is_some_and(|ahead| ahead.hi < -tol);
    if !past || open_at(body, v) {
        return Ok(Retried::clean(false));
    }
    let (Some(point), Some(held)) = (
        body.vertex(v).map(scx_brep::Vertex::point),
        crate::corner::held_out(body, run, v),
    ) else {
        return Ok(Retried::clean(false));
    };
    if held.is_some_and(|m| past_held(run, l, point, m).lo <= tol) {
        return Ok(Retried::clean(false));
    }
    at_smooth_end(
        body,
        run.at_vertex(body, v),
        v,
        size,
        (bend_of, earlier),
        budget,
        stop,
    )
}

/// Row `PF12542`: whether at each end of `run` in `open`, one of whose rails has no crossing, every
/// crossing of a smooth edge comes after the turn there ([`crate::turn_first`]): the rail ends at
/// the turn, so nothing is unsettled. `ev` holds the vertices at the run's ends, and no crossing is
/// read at a `bridged` one. `None` where a crossing stays unread or comes before the turn; else the
/// vertices of those that come after it only if the ball turns there.
#[allow(clippy::too_many_arguments)]
fn all_turn_first(
    body: &Brep,
    picks: &crate::turn_first::Picks<'_>,
    run: &Run,
    ev: [VertexId; 2],
    bridged: [bool; 2],
    open: [bool; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<VertexId>>, TraceError> {
    // an end that is no turn costs no reading
    let turn = |v: VertexId| picks.turn(body, v).is_some();
    if (open.iter().zip(ev)).any(|(&open, v)| open && !turn(v)) {
        return Ok(None);
    }
    let ([b0, b1], [o0, o1]) = (bridged, open);
    let got = crate::leave::leaves_read(body, run, true, [b0 || !o0, b1 || !o1], budget, stop)?;
    let smooth: Vec<&Leave> = got.read.iter().filter(|l| l.smooth()).collect();
    let each = |end: usize, open: bool| !open || smooth.iter().any(|l| l.end() == end);
    if got.unsettled.is_some() || !each(0, o0) || !each(1, o1) {
        return Ok(None);
    }
    let mut by_ball = Vec::new();
    for l in smooth {
        let Some(&v) = ev.get(l.end()) else {
            return Ok(None);
        };
        match crate::turn_first::turns_first(body, picks, run, l, v, budget, stop)? {
            Turned::Yes => {}
            Turned::ByBall => by_ball.push(v),
            Turned::No => return Ok(None),
        }
    }
    Ok(Some(by_ball))
}

/// Row `PF12587`: whether the smooth crossing `l` of a rail of `run`, at `v` where the chain ends (no
/// other run's edge meets `v`), ends the rail there: both supports run on into faces that go on tangent and bend away
/// from the ball ([`crate::free_cap::FallsAway`]), the crossing is onto one of them, and the End is
/// the cap on the two side lines, so nothing rolls on. A chamfer by the rule before D166, or asked to run on, has no such cap.
/// Between planes and between their nets alike.
fn ends_on_side_lines(
    body: &Brep,
    runs: &[Run],
    run: &Run,
    (l, v): (&Leave, VertexId),
    (bend_of, stops_at): (&BTreeMap<EdgeId, Bend>, &dyn Fn(EdgeId, VertexId) -> bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let e = run.at_vertex(body, v);
    let Some(&bend) = bend_of.get(&e) else {
        return Ok(false);
    };
    let runs_on = run.blend().section() == Section::Chord && !stops_at(e, v);
    if runs_on || !face_holds(body, l.onto(), v) || run.faces().contains(&l.onto()) {
        return Ok(false);
    }
    for other in runs {
        stop.check().map_err(|_| PlanError::Stopped)?;
        budget.charge(1).map_err(PlanError::Exhausted)?;
        if !other.covers(e) && stretch_ends(body, other.pieces())?.contains(&v) {
            return Ok(false);
        }
    }
    let sized = |wedge| crate::free_cap::set_back(run.blend(), wedge);
    let at = crate::free_cap::FallsAway::at(body, (v, e, bend), run.faces(), sized, budget, stop)
        .map_err(|halt| match halt {
        Halt::Exhausted(x) => PlanError::Exhausted(x),
        Halt::Stopped => PlanError::Stopped,
    })?;
    Ok(at.is_some())
}

/// Row `PF5638`: whether the smooth crossing `l` of a rail of `run`, past the End's plane at
/// `v` where the chain ends (no other run's edge meets `v`), is cut by the end faces there:
/// no edge continues the round's edge at `v` along a crease ([`unasked_run_on`]: only smooth
/// seams leave `v` that way, which the pin's `continuing_edges` passes as tangential), so the
/// End is on the end face, and this rail itself crosses onto its own face beyond, which
/// continues its own end face smoothly ([`own_beyond_continues`]). The pin's End on the end
/// face runs the round on straight past `v`, its rails on their supports continued, and the
/// end faces cut it where it leaves the material; nothing rolls on (a later round of the
/// upright a setback corner leaves sharp, whose rails cross the patch's smooth joins above
/// its cusp).
fn cut_by_end_faces(
    body: &Brep,
    runs: &[Run],
    run: &Run,
    l: &Leave,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let past =
        ahead_of_cap(body, run, v, l).is_some_and(|a| a.hi < -body.resolution().approx().mm());
    if !past {
        return Ok(false);
    }
    for other in runs {
        if !run.pieces().meets(other.pieces()) && stretch_ends(body, other.pieces())?.contains(&v) {
            return Ok(false);
        }
    }
    let trace = |cause: TraceError| match cause {
        TraceError::Exhausted(x) => PlanError::Exhausted(x),
        TraceError::Stopped => PlanError::Stopped,
        cause => PlanError::Read {
            edge: run.lead(),
            cause,
        },
    };
    if unasked_run_on(body, runs, run.at_vertex(body, v), v, budget, stop)
        .map_err(trace)?
        .is_some()
    {
        return Ok(false);
    }
    own_beyond_continues(
        body,
        (run.at_vertex(body, v), Reach::of_run(run)),
        run.faces(),
        l.rail(),
        l.onto(),
        v,
        budget,
        stop,
    )
}

/// Rows `PF6408`, `PF6355`: whether the smooth crossing `l` of a rail of `run`, at `v` where
/// the chain ends (no other run's edge meets `v`), ends the rail there, the end faces cutting
/// the round, instead of rolling on. `ls` is the run's leaves. The end faces are those round
/// `v` ([`crate::corner::faces_round`]). It is so where the face crossed onto curves tighter
/// than the ball there ([`crate::end_tight::tighter_than_ball`]), so the ball does not touch it
/// past the seam, and that face cuts the round:
/// - it is the rail's own end face, wherever the crossing lies (a pocket floor's round from 4
///   to 6 that starts at 6 on the end, at 4, of the one before); or
/// - it is the face next to it, their cuts following each other
///   ([`crate::corner::end_chain`]), the crossing past the End's plane at `v` (the third law
///   round at a cube's corner: one rail crosses onto the second round, its end face, the
///   other onto the first round beside it).
///
/// Only for a ball's round ([`crate::end_tight::rolls_a_ball`]): a chamfer or a conic goes on as
/// it did.
///
/// Both readings, the tighter face and the place past the plane, are proofs over everywhere
/// the crossing may be ([`crate::end_tight`]); where one is not shown, this is `false`.
/// That no edge at `v` runs on from `e` with a cap is shown too ([`none_caps`]); where it is
/// not, Prove does not end the rail here, and Sample reads it (the site [`Owed::EndReads`]).
///
/// A flatter face beyond cuts nothing: the rail runs on over it and may never reach its end
/// face (the pin's `passes_over_its_end_face`, a wall's foot rounded past the plate's round).
///
/// Not at an End at a smooth vertex ([`at_smooth_end`]), which a cap ends, not an end face. A
/// tighter face beyond that is no end face at `v` cuts nothing there: the round is refused as
/// too large (row `PF1143`).
///
/// The pin's rule in its rollover (`fillet_solver/p2.rs`, `find_rollover_side_edge`): a rail's
/// first or last piece off its face, at an end its corner has not processed, is no rollover
/// but that corner's to cut.
#[allow(clippy::too_many_arguments)]
fn ends_on_end_faces(
    body: &Brep,
    runs: &[Run],
    run: &Run,
    ls: &[Leave],
    l: &Leave,
    v: VertexId,
    size: f64,
    (bend_of, earlier): (&BTreeMap<EdgeId, Bend>, Earlier<'_>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    if !crate::end_tight::rolls_a_ball(run) {
        return Ok(Retried::clean(false));
    }
    let e = run.at_vertex(body, v);
    let others = others_at(body, v, &[(e, Reach::of_run(run))])?;
    let Some((round, _)) = crate::corner::faces_round(body, &others, run.faces()) else {
        return Ok(Retried::clean(false));
    };
    let own = match l.rail() {
        0 => round.first(),
        1 => round.last(),
        _ => None,
    };
    let own = own == Some(&l.onto());
    let past = || crate::end_tight::past_end_plane(body, e, v, l);
    let beside = || {
        let other = ls
            .iter()
            .find(|o| o.end() == l.end() && o.rail() != l.rail())?;
        let mut onto = [l.onto(); 2];
        *onto.get_mut(other.rail())? = other.onto();
        crate::corner::end_chain(body, &others, run.faces(), onto)
    };
    if run.faces().contains(&l.onto()) || !(own || past() && beside().is_some()) {
        return Ok(Retried::clean(false));
    }
    for other in runs {
        if !other.covers(e) && stretch_ends(body, other.pieces())?.contains(&v) {
            return Ok(Retried::clean(false));
        }
    }
    if !crate::end_tight::tighter_than_ball(body, run, l, bend_of.get(&e), budget)? {
        return Ok(Retried::clean(false));
    }
    // no edge there runs on from `e` under a cap: shown, or in the site's Sample arm read as
    // the corner reads it
    let reach = Reach::of_run(run);
    if ends_read(run.proofs()).is_none() {
        let clear = others.iter().any(|o| bend_of.contains_key(o))
            || none_caps(body, e, v, &others, (reach, earlier), budget, stop)?;
        return Ok(Retried::clean(clear));
    }
    let smooth = at_smooth_end(body, e, v, (size, reach), (bend_of, earlier), budget, stop)?;
    Ok(Retried {
        value: !smooth.value,
        retried: smooth.retried,
    })
}

/// Row `PF5638` (t2 1218zzB9b): whether rail `rail` of the round on `e` (supports `supports`,
/// the rails in their order), leaving onto `onto` at `e`'s end vertex `v`, crosses onto its
/// own face beyond: `onto` is neither a support nor one of the end faces round `v`
/// ([`crate::corner::faces_round`], from rail 0's side to rail 1's), it shares one edge with
/// the end face on this rail's side (the first for rail 0, the last for rail 1), lies on
/// another surface, and continues that end face smoothly across that edge, to the pin's
/// tangency (its walk past tangent edges round the vertex, `make_nx1_corner_topology`), read
/// at the edge's middle. Or it is the next face but one, a face between the two sharing an
/// edge with each, all three round one vertex, and each edge read so (row `PF8521`: a sharp
/// edge's own patch, the part of its neighbour face and the round's). Unlike [`past_end_faces`] (rows `BL16-cove`, `PF953`), it never
/// takes the other rail's join for this rail's (a rail onto its own end face is not past it),
/// and it reads the join with two end faces as with one (no topology-only answer).
#[allow(clippy::too_many_arguments)]
fn own_beyond_continues(
    body: &Brep,
    (e, reach): (EdgeId, Reach),
    supports: [FaceId; 2],
    rail: usize,
    onto: FaceId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    if body.vertex(v).is_none() {
        return Ok(false);
    }
    let others = others_at(body, v, &[(e, reach)])?;
    let Some((round, _)) = crate::corner::faces_round(body, &others, supports) else {
        return Ok(false);
    };
    if round.contains(&onto) || supports.contains(&onto) {
        return Ok(false);
    }
    let own = match rail {
        0 => round.first(),
        1 => round.last(),
        _ => None,
    };
    let Some(&own) = own else {
        return Ok(false);
    };
    let joins = match crate::corner::shared_edge(body, own, onto) {
        Some(x) => vec![x],
        None => match crate::corner::one_between(body, own, onto, supports) {
            Some((_, xs)) => xs.to_vec(),
            None => return Ok(false),
        },
    };
    // a face beyond on the end face's own surface is a split of it, not a face that cuts
    let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    if surface(own) == surface(onto) {
        return Ok(false);
    }
    for x in joins {
        let Some(EdgeShape::Curve { interval, .. }) = body.edge(x).map(scx_brep::Edge::shape)
        else {
            return Ok(false);
        };
        match read(body, x, interval.mid(), budget, stop) {
            Ok(r) => {
                let ([n0, n1], [b0, b1]) = (r.n, r.into);
                let sin = crate::corner::PIN_TANGENCY_SIN * n0.length() * n1.length();
                if n0.cross(n1).length() > sin || b0.dot(b1) > 0.0 {
                    return Ok(false);
                }
            }
            Err(TraceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
            Err(TraceError::Stopped) => return Err(PlanError::Stopped),
            Err(_) => return Ok(false),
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
    (bend_of, earlier): (&BTreeMap<EdgeId, Bend>, Earlier<'_>),
    rims: &crate::closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let e = run.at_vertex(body, v);
    if !rims.rolls_to_end(e, v) || !cap_cuts(body, run, v, l) {
        return Ok(Retried::clean(false));
    }
    let others = others_at(body, v, &[(e, Reach::of_run(run))])?;
    let sized = (size, Reach::of_run(run));
    let found = at_smooth(body, v, e, &others, sized, (bend_of, earlier), budget, stop)?;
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

/// Whether the End's cap at the smooth vertex `v` cuts the rail of `run` where or before it
/// leaves its face at the crossing `l`, over a seam at `v`: `l` lies on the End's plane or past
/// it (rows `PF1087`, `PF117`), not before it by more than the approximation tolerance.
fn cap_cuts(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> bool {
    let at_v = |x: EdgeId| body.edge(x).is_some_and(|g| g.ends().contains(&v));
    at_v(l.edge())
        && ahead_of_cap(body, run, v, l)
            .is_some_and(|ahead| ahead.hi <= body.resolution().approx().mm())
}

/// Row `PF8727`: whether the End's cap at the smooth vertex `v` cuts the rail of `run` before it
/// reaches the crossing `l`, over a seam that is not at `v`: the rail is on its face up to the
/// cap, so nothing rolls on. A box's upright beside its rounded foot, whose two foot rounds
/// begin at different heights: the edge ends where the higher one does, and the rail on the
/// other side leaves it over that side's own, lower round. The crossing stands past the edge's
/// own end along the run, and past the cap's plane there, the square one and a held one
/// ([`crate::corner::held_out`]) alike, not before either by more than the approximation
/// tolerance.
fn cap_cuts_short_of(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> bool {
    // a pair a seam parts ends at a corner, not at a smooth vertex's cap
    let Some(e) = run.pieces().single() else {
        return false;
    };
    let (Some(edge), Some(vertex)) = (body.edge(e), body.vertex(v)) else {
        return false;
    };
    if body.edge(l.edge()).is_none_or(|g| g.ends().contains(&v)) {
        return false;
    }
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return false;
    };
    // along the run, not only by the plane: a bent edge's far part can stand behind it too
    let [lo, hi] = l.t();
    let past_end = if l.end() == 0 {
        lo.max(hi) <= interval.min()
    } else {
        lo.min(hi) >= interval.max()
    };
    let tol = body.resolution().approx().mm();
    past_end
        && ahead_of_cap(body, run, v, l).is_some_and(|ahead| ahead.hi <= tol)
        && match crate::corner::held_out(body, run, v) {
            Some(Some(m)) => past_held(run, l, vertex.point(), m).lo >= -tol,
            Some(None) => true,
            None => false,
        }
}

/// Row PF4311: whether a leave `ahead` before the plane square to the edge at the vertex
/// (positive before it, toward the round) and `held` along the held cap's outward normal
/// (`None` where the cap is the square plane) lies on the End's cap or past it: under a
/// square cap not before its plane, under a held cap between its two planes (on or before
/// the square plane, not before the held one), each to `tol`. A leave further back along the round than the cap reaches is
/// the rail's own, not the cap's. Row PF5308: a leave past the cap is cut off by it too (the
/// cap ends the round before the rail leaves its face), so it settles the stall as one on
/// the plane does: E132's chamfer rail on ruling D59's F20 leaves F54 0.132 mm past the
/// square cap at V88.
fn within_cap(ahead: Ivl, held: Option<Ivl>, tol: f64) -> bool {
    match held {
        Some(h) => ahead.lo >= -tol && h.lo >= -tol,
        None => ahead.hi <= tol,
    }
}

fn lifted(p: Point3) -> Vec3<Ivl> {
    (p - Point3::ORIGIN).map(Ivl::from)
}

/// The proof owed where the plan reads a rail's smooth crossing at a chain's end in `f64`,
/// chosen up front at the decision site [`DecisionSite::EndReads`] (row `PF7319`): under
/// [`Proofs::Sample`], as the pin does. `None` otherwise: the read is a proof. Not of the
/// site are the readings of the corner itself ([`at_smooth_end`] before the trace, row
/// `PF7593`; [`continues_at`]).
fn ends_read(proofs: Proofs) -> Option<Owed> {
    let mut owed = None;
    let read = proofs
        .fork_decision(
            DecisionSite::EndReads,
            &mut (),
            (),
            |(), ()| Ok(false),
            |(), lic, ()| sampled::ends_read(lic),
        )
        .unwrap_or_else(|never: core::convert::Infallible| match never {})
        // the plan notes it for the body ([`Plan::ends_owed`])
        .settle_with(|mark| owed = Some(mark.site().owed()));
    owed.filter(|_| read)
}

/// How far from [`Leave::point`] the crossing `l` of `run` may stand, either way, as the
/// decision site [`Owed::EndReads`] reads it: its bound where it is proved; nothing in the
/// site's Sample arm, which takes the point for the crossing.
fn stands_within(run: &Run, l: &Leave) -> Ivl {
    if ends_read(run.proofs()).is_some() {
        Ivl::from(0.0)
    } else {
        Ivl::new(-l.bound(), l.bound())
    }
}

/// How far the crossing `l` of `run` lies past the held cap's plane through `point` of normal
/// `m` ([`crate::corner::held_out`], the one the cap is built on): every value it can have,
/// `m`'s own length enclosed, as [`stands_within`] reads the crossing.
fn past_held(run: &Run, l: &Leave, point: Point3, m: Vec3) -> Ivl {
    let m = m.map(Ivl::from);
    let long = (m.x.square() + m.y.square() + m.z.square()).sqrt();
    (lifted(l.point()) - lifted(point)).dot(m) / long + stands_within(run, l)
}

/// How far the crossing `l` of a rail of `run` lies ahead of the End's plane at `v`, square
/// to the edge there, back along the run; `None` without the vertex or the edge's tangent.
///
/// The decision site [`Owed::EndReads`] (row `PF7319`): every value it can have, the crossing
/// anywhere within its bound ([`crate::end_tight::ahead_of_cap`]), so a comparison of it with
/// the tolerance is a proof, and where the values straddle the tolerance neither side is
/// shown; under `Proofs::Sample` the one value read at the crossing's point in `f64`. The
/// plane is the cap's own, through the vertex's stored point.
fn ahead_of_cap(body: &Brep, run: &Run, v: VertexId, l: &Leave) -> Option<Ivl> {
    // A chord ending on a tangent edge is trimmed by the plane through
    // that edge. Use the same plane when deciding whether to roll on.
    if l.smooth()
        && let Some(m) = crate::corner::chord_contact(body, run, v, l.edge())
    {
        return Some(-past_held(run, l, body.vertex(v)?.point(), m));
    }
    if ends_read(run.proofs()).is_none() {
        return crate::end_tight::ahead_of_cap(body, run.at_vertex(body, v), v, l, 0.0);
    }
    let vertex = body.vertex(v)?;
    // the edge leaving `v` points back along the run
    let into = crate::runout::leaving(body, run.at_vertex(body, v), v)?;
    Some(Ivl::from((l.point() - vertex.point()).dot(into)))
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
    size: (f64, Reach),
    (bend_of, earlier): (&BTreeMap<EdgeId, Bend>, Earlier<'_>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let others = others_at(body, v, &[(e, size.1)])?;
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

/// Whether it is shown that [`at_smooth`] finds no edge of `others` for the end of `e` at `v`
/// (row `PF7319`), as at an end that meets another asked chamfer. An edge that is closed, shares no face with `e`, or is an earlier pass's is
/// none by the body's topology (one between two faces that continue both of `e`'s is not,
/// [`joints_past_both`]); every other one is shown to turn away from `e`
/// ([`crate::end_tight::turns_at`]) or to take the round run on out of the part
/// ([`leaves_shown`]).
fn none_caps(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    others: &[EdgeId],
    (reach, earlier): (Reach, Earlier<'_>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    // an end that meets another asked chamfer is the corner of both (row PF7628)
    if earlier.ends.contains(&(e, v)) {
        return Ok(true);
    }
    let sin = crate::corner::PIN_TANGENCY_SIN;
    // whether it runs into a point that is smooth all round ([`dies_past_both`]), read once
    let mut dies = None;
    for &o in others {
        if made_earlier(body, o, earlier)
            || is_closed(body, o)?
            || crate::end_tight::turns_at(body, e, o, v, sin)
        {
            continue;
        }
        if !shares_face(body, e, o) {
            // an edge past two faces that continue both of `e`'s may cap it (row PF11307)
            let dies = match dies {
                Some(d) => d,
                None => *dies.insert(
                    dies_past_both(body, v, e, others, (reach, earlier.cut), budget, stop)?
                        .value
                        .is_some(),
                ),
            };
            if dies {
                return Ok(false);
            }
            if joints_past_both(body, v, e, o, budget, stop)?.is_none()
                || past_both_stays(body, v, e, o, (reach, earlier.cut), budget, stop)?
                    == Some(false)
            {
                continue;
            }
            return Ok(false);
        }
        if earlier.stops {
            return Ok(false);
        }
        let read = run_on_read(body, v, e, o, earlier.cut, budget, stop)?;
        if read.and_then(|r| leaves_shown(body, &r, reach)) != Some(true) {
            return Ok(false);
        }
    }
    Ok(true)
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
        edge: run.lead(),
        boundary: s.boundary,
        face: s.at.onto,
    })
}

/// Row `PF4478`: the refusal of the first roll-on piece marked as meeting its link's own
/// piece at the join ([`Seam::meets`]) where no other such piece there meets it on the same
/// section ([`crate::trace::roll_on_pieces_meet`]); `None` where each one does.
fn unmet_pieces(seams: &[Seam], rolled: &[Run], tol: f64) -> Option<TraceError> {
    let piece = |s: &Seam| s.traced.and_then(|i| rolled.get(i));
    for (i, s) in seams.iter().enumerate().filter(|(_, s)| s.meets) {
        let v = s.at.vertex;
        let met = piece(s).is_some_and(|p| {
            seams.iter().enumerate().any(|(j, o)| {
                j != i
                    && o.meets
                    && o.at.vertex == v
                    && piece(o).is_some_and(|q| crate::trace::roll_on_pieces_meet(p, q, v, tol))
            })
        });
        if !met {
            return Some(TraceError::RollOn {
                edge: piece(s).map_or(s.boundary, Run::lead),
                boundary: s.boundary,
                face: s.at.onto,
            });
        }
    }
    None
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

/// The face each of `seams` rolls off and the piece it starts, for [`rolls::Rolls`].
fn steps(seams: &[Seam]) -> impl Iterator<Item = [usize; 2]> + '_ {
    seams.iter().map(|s| [s.run, s.piece])
}

/// Row `PF4306`: a roll-on off a run's own face and back onto it mid-link, as the insert
/// writes it ([`Planned::backs`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Back {
    /// The run's edge, twice; the two links' where one rolls off and the next comes back.
    pub(crate) edges: [EdgeId; 2],
    /// The smooth seam crossed off the face.
    pub(crate) boundary: EdgeId,
    /// The one crossed back onto it: the same, or another edge of one curve parted between.
    pub(crate) again: EdgeId,
    /// The face rolled off and back onto: the consumed band runs across it to the seam.
    pub(crate) off: FaceId,
    /// The face rolled onto, notched at the seam between the two crossings.
    pub(crate) onto: FaceId,
    /// Round a closed chain, the run's other face, which its rail there stays on.
    pub(crate) kept: Option<FaceId>,
}

/// A roll-on off and back onto a run's own faces mid-link (row `PF4306`, [`back_on`]): the
/// run's index, its leave, and the pieces of the chained roll-on past it, the last back on the
/// run's own faces and running on to its join; or its one piece and the link at the join whose own
/// piece it meets there (row `PF4478`).
type BackOn = (usize, Leave, Pieces, Option<usize>);

/// A chained roll-on's pieces ([`roll_on_chained`]): each crossing, its seam and its run.
type Pieces = Vec<(Crossing, EdgeId, Run)>;

/// Row `PF4306`: the leaves of run `k` of `t`, a link of a closed chain of several links, with
/// the crossings of smooth seams read too ([`crate::leave::leaves_in`]), where a rail had no
/// crossing without them and each smooth one is a roll-on off the run's face and back onto it
/// before the join: the run's other rail runs on to the join at that end, no link at the join
/// lies on the face rolled onto ([`roll_on_next`]), and the chained roll-on past the crossing
/// ([`roll_on_chained`]) comes back onto the run's own two faces and reaches the join there. The
/// link at the join may lie on those two faces as well, where the chain's edges are one edge that
/// a seam parts: the piece back on them joins that link as the run itself would.
/// Each such leave with its pieces ([`Backed::On`]); [`Backed::Refused`] where a smooth
/// crossing leaves the run's face mid-link, its other rail running on to the join and no link
/// there on the face rolled onto, but the roll-on past it does not come back (the run would
/// end at its crossing with nothing past it, and the insert could not close the face it left:
/// the plan refuses it); [`Backed::Not`] otherwise (the run stays unsettled, as before).
///
/// Where the link at the join rolls off its face as well before the join, onto the same round, the
/// chained roll-on ends there with one piece, which meets that link's own (row `PF4478`).
///
/// `read` are the run's leaves where they are all read already: the crossing of a smooth seam onto
/// a net is, without asking for the smooth ones (row `PF12924`, [`leaves_unlinked`]).
///
/// The pin's route: its trace splits the rail at each tangent crossing and retraces the part
/// past it on the face beyond (`ProcessRollOver`, `Recovery::segments`), so a rail that
/// leaves its face over a smooth edge and comes back is three pieces of fillet geometry.
///
/// # Errors
///
/// The march's own, the budget's and the stop's.
#[allow(clippy::too_many_arguments)]
fn back_on(
    body: &Brep,
    t: &Trace,
    next_runs: &mut NextRuns<'_>,
    k: usize,
    vertices: [VertexId; 2],
    read: Option<&[Leave]>,
    bridged: [bool; 2],
    closed: bool,
    (tol, scale): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Backed, TraceError> {
    let Some(run) = t.runs().get(k) else {
        return Ok(Backed::Not);
    };
    let ls = match read {
        Some(ls) => ls.to_vec(),
        None => match crate::leave::leaves_in(body, run, true, bridged, budget, stop) {
            Ok(ls) => ls,
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
            Err(_) => return Ok(Backed::Not),
        },
    };
    let mut out = Vec::new();
    for l in ls.iter().filter(|l| l.smooth()) {
        let Some(&vertex) = vertices.get(l.end()) else {
            return Ok(Backed::Not);
        };
        // the run's other rail runs on to the join at that end, or, where an open chain ends
        // there (row PF12016), past the End's plane, where the cap cuts it
        let kept = run
            .ends()
            .get(1 - l.rail())
            .and_then(|e| e.get(l.end()))
            .copied();
        let to = match kept {
            Some(TraceEnd::Join { vertex: v }) if v == vertex => Toward::Join,
            Some(TraceEnd::RunsOut { .. } | TraceEnd::Boundary { .. }) if !closed => Toward::End,
            _ => return Ok(Backed::Not),
        };
        let [lo, hi] = l.t();
        let at = Crossing {
            t: 0.5 * (lo + hi),
            end: l.end(),
            vertex,
            onto: l.onto(),
            rail: l.rail(),
            to,
            swing: 0.0,
            beyond: None,
            capped: false,
            cut: None,
            owed: l.owed_along(),
        };
        // onto the link at the join: rolled on over as any other
        if to == Toward::Join && roll_on_next(next_runs, k, at, budget, stop)?.is_some() {
            if closed {
                continue;
            }
            return Ok(Backed::Not);
        }
        // a face an end face meets carries the ball on to the end ([`onto_ends`]); any other has
        // to give it back before that
        if to == Toward::End && meets_end_face(body, run, vertex, l.onto(), budget, stop)? {
            return Ok(Backed::Not);
        }
        match roll_on_chained(
            body,
            t.runs(),
            k,
            at,
            l.edge(),
            next_runs,
            false,
            true,
            tol,
            scale,
            budget,
            stop,
        ) {
            Ok(Some((pieces, n)))
                if (n == k || closed)
                    && t.runs().get(n).is_some_and(|r| r.faces() == run.faces())
                    && pieces.len() > 1
                    && pieces.last().is_some_and(|p| p.2.faces() == run.faces()) =>
            {
                out.push((*l, pieces, None));
            }
            // the link at the join rolls off its face too, and the two pieces meet there (row
            // PF4478): a seam ends in the middle of the stretch rolled over
            Ok(Some((pieces, _)))
                if closed
                    && let [(at, _, piece)] = pieces.as_slice()
                    && let Some(n) = crate::trace::roll_on_meets_at(
                        next_runs,
                        k,
                        run.lead(),
                        piece,
                        *at,
                        budget,
                        stop,
                    )? =>
            {
                out.push((*l, pieces, Some(n)));
            }
            // round a closed chain a cause names what the piece met; an open one goes on to the
            // other readings of its end
            Err(e) if closed || matches!(e, TraceError::Exhausted(_) | TraceError::Stopped) => {
                return Err(e);
            }
            _ => return Ok(Backed::Refused),
        }
    }
    if out.is_empty() {
        return Ok(Backed::Not);
    }
    Ok(Backed::On(ls, out))
}

/// Row `PF12924`: whether one of `ls`, the leaves of run `k`, which ends at `vertices`, rolls off
/// its face over a smooth seam where no link at the join lies on the face beyond
/// ([`NextRuns::apart`]). A seam onto a net has its crossing read with the other leaves, so nothing
/// is left unsettled there, and [`back_on`] is asked by this in place of that.
///
/// # Errors
///
/// The budget's (a unit for each leave, and [`NextRuns::apart`]'s) and the stop's.
fn leaves_unlinked(
    next_runs: &mut NextRuns<'_>,
    k: usize,
    vertices: [VertexId; 2],
    ls: &[Leave],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    for l in ls {
        stop.check().map_err(|_| Halt::Stopped)?;
        budget.charge(1).map_err(Halt::Exhausted)?;
        let Some(&vertex) = vertices.get(l.end()).filter(|_| l.smooth()) else {
            continue;
        };
        if (next_runs.apart(k, l.onto(), vertex, |_, _| true, budget, stop)?).is_none() {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether a face at `v` other than `run`'s own two shares an edge with `face`, or is it.
///
/// # Errors
///
/// The budget's (a unit for each edge read, before it is read) and the stop's.
fn meets_end_face(
    body: &Brep,
    run: &Run,
    v: VertexId,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let mut ends: BTreeSet<FaceId> = BTreeSet::new();
    for e in body.vertex(v).iter().flat_map(|x| x.edges()) {
        stop.check()?;
        budget.charge(1)?;
        for fin in e.fins() {
            if !run.faces().contains(&fin.face) {
                ends.insert(fin.face);
            }
        }
    }
    for u in body
        .face(face)
        .iter()
        .flat_map(|f| f.loops())
        .flat_map(scx_brep::Loop::uses)
    {
        stop.check()?;
        budget.charge(1)?;
        if u.edge().fins().any(|fin| ends.contains(&fin.face)) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// What [`back_on`] finds of a run's mid-link roll-ons (row `PF4306`).
enum Backed {
    /// Each roll-on comes back onto the run's faces, or to the piece of the link at the join: the
    /// run's leaves, each such leave with its chained pieces and that link.
    On(Vec<Leave>, Vec<(Leave, Pieces, Option<usize>)>),
    /// A rail leaves its face mid-link and does not come back: refused.
    Refused,
    /// No such roll-on.
    Not,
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
    next_runs: &mut NextRuns<'_>,
    k: usize,
    bridged: [bool; 2],
    open: [bool; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Leave>>, PlanError> {
    let Some(run) = t.runs().get(k) else {
        return Ok(None);
    };
    let vertices = stretch_ends(body, run.pieces())?;
    // an end with no link at its vertex has none to roll on to: nothing is read again
    for (v, open) in vertices.into_iter().zip(open) {
        if !open {
            continue;
        }
        let mut link = false;
        for (j, other) in t.runs().iter().enumerate() {
            link |= j != k && stretch_ends(body, other.pieces())?.contains(&v);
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
    for l in ls.iter().filter(|l| l.smooth()) {
        let linked = match vertices.get(l.end()) {
            Some(&v) => next_runs.apart(k, l.onto(), v, |_, _| true, budget, stop)?,
            None => None,
        };
        if linked.is_none() {
            return Ok(None);
        }
    }
    Ok(Some(ls))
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
    next_runs: &mut NextRuns<'_>,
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
    let vertices = stretch_ends(body, run.pieces())?;
    let mut linked = [false; 2];
    for (end, (v, open)) in vertices.into_iter().zip(open).enumerate() {
        if !open {
            continue;
        }
        let mut link = false;
        for (j, other) in t.runs().iter().enumerate() {
            link |= j != k && stretch_ends(body, other.pieces())?.contains(&v);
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
    let mut takes = Vec::new();
    for l in ls {
        if linked.get(l.end()).copied().unwrap_or(false)
            && l.smooth()
            && !read
                .iter()
                .any(|r| r.rail() == l.rail() && r.end() == l.end())
            && let Some(&v) = vertices.get(l.end())
            && (next_runs.apart(k, l.onto(), v, |_, _| true, budget, stop)?).is_some()
        {
            takes.push(l);
        }
    }
    Ok(takes)
}

/// The plan of a blend (the module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct Plan {
    /// Shared, not copied, by the plan that [`Self::with_poles_gone`] makes of this one: its traces are
    /// as long as the rails, and it lists the faces of the passes before.
    rest: Arc<Rest>,
    corners: Vec<Corner>,
    /// Issue 1087: the faces whose poles all lie in a chain's band, with the seams that go there
    /// ([`crate::pole_in_band`]), read off the traced rails.
    poles_gone: Vec<crate::pole_in_band::PolesGone>,
}

/// What a [`Plan`] holds but for its corners.
#[derive(Debug, Clone, PartialEq)]
#[allow(clippy::struct_excessive_bools)] // independent readings of one blend
struct Rest {
    chains: Vec<Planned>,
    /// The chains and their runs by the edges they go over.
    over: over::Over,
    /// The place of each corner in the plan's list, by its vertex. No corner is added, taken away or moved
    /// once the plan is made.
    corner_at: BTreeMap<VertexId, usize>,
    /// Row `PF10873`: for each chain that blends a boss's foot, the other feet's blends it meets.
    feet: Vec<Option<Beside>>,
    overflows: Vec<Overflow>,
    /// Row `BL23`: the leaves (chain, run, leave) past their end face
    /// ([`past_end_face`]), overflows here, run out in [`plan_run_out`]'s plan,
    /// each with whether that face is a plane as written (no net, row `PF7438`, and no
    /// cylinder, row `PF9698`).
    beyond: Vec<(usize, usize, Leave, bool)>,
    /// Row `PF7421`: the ends read on a round end face whose arc turned back from a rail
    /// ([`crate::runout::turned_away`]): the vertex, the end face and its side edge there.
    turned: Vec<(VertexId, FaceId, EdgeId)>,
    /// Row `BL16u`: whether a run lies off its edge's own faces (on a smooth neighbour) or a
    /// roll-on rolls on again, which the insert does not take yet.
    neighbours: bool,
    /// Row `PF7374`: whether it was planned across seams ([`plan_across_seams`]), with or
    /// without a run on a neighbour.
    across: bool,
    /// Row `PF102`: the arcs bridged, each out of the chains.
    bridges: Vec<crate::tight::Bridge>,
    /// Row `PF80`: the asked edges' sides that roll over onto the face beyond, traced there
    /// ([`crate::tangent_roll`]).
    rolled_over: Vec<crate::tangent_roll::RolledOver>,
    /// Row `PF80`: the sides whose ball is off its face past a smooth far edge onto a face
    /// beyond that does not carry it ([`crate::tangent_roll::Decided::folded`]).
    folded: Vec<crate::tangent_roll::RolledOver>,
    /// The sides whose ball is larger than any the face beyond and the other side's face touch
    /// together, with the largest that is ([`crate::tangent_roll::Decided::outgrown`]).
    outgrown: Vec<(crate::tangent_roll::RolledOver, f64)>,
    /// The analytic surfaces the NURBS and offset faces beside the asked edges stand for
    /// ([`crate::stand_in`]), read once.
    analytic: BTreeMap<FaceId, StandIn>,
    /// The proof owed where a read the plan made took a refusal as the pin takes it, as
    /// "none" ([`crate::retried`]): a recognition ([`crate::stand_in`], RD14) or a roll-over's
    /// far edge ([`crate::tangent_roll::decide`], RD15), a contact ([`crate::trace::contact`],
    /// RD11). A chain's trace carries its own ([`crate::trace::Trace::retried`], RD16). The
    /// blend that builds from the plan notes it on its operation.
    retried: Option<Owed>,
    /// Row `PF6272`: each plain end's ledge class where it is not [`crate::free_cap::Ledge::Not`],
    /// with the cap proved to close it ([`crate::free_cap::ledges`]), read once under the plan's
    /// budget and stop.
    ledges: Vec<crate::free_cap::LedgeEnd>,
    /// Row `PF6136`: what the ends of the plan's rounds carry on past a face that stops at their wall.
    extension: SurfaceExtension,
    /// Row `PF9455`: that of single ends ([`crate::BlendOptions::edge_extensions`]).
    listed: Vec<crate::EdgeExtension>,
    /// The asks that are chamfers, by index: the choice is a round's ([`Plan::follows`]).
    chamfers: Vec<usize>,
    /// Row `PF6638`: what held back the plan across seams this one was kept over
    /// (`insert.rs` `across_seams`).
    seams_held: Option<crate::overflow::SeamsHeld>,
    /// Row `PF7782`: whether the lone round keeps the far edge, where the sampled arm of
    /// [`scx_num::cert::DecisionSite::NetOwnPlane`] decided it.
    net_sampled: Option<bool>,
    /// Row `PF7628`: the ends that meet a chamfer of another pass ([`Earlier::ends`]).
    meets: Vec<(EdgeId, VertexId)>,
    /// The faces earlier passes of the same blend made ([`Earlier::faces`]), which a plan made
    /// again after this one meets as this one did.
    made: Vec<FaceId>,
    /// [`Earlier::stops`].
    stops: bool,
    /// [`Earlier::cut`].
    cut: CutEdges,
    /// [`Earlier::rims`].
    rims: Option<RimChamfers>,
    /// [`Earlier::beside`].
    beside: Option<RimBesideEdge>,
    /// Row `PF10807`: the pairs of vertices whose new ones stay two ([`Reads::opened`]).
    opened: Vec<[VertexId; 2]>,
    /// Row `PF11166`: the ends with a style of their own ([`Reads::end_at`]).
    end_at: Vec<crate::EndAt>,
    /// [`Reads::wall_foot`].
    wall_foot: crate::WallFoot,
    /// Row `PF12542`: the runs whose unsettled crossings all come after the turn, if the ball turns.
    ball_turns: Vec<BallTurn>,
    /// Row `PF12542`: whether a crossing was settled by such a turn ([`Plan::with_balls_made`]).
    rests_on_ball: bool,
    /// The vertices a chain's faces end at ([`Reads::pinched`]).
    pinched: Vec<VertexId>,
    /// Row `PF9585`: the ends where a rail runs on over a hollow edge past the end of the blend
    /// beside it ([`crate::past_first`]).
    past_firsts: BTreeMap<(EdgeId, VertexId), crate::past_first::PastFirst>,
    /// Row `PF7319`: the proof owed where a run's smooth crossings, or its stall past an End's
    /// cap, were read in `f64` ([`ends_read`]).
    ends_owed: Option<Owed>,
    /// Row `PF8645`: whether a round, read by the march itself, rolls over onto a net before the
    /// cap of its End at a smooth vertex, away from any mid-link crossing ([`read_onto_ends`]).
    /// Its piece touches that net along its rail up to the End's plane, and nothing proves the
    /// two apart beside it: the body owes that.
    touch_owed: bool,
    /// Row `PF9047`: the proof owed where a side of [`Self::rolled_over`] was decided at the
    /// sections of its edge ([`crate::tangent_roll::Decided::sampled`]), whatever was retried.
    rolls_owed: Option<Owed>,
}

/// What a pass of one blend meets of the blend's other passes: there the two are the corner
/// of one blend, never an End with its own cap between them.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Earlier<'a> {
    /// The faces an earlier pass made (row `PF2368`).
    pub(crate) faces: &'a [FaceId],
    /// The ends, an asked edge at a vertex, where the edge's band meets the band of another
    /// asked chamfer across an edge not asked ([`crate::crossing_ends`], row `PF7628`). The
    /// chamfer is cut on its end face's plane there: it neither runs on past a narrow end face
    /// ([`crate::narrow_end`]) nor stops at a smooth vertex ([`EndKind::AtSmooth`]).
    pub(crate) ends: &'a [(EdgeId, VertexId)],
    /// Whether the blend stops at the end of the edge picked ([`crate::EndStyle::Square`]) or by the
    /// rule before Brett's D166 ([`crate::EndStyle::AsBefore`], the default here as there): one rule for
    /// every end of a plan, taken from [`Reads::ends`] before anything is read.
    pub(crate) stops: bool,
    /// The edges an earlier pass cut short (row `PF11647`), by either rule for the ends.
    pub(crate) cut: &'a CutEdges,
    /// The two rims' chamfers let past the contact of their bands (#649): no pass of others has them.
    pub(crate) rims: Option<&'a RimChamfers>,
    /// The hole's rim and the straight edge beside it asked together (issue 3356): no pass of others
    /// has them.
    pub(crate) beside: Option<RimBesideEdge>,
    /// Whether the blend is of some of the picks, made for another to be compared with
    /// ([`crate::past_opening::standing`], row `PF13296`): it isn't compared itself.
    pub(crate) compared: bool,
}

/// Equal chamfers of whole rims, two of a flat overlapping, that may be cut all the same (#649), decided
/// before the plan by [`crate::crease::chamfer_rims_meet`]: only these go past the bands' contact, and
/// `first`, where two of them touch, is what a trim that refuses them answers.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct RimChamfers {
    /// The rims: a pair that overlaps, and those asked with it.
    pub(crate) edges: Vec<EdgeId>,
    /// The one distance all are cut at.
    pub(crate) size: Length,
    /// The size at which the bands first touch, the edge it is named on, and where.
    pub(crate) first: (f64, EdgeId, crate::insert::FitSite),
}

impl RimChamfers {
    /// Whether `asks` are these rims and nothing else.
    pub(crate) fn asked(&self, asks: &[BlendAsk]) -> bool {
        // (a handful, as `chamfer_rims_meet` lets through)
        asks.iter().map(|x| x.edges.len()).sum::<usize>() == self.edges.len()
            && self
                .edges
                .iter()
                .all(|e| asks.iter().any(|x| x.edges.contains(e)))
            && asks.iter().all(|x| {
                x.section == Section::Chord
                    && matches!(x.size, Size::Chamfer(crate::Chamfer::Equal(d)) if d == self.size)
            })
    }
}

impl<'a> Earlier<'a> {
    /// What a pass of a blend under `opts` meets, where the passes before it made `faces` and it meets
    /// chamfers of another at `ends`: nothing by the rule before D166, under which the passes that ask
    /// this knew none of them.
    pub(crate) fn of(
        opts: &crate::BlendOptions,
        faces: &'a [FaceId],
        ends: &'a [(EdgeId, VertexId)],
    ) -> Self {
        if !opts.ends.stops() {
            return Self::default();
        }
        Self {
            faces,
            ends,
            stops: true,
            cut: CutEdges::none(),
            rims: None,
            beside: None,
            compared: false,
        }
    }

    /// The same, where the passes before cut the edges `cut` short.
    pub(crate) const fn cutting(self, cut: &'a CutEdges) -> Self {
        Self { cut, ..self }
    }
}

impl Plan {
    /// Whether `e`'s end at `v` meets a chamfer of another pass ([`Earlier::ends`]).
    pub(crate) fn meets(&self, e: EdgeId, v: VertexId) -> bool {
        self.rest.meets.contains(&(e, v))
    }

    /// The decision the plan's reads of its rails' smooth crossings rest on
    /// ([`Owed::EndReads`]), where they were sampled.
    pub(crate) fn ends_owed(&self) -> Option<Owed> {
        self.rest.ends_owed
    }

    /// Whether a round's piece touches a net at a smooth End unproved (the field's words).
    pub(crate) fn touch_owed(&self) -> bool {
        self.rest.touch_owed
    }

    /// The proof a roll-over decided at sections owes (the field's words).
    pub(crate) fn rolls_owed(&self) -> Option<Owed> {
        self.rest.rolls_owed
    }

    /// Whether a blend's end at `v` was read on `face`, a round one whose arc, side edge `x`,
    /// turned back (row `PF7421`).
    pub(crate) fn turned(&self, v: VertexId, face: FaceId, x: EdgeId) -> bool {
        self.rest.turned.contains(&(v, face, x))
    }

    /// Row `PF12542`: where a run's unsettled crossings come after the turn if the ball turns there.
    pub(crate) fn ball_turns(&self) -> &[BallTurn] {
        &self.rest.ball_turns
    }

    /// Row `PF12542`: this plan with nothing unsettled on the runs (chain, run) `made` holds, whose
    /// [`Plan::ball_turns`] are the corners made there.
    pub(crate) fn with_balls_made(mut self, made: impl Fn((usize, usize)) -> bool) -> Self {
        let rest = Arc::make_mut(&mut self.rest);
        rest.overflows.retain(|o| match *o {
            Overflow::Unsettled { chain, run, .. } => !made((chain, run)),
            _ => true,
        });
        let were = rest.ball_turns.len();
        rest.ball_turns.retain(|b| !made((b.chain, b.run)));
        rest.rests_on_ball |= rest.ball_turns.len() < were;
        self
    }

    /// Row `PF12542`: whether only a ball's turn ends some rail of this plan short of an edge, so
    /// that no route whose corners are mitres may build it.
    pub(crate) fn rests_on_ball(&self) -> bool {
        self.rest.rests_on_ball
    }

    /// What the blend does at the foot of a wall ([`Reads::wall_foot`]).
    pub(crate) fn wall_foot(&self) -> crate::WallFoot {
        self.rest.wall_foot
    }

    /// What a further plan of the same blend is read under: `proofs`, and this plan's choice.
    pub(crate) fn reads(&self, proofs: Proofs) -> Reads<'_> {
        Reads {
            proofs,
            extension: self.rest.extension,
            listed: self.rest.listed.as_slice(),
            ends: if self.rest.stops {
                crate::EndStyle::Square
            } else {
                crate::EndStyle::AsBefore
            },
            opened: self.rest.opened.as_slice(),
            pinched: self.rest.pinched.as_slice(),
            wall_foot: self.rest.wall_foot,
            end_at: self.rest.end_at.as_slice(),
        }
    }

    /// Whether the blend of `e` stops at `v` on the plane of the wall there, however the opening goes on
    /// behind it ([`crate::EndStyle::Square`], [`crate::behind_front`]).
    pub(crate) fn stops_at(&self, e: EdgeId, v: VertexId) -> bool {
        let own = crate::ends::own_style(&self.rest.end_at, (e, v));
        self.rest.stops && own.is_none_or(|x| x == crate::EndStyle::Square)
    }

    /// The rule the plan's blend of an edge ends by at a vertex: [`crate::EndStyle::AsBefore`], or one of the
    /// newer two.
    pub(crate) fn style_at(&self, at: (EdgeId, VertexId)) -> crate::EndStyle {
        let all = if self.rest.stops {
            crate::EndStyle::Square
        } else {
            crate::EndStyle::AsBefore
        };
        crate::ends::own_style(&self.rest.end_at, at).unwrap_or(all)
    }

    /// This plan with the pairs `opened` ([`Reads::opened`]).
    #[cfg(test)]
    pub(crate) fn open(&mut self, opened: &[[VertexId; 2]]) {
        Arc::make_mut(&mut self.rest).opened = opened.to_vec();
    }

    /// The pairs of the body's vertices whose new ones stay two ([`Reads::opened`]).
    pub(crate) fn opened(&self) -> &[[VertexId; 2]] {
        &self.rest.opened
    }

    /// The vertices a chain's faces end at ([`Reads::pinched`]).
    pub(crate) fn pinched(&self) -> &[VertexId] {
        &self.rest.pinched
    }

    /// Whether the blend of `e` is a chamfer. [`crate::BlendOptions::surface_extension`] is a round's
    /// choice (Brett D120): a chamfer's end is one under either value.
    pub(crate) fn chamfered(&self, e: EdgeId) -> bool {
        crate::corner::planned_of(self, e).is_some_and(|c| self.rest.chamfers.contains(&c.ask()))
    }

    /// Whether the round of `e` was asked to end at `v` on the face carried on, one level at the wall
    /// or not.
    pub(crate) fn follows(&self, e: EdgeId, v: VertexId) -> bool {
        self.extension(e, v).is_some_and(SurfaceExtension::follows) && !self.chamfered(e)
    }

    /// What the round of `e` carries on at `v` ([`crate::BlendOptions::surface_extension`]).
    pub(crate) fn extension(&self, e: EdgeId, v: VertexId) -> Option<SurfaceExtension> {
        crate::corner::extension_at(self.rest.extension, &self.rest.listed, e, v)
    }

    /// The ledge class of the round of `e` ending at `v` ([`crate::free_cap::ledges`]).
    pub(crate) fn ledge(&self, v: VertexId, e: EdgeId) -> crate::free_cap::Ledge {
        self.ledge_end(v, e)
            .map_or(crate::free_cap::Ledge::Not, |l| l.class)
    }

    /// The cap proved to close the round of `e` at `v` on its ledge
    /// ([`crate::free_cap::on_tangent_plane`]); `None` where that end is no ledge's, or no cap on
    /// it is proved.
    pub(crate) fn ledge_cap(&self, v: VertexId, e: EdgeId) -> Option<&crate::corner::Cap> {
        self.ledge_end(v, e)?.cap.as_deref()
    }

    /// None where a rail runs on past the blend beside the round (row `PF9585`): that blend's own
    /// tangent plane, run on below its foot, is no face of the wall there.
    fn ledge_end(&self, v: VertexId, e: EdgeId) -> Option<&crate::free_cap::LedgeEnd> {
        if self.past_first(e, v).is_some() {
            return None;
        }
        self.rest
            .ledges
            .iter()
            .find(|l| l.vertex == v && l.edge == e)
    }

    /// The proof owed for a refusal the plan's reads, or its chains' traces, took as the pin
    /// takes it (the field's docs); `None` where none was.
    pub(crate) fn retried(&self) -> Option<Owed> {
        if self.rest.retried.is_some() {
            return self.rest.retried;
        }
        self.rest
            .chains
            .iter()
            .find_map(|c| c.trace().and_then(Trace::retried))
    }

    /// The proofs owed for retries its chains' runs took ([`Trace::runs_retried`]), each
    /// kind once: [`Owed::ScxRetry`] for row `PF1616`'s fallback.
    pub(crate) fn runs_retried(&self) -> Vec<Owed> {
        let mut seen: Vec<Owed> = self
            .rest
            .chains
            .iter()
            .filter_map(|c| c.trace())
            .flat_map(Trace::runs_retried)
            .collect();
        seen.sort();
        seen.dedup();
        seen
    }

    /// The warnings on its chains' links chamfered at other sizes than asked, read on the
    /// straight section ([`Trace::straight`], row `PF4823`).
    pub(crate) fn straight(&self) -> impl Iterator<Item = scx_brep::op::Warning> + '_ {
        self.rest
            .chains
            .iter()
            .filter_map(|c| c.trace())
            .flat_map(|t| t.straight().iter().copied())
    }

    /// The analytic surface `face` stands for, where it is a NURBS or offset face beside an
    /// asked edge read as one ([`crate::stand_in`]); its own surface otherwise.
    pub(crate) fn surface_of<'s>(&'s self, face: FaceId, own: &'s Surface) -> &'s Surface {
        self.rest.analytic.get(&face).map_or(own, StandIn::surface)
    }

    /// What `face` stands for with the scope that was proved over, where [`Self::surface_of`]
    /// gives another surface than its own.
    pub(crate) fn stand_in_of(&self, face: FaceId) -> Option<&StandIn> {
        self.rest.analytic.get(&face)
    }

    /// Row `BL16u`: whether a run of the plan lies on a smooth neighbour of its edge's face
    /// or a roll-on piece rolls on again; only [`plan_across_seams`] plans either.
    #[must_use]
    pub fn on_neighbours(&self) -> bool {
        self.rest.neighbours
    }

    /// Whether the blend's ends are square ([`Earlier::stops`]).
    pub(crate) fn stops(&self) -> bool {
        self.rest.stops
    }

    /// [`Earlier::cut`].
    pub(crate) fn cut(&self) -> &CutEdges {
        &self.rest.cut
    }

    /// What the passes before this plan's made, for a plan of the same asks made again: by the
    /// rule before D166 none, as such a plan never met them, but for the edges they cut short.
    fn earlier(&self) -> Earlier<'_> {
        if !self.rest.stops {
            return Earlier {
                rims: self.rest.rims.as_ref(),
                beside: self.rest.beside,
                ..Earlier::default().cutting(&self.rest.cut)
            };
        }
        Earlier {
            faces: &self.rest.made,
            ends: &self.rest.meets,
            stops: true,
            cut: &self.rest.cut,
            rims: self.rest.rims.as_ref(),
            beside: self.rest.beside,
            compared: false,
        }
    }

    /// The two rims' chamfers let past the contact of their bands ([`Earlier::rims`]).
    pub(crate) fn rims(&self) -> Option<&RimChamfers> {
        self.rest.rims.as_ref()
    }

    /// The hole's rim and the straight edge beside it the plan is of ([`Earlier::beside`]).
    pub(crate) fn beside(&self) -> Option<&RimBesideEdge> {
        self.rest.beside.as_ref()
    }

    /// Row `PF102`: the arcs bridged.
    pub(crate) fn bridges(&self) -> &[crate::tight::Bridge] {
        &self.rest.bridges
    }

    /// Row `PF80`: the sides rolled over onto the face beyond.
    pub(crate) fn rolled_over(&self) -> &[crate::tangent_roll::RolledOver] {
        &self.rest.rolled_over
    }

    /// [`Self::rolled_over`], for a test to list in another order.
    #[cfg(test)]
    pub(crate) fn rolled_over_mut(&mut self) -> &mut [crate::tangent_roll::RolledOver] {
        &mut Arc::make_mut(&mut self.rest).rolled_over
    }

    /// Row `PF80`: the face beyond a smooth far edge of `off` that does not carry the ball of
    /// asked edge `edge` (its offset by the ball folds), where the ball is off `off` there.
    pub(crate) fn folded_onto(&self, edge: EdgeId, off: FaceId) -> Option<FaceId> {
        self.rest
            .folded
            .iter()
            .find(|r| r.edge == edge && r.off == off)
            .map(|r| r.onto)
    }

    /// The face beyond a smooth far edge of `off` that the ball of asked edge `edge` is too large
    /// for, and the radius of the largest that is not, in mm.
    pub(crate) fn outgrown_onto(&self, edge: EdgeId, off: FaceId) -> Option<(FaceId, f64)> {
        self.rest
            .outgrown
            .iter()
            .find(|(r, _)| r.edge == edge && r.off == off)
            .map(|(r, most)| (r.onto, *most))
    }

    /// The chains, in the order of their first asked edge.
    #[must_use]
    pub fn chains(&self) -> &[Planned] {
        &self.rest.chains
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
        let place = self.rest.corner_at.get(&vertex).copied();
        match place.and_then(|i| self.corners.get_mut(i)) {
            Some(c) if matches!(c.kind, CornerKind::End(EndKind::AtSmooth { .. })) => {
                c.kind = CornerKind::End(EndKind::OnRound { round });
                let rest = Arc::make_mut(&mut self.rest);
                for planned in &mut rest.chains {
                    planned.drop_end_rolls(vertex);
                }
                // ended on the round, it ends on no ledge, and a cap read from its run before the
                // roll was dropped is not this end's
                rest.ledges.retain(|l| l.vertex != vertex);
                true
            }
            _ => false,
        }
    }

    /// The corner at `vertex`, if an asked edge ends there.
    #[must_use]
    pub fn corner(&self, vertex: VertexId) -> Option<&Corner> {
        let place = *self.rest.corner_at.get(&vertex)?;
        self.corners.get(place)
    }

    /// The first traced run over `e`, in the order of the chains and their runs, with its leaves.
    pub(crate) fn first_run(&self, e: EdgeId) -> Option<(&Run, &[Leave])> {
        let at = self.rest.over.runs(e).next()?;
        let found = over::found(&self.rest.chains, at)?;
        let leaves = found.planned.leaves.get(found.at[1]);
        Some((found.run, leaves.map_or(&[][..], Vec::as_slice)))
    }

    /// The first chain with `e` in a link.
    pub(crate) fn chain_over(&self, e: EdgeId) -> Option<&Planned> {
        self.rest.chains.get(self.rest.over.chains(e).next()?)
    }

    /// The first traced run over `e` in the first chain with `e` in a link.
    pub(crate) fn run_in_chain(&self, e: EdgeId) -> Option<&Run> {
        let i = self.rest.over.chains(e).next()?;
        let k = self.rest.over.run_in(i, e)?;
        Some(over::found(&self.rest.chains, [i, k])?.run)
    }

    /// The other edges round `vertex` its end faces are read from: the corner's, less a
    /// split of the support a roll-on piece crossed to this free end (row `PF953`), which
    /// bounds the round, not its cut (as [`crate::corner`]'s cap leaves it out at a capped
    /// end, row `PF1002`).
    pub(crate) fn end_others(&self, vertex: VertexId) -> Option<Vec<EdgeId>> {
        let seam = self.rest.chains.iter().find_map(|p| p.free_seam_at(vertex));
        self.corner(vertex).map(|c| {
            c.others()
                .iter()
                .copied()
                .filter(|&x| Some(x) != seam)
                .collect()
        })
    }

    /// The end of the round of `e` at `v` where a rail runs on past the blend beside it (row
    /// `PF9585`).
    pub(crate) fn past_first(
        &self,
        e: EdgeId,
        v: VertexId,
    ) -> Option<crate::past_first::PastFirst> {
        self.rest.past_firsts.get(&(e, v)).copied()
    }

    /// What the foot `chain` blends meets; `None` for a chain that blends no boss's foot (row
    /// `PF10873`).
    pub(crate) fn foot(&self, chain: usize) -> Option<&Beside> {
        self.rest.feet.get(chain)?.as_ref()
    }

    /// The overflows, in chain order and then run order.
    #[must_use]
    pub fn overflows(&self) -> &[Overflow] {
        &self.rest.overflows
    }

    /// Issue 1087: this plan with the poles `gone` in a chain's band. The seams that go with them
    /// are no side edges of the corners they end at. Only the corners are copied, each paid for before;
    /// all else is this plan's own ([`Self::rest`]).
    ///
    /// # Errors
    ///
    /// `walk`'s.
    pub(crate) fn with_poles_gone(
        &self,
        gone: Vec<crate::pole_in_band::PolesGone>,
        walk: &mut crate::room::Meter<'_>,
    ) -> Result<Self, crate::InsertError> {
        walk.walk(gone.iter().map(|g| g.edges.len()).sum())?;
        let edges: BTreeSet<EdgeId> = gone.iter().flat_map(|g| &g.edges).copied().collect();
        let mut corners = Vec::with_capacity(self.corners.len());
        for c in &self.corners {
            c.walked(walk)?;
            let mut c = c.clone();
            c.others.retain(|x| !edges.contains(x));
            corners.push(c);
        }
        Ok(Self {
            rest: Arc::clone(&self.rest),
            corners,
            poles_gone: gone,
        })
    }

    /// Whether this plan and `other` hold one [`Self::rest`].
    #[cfg(test)]
    pub(crate) fn shares(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.rest, &other.rest)
    }

    /// The poles in a chain's band ([`Self::with_poles_gone`]).
    pub(crate) fn poles_gone(&self) -> &[crate::pole_in_band::PolesGone] {
        &self.poles_gone
    }

    /// The plan without the overflows at the places `drop` of its list, its chains' leaves as they
    /// are (row `PF12088`, crossings not found past a join whose turn ends the rails short of them).
    #[must_use]
    pub(crate) fn without_overflows(mut self, drop: &BTreeSet<usize>) -> Self {
        let rest = Arc::make_mut(&mut self.rest);
        let mut place = 0;
        rest.overflows.retain(|_| {
            place += 1;
            !drop.contains(&(place - 1))
        });
        self
    }

    /// The plan without the leaves `drop` (chain, run, leave): each one's
    /// [`Overflow::Leaves`] and its entry in its chain's [`Planned::leaves`] (row `PF2594`, a
    /// leave read past a join whose turn ends the rails short of it).
    #[must_use]
    pub(crate) fn without_leaves(mut self, drop: &[(usize, usize, Leave)]) -> Self {
        let rest = Arc::make_mut(&mut self.rest);
        rest.overflows.retain(|o| match *o {
            Overflow::Leaves { chain, run, leave } => !drop.contains(&(chain, run, leave)),
            _ => true,
        });
        for &(chain, run, leave) in drop {
            if let Some(read) = rest
                .chains
                .get_mut(chain)
                .and_then(|c| c.leaves.get_mut(run))
            {
                read.retain(|l| *l != leave);
            }
        }
        self
    }

    /// Row `BL23`: whether `leave` of run `run` of chain `chain` is past its end face,
    /// so [`plan_run_out`] runs it out there.
    pub(crate) fn beyond(&self, chain: usize, run: usize, leave: &Leave) -> bool {
        self.rest
            .beyond
            .iter()
            .any(|&(c, r, l, _)| (c, r, l) == (chain, run, *leave))
    }

    /// Row `PF7438`: whether `leave` is past an end face that is a plane as written
    /// ([`Plan::beyond`] holds for a net's and a cylinder's too). Only such a leave is refused its
    /// run-on by the crease trim (`crease::cut_rounds`): one past either keeps the trim's route where the trim
    /// builds it, and runs out only where the trim refuses it (`insert.rs` `runs_out_first`).
    pub(crate) fn beyond_plane(&self, chain: usize, run: usize, leave: &Leave) -> bool {
        self.rest.beyond.contains(&(chain, run, *leave, true))
    }

    /// Row `PF6638`: this plan, kept over the plan across seams that `held` held back.
    pub(crate) fn kept_over(mut self, held: Option<crate::overflow::SeamsHeld>) -> Self {
        Arc::make_mut(&mut self.rest).seams_held = held;
        self
    }

    /// Row `PF7782`: this plan with what the points tried on a net decided, so that the site is
    /// asked once a blend.
    pub(crate) fn with_net_sampled(mut self, kept: Option<bool>) -> Self {
        Arc::make_mut(&mut self.rest).net_sampled = kept;
        self
    }

    /// Row `PF7782`: what the points tried on a net decided ([`Self::with_net_sampled`]).
    pub(crate) fn net_sampled(&self) -> Option<bool> {
        self.rest.net_sampled
    }

    /// Row `PF6638`: what held back the plan across seams ([`Self::kept_over`]).
    pub(crate) fn seams_held(&self) -> Option<crate::overflow::SeamsHeld> {
        self.rest.seams_held
    }

    /// Row `PF1204`: whether any leave is past its planar end face ([`Plan::beyond`]).
    pub(crate) fn has_beyond(&self) -> bool {
        !self.rest.beyond.is_empty()
    }
}

/// An edge not asked at a corner: smooth (its faces continue each other, or it is a seam of
/// one face) or sharp with a convexity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Character {
    Smooth,
    Sharp(Bend),
}

/// The caller's choices a plan is read under.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Reads<'a> {
    /// Proved, sampled or deferred reads.
    pub proofs: Proofs,
    /// What a round's end carries on ([`crate::BlendOptions::surface_extension`]).
    pub extension: SurfaceExtension,
    /// That of single ends ([`crate::BlendOptions::edge_extensions`]): none, or every round's.
    pub listed: &'a [crate::EdgeExtension],
    /// The rule of the blend's ends ([`crate::BlendOptions::ends`]): [`crate::EndStyle::AsBefore`] or,
    /// for either other style, the square end (a run-on is built from it, [`crate::straight_on`]).
    pub ends: crate::EndStyle,
    /// The pairs of vertices made of one by opening a line two rounds touch along
    /// ([`crate::BlendOptions`], row `PF10807`).
    pub opened: &'a [[VertexId; 2]],
    /// The vertices at which a blend's faces end though its chain runs on
    /// ([`crate::BlendOptions`]).
    pub pinched: &'a [VertexId],
    /// What a blend does at the foot of a wall ([`crate::BlendOptions::wall_foot`]).
    pub wall_foot: crate::WallFoot,
    /// The ends where the opening widens that don't stop square under [`Reads::ends`]
    /// ([`crate::BlendOptions::end_at`]), in any order; of an end listed again the first style stands.
    pub end_at: &'a [crate::EndAt],
}

/// Reads of these proofs under the default [`SurfaceExtension`].
impl From<Proofs> for Reads<'_> {
    fn from(proofs: Proofs) -> Self {
        Self {
            proofs,
            extension: SurfaceExtension::default(),
            listed: &[],
            ends: crate::EndStyle::AsBefore,
            opened: &[],
            pinched: &[],
            wall_foot: crate::WallFoot::Stop,
            end_at: &[],
        }
    }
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
    if let Some(read) = crate::touching::read(asks, budget, stop)? {
        return plan(body, &read.asks, tolerance, budget, stop).map_err(|e| read.plan_refused(e));
    }
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        RunOut::No,
        false,
        TracePast::No,
        None,
        (Earlier::default(), &[]),
        Reads::from(Proofs::Prove),
        false,
    )
    .0
}

/// [`plan`] under the caller's `proofs` (row PF3742): under `Proofs::Sample` each chain is
/// traced by the pin's sampled trace (the decision site `SampledTrace`).
///
/// # Errors
///
/// As [`plan`].
pub fn plan_under(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
    reads: Reads<'_>,
) -> Result<Plan, PlanError> {
    if let Some(read) = crate::touching::read(asks, budget, stop)? {
        return plan_under(body, &read.asks, tolerance, budget, stop, reads)
            .map_err(|e| read.plan_refused(e));
    }
    let end_at = crate::ends::in_order(reads.end_at, budget, stop)?;
    let reads = Reads {
        end_at: &end_at,
        ..reads
    };
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        RunOut::No,
        false,
        TracePast::No,
        None,
        (Earlier::default(), &[]),
        reads,
        false,
    )
    .0
}

/// [`plan_under`] for an operation, with whether it promotes geometry
/// ([`scx_brep::op::Cx::promotes`]): only then is a wall revolved from an arc read as the
/// spindle torus it is ([`Support::on_spindle`](scx_surface::blend::Support::on_spindle), row
/// `PF7124`). The plans with no operation ([`plan`], [`plan_under`], [`plan_across_seams`])
/// have no such setting and do not.
pub(crate) fn plan_as(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
    reads: Reads<'_>,
    promotes: bool,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        RunOut::No,
        false,
        TracePast::No,
        None,
        (Earlier::default(), &[]),
        reads,
        promotes,
    )
    .0
}

/// [`plan`] for a later pass of one blend (row `PF2368`, the pin's `overflow_first` second
/// pass, `Pass::earlier`): `earlier` holds the faces the earlier pass made, whose edges no
/// asked edge ends at smoothly into ([`at_smooth`]): the rounds meet as one blend's corner.
/// So do the ends it holds (row `PF7628`).
///
/// # Errors
///
/// As [`plan`].
pub(crate) fn plan_after(
    body: &Brep,
    asks: &[BlendAsk],
    earlier: Earlier<'_>,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
    reads: Reads<'_>,
    promotes: bool,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        RunOut::No,
        false,
        TracePast::No,
        None,
        (earlier, &[]),
        reads,
        promotes,
    )
    .0
}

/// [`plan_under`] for the second pass of a blend whose concave rounds went first: `laid` are
/// the faces the first pass made. A round may still end at a smooth vertex into one of their
/// edges, which the pass reads to run on along it, but a rail that crosses onto one of them may
/// have rolled onto another round of the same blend: the provisional End alone cannot discard
/// that crossing, so it is kept for the cut's own tests ([`past_the_cap`], row `PF7176`).
///
/// # Errors
///
/// As [`plan`].
pub(crate) fn plan_beside(
    body: &Brep,
    asks: &[BlendAsk],
    laid: &[FaceId],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
    reads: Reads<'_>,
    promotes: bool,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        RunOut::No,
        false,
        TracePast::No,
        None,
        (Earlier::default(), laid),
        reads,
        promotes,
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
    reads: Reads<'_>,
    promotes: bool,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        RunOut::No,
        false,
        TracePast::Off,
        None,
        (Earlier::default(), &[]),
        reads,
        promotes,
    )
    .0
}

/// Row `PF6388`: [`plan`] with each chain's face other than `base` continued past its rims
/// from the start: a boss's foot on `base`, every wall continued ([`crate::capped_foot`]).
pub(crate) fn plan_walls(
    body: &Brep,
    asks: &[BlendAsk],
    base: FaceId,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
    reads: Reads<'_>,
    promotes: bool,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        RunOut::No,
        false,
        TracePast::Beside(base),
        None,
        (Earlier::default(), &[]),
        reads,
        promotes,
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
    reads: Reads<'_>,
    promotes: bool,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        RunOut::No,
        false,
        TracePast::Faces(faces, to),
        None,
        (Earlier::default(), &[]),
        reads,
        promotes,
    )
    .0
}

/// Row `PF7140`: [`plan_continuing`] of a closed edge's round, whose trace whole round it is
/// sampled under [`Proofs::Sample`] as a trace on its faces is ([`crate::closed::Rims::whole_round`]):
/// the caller ([`crate::crease_ring`]) decides on it and marks what it makes.
pub(crate) fn plan_whole_round(
    body: &Brep,
    asks: &[BlendAsk],
    faces: [FaceId; 2],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
    reads: Reads<'_>,
    promotes: bool,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        RunOut::No,
        false,
        TracePast::Whole(faces),
        None,
        (Earlier::default(), &[]),
        reads,
        promotes,
    )
    .0
}

/// Which leaves past their planar end face ([`Plan::beyond`]) a plan runs out there.
#[derive(Debug, Clone, Copy)]
pub(crate) enum RunOut<'a> {
    /// None: each is an overflow.
    No,
    /// Every one (row `BL23`).
    Every,
    /// Those of these overflows only; any other stays an overflow, for the route that takes it
    /// (row `PF6638`).
    These(&'a [Overflow]),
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
    /// These faces, from the start, under a closed edge's round whose trace takes the caller's
    /// proofs ([`plan_whole_round`]).
    Whole([FaceId; 2]),
    /// Each chain's face other than this one, from the start ([`plan_walls`]).
    Beside(FaceId),
}

/// The face [`plan_past`] continues for a chain whose trace starts off `face`: the one its
/// links all border (the crease trim's scope), which need not be the one the first failing
/// link is off; `face` itself where there is no such face.
fn along_the_chain(body: &Brep, chain: &Chain, face: FaceId) -> FaceId {
    let along = |f: FaceId| crate::insert::along_every_link(body, chain, f);
    if along(face) {
        return face;
    }
    let first = chain.links().first().map(crate::chain::Link::pieces);
    first
        .and_then(|p| p.faces(body).find(|&f| along(f)))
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
    if let Some(read) = crate::touching::read(asks, budget, stop)? {
        return plan_across_seams(body, &read.asks, tolerance, budget, stop)
            .map_err(|e| read.plan_refused(e));
    }
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        RunOut::No,
        true,
        TracePast::No,
        None,
        (Earlier::default(), &[]),
        Reads::from(Proofs::Prove),
        false,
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
    reads: Reads<'_>,
    promotes: bool,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        RunOut::No,
        true,
        TracePast::No,
        Some(before),
        (before.earlier(), &[]),
        reads,
        promotes,
    )
    .0
}

/// Row `BL23`: [`plan`] with each leave past its planar end face ([`Plan::beyond`]) run out
/// at the end face (row `BL35`'s end) instead of an overflow. Asked only where the overflow's
/// roll or crease would refuse, decided up front (row `PF1204`, `insert.rs` `runs_out_first`),
/// so a blend the roll builds keeps its route and its work. `before`
/// is that plan, of the same asks: a chain it traced on its own faces,
/// each link from its middle, is not traced again (row `PF840`). Where `before` was planned
/// across seams (row `PF4478`: a chain's rolled-off face settled there, another chain's leave
/// left), so is this one, its rolled-on pieces planned as there; also where no run of it lies on
/// a neighbour (row `PF7374`: a link off its face at its middle started where its ball touches
/// it, which a plan on the faces alone would read as rolled off).
/// `ends` says which of those leaves run out.
#[allow(clippy::too_many_arguments)]
pub(crate) fn plan_run_out(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    before: &Plan,
    ends: RunOut<'_>,
    budget: &mut Budget,
    stop: &Stop,
    reads: Reads<'_>,
    promotes: bool,
) -> Result<Plan, PlanError> {
    plan_ends(
        body,
        asks,
        tolerance,
        budget,
        stop,
        ends,
        before.rest.across,
        TracePast::No,
        Some(before),
        (before.earlier(), &[]),
        reads,
        promotes,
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
    run_out: RunOut<'_>,
    neighbours: bool,
    past: TracePast,
    before: Option<&Plan>,
    (earlier, laid): (Earlier<'_>, &[FaceId]),
    reads: Reads<'_>,
    promotes: bool,
) -> (Result<Plan, PlanError>, bool) {
    let mut tried = false;
    let plan = plan_body(
        body,
        asks,
        tolerance,
        budget,
        stop,
        run_out,
        neighbours,
        past,
        before,
        (earlier, laid),
        reads,
        promotes,
        &mut tried,
    );
    let plan = plan.and_then(|plan| {
        crate::touching::beside_straight(body, &plan, budget, stop)?;
        Ok(plan)
    });
    (plan, tried)
}

/// [`plan_ends`]'s plan, setting `tried` once a run lies off its edge's own faces or a
/// roll-on piece rolls on again.
#[allow(clippy::too_many_arguments)]
#[expect(
    clippy::too_many_lines,
    reason = "one plan: links, bridges, chains and corners, each read from the ones before"
)]
fn plan_body(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
    run_out: RunOut<'_>,
    neighbours: bool,
    past: TracePast,
    before: Option<&Plan>,
    (earlier, laid): (Earlier<'_>, &[FaceId]),
    reads: Reads<'_>,
    promotes: bool,
    tried: &mut bool,
) -> Result<Plan, PlanError> {
    let Reads {
        proofs,
        extension,
        listed,
        ends: style,
        opened,
        pinched,
        wall_foot,
        end_at: own_styles,
    } = reads;
    debug_assert!(crate::ends::is_in_order(own_styles), "{own_styles:?}");
    let earlier = Earlier {
        stops: style.stops(),
        ..earlier
    };
    // whether the blend of an edge ends on the end wall's plane where the opening widens behind it
    let stops_at = |e: EdgeId, v: VertexId| {
        crate::ends::own_style(own_styles, (e, v)).unwrap_or(style) == crate::EndStyle::Square
    };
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

    let mut ball_turns = Vec::new();
    // row PF12542: what a rail's end at a turn is read by
    let picks = crate::turn_first::Picks {
        asks,
        ask_of: &ask_of,
        at: &at,
        bend_of: &bend_of,
    };

    // Links: two asked edges, the only ones at the vertex, open, of one convexity and one
    // ask's size (radii as [`one_radius`] reads them) and section, running on into each other with no sharp side edge between
    // them ([`side_at`]).
    let same_ask = |a: EdgeId, b: EdgeId| {
        let (Some(&i), Some(&j)) = (ask_of.get(&a), ask_of.get(&b)) else {
            return false;
        };
        match (asks.get(i), asks.get(j)) {
            (Some(x), Some(y)) => {
                x.section == y.section
                    && (x.size == y.size
                        || one_radius([&x.size, &y.size])
                        || one_side(body, [a, b], [&x.size, &y.size]))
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
    // those joined by the first-order bound, one of whose links runs on past the vertex
    let mut behind: BTreeSet<VertexId> = BTreeSet::new();
    // a chamfer's links mitred at a sharp side edge, which still run on into each other within
    // the tangency tolerance: one chamfer's wedge chain all the same (the pin's
    // `chains_among`, row `PF2754`), each chain measured along it ([`Chain::wedge`])
    let mut mitred: BTreeMap<VertexId, [EdgeId; 2]> = BTreeMap::new();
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
            let reach = |e: EdgeId| (e, asked_reach(&ask_of, asks, e));
            let size = size.map_or(0.0, |a| a.size.scale().mm());
            // Row PF7170: where the faces meet tangentially at the vertex the round's section
            // has no width, so neither round has anything to run on into the other with: each
            // closes on the vertex ([`EndKind::Vanishes`]), as it does asked alone
            let allowed = (tolerance.mm(), tolerance.mm() / size);
            let closing = closes_at(body, v, [a, b], allowed, budget, stop)?;
            if closing == Closing::Closes {
                continue;
            }
            let others = others_at(body, v, &[reach(a), reach(b)])?;
            let pair = crate::join_gap::asked([a, b], asks, &ask_of);
            let chamfer = ask_of
                .get(&a)
                .and_then(|&i| asks.get(i))
                .is_some_and(|x| matches!(x.size, Size::Chamfer(_)));
            let side = side_at(body, v, pair, &others, size, &mut spans, budget, stop)?;
            // where the faces' normals at the vertex do not decide, whether the rounds run on there
            // is not told; where they turn there anyway nothing rests on it
            if let Closing::Unread { edge } = closing
                && !matches!(side, SideAt::Turns)
            {
                let cause = TraceError::ClosingUndecided { edge, vertex: v };
                return Err(PlanError::Read { edge, cause });
            }
            match side {
                SideAt::Turns => {
                    if chamfer {
                        mitred.insert(v, [a, b]);
                    }
                }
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
    let stood = crate::stand_in::of_edges(body, &order, promotes, budget, stop)?;
    let mut retried = stood.retried;
    // what a run's end reads owe, where they were read in `f64` (row PF7319)
    let mut ends_owed = None;
    let mut past_firsts = BTreeMap::new();
    let mut touch_owed = false;
    let analytic = stood.value;
    let mut bridges = bridges_in(body, &order, &ask_of, asks, &links, &analytic, tolerance);
    // Row PF11513: so is a rim's bend tighter than its round, cut at the round's contacts beside
    // it ([`crate::bend_corner`], sampled)
    let found =
        crate::bend_corner::bends(body, asks, reads.proofs, budget, stop).map_err(halted)?;
    let short = found.short;
    for b in found.bends {
        let made = b.bridge(body, tolerance.mm(), budget, stop);
        let Some(b) = made.map_err(halted)? else {
            continue;
        };
        for (v, _) in &b.inner {
            links.remove(v);
        }
        bridges.push(b.into());
    }
    // the vertices the bridges end at, which every run's ends and every corner are looked up in
    let mut bridged_at = BTreeSet::new();
    for b in &bridges {
        for v in b.vertices {
            links.remove(&v);
            bridged_at.insert(v);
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
    let mut placed: BTreeSet<EdgeId> = (bridges.iter())
        .flat_map(|b| b.edges.iter().copied())
        .collect();
    let mut chains = Vec::new();
    let mut overflows = Vec::new();
    let mut beyond = Vec::new();
    let mut turned = Vec::new();
    // every face's edges, listed once for all the chains (`closed` module docs)
    // Row PF80: the sides of the asked edges that roll over a smooth far edge onto the face
    // beyond (the `tangent_roll` module docs); the trace puts their supports there.
    let (mut rolled_over, mut folded, mut outgrown) = (Vec::new(), Vec::new(), Vec::new());
    let mut rolls_owed = None;
    for &e in &order {
        let Some(a) = ask_of.get(&e).and_then(|&i| asks.get(i)) else {
            continue;
        };
        let decided =
            crate::tangent_roll::decide(body, e, &a.size, a.section, tolerance, budget, stop)?;
        retried = retried.or(decided.retried);
        if !decided.sampled.is_empty() {
            rolls_owed = crate::tangent_roll::ROLL_BASIS.owed();
        }
        rolled_over.extend(decided.rolled);
        folded.extend(decided.folded);
        outgrown.extend(decided.outgrown);
    }
    // Row PF1002: the ends the plan settles by its roll-on to an End, an End at a smooth
    // vertex, decided before the trace: a march that stalls toward one after a rail left
    // its face runs out there (the pin's #2406), and the roll-on reads it ([`onto_ends`]). In
    // the plan across seams too, which reads such a rail's crossing itself ([`read_onto_ends`],
    // row PF9234): another chain's crossing left unsettled does not change where this one ends. By the
    // rule before D166 that plan settles none
    let mut to_ends = Vec::new();
    for &e in order.iter().filter(|_| earlier.stops || !neighbours) {
        let ask = ask_of.get(&e).and_then(|&i| asks.get(i));
        let size = (
            ask.map_or(0.0, |a| a.size.scale().mm()),
            ask.map_or(Reach { foot: None }, Reach::of_ask),
        );
        for v in ends(body, e)? {
            if at_smooth_end(body, e, v, size, (&bend_of, earlier), budget, stop)?
                .owing(&mut retried)
            {
                to_ends.push((e, v));
            }
        }
    }
    // every chain is built before any is traced, so a trace can read a neighbouring
    // chain's own ask and measured offsets at a shared vertex (row `PF5799`,
    // `trace::concave_crossing`)
    let mut built = Vec::new();
    // the chain of `edges`, `first`'s own, from the end they are given from, its joints read
    // for the blend's size: the one test whichever end it is walked from (row PF7176)
    let walked =
        |(first, ask): (EdgeId, usize), edges: &[EdgeId], closed: bool, budget: &mut Budget| {
            let rolled = |edges: &[EdgeId], open: bool| {
                Chain::rolled(body, edges, size_of(first), open)
                    .map_err(|cause| PlanError::trace(ask, cause))
            };
            // a loop of two or more edges is closed only where its links close it: a single
            // closed edge is its own loop
            let mut chain = rolled(edges, !closed && edges.len() > 1)?
                .joined_across(&across, &behind)
                .cornered(!closed && edges.len() == 1 && at_a_corner(body, &ask_of, first));
            if !closed && let Some((group, open)) = wedge_chain(body, edges, &mitred)? {
                chain = chain.wedged(Some(rolled(&group, open)?));
            }
            let constant = asks.get(ask).and_then(|a| match a.size {
                Size::Radius(r) if a.section == Section::Circle => Some((r.mm(), a.section)),
                Size::Chamfer(crate::Chamfer::Equal(d)) if a.section == Section::Chord => {
                    Some((d.mm(), a.section))
                }
                _ => None,
            });
            if let Some(size) = constant {
                chain =
                    (chain.over_the_edge(body, size, |e| ask_of.contains_key(&e), budget, stop))
                        .map_err(|cause| PlanError::trace(ask, cause))?;
            }
            Ok::<Chain, PlanError>(chain)
        };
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
        let chain = walked((first, ask), &edges, closed, budget)?;
        built.push((first, edges, chain));
    }
    let asked_chains: Vec<crate::closed::AskedChain> = built
        .iter()
        .filter_map(|(first, .., chain)| {
            let a = ask_of.get(first).and_then(|&i| asks.get(i))?;
            Some(crate::closed::AskedChain {
                chain: chain.clone(),
                size: a.size.clone(),
                section: a.section,
            })
        })
        .collect();
    let rims = crate::closed::Rims::new(body)
        .standing(analytic.clone())
        .asked(&order)
        .asked_chains(asked_chains)
        .rolled(rolled_over.clone())
        .rolling_to(to_ends)
        .meeting(earlier.ends)
        .settling_stalls()
        .held_at(
            bridges
                .iter()
                .flat_map(crate::tight::Bridge::held)
                .collect(),
        )
        .whole_round(matches!(past, TracePast::Whole(_)))
        .under(proofs)
        .stopping(earlier.stops)
        .ending_at_feet(wall_foot.is_stop())
        .cutting(earlier.cut)
        .promoting(promotes);
    // a round in a groove too wide to touch both its faces is off its wall from the start (row
    // PF7062): kept on the rim it may still build ([`crate::groove_ring`])
    let of: Vec<_> = built
        .iter()
        .map(|(first, _, chain)| {
            let ask = asks.get(ask_of.get(first).copied().unwrap_or(0));
            (chain, ask, bend_of.get(first) == Some(&Bend::Concave))
        })
        .collect();
    let read = |f: FaceId, own: &Surface| match analytic.get(&f) {
        Some(s) => (s.surface().clone(), s.within().length().mm()),
        None => (own.clone(), 0.0),
    };
    let mut too_wide = crate::groove_rim::too_wide(body, &of, read, tolerance.mm(), budget, stop)
        .map_err(|cause| PlanError::trace(0, cause))?;
    // a foot's blend that runs onto another foot's is the crease trim's, no rail of it traced (row
    // PF10873)
    let feet = crate::foot_on_foot::feet(body, &of, tolerance.mm(), budget, stop)
        .map_err(|cause| PlanError::trace(0, cause))?;
    for (wide, foot) in too_wide.iter_mut().zip(&feet) {
        *wide = wide.or(foot.as_ref().filter(|f| f.meets()).map(Beside::at));
    }
    for ((first, edges, mut chain), wide) in built.into_iter().zip(too_wide) {
        let ask = ask_of.get(&first).copied().unwrap_or(0);
        let index = chains.len();
        let bend = bend_of.get(&first).copied().unwrap_or(Bend::Convex);
        let Some(a) = asks.get(ask) else {
            return Err(PlanError::NoEdges { ask });
        };
        let mut seams = Vec::new();
        let mut joined = Vec::new();
        let mut rolled = Vec::new();
        let mut split_crosses = Vec::new();
        let traced_before = before
            .and_then(|b| b.chains().get(index))
            .filter(|b| b.chain == chain)
            .and_then(|b| b.trace.as_ref());
        // row PF22-e: the plan before traced this chain as across seams; row PF840: or, for a
        // plan not across seams, on its own faces as this one would
        let same = traced_before.filter(|t| t.across_seams() && (neighbours || !t.off(body)));
        let traced = if let Some(t) = same {
            *tried |= t.off(body);
            Ok(t.clone())
        } else if let Some((edge, face)) = wide {
            Err(TraceError::StartsOutside { edge, face })
        } else if let TracePast::Beside(base) = past {
            let mut walls: Vec<FaceId> = chain
                .links()
                .iter()
                .flat_map(|l| l.pieces().faces(body))
                .filter(|f| *f != base)
                .collect();
            walls.sort_unstable();
            walls.dedup();
            traced_past(
                body, &chain, &a.size, a.section, tolerance, &walls, &rims, budget, stop,
            )
        } else if let TracePast::Whole(faces) = past {
            traced_past(
                body, &chain, &a.size, a.section, tolerance, &faces, &rims, budget, stop,
            )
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
        // keeps that trace only where each rail leaves onto an end face at its end (the
        // end face cuts the round there, as the pin's trace from the end sections does).
        // A start beside a hole may also leave onto its rim (#1983).
        // Any other leave stays off its face, for the roll, the crease
        // trim and the traces past the face, as before
        // perf: on a lone edge at a corner, or behind a curved end face (row PF5487),
        // that stays off, the quarter's run is traced, then dropped
        let traced = match traced {
            Ok(t)
                if let Some((edge, off)) = t.lone_off()
                    && !lone_on_end_faces(
                        body,
                        &t,
                        off.opening.then_some(off.face),
                        asks,
                        &bridged_at,
                        neighbours,
                        budget,
                        stop,
                    )
                    .map_err(|cause| PlanError::trace(ask, cause))? =>
            {
                Err(TraceError::StartsOutside {
                    edge,
                    face: off.face,
                })
            }
            t => t,
        };
        // row PF11513: a rim refused at its tightest bend takes the bend's corner up to a larger size
        let traced = match traced {
            Err(TraceError::TooTight {
                edge,
                face,
                offset,
                sampled,
                ..
            }) if let Some(rim) = short.iter().find(|s| s.of(edge))
                && let Some((below, limit)) = rim.below(body, budget, stop).map_err(halted)? =>
            {
                let margin = body
                    .edge(edge)
                    .map_or(0.0, |e| FIT_MARGIN * crate::chain::accuracy(body, e));
                Err(TraceError::TooTight {
                    edge,
                    face,
                    offset,
                    fits: (below - margin).max(0.0),
                    below: Some(below),
                    sampled,
                    bend: Some(limit),
                })
            }
            traced => traced,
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
                let other = walked((first, ask), &back, false, budget)?;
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
                match beyond_the_end(body, &chain, edge, (ask, a), tolerance, &rims, budget, stop)?
                {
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
        // row PF5708: a held chamfer whose foot leaves the plane over a smooth edge rolls onto the
        // face beyond it (a strip whose rim is rounded): it is not run on past that edge on the
        // plane continued, off the body
        let mut runs_on = false;
        if let Err(TraceError::StartsOutside { face, .. }) = &traced
            && a.size.held_law(a.section)
            && plane(*face)
        {
            let along: Vec<EdgeId> = (chain.links().iter())
                .flat_map(|l| l.pieces().iter())
                .collect();
            for x in crate::on_edge::face_edges(body, *face) {
                if along.contains(&x) {
                    continue;
                }
                match crate::chain::smooth_seam(body, x, budget, stop) {
                    Ok(true) => {
                        runs_on = true;
                        break;
                    }
                    Err(cause @ (TraceError::Exhausted(_) | TraceError::Stopped)) => {
                        return Err(PlanError::trace(ask, cause));
                    }
                    Ok(false) | Err(_) => {}
                }
            }
        }
        let off_plane = |face: FaceId| {
            bend == Bend::Concave
                && !runs_on
                && !neighbours
                && same.is_none()
                && !chain.is_closed()
                && plane(face)
                && match chain.links() {
                    [l] => l.pieces().faces(body).any(|f| f != face && !plane(f)),
                    _ => false,
                }
        };
        // row PF7802: so too a round between two planes whose rail enters that face past an end
        // of the edge, where the end faces cut it (pin #36708: a wall on a floor between two
        // barrels)
        let past_an_end = match (&traced, &a.size, chain.links()) {
            (Err(TraceError::StartsOutside { face, .. }), Size::Radius(r), [l])
                if past == TracePast::No
                    && !neighbours
                    && same.is_none()
                    && !chain.is_closed()
                    && bend == Bend::Concave
                    && a.section == Section::Circle
                    && l.pieces().ends(body).is_some_and(|ends| {
                        // each end with the edge that ends there
                        (ends.into_iter().zip([false, true])).all(|(v, last)| {
                            crate::runout::one_end(body, l.pieces().at_end(last), v)
                        })
                    }) =>
            {
                crate::link_edge::LinkEdge::of(body, l.pieces())
                    .and_then(|e| {
                        crate::enters_past_end::rail_middle(body, &e, *face, r.mm(), budget, stop)
                    })
                    .map_err(|cause| PlanError::trace(ask, cause))?
                    .is_some()
            }
            _ => false,
        };
        // row PF7118: whatever takes a chain that starts off its face reads one edge a link,
        // whether the trace says so or the groove's width does before one is asked
        let traced = match traced {
            Err(TraceError::StartsOutside { .. }) => chain.one_edge_each().and(traced),
            traced => traced,
        };
        let traced = match traced {
            Err(TraceError::StartsOutside { edge, face })
                if past == TracePast::Off
                    || past_an_end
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
                        )?) =>
            {
                // row PF6216: round a closed chain every face of its links is continued, not
                // only the one along the chain: the sheet is cut by the faces beyond them, and
                // a rail may run off a face of some links only (a hole's rim chamfered past a
                // round's lower end: the round's rail runs on on its extended cylinder, as the
                // wall's runs on below the bottom). Chosen up front from the chain
                let along = along_the_chain(body, &chain, face);
                let mut faces = vec![along];
                if chain.is_closed() {
                    for l in chain.links() {
                        for f in l.pieces().faces(body) {
                            if !faces.contains(&f) {
                                faces.push(f);
                            }
                        }
                    }
                }
                traced_past(
                    body, &chain, &a.size, a.section, tolerance, &faces, &rims, budget, stop,
                )
            }
            t => t,
        };
        let (traced, left) = match traced {
            Ok(mut t) => {
                let mut left = Vec::with_capacity(t.runs().len());
                let mut rolls = Vec::new();
                // row PF4306: the mid-link roll-ons off and back onto a run's own faces round a
                // closed chain of several links, traced when their leaves were read
                let mut back: Vec<BackOn> = Vec::new();
                let mut ran_out = Vec::new();
                let mut ends_to: Vec<(usize, Leave, Run)> = Vec::new();
                let mut next_runs = NextRuns::new(body, t.runs());
                for (k, run) in t.runs().iter().enumerate() {
                    let ev = stretch_ends(body, run.pieces())?;
                    // an open end's rails stop at its section, no crossing read (the free
                    // edge has no face across)
                    let bridged = ev.map(|v| bridged_at.contains(&v) || open_at(body, v));
                    let crate::leave::Leaves {
                        read: mut ls,
                        unsettled,
                        open,
                    } = crate::leave::leaves_read(body, run, neighbours, bridged, budget, stop)
                        .map_err(|cause| PlanError::trace(ask, cause))?;
                    let rolled = if !neighbours
                        && matches!(unsettled, Some(TraceError::NoCrossing { .. }))
                    {
                        onto_links(body, &t, &mut next_runs, k, bridged, open, budget, stop)?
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
                    // row PF4306: round a closed chain of several links, a rail that crosses a
                    // smooth seam part way along its link and back again before the join rolls
                    // on over it and back onto its own face (the pin's rollover splits the
                    // rail at each tangent crossing, `ProcessRollOver`)
                    // row PF12924: over a seam onto a net the crossing is read already, and only
                    // the roll-on past it is left to find
                    let unlinked = !neighbours
                        && rolled.is_none()
                        && unsettled.is_none()
                        && chain.is_closed()
                        && !one_closed(&chain)
                        && leaves_unlinked(&mut next_runs, k, ev, &ls, budget, stop)?;
                    let rolled = match rolled {
                        None if !neighbours
                            && !one_closed(&chain)
                            && (unlinked
                                || matches!(unsettled, Some(TraceError::NoCrossing { .. }))) =>
                        {
                            let at = (tolerance.mm(), a.size.scale().mm());
                            let read = unlinked.then_some(ls.as_slice());
                            let closed = chain.is_closed();
                            match back_on(
                                body,
                                &t,
                                &mut next_runs,
                                k,
                                ev,
                                read,
                                bridged,
                                closed,
                                at,
                                budget,
                                stop,
                            )
                            .map_err(|cause| PlanError::trace(ask, cause))?
                            {
                                Backed::On(ls, pieces) => {
                                    back.extend(pieces.into_iter().map(|(l, p, n)| (k, l, p, n)));
                                    Some(ls)
                                }
                                // an open chain not rolled back is read as before: rolled on
                                // to its end, or refused by what reads it next
                                Backed::Refused if !chain.is_closed() => None,
                                Backed::Refused => {
                                    if let Some(cause) = unsettled {
                                        return Err(PlanError::trace(ask, cause));
                                    }
                                    None
                                }
                                Backed::Not => None,
                            }
                        }
                        r => r,
                    };
                    // row PF1002: a run whose open ends are the chain's, each rail rolling on
                    // over a smooth seam before it, settles there with those crossings
                    let seamed = (0..2).any(|end| run.seam_cross(end).is_some());
                    // row PF5355: PF5143's reads below (a seamed run's unread crossing, a
                    // stall's far-end crossings) are the trace the caller samples only (the
                    // decision site SampledTrace's mark, under `Proofs::Sample`); a run sampled
                    // for its own reason (a seam unrolled), which Prove takes too, or certified
                    // settles as before PF5143
                    let samples = run.sampled() == Some(Owed::SampledTrace);
                    let to_ends = match (&rolled, &unsettled) {
                        (None, Some(TraceError::NoCrossing { .. }))
                            if !neighbours && (!seamed || !samples) =>
                        {
                            let at = (tolerance.mm(), a.size.scale().mm());
                            let b = &bend_of;
                            let r = &rims;
                            onto_ends(body, ask, &t, k, bridged, open, &ls, at, b, r, budget, stop)?
                                .owing(&mut retried)
                        }
                        // row PF2076: a run that ends at a seam ball, its rail's crossing of
                        // the seam proved with the ball: the roll-on to the End past it, as
                        // a crossing the march left open there; row PF5143: so too where a
                        // rail's crossing at the other end is left unread (the `issue_851` ball
                        // of 1.95 in an r 2 round, its round rail reaching the front's seam
                        // on the End's plane there), which the End's read takes with it
                        (None, None | Some(TraceError::NoCrossing { .. }))
                            if !neighbours && seamed && (unsettled.is_none() || samples) =>
                        {
                            let at = (tolerance.mm(), a.size.scale().mm());
                            let b = &bend_of;
                            let r = &rims;
                            let seam = |l: &Leave| {
                                run.seam_cross(l.end())
                                    .is_some_and(|c| c.rail == l.rail() && c.seam == l.edge())
                            };
                            let others: Vec<Leave> =
                                ls.iter().filter(|l| !seam(l)).copied().collect();
                            let open = [0, 1].map(|end| {
                                open.get(end).copied().unwrap_or(false)
                                    || ls.iter().any(|l| l.end() == end && seam(l))
                            });
                            onto_ends(
                                body, ask, &t, k, bridged, open, &others, at, b, r, budget, stop,
                            )?
                            .owing(&mut retried)
                        }
                        // row PF2489: across seams too, where a run on a smooth neighbour
                        // crosses back onto its edge's own face part way to the chain's end
                        // (18823's slope link, on the round at its middle)
                        (None, None) => {
                            let at = (tolerance.mm(), a.size.scale().mm());
                            read_onto_ends(
                                body,
                                ask,
                                &t,
                                k,
                                &ls,
                                at,
                                &bend_of,
                                &rims,
                                &mut touch_owed,
                                budget,
                                stop,
                            )?
                        }
                        _ => Vec::new(),
                    };
                    // row PF12542: a rail that comes to the turn at its end before it leaves its
                    // face over a smooth edge has no crossing there to settle
                    // perf: PF12542: the open ends' crossings read once more, at such a turn only
                    let settled = match unsettled {
                        Some(TraceError::NoCrossing { .. } | TraceError::Grazing { .. })
                            if !neighbours && to_ends.is_empty() && rolled.is_none() =>
                        {
                            all_turn_first(body, &picks, run, ev, bridged, open, budget, stop)
                                .map_err(|cause| PlanError::trace(ask, cause))?
                        }
                        _ => None,
                    };
                    // (where one hangs on the ball's turn the crossing stays unsettled here, for
                    // whoever knows the corner that is made: [`Plan::with_balls_made`])
                    let unsettled =
                        unsettled.filter(|_| settled.as_ref().is_none_or(|b| !b.is_empty()));
                    let hang = settled.into_iter().flatten();
                    ball_turns.extend(hang.map(|vertex| BallTurn {
                        chain: index,
                        run: k,
                        vertex,
                    }));
                    // a march that ran out stalled toward an end the plan gave its roll-on to
                    // an End (`Rims::to_ends`) is refused where that roll-on does not build;
                    // row PF1602: one toward a join, where a rail rolls on past a smooth seam
                    // there onto the next link's face ([`onto_links`]), is settled by that
                    // roll-on's piece, marched from the crossing to the join on the face
                    // beyond ([`crate::trace::roll_on`]), which refuses by name where it does
                    // not reach it; row PF3781: one past a turn of two asked rounds (a vertex
                    // of three edges, two of them asked, [`turn_of_two`]) is that run's run-on
                    // past the turn, which the turn's solve cuts back at the rails' crossing
                    // before the stall (F21's corners: the side rail on the shared support never
                    // leaves it, the other's sections close on a limit point), so it is settled
                    // as run out there; row PF4311: one past the End's plane, every rail that left
                    // toward the end having left on that plane ([`stall_capped`]), is cut by the
                    // End's cap before the stall
                    for end in 0..2 {
                        // row PF7178: the crossing [`onto_links`] would read, read by the
                        // march itself, settles the stall the same way
                        let rolls_on = rolled
                            .as_ref()
                            .is_some_and(|on| on.iter().any(|l| l.end() == end && l.smooth()))
                            || run.stall(end).is_some()
                                && match ev.get(end) {
                                    Some(&v) => {
                                        all_onto_next(&mut next_runs, k, &ls, end, v, budget, stop)?
                                    }
                                    None => false,
                                };
                        let turn_end = match ev.get(end) {
                            Some(&v) => {
                                turn_of_two(body, v, run.at_vertex(body, v), &order, &links)?
                            }
                            None => false,
                        };
                        let capped = match ev.get(end) {
                            Some(&v) if run.stall(end).is_some() => {
                                // row PF5143: a run from a seam ball whose other end's
                                // crossing the march left unread (the End's read took it,
                                // [`onto_ends`]) reads that end's crossings for the cap. Only a
                                // run the caller samples (row PF5355): a certified march
                                // that stalled proved nothing past its stall, and the net over
                                // its still tail (knife r 1.99, 65536 floor spans whose wall
                                // rail moves under 1e-6 each) fails the curve check, so it stays
                                // refused as stalled, as does a Prove run sampled for its own
                                // reason (a seam unrolled)
                                let read_here = if samples
                                    && seamed
                                    && !stall_capped(body, run, &ls, end, v)
                                {
                                    let skip = [end != 0, end != 1];
                                    match crate::leave::leaves_in(
                                        body, run, true, skip, budget, stop,
                                    ) {
                                        Ok(more) => more,
                                        Err(TraceError::Exhausted(e)) => {
                                            return Err(PlanError::Exhausted(e));
                                        }
                                        Err(TraceError::Stopped) => return Err(PlanError::Stopped),
                                        Err(_) => Vec::new(),
                                    }
                                } else {
                                    Vec::new()
                                };
                                let with: Vec<Leave> =
                                    ls.iter().chain(&read_here).copied().collect();
                                stall_capped(body, run, &with, end, v)
                                    && !stall_named_too_large(body, asks, ask, run, budget, stop)?
                            }
                            _ => false,
                        };
                        if capped {
                            ends_owed = ends_read(proofs);
                        }
                        if let Some(stalled) = run.stall(end)
                            && !to_ends.iter().any(|(l, _)| l.end() == end)
                            && !rolls_on
                            && !turn_end
                            && !capped
                            // row PF7374: a plan on the faces alone whose crossing there is
                            // not settled overflows below, for the plan across seams
                            && (neighbours || unsettled.is_none())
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
                            let more = joins_read(
                                body,
                                &t,
                                &mut next_runs,
                                k,
                                bridged,
                                open,
                                &ls,
                                budget,
                                stop,
                            )?;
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
                    // row PF7176: a crossing past the End's cap at a smooth vertex is not the
                    // round's (after the stall above, which reads it)
                    let mut kept = Vec::with_capacity(ls.len());
                    for l in ls {
                        // row PF12542: nor is one past a turn
                        let turned = match ev.get(l.end()) {
                            Some(&v) if l.smooth() => {
                                crate::turn_first::turns_first(
                                    body, &picks, run, &l, v, budget, stop,
                                )
                                .map_err(|cause| PlanError::trace(ask, cause))?
                                    == Turned::Yes
                            }
                            _ => false,
                        };
                        let past = turned
                            || l.smooth()
                                && !laid.contains(&l.onto())
                                && match ev.get(l.end()) {
                                    Some(&v) => past_the_cap(
                                        body,
                                        run,
                                        &l,
                                        v,
                                        (a.size.scale().mm(), Reach::of_ask(a)),
                                        (&bend_of, earlier),
                                        budget,
                                        stop,
                                    )?
                                    .owing(&mut retried),
                                    None => false,
                                };
                        if !past {
                            kept.push(l);
                        }
                    }
                    let mut ls = kept;
                    // row BL23: a rail that leaves only past its end face's plane, the end
                    // face cutting it first, runs out there (row BL35's end) on the retry;
                    // row PF1160: one past a tangent seam's continuation at once, as no roll
                    // or crease reaches past a face that only touches its support
                    let mut pasts = Vec::with_capacity(ls.len());
                    for l in &ls {
                        let at = ev.get(l.end()).copied();
                        // rows PF7673, PF7884: one past the end face's surface where the rail's
                        // support is split at the vertex runs out on that surface
                        if let Some(v) = at
                            && past_split(body, (&ask_of, &bend_of), run, l, v, budget, stop)?
                        {
                            pasts.push(Some(Past::Split));
                            continue;
                        }
                        let v = at.filter(|_| !l.smooth());
                        // rows PF7421, PF7728: one behind a round end face whose arc turned back
                        // runs out at its near side, whichever face it leaves onto
                        let behind = match v {
                            Some(v) => crate::runout::turned_away(body, run, l, v, budget, stop)?,
                            None => None,
                        };
                        pasts.push(match (behind, v) {
                            (Some((end, side)), _) => Some(Past::Turned(end, side)),
                            (None, Some(v)) if !face_holds(body, l.onto(), v) => past_end_face(
                                body,
                                &rolled_over,
                                run,
                                &ls,
                                l,
                                v,
                                tolerance.mm(),
                                budget,
                                stop,
                            )?
                            .owing(&mut retried),
                            (None, Some(v))
                                if crate::runout::crown_before(body, run, l, v, budget, stop)? =>
                            {
                                Some(Past::Crown)
                            }
                            _ => None,
                        });
                    }
                    // `retain` visits each leave once, in order: `pasts` lines up with `ls`
                    let mut pasts = pasts.into_iter();
                    ls.retain(|l| {
                        let Some(past) = pasts.next().flatten() else {
                            return true;
                        };
                        // whether past an end face, and past one that is a plane as written
                        let ((at_face, flat), exit) = match past {
                            Past::EndFace(exit) => ((true, exit.is_none()), exit),
                            Past::Cylinder => ((true, false), None),
                            Past::Seam | Past::Split | Past::Crown => ((false, false), None),
                            Past::Turned(end, side) => {
                                if let Some(&v) = ev.get(l.end()) {
                                    turned.push((v, end, side));
                                }
                                ((false, false), None)
                            }
                        };
                        if at_face {
                            beyond.push((index, k, *l, flat));
                            let leave = Overflow::Leaves {
                                chain: index,
                                run: k,
                                leave: *l,
                            };
                            let out = match run_out {
                                RunOut::No => false,
                                RunOut::Every => true,
                                RunOut::These(these) => these.contains(&leave),
                            };
                            if !out {
                                return true;
                            }
                        }
                        // the last parameter on the face: the bracket's end nearer the edge
                        let [lo, hi] = l.t();
                        let inside = if l.end() == 0 { hi } else { lo };
                        ran_out.push((k, l.rail(), l.end(), inside, exit));
                        false
                    });
                    let size = a.size.scale().mm();
                    if ls.iter().any(Leave::smooth) {
                        ends_owed = ends_read(proofs);
                    }
                    through_corners(body, run, &mut ls);
                    let mut on_end_faces: Vec<Leave> = Vec::new();
                    for l in ls.iter().filter(|l| l.smooth()) {
                        if back.iter().any(|(j, m, ..)| *j == k && m == l) {
                            rolls.push((k, *l));
                            continue;
                        }
                        // row PF9234: a rail whose piece was marched to the cap of an End at a
                        // smooth vertex rolls on to it: the other rail, its trace run on past
                        // that cap, can leave onto the same round, which is no end face there
                        let to_cap = earlier.stops
                            && ends_to.iter().any(|(j, m, _)| *j == k && m == l)
                            && (ev.get(l.end()))
                                .is_some_and(|&v| rims.rolls_to_end(run.at_vertex(body, v), v));
                        let cut = !to_cap
                            && (cut_at_seam(body, &ls, l, tolerance, budget, stop)?
                                || match ev.get(l.end()) {
                                    Some(&v) => {
                                        split_turn(body, &ask_of, t.runs(), run, l, v)
                                            || capped_at_end(
                                                body,
                                                t.runs(),
                                                run,
                                                v,
                                                l,
                                                budget,
                                                stop,
                                            )?
                                            || (earlier.stops
                                                && rims.rolls_to_end(run.at_vertex(body, v), v)
                                                && on_the_cap(body, run, v, l))
                                            || ends_on_side_lines(
                                                body,
                                                t.runs(),
                                                run,
                                                (l, v),
                                                (&bend_of, &stops_at),
                                                budget,
                                                stop,
                                            )?
                                            || cut_by_end_faces(
                                                body,
                                                t.runs(),
                                                run,
                                                l,
                                                v,
                                                budget,
                                                stop,
                                            )?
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
                                            || (!earlier.stops
                                                && ends_past_bend(
                                                    body, run, l, v, size, &bend_of, budget, stop,
                                                )?
                                                .owing(&mut retried))
                                    }
                                    None => false,
                                });
                        // a rail already rolled on to the end (its piece traced there) ends
                        // with that piece
                        let on_ends = !cut
                            && !ends_to.iter().any(|(j, m, _)| *j == k && m == l)
                            && match ev.get(l.end()) {
                                Some(&v) => ends_on_end_faces(
                                    body,
                                    t.runs(),
                                    run,
                                    &ls,
                                    l,
                                    v,
                                    size,
                                    (&bend_of, earlier),
                                    budget,
                                    stop,
                                )?
                                .owing(&mut retried),
                                None => false,
                            };
                        if on_ends {
                            on_end_faces.push(*l);
                        } else if !cut {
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
                            && match ev.get(l.end()) {
                                Some(&v) => next_runs
                                    .apart(k, l.onto(), v, |_, _| true, budget, stop)?
                                    .is_some(),
                                None => false,
                            };
                        let ends_there = match ev.get(l.end()).copied() {
                            Some(v) => {
                                rolled_on
                                    || onto_next
                                    // row PF9234: one that leaves on the cap of its End at a
                                    // smooth vertex ends with the cap, whichever edge of its
                                    // face it meets there (a side of an earlier round's arc),
                                    // smooth or not
                                    || (earlier.stops
                                        && rims.rolls_to_end(run.at_vertex(body, v), v)
                                        && on_the_cap(body, run, v, l))
                                    || on_end_faces.contains(l)
                                    || face_holds(body, l.onto(), v)
                                    || end_face_corner(body, run, l, v).is_some()
                                    || at_end_corner_side(body, &chain, run, l)
                                    || past_end.is_some_and(|p: PastEnd| p.takes(body, run, l, v))
                                    || past_end_faces(
                                        body,
                                        &rolled_over,
                                        run,
                                        &ls,
                                        l,
                                        v,
                                        &bend_of,
                                        budget,
                                        stop,
                                    )?
                                    || (wall_foot.is_stop()
                                        && bend_of.get(&run.at_vertex(body, v))
                                            == Some(&Bend::Convex)
                                        && past_first_blend(body, run, (&ls, l), v, (size, tolerance.mm(), stops_at(run.at_vertex(body, v), v)), budget, stop)?
                                            .is_some_and(|p| {
                                                past_firsts.insert((p.edge, p.vertex), p);
                                                true
                                            }))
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
                        // row PF4306: off and back onto the run's own faces mid-link (taken
                        // above), no overflow
                        if back.iter().any(|(j, m, ..)| *j == k && m == l) {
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
                for (k, rail, end, inside, exit) in ran_out {
                    t.run_out(k, rail, end, inside, exit);
                }
                // the runs that ran out are changed: they are listed again when next asked for
                let mut next_runs = NextRuns::new(body, t.runs());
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
                // row PF4306: the roll-ons off and back onto a run's own faces first, so a
                // link that rolls on at their join meets the piece back on the run's faces
                // there, not the run cut at its crossing
                let mut back_done = Vec::with_capacity(back.len());
                for (k, l, pieces, met) in back {
                    let piece = t.runs().len() + seams.len();
                    seams.extend(chained_seams(
                        pieces,
                        met.unwrap_or(k),
                        k,
                        piece,
                        scale,
                        met.is_some(),
                        &mut rolled,
                    ));
                    back_done.push((k, l));
                }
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
                    if back_done.contains(&(k, l)) {
                        continue;
                    }
                    let made = roll_on(
                        body,
                        &t,
                        &mut next_runs,
                        k,
                        &l,
                        piece,
                        scale,
                        tolerance.mm(),
                        neighbours,
                        (chain.is_closed() && l.slight && !l.smooth())
                            || (one_closed(&chain) && l.smooth() && !neighbours),
                        to_end,
                        &seams,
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
                // row PF4478: each piece that meets its link's own piece at the join (both
                // rolled over onto the same round before it) meets it on the join's section
                if let Some(cause) = unmet_pieces(&seams, &rolled, tolerance.mm()) {
                    return Err(PlanError::trace(ask, cause));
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
                if let Some(cause) =
                    irregular_link(body, &chain, (ask, a), edge, tolerance, &rims, budget, stop)?
                {
                    return Err(PlanError::trace(ask, cause));
                }
                overflows.push(Overflow::Off {
                    chain: index,
                    edge,
                    face,
                });
                (None, Vec::new())
            }
            Err(cause) => return Err(PlanError::trace(ask, cause)),
        };
        // row PF10674: the ball of each piece kept is judged along it, on the faces it rolls on
        for piece in &rolled {
            let folds = crate::trace::piece_folds(piece, tolerance.mm(), budget, stop)
                .map_err(|cause| PlanError::trace(ask, cause))?;
            if let Some(cause) = folds {
                return Err(PlanError::trace(ask, cause));
            }
        }
        // a piece to a free end (row PF953) left its faces where the end's cut takes it
        let way = rolls::Rolls::of(steps(&seams), || {
            stop.check()?;
            Ok::<(), PlanError>(budget.charge(1)?)
        })?;
        let mut free_at: BTreeMap<usize, &Seam> = BTreeMap::new();
        for s in seams.iter().filter(|s| s.next.is_none()) {
            stop.check()?;
            budget.charge(1)?;
            if let Some(i) = s.traced {
                free_at.entry(i).or_insert(s);
            }
        }
        let mut rolled_leaves = Vec::with_capacity(rolled.len());
        for (i, piece) in rolled.iter().enumerate() {
            // (one that rolls on again before the end, row PF12016, ends at that crossing)
            let at_end = free_at.get(&i).copied();
            let free = at_end.is_some_and(|s| way.on(s.piece).is_none())
                && (piece.ends().iter().flatten()).any(|e| matches!(e, TraceEnd::Boundary { .. }));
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
            if let Some(s) = at_end
                && let Some(run) = (traced.as_ref()).and_then(|t| t.runs().get(way.off(s.run)))
                && let Some(f) = end_cut(body, run, s.at.vertex, &rims)
            {
                cut_short(body, piece, &got.read, s, f, tolerance.mm(), budget, stop)
                    .map_err(|cause| PlanError::trace(ask, cause))?;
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
            rolls: way,
            joined,
            rolled,
            past_end,
            rolled_leaves,
            split_crosses,
        });
    }

    // The corners, each vertex once, in the order the chains reach them.
    let over = over::Over::of(&chains, budget, stop)?;
    let mut place_of = BTreeMap::new();
    let mut corners: Vec<Corner> = Vec::new();
    for planned in &chains {
        for link in planned.chain.links() {
            let [s, t] = stretch_ends(body, link.pieces())?;
            let (entry, exit) = if link.is_forward() { (s, t) } else { (t, s) };
            for v in [entry, exit] {
                // (each vertex passed here gets one corner)
                let Entry::Vacant(new) = place_of.entry(v) else {
                    continue;
                };
                new.insert(corners.len());
                stop.check()?;
                let blended = at.get(&v).cloned().unwrap_or_default();
                if bridged_at.contains(&v) {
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
                        own_seams: Vec::new(),
                        turn_seams: Vec::new(),
                        slight: false,
                        runs_out: false,
                        hold: None,
                    });
                    continue;
                }
                let corner = corner_at(
                    body,
                    v,
                    blended,
                    &Ctx {
                        chains: &chains,
                        over: &over,
                        bend_of: &bend_of,
                        links: &links,
                        across: &across,
                        asks,
                        ask_of: &ask_of,
                        earlier,
                        own_styles,
                        tolerance: tolerance.mm(),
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
    let rest = Rest {
        chains,
        over,
        corner_at: place_of,
        feet,
        overflows,
        beyond,
        turned,
        neighbours: *tried,
        across: neighbours,
        bridges,
        rolled_over,
        folded,
        outgrown,
        analytic,
        retried,
        ledges: Vec::new(),
        extension,
        listed: listed.to_vec(),
        opened: opened.to_vec(),
        end_at: own_styles.to_vec(),
        chamfers: (asks.iter().enumerate())
            .filter(|(_, a)| a.section == Section::Chord)
            .map(|(i, _)| i)
            .collect(),
        seams_held: None,
        net_sampled: None,
        meets: earlier.ends.to_vec(),
        made: earlier.faces.to_vec(),
        stops: earlier.stops,
        cut: earlier.cut.clone(),
        wall_foot,
        ball_turns,
        rests_on_ball: false,
        pinched: pinched.to_vec(),
        past_firsts,
        rims: earlier.rims.cloned(),
        beside: earlier.beside,
        ends_owed,
        touch_owed,
        rolls_owed,
    };
    let mut plan = Plan {
        rest: Arc::new(rest),
        corners,
        poles_gone: Vec::new(),
    };
    // an end whose choice a pass before this one lost is refused, never given another's (row PF9455)
    let lost = plan.corners().iter().find_map(|c| match c.blended() {
        &[e] if plan.extension(e, c.vertex()).is_none() && !plan.chamfered(e) => Some(e),
        _ => None,
    });
    if let Some(edge) = lost {
        return Err(PlanError::EndChoice { edge });
    }
    // the ledge classes read once, from the plan's own caps (row PF6272)
    let ledges = crate::free_cap::ledges(body, &plan, budget, stop).map_err(|e| match e {
        scx_surface::SurfaceError::Exhausted(x) => PlanError::Exhausted(x),
        _ => PlanError::Stopped,
    })?;
    Arc::make_mut(&mut plan.rest).ledges = ledges;
    Ok(plan)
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
        let Some(edge) = body.edge(run.lead()) else {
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
                edge: run.lead(),
                off,
                onto,
                far,
            });
        }
    }
    out
}

/// The plan's error of a halt in reading the rims' bends.
const fn halted(h: Halt) -> PlanError {
    match h {
        Halt::Exhausted(x) => PlanError::Exhausted(x),
        Halt::Stopped => PlanError::Stopped,
    }
}

/// Row `PF102`: the asked arcs [`crate::tight::bridge_at`] bridges, each linked at both ends
/// to its flank, asked with it as a ball's circular round or an equal chamfer (#12127).
fn bridges_in(
    body: &Brep,
    order: &[EdgeId],
    ask_of: &BTreeMap<EdgeId, usize>,
    asks: &[BlendAsk],
    links: &BTreeMap<VertexId, [EdgeId; 2]>,
    stands: &BTreeMap<FaceId, StandIn>,
    tolerance: Length,
) -> Vec<crate::tight::Bridge> {
    let mut out = Vec::new();
    for &e in order {
        let Some(ask) = ask_of.get(&e).and_then(|&i| asks.get(i)) else {
            continue;
        };
        // a round's ball, or an equal chamfer, its chord (#12127)
        let (big, profile) = match (&ask.size, ask.section) {
            (Size::Radius(big), Section::Circle) => (big.mm(), crate::tight::Profile::Ball),
            (Size::Chamfer(crate::Chamfer::Equal(d)), Section::Chord) => {
                (d.mm(), crate::tight::Profile::Chord)
            }
            _ => continue,
        };
        // the cheap test first: an arc tighter than the ball
        let tight = body.edge(e).is_some_and(|x| {
            matches!(x.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. } if c.radius().mm() < big)
        });
        if !tight {
            continue;
        }
        let Some(b) = crate::tight::bridge_at(body, stands, e, big, profile, tolerance.mm()) else {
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
    over: &'a over::Over,
    bend_of: &'a BTreeMap<EdgeId, Bend>,
    links: &'a BTreeMap<VertexId, [EdgeId; 2]>,
    /// The linked vertices joined across a sharp side edge ([`SideAt::JoinsAcross`]).
    across: &'a BTreeSet<VertexId>,
    asks: &'a [BlendAsk],
    ask_of: &'a BTreeMap<EdgeId, usize>,
    /// What the asks meet of the same blend's other passes ([`plan_after`]).
    earlier: Earlier<'a>,
    /// The ends with a style of their own ([`Reads::end_at`]).
    own_styles: &'a [crate::EndAt],
    /// The approximation tolerance, mm.
    tolerance: f64,
}

impl<'a> Ctx<'a> {
    /// The traced runs over `e`, in the order of the chains and their runs.
    ///
    /// # Errors
    ///
    /// [`PlanError::Exhausted`] and [`PlanError::Stopped`]: the look and each run found after the first
    /// are paid for before they are read.
    fn runs_over(
        &self,
        e: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<over::Found<'a>>, PlanError> {
        over::step(budget, stop)?;
        let mut runs = Vec::new();
        for at in self.over.runs(e) {
            if !runs.is_empty() {
                over::step(budget, stop)?;
            }
            runs.extend(over::found(self.chains, at));
        }
        Ok(runs)
    }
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
    let first_ask = blended
        .first()
        .and_then(|e| ctx.ask_of.get(e))
        .and_then(|&i| ctx.asks.get(i));
    let size = first_ask.map_or(0.0, |a| a.size.scale().mm());
    let reach = first_ask.map_or(Reach { foot: None }, Reach::of_ask);
    let rounds: Vec<_> = blended
        .iter()
        .map(|&e| (e, asked_reach(ctx.ask_of, ctx.asks, e)))
        .collect();
    let mut over = Vec::with_capacity(blended.len());
    for &e in &blended {
        over.push(ctx.runs_over(e, budget, stop)?);
    }
    let (mut others, mut own_seams) = corner_edges(body, v, &rounds)?;
    // where only seams that are no edges stand between two links of an open chain, the chain runs
    // on through no corner (row PF7490)
    if let [a, b] = blended[..]
        && ctx.links.contains_key(&v)
        && !one_closed_chain(ctx, [a, b], budget, stop)?
    {
        let (rest, seams) = crate::ball_seam::parted(body, v, others, &rounds);
        others = rest;
        own_seams.extend(seams);
    }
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
    let mut runs_out = false;
    let kind = match blended.as_slice() {
        _ if vanishes_at(v, &over) => CornerKind::End(EndKind::Vanishes),
        [e] if is_closed(body, *e)? => join(spans, budget)?,
        [e] => {
            let (kind, past) = end_at(
                body,
                v,
                (*e, over.first().map_or(&[][..], Vec::as_slice)),
                &others,
                (size, reach),
                ctx,
                budget,
                stop,
            )?
            .owing(&mut retried);
            runs_out = past;
            kind
        }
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
        (CornerKind::Join(_), [a, b]) if one_closed_chain(ctx, [*a, *b], budget, stop)? => Some(*a),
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
    // a Turn's shared support's own seam (row PF4882): no side edge between its faces, where
    // another side edge stays for the mitre. A seam that is the Turn's only other edge is the
    // crease the mitre runs across (a teardrop prism's tip, where its wall closes on itself).
    // So is the smooth edge between the two pieces of that support, one under each round
    // (row PF5210: a post's side split where its rim meets a gable's ridge), which the pin's
    // `side_edges_tangent` passes as it passes the seam, where the two rounds' rails cross it
    // at one point (the pin's `adjust_topology_nx2`: no adjustment, the mitre); where they
    // cross it apart, or one does not reach it, the split stays a side edge and the turn is
    // stepped there (rows PF528, PF962, PF1192: the pin splits the vertex).
    let (mut turn_seams, mut rest) = (Vec::new(), Vec::with_capacity(others.len()));
    let mut slight = false;
    for o in others {
        let split = kind == CornerKind::Turn && split_support(body, o, &blended);
        let at_once = if split {
            rails_cross_once(body, v, o, &blended, &over, ctx)?
        } else {
            None
        };
        if kind == CornerKind::Turn && shared_seam(body, o, &blended) {
            turn_seams.push(o);
        } else if let Some(line) = at_once
            && character(body, o, size, budget, stop)? == Character::Smooth
        {
            slight |= line;
            turn_seams.push(o);
        } else {
            rest.push(o);
        }
    }
    let others = rest;
    slight &= !others.is_empty();
    let (turn_seams, others) = if others.is_empty() {
        (Vec::new(), turn_seams)
    } else {
        (turn_seams, others)
    };
    // the crease two smooth faces open up between them, beside a wall both rounds roll on (row
    // PF12088)
    if let (CornerKind::Turn, &[a, b], &[o]) = (kind, blended.as_slice(), others.as_slice())
        && let [Some(ra), Some(rb)] = [0, 1].map(|i| over.get(i).and_then(|r| r.first()))
    {
        let runs = [ra.run, rb.run];
        slight |= crate::turn::slight::beside_crease(body, (v, o), [a, b], runs, budget, stop)?;
    }
    let sides = match (kind, blended.as_slice()) {
        (CornerKind::End(EndKind::OnEndFace), [e]) => match bend(e) {
            Some(mine) => same_sides(body, v, *e, &others, mine, size, budget, stop)?
                .owing(&mut retried)
                .map(|s| s.sides),
            None => None,
        },
        _ => None,
    };
    let hold = match (kind, blended.as_slice()) {
        (CornerKind::End(EndKind::OnEndFace), [e]) => match bend(e) {
            Some(mine) => {
                let cliffs = sides.is_some_and(|s| s.iter().all(|&(_, same)| !same));
                let own = crate::ends::own_style(ctx.own_styles, (*e, v));
                let stops = ctx.earlier.stops && own.is_none_or(|x| x == crate::EndStyle::Square);
                let read = (cliffs, stops);
                crate::free_cap::end_hold(body, (v, *e), &others, mine, read, budget, stop)?
            }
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
            own_seams,
            turn_seams,
            slight,
            runs_out: runs_out && kind == CornerKind::End(EndKind::OnEndFace),
            hold,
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
pub(crate) fn same_sides(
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

/// Whether `v` is a turn of two asked rounds (row `PF3781`): a vertex of three edges, `e`
/// and one other of `asked` among them, not a link of one chain (a vertex in `links`, where
/// the two asked edges run on into each other: a stall toward the join there with no roll-on
/// refuses by name, row `PF1602`).
fn turn_of_two(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    asked: &[EdgeId],
    links: &BTreeMap<VertexId, [EdgeId; 2]>,
) -> Result<bool, PlanError> {
    if links.contains_key(&v) {
        return Ok(false);
    }
    let vertex = body.vertex(v).ok_or(PlanError::NoVertex { vertex: v })?;
    let at: Vec<EdgeId> = vertex.edges().map(scx_brep::Edge::id).collect();
    let others = at.iter().filter(|&&x| x != e && asked.contains(&x)).count();
    Ok(at.len() == 3 && others == 1)
}

/// The reach of the round asked on `e`, none where it is not asked.
fn asked_reach(ask_of: &BTreeMap<EdgeId, usize>, asks: &[BlendAsk], e: EdgeId) -> Reach {
    let ask = ask_of.get(&e).and_then(|&i| asks.get(i));
    ask.map_or(Reach { foot: None }, Reach::of_ask)
}

/// The edges at `v` besides the `blended` ones, each once. A collapsed edge (a pole of a
/// sphere the rim runs through, which a record's body gains on import) is a point: it stands
/// between no side faces, so it is not one of them (PF1369; the pin's body has no such edge).
///
/// Nor is a ball's own seam that ends there, `v` on the ball's pole, the pole inside the band of the
/// one round over both edges beside it (each of `blended` has its round's reach), or the seam along
/// a `blended` arc ([`crate::ball_seam`], rows `PF7447`, `PF7490`): the face lies on both its sides.
pub(crate) fn others_at(
    body: &Brep,
    v: VertexId,
    blended: &[(EdgeId, Reach)],
) -> Result<Vec<EdgeId>, PlanError> {
    corner_edges(body, v, blended).map(|(others, _)| others)
}

/// [`others_at`], with the balls' own seams left out of them. They stay among the edges at a
/// closed edge's vertex, and where nothing else stands between two blended edges, which may be
/// links of a closed chain: no corners ([`crate::short_seam`]'s).
fn corner_edges(
    body: &Brep,
    v: VertexId,
    blended: &[(EdgeId, Reach)],
) -> Result<(Vec<EdgeId>, Vec<crate::ball_seam::BallSeam>), PlanError> {
    let vertex = body.vertex(v).ok_or(PlanError::NoVertex { vertex: v })?;
    let mut others = Vec::new();
    for e in vertex.edges() {
        let id = e.id();
        if matches!(e.shape(), EdgeShape::Collapsed) {
            continue;
        }
        if blended.iter().all(|b| b.0 != id) {
            others.push(id);
        }
    }
    for &(e, _) in blended {
        if is_closed(body, e)? {
            return Ok((others, Vec::new()));
        }
    }
    let (rest, seams) = crate::ball_seam::parted(body, v, others.clone(), blended);
    if rest.is_empty() && blended.len() == 2 {
        return Ok((others, Vec::new()));
    }
    Ok((rest, seams))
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

/// The wedge chain of the open chain of `edges` (in its order), where it reaches past them:
/// the chain continued at each end through the joints of `mitred` (a chamfer's links mitred at
/// a sharp side edge that run on within the tangency tolerance, the pin's `chains_among`),
/// in `edges`' direction (from their first link on, where it closes), and whether it is
/// open. `None` where no joint
/// of `mitred` continues it. Topology reads only.
fn wedge_chain(
    body: &Brep,
    edges: &[EdgeId],
    mitred: &BTreeMap<VertexId, [EdgeId; 2]>,
) -> Result<Option<(Vec<EdgeId>, bool)>, PlanError> {
    let (Some(&first), Some(&last)) = (edges.first(), edges.last()) else {
        return Ok(None);
    };
    let next = |v: VertexId, e: EdgeId| -> Option<EdgeId> {
        let [a, b] = *mitred.get(&v)?;
        if a == e {
            Some(b)
        } else if b == e {
            Some(a)
        } else {
            None
        }
    };
    // the chain's own ends: where its first link starts and its last ends
    let [s0, e0] = ends(body, first)?;
    let entry = match edges.get(1) {
        Some(&second) => {
            let [s1, e1] = ends(body, second)?;
            if s0 == s1 || s0 == e1 { e0 } else { s0 }
        }
        None => s0,
    };
    let exit = match edges.len() {
        1 => other_end(body, first, entry)?,
        n => {
            let before = edges.get(n - 2).copied().unwrap_or(first);
            let [s, e] = ends(body, last)?;
            let [bs, be] = ends(body, before)?;
            if s == bs || s == be { e } else { s }
        }
    };
    let mut group: Vec<EdgeId> = edges.to_vec();
    let (mut v, mut cur) = (exit, last);
    let mut closed = false;
    while let Some(p) = next(v, cur) {
        if p == first {
            closed = true;
            break;
        }
        if group.contains(&p) {
            break;
        }
        group.push(p);
        v = other_end(body, p, v)?;
        cur = p;
    }
    if !closed {
        let mut head = Vec::new();
        let (mut v, mut cur) = (entry, first);
        while let Some(p) = next(v, cur) {
            if group.contains(&p) || head.contains(&p) {
                break;
            }
            head.push(p);
            v = other_end(body, p, v)?;
            cur = p;
        }
        head.reverse();
        head.extend(group);
        group = head;
    }
    Ok((group.len() > edges.len()).then_some((group, !closed)))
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
/// Other edges smooth along their length are passed, as the pin passes them (row `PF5210`): one
/// sharp edge among them is the side edge. With two or more sharp other edges a face stands
/// between the side faces, or none is shared: the shared section ends on a cliff
/// ([`JoinKind::Cliff`]), which the pin builds by its overflow.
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
    // the pin's `side_edges_tangent` passes every other edge tangent along its length (a
    // seam of the support both rounds run along, or the smooth edge between two pieces of
    // it: row PF5210, an elliptic post's side split where its rim crosses a gable's ridge);
    // only a sharp one parts the rounds' balls, so one sharp edge among smooth ones is the
    // side edge, as where it stands alone
    //
    // A closed edge through `v` (a pocket's rim whose seam is at the vertex, T-7369, row
    // PF5524) leaves it at both its ends: two edges of the pin's ring of edge uses there, as
    // the same rim split elsewhere is two edges. Sharp, it is two sharp side edges.
    let o = match others {
        [o] if !is_closed(body, *o)? => *o,
        [] => return Ok(SideAt::Smooth),
        _ => {
            let mut sharp = None;
            for &o in others {
                if character(body, o, size, budget, stop)? == Character::Smooth {
                    continue;
                }
                if is_closed(body, o)? || sharp.replace(o).is_some() {
                    return Ok(SideAt::Smooth);
                }
            }
            match sharp {
                Some(o) => o,
                None => return Ok(SideAt::Smooth),
            }
        }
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

/// Whether rounds of two edges close on the vertex they share ([`closes_at`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Closing {
    /// Each closes on it: both edges' faces are tangent there, by bounded normals.
    Closes,
    /// Not both do, by bounded normals.
    Open,
    /// The normals at the end of `edge` do not decide it: one is not bounded, or the opening is
    /// within their error of the sine asked.
    Unread { edge: EdgeId },
}

/// Whether each of `edges` has its two faces tangent at its end at `v`, so that a round of either
/// closes on `v`. A round of radius `r` between faces that open by the sine `s` has a section `r s`
/// wide, so they are tangent where that is within the tolerance `tol`: `within` is `tol` over the
/// size. The width is that of a round by its radius alone: a chamfer is held to the same sine by
/// its setback, and a law by its largest size.
///
/// It is the end's own normals that decide ([`crate::end_read`]), at a pole the limits the edge
/// comes in to: how long the edge is, how it is split and how its curve is parameterised have no
/// part in it. Where they do not decide nothing stands in for them.
fn closes_at(
    body: &Brep,
    v: VertexId,
    edges: [EdgeId; 2],
    (tol, within): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Closing, PlanError> {
    let mut unread = None;
    for e in edges {
        let read = |cause| match cause {
            TraceError::Exhausted(x) => PlanError::Exhausted(x),
            TraceError::Stopped => PlanError::Stopped,
            cause => PlanError::Read { edge: e, cause },
        };
        let (_, [t0, t1]) = curve_of(body, e).map_err(read)?;
        let starts = body.edge(e).is_some_and(|x| x.start().id() == v);
        let t = if starts { t0 } else { t1 };
        let end = crate::end_read::end(body, e, t, (tol, within), budget, stop).map_err(read)?;
        if end.held {
            if end.tangent {
                continue;
            }
            return Ok(Closing::Open);
        }
        unread = unread.or(Some(e));
    }
    Ok(unread.map_or(Closing::Closes, |edge| Closing::Unread { edge }))
}

/// Whether every run of the blended edges at `v` vanishes there, both rails
/// ([`TraceEnd::Vanishes`]): `over`, the runs over each.
fn vanishes_at(v: VertexId, over: &[Vec<over::Found<'_>>]) -> bool {
    // a run over two of the edges is one
    let runs: BTreeMap<[usize; 2], &Run> = over.iter().flatten().map(|f| (f.at, f.run)).collect();
    let at_v = |r: &Run| {
        r.ends().iter().all(|rail| {
            rail.iter()
                .any(|x| matches!(x, TraceEnd::Vanishes { vertex } if *vertex == v))
        })
    };
    !runs.is_empty() && runs.len() == over.len() && runs.into_values().all(at_v)
}

/// The end of the chain holding `e` at its open end `v`, with whether the round run on past
/// `v` runs out of the part along an edge that continues `e` there ([`runs_on_past`], where
/// [`at_smooth`] took none).
#[allow(clippy::too_many_arguments)]
fn end_at(
    body: &Brep,
    v: VertexId,
    (e, over): (EdgeId, &[over::Found<'_>]),
    others: &[EdgeId],
    size: (f64, Reach),
    ctx: &Ctx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<(CornerKind, bool)>, PlanError> {
    // A sheet's free edge at the vertex leaves the round open there (the pin's open corner,
    // #24959): no face across it ends the round, and none of the other ends' tests reads it
    if open_at(body, v) {
        return Ok(Retried::clean((CornerKind::End(EndKind::Open), false)));
    }
    if let Some(edge) = held_to_tangent_end(body, v, (e, over), others, budget, stop)? {
        return Ok(Retried::clean((
            CornerKind::End(EndKind::AtSmooth { edge }),
            false,
        )));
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
            value: (CornerKind::End(EndKind::AtSmooth { edge: o }), false),
            retried,
        });
    }
    // A blend run on past this end into the part refuses before anything is built: only
    // where it runs on past the vertex at all ([`runs_on_past`]), the cap at a smooth vertex
    // having ended it otherwise.
    let past =
        runs_on_past(body, v, e, others, size.0, ctx.bend_of, budget, stop)?.owing(&mut retried);
    if past && let Some((vertex, fits)) = into_the_part(body, v, e, size.0, ctx, budget, stop)? {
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
    let over = (over.iter()).find(|f| f.planned.past_end.is_none_or(|at| at.link != e));
    let run = over.map(|f| f.run);
    // row PF14411: nor does a rail that stopped on the surface the other one rolled off, where
    // the piece past the seam leaves both its faces: the round ends as that piece does
    let off_both = over
        .and_then(|f| f.planned.piece_ending(e, v))
        .is_some_and(|(piece, _)| {
            (piece.ends().iter())
                .all(|rail| matches!(rail.get(side), Some(TraceEnd::Boundary { .. })))
        });
    let runs_out = !off_both
        && run.is_some_and(|r| {
            // row PF5695: a rail cut at its partner's led exit ([`Run::led_cut`]) does not run
            // out there: the roll-on piece past the exit carries it on
            r.ends().iter().enumerate().any(|(j, rail)| {
                matches!(rail.get(side), Some(TraceEnd::RunsOut { .. })) && !r.led_cut(1 - j, side)
            })
        });
    if runs_out {
        // a blend that runs on out of the part has no cap where its walls end before it has left
        // (rows BL41, PF8817)
        if past
            && let Some(cause) = run.and_then(|r| r.walls_end(side))
            && let Some(&ask) = ctx.ask_of.get(&e)
        {
            return Err(PlanError::trace(ask, cause));
        }
        // nor one whose march stopped at the end of a wall not proved to carry it on, one rail
        // still on its face, where two end faces meet: its other rail has not come to where the
        // next wall takes it over, and a blend built on that unfinished line leaves too much
        // (issue 4649)
        if let Some(r) = run
            && let Some(cause) = r.short_of_its_wall(side)
            && let Some(&ask) = ctx.ask_of.get(&e)
            && crate::runout::ends_on_two(body, v, e, &r.faces(), budget, stop)?
        {
            return Err(PlanError::trace(ask, cause));
        }
        return Ok(Retried {
            value: (CornerKind::End(EndKind::RunsOut), past),
            retried,
        });
    }
    Ok(Retried {
        value: (CornerKind::End(EndKind::OnEndFace), past),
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
    bend_of_sides(body, e, side).map(Character::Sharp)
}

/// [`character`] of `e` at its parameter `t`, not its middle: where it ends, say.
///
/// # Errors
///
/// As [`character`].
pub(crate) fn character_at(
    body: &Brep,
    e: EdgeId,
    t: f64,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Character, PlanError> {
    let read =
        read(body, e, t, budget, stop).and_then(|r| crate::chain::decide_sides(body, e, &r, size));
    match read {
        Ok((side, _)) => bend_of_sides(body, e, side).map(Character::Sharp),
        Err(TraceError::Smooth { .. }) => Ok(Character::Smooth),
        Err(cause) => Err(plan_read(e, cause)),
    }
}

/// Whether `e` is convex at all 17 readings along it ([`crate::chain::sides_along`], which proves
/// nothing between them): `false` for an edge read concave, or tangent, at one of them.
///
/// # Errors
///
/// As [`character`].
pub(crate) fn convex_along(
    body: &Brep,
    e: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    match crate::chain::sides_along(body, e, size, budget, stop) {
        Ok(Some(side)) => Ok(bend_of_sides(body, e, side)? == Bend::Convex),
        Ok(None) => Ok(false),
        Err(cause) => Err(plan_read(e, cause)),
    }
}

/// The bend of `e` whose faces have the ball on `side`, in the order of its fins.
fn bend_of_sides(body: &Brep, e: EdgeId, side: [Side; 2]) -> Result<Bend, PlanError> {
    let edge = body.edge(e).ok_or(PlanError::Read {
        edge: e,
        cause: TraceError::NoEdge { edge: e },
    })?;
    let mut inside = [false; 2];
    for ((slot, fin), s) in inside.iter_mut().zip(edge.fins()).zip(side) {
        let face = body.face(fin.face).ok_or(PlanError::Read {
            edge: e,
            cause: TraceError::NotTwoFaces { edge: e },
        })?;
        let solid_front = face.shell(FaceSide::Front).region().is_solid();
        *slot = (s == Side::Front) == solid_front;
    }
    match inside {
        [true, true] => Ok(Bend::Convex),
        [false, false] => Ok(Bend::Concave),
        _ => Err(PlanError::NoBend { edge: e }),
    }
}

/// The two vertices a link ends at ([`crate::EdgePieces::ends`]), a vertex between two of its edges none.
fn stretch_ends(body: &Brep, pieces: &crate::EdgePieces) -> Result<[VertexId; 2], PlanError> {
    let edge = pieces.lead();
    pieces.ends(body).ok_or(PlanError::Read {
        edge,
        cause: TraceError::NoEdge { edge },
    })
}

fn ends(body: &Brep, e: EdgeId) -> Result<[VertexId; 2], PlanError> {
    let edge = body.edge(e).ok_or(PlanError::Read {
        edge: e,
        cause: TraceError::NoEdge { edge: e },
    })?;
    Ok([edge.start().id(), edge.end().id()])
}

/// The edge of `others` that `e` runs on into at `v` where the faces of both turn tangent there and
/// change bend, or the body is smooth all round `v` ([`runs_on_tangent`]), and the chamfer of `e`
/// comes to it held to its distances (row `PF1992`: the outer half of a mitred elbow's joint, whose
/// chord lies inside the part): an [`EndKind::AtSmooth`] end, its cap the region between the chord
/// and the faces. A blend that vanishes there is [`EndKind::Vanishes`] before this is asked ([`vanishes_at`]).
fn held_to_tangent_end(
    body: &Brep,
    v: VertexId,
    (e, over): (EdgeId, &[over::Found<'_>]),
    others: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, PlanError> {
    if !over.iter().any(|f| f.run.blend().held_along()) {
        return Ok(None);
    }
    runs_on_tangent(body, v, e, others, budget, stop).map_err(|cause| match cause {
        TraceError::Exhausted(x) => PlanError::Exhausted(x),
        _ => PlanError::Stopped,
    })
}

/// The edge of `others`, open and beside a face of `e`, that `e` runs on into at `v` where the faces
/// of both turn tangent there: the crease goes on past `v` and changes its bend. Where the body is
/// smooth all round `v` instead, the first edge beside a face of `e`: the crease dies out there (a
/// corner where two rounds of one size meet the face above them), with no face across `v` to end a
/// chamfer that comes to it as wide as anywhere.
///
/// # Errors
///
/// [`TraceError::Exhausted`] and [`TraceError::Stopped`].
pub(crate) fn runs_on_tangent(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, TraceError> {
    if !crate::corner::tangent_at(body, e, v, budget, stop)?.value {
        return Ok(None);
    }
    for &o in others {
        if shares_face(body, e, o)
            && continues_at(body, e, o, v)
            && crate::corner::tangent_at(body, o, v, budget, stop)?.value
        {
            return Ok(Some(o));
        }
    }
    // no edge at `v` turns the body: the crease dies out in it, and no face across `v` ends it
    let mut first = None;
    for &o in others {
        if !crate::corner::tangent_at(body, o, v, budget, stop)?.value {
            return Ok(None);
        }
        if first.is_none() && shares_face(body, e, o) {
            first = Some(o);
        }
    }
    Ok(first)
}

/// The edge of `others` at `v` that `e` runs on into there as an [`EndKind::AtSmooth`] end
/// ([`end_at`]'s rule): not asked, tangent and sharp in `e`'s bend, and
///
/// - along a face of `e` (row `PF982`), and by the rule before Brett's D166 not running out of
///   the part ([`run_on_leaves`]); or
/// - between two faces that continue the two of `e` smoothly there ([`runs_past_both`], row
///   `PF11307`: the seam of two rounds of a pocket's floor, which runs on into the pocket's
///   upright corner), where the round run on is shown to run out of the part across neither
///   ([`past_both_stays`]): no face past `v` then ends it.
///
/// So too an edge of `others` that is no crease, where the body is smooth past `v` all the way round
/// from one of those two faces to the other ([`dies_past_both`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn at_smooth(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    (size, reach): (f64, Reach),
    (bend_of, earlier): (&BTreeMap<EdgeId, Bend>, Earlier<'_>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<EdgeId>>, PlanError> {
    // an end that meets another asked chamfer is the corner of both, on its end face (row PF7628)
    if earlier.ends.contains(&(e, v)) {
        return Ok(Retried::clean(None));
    }
    let Some(&mine) = bend_of.get(&e) else {
        return Ok(Retried::clean(None));
    };
    let mut retried = None;
    for &o in others {
        // an edge of a round an earlier pass of this blend made (the rounds that overflow go
        // first, row PF2368) is the other round of one blend: the two meet as the corner of
        // both, never with an End and its cap between them (the pin's `continuing_edges`,
        // `earlier_pass_faces`, the fork's 9822462)
        if made_earlier(body, o, earlier) {
            continue;
        }
        let beside = shares_face(body, e, o);
        if !beside && !runs_past_both(body, v, e, o, budget, stop)?.owing(&mut retried) {
            continue;
        }
        if !bend_runs_on(body, v, e, o, mine, size, budget, stop)?.owing(&mut retried) {
            continue;
        }
        let kept = if beside {
            earlier.stops || !run_on_leaves(body, v, e, o, (reach, earlier.cut), budget, stop)?
        } else {
            past_both_stays(body, v, e, o, (reach, earlier.cut), budget, stop)? == Some(true)
        };
        if kept {
            // no End at the smooth vertex where a face of `e` closes to a point there
            // (#30686): its rail crosses onto the face beyond first
            let closes =
                face_closes_at(body, v, e, others, mine, size, budget, stop)?.owing(&mut retried);
            return Ok(Retried {
                value: (!closes).then_some(o),
                retried,
            });
        }
    }
    // or it runs into the point where every other face at `v` turns smoothly
    let last = if others.iter().any(|&o| made_earlier(body, o, earlier)) {
        None
    } else {
        dies_past_both(body, v, e, others, (reach, earlier.cut), budget, stop)?.owing(&mut retried)
    };
    Ok(Retried {
        value: last,
        retried,
    })
}

/// Whether a face C of `e` (of bend `mine`) closes to a point at `v` before an end face E
/// (the pin's `blend_face_closes_at`, #30686): another of C's edges, of `others` at `v`, sharp
/// in `e`'s bend and not between faces tangent there, leaves `v` the way `e` does, within the
/// pin's fillet tangency, and its face beyond, E, meets `e`'s other face along an edge at `v`
/// too (a chamfer narrowing to nothing where its top edge runs tangent into a cone's circle, E
/// the cone). No rail on C reaches the plane through `v` square to `e`, whatever the radius:
/// it crosses onto E first, and the End is on E, not at the smooth vertex. Without such an E
/// (a ball's rim touching the face beyond at a point, #2175) the End stays at the smooth vertex.
#[allow(clippy::too_many_arguments)]
fn face_closes_at(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    mine: Bend,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let faces_of = |x: EdgeId| -> Vec<FaceId> {
        body.edge(x)
            .map_or_else(Vec::new, |g| g.fins().map(|f| f.face).collect())
    };
    let fil_faces = faces_of(e);
    let (&[f0, f1], Some(along)) = (fil_faces.as_slice(), crate::runout::leaving(body, e, v))
    else {
        return Ok(Retried::clean(false));
    };
    let sin = crate::corner::PIN_TANGENCY_SIN;
    let cos = (1.0 - sin * sin).sqrt();
    let mut retried = None;
    for &o in others {
        if is_closed(body, o)? {
            continue;
        }
        // C, the face that closes, and E, the face beyond the edge
        let (closing, beyond) = match *faces_of(o).as_slice() {
            [g0, g1] if (g0 == f0 || g0 == f1) && g1 != f0 && g1 != f1 => (g0, g1),
            [g0, g1] if (g1 == f0 || g1 == f1) && g0 != f0 && g0 != f1 => (g1, g0),
            _ => continue,
        };
        let Some(leave) = crate::runout::leaving(body, o, v) else {
            continue;
        };
        if leave.dot(along) <= cos {
            continue;
        }
        let tangent =
            crate::corner::tangent_at(body, o, v, budget, stop).map_err(|cause| match cause {
                TraceError::Exhausted(x) => PlanError::Exhausted(x),
                _ => PlanError::Stopped,
            })?;
        if tangent.owing(&mut retried)
            || character(body, o, size, budget, stop)? != Character::Sharp(mine)
        {
            continue;
        }
        // E is the End's end face: it meets the blend's other face at the vertex too
        let open = if closing == f0 { f1 } else { f0 };
        if others.iter().any(|&s| {
            let sf = faces_of(s);
            sf.contains(&open) && sf.contains(&beyond)
        }) {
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
    // Unlike [`at_smooth`], an edge of a round an earlier pass made is not passed over: the
    // pin's `blend_runs_out_past_vertex` asks `continuing_edges` with no earlier-pass faces
    // (`&[]`), so such an edge continuing `e` counts as the blend running on, and
    // [`into_the_part`] decides from the faces past `v` as for any other (row PF4046 review)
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

/// The edges at `v` between each face of `e` and a face of `o` of its own, where `e` and `o`
/// share none (row `PF11307`): the one on `e`'s first face, then the one on its second. `None`
/// by the body's topology where they share a face, or one of `e`'s meets neither of `o`'s along
/// an edge at `v`. Each edge at `v` is paid for as it is read.
///
/// # Errors
///
/// [`PlanError::Exhausted`] and [`PlanError::Stopped`].
fn joints_past_both(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    o: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[EdgeId; 2]>, PlanError> {
    let two = |x: EdgeId| -> Option<[FaceId; 2]> {
        let mut fins = body.edge(x)?.fins().map(|f| f.face);
        match (fins.next(), fins.next(), fins.next()) {
            (Some(f), Some(g), None) if f != g => Some([f, g]),
            _ => None,
        }
    };
    let (Some(mine), Some(past), Some(vertex)) = (two(e), two(o), body.vertex(v)) else {
        return Ok(None);
    };
    if mine.iter().any(|f| past.contains(f)) {
        return Ok(None);
    }
    // per face of `e`, the edge it meets each face of `o` along
    let mut met = [[None; 2]; 2];
    for x in vertex.edges() {
        stop.check().map_err(|_| PlanError::Stopped)?;
        budget.charge(1).map_err(PlanError::Exhausted)?;
        let Some(sides) = two(x.id()) else {
            continue;
        };
        for (f, row) in mine.iter().zip(&mut met) {
            for (g, slot) in past.iter().zip(row) {
                if slot.is_none() && sides.contains(f) && sides.contains(g) {
                    *slot = Some(x.id());
                }
            }
        }
    }
    Ok(match met {
        [[Some(x), _], [_, Some(y)]] | [[_, Some(x)], [Some(y), _]] => Some([x, y]),
        _ => None,
    })
}

/// Whether `o` runs on from `e` at `v` between two faces that continue the two of `e` smoothly
/// there, each across an edge at `v` whose faces meet tangentially (row `PF11307`, the pin's
/// `continuing_edges` with its `include_smooth_faces`).
fn runs_past_both(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    o: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let mut retried = None;
    if !continues_at(body, e, o, v) {
        return Ok(Retried::clean(false));
    }
    let Some(joints) = joints_past_both(body, v, e, o, budget, stop)? else {
        return Ok(Retried::clean(false));
    };
    let closing = closing_at(body, v, budget, stop)?;
    for x in joints {
        let tangent = smooth_at(body, x, v, &closing, budget, stop)?;
        if !tangent.owing(&mut retried) {
            return Ok(Retried {
                value: false,
                retried,
            });
        }
    }
    Ok(Retried {
        value: true,
        retried,
    })
}

/// Whether `o` lies on a face an earlier pass of this blend made.
fn made_earlier(body: &Brep, o: EdgeId, earlier: Earlier<'_>) -> bool {
    !earlier.faces.is_empty()
        && body
            .edge(o)
            .is_some_and(|x| x.fins().any(|f| earlier.faces.contains(&f.face)))
}

/// Whether the two faces of `e` meet at an angle at its end `v`, past the pin's tangency, from both
/// normals read there: `Some(true)` for a crease, `Some(false)` where they are tangent. `None` where one
/// of them is not read: that is no crease, and no tangency.
fn crease_at(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, PlanError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Ok(None);
    };
    let t = if edge.start().id() == v {
        interval.min()
    } else {
        interval.max()
    };
    match read(body, e, t, budget, stop) {
        Ok(r) => {
            let [a, b] = r.n;
            let sin = a.cross(b).length();
            Ok(sin
                .is_finite()
                .then_some(sin > crate::corner::PIN_TANGENCY_SIN))
        }
        Err(TraceError::Exhausted(x)) => Err(PlanError::Exhausted(x)),
        Err(TraceError::Stopped) => Err(PlanError::Stopped),
        Err(_) => Ok(None),
    }
}

/// The faces that close to a point at `v`: a collapsed edge of theirs lies there. Each edge at `v` is paid
/// for as it is looked at.
pub(crate) fn closing_at(
    body: &Brep,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, PlanError> {
    let mut found = Vec::new();
    for c in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
        stop.check().map_err(|_| PlanError::Stopped)?;
        budget.charge(1).map_err(PlanError::Exhausted)?;
        if matches!(c.shape(), EdgeShape::Collapsed) {
            found.extend(c.fins().map(|f| f.face));
        }
    }
    Ok(found)
}

/// Whether the two faces of `o` run on into each other at its end `v`. Where one of them is among
/// `closing`, those that close to a point there ([`closing_at`]), the point alone has no normal, and what
/// its partials give is their rounding: each face's normal is then the one `o` comes in to, by `o`'s own
/// place on it ([`crate::end_read::toward`]), and the answer is `true` only where the bounds of both show
/// it. Else it is [`crate::corner::tangent_at`]'s. Each normal read is paid for.
pub(crate) fn smooth_at(
    body: &Brep,
    o: EdgeId,
    v: VertexId,
    closing: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let no = Ok(Retried::clean(false));
    let (Some(edge), Some(vertex)) = (body.edge(o), body.vertex(v)) else {
        return no;
    };
    if !edge.fins().any(|f| closing.contains(&f.face)) {
        return crate::corner::tangent_at(body, o, v, budget, stop).map_err(|cause| match cause {
            TraceError::Exhausted(x) => PlanError::Exhausted(x),
            _ => PlanError::Stopped,
        });
    }
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return no;
    };
    let uses: Vec<_> = edge.uses().collect();
    let (&[a, b], Some(way)) = (uses.as_slice(), crate::runout::leaving(body, o, v)) else {
        return no;
    };
    if a.face().id() == b.face().id() {
        return no;
    }
    let t = if edge.start().id() == v {
        interval.min()
    } else {
        interval.max()
    };
    let sin = crate::corner::PIN_TANGENCY_SIN;
    let tol = body.resolution().approx().mm();
    let mut sides = Vec::with_capacity(2);
    for u in [a, b] {
        stop.check().map_err(|_| PlanError::Stopped)?;
        budget.charge(1).map_err(PlanError::Exhausted)?;
        let read = crate::end_read::toward(u, t, vertex.point(), (tol, sin), budget, stop);
        let read = read.map_err(|cause| match cause {
            TraceError::Exhausted(x) => PlanError::Exhausted(x),
            _ => PlanError::Stopped,
        })?;
        let Some((n, error)) = read else {
            return no;
        };
        // the way into the face from the edge, along one way of the edge for both
        let run = if u.sense() == Sense::Forward {
            way
        } else {
            -way
        };
        sides.push((n, n.cross(run), error));
    }
    let &[(n, into, d), (m, beyond, e)] = sides.as_slice() else {
        return no;
    };
    // a product of two unit vectors is off by no more than this
    let off = d + e + d * e;
    Ok(Retried::clean(
        n.cross(m).length() + off <= sin && into.dot(beyond) + off < 0.0,
    ))
}

/// The edge of `others` that `e` runs on into at `v` where it is the only crease there: each face
/// of `e` goes on smoothly across its one other edge at `v`, and so does every face past those (the
/// seam of two rounds of a pocket's floor that comes right up to the rounds of the pocket's rim,
/// whose corner closes to a point there), and the round run on is shown to run out of the part
/// across neither face of `e` ([`past_both_stays`]). Where several edges run on (both sides of such a
/// corner), that is asked of each, and the first is named. `None` elsewhere.
fn dies_past_both(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    others: &[EdgeId],
    (reach, cut): (Reach, &CutEdges),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<EdgeId>>, PlanError> {
    let none = Ok(Retried::clean(None));
    let mut on = Vec::new();
    for &o in others {
        stop.check().map_err(|_| PlanError::Stopped)?;
        budget.charge(1).map_err(PlanError::Exhausted)?;
        if !shares_face(body, e, o) && continues_at(body, e, o, v) {
            on.push(o);
        }
    }
    let Some(&first) = on.first() else {
        return none;
    };
    // `e` itself is a crease at `v`, read there: an end that is not read is none
    if crease_at(body, e, v, budget, stop)? != Some(true) {
        return none;
    }
    let closing = closing_at(body, v, budget, stop)?;
    let mut beside = 0_usize;
    for &o in others {
        stop.check().map_err(|_| PlanError::Stopped)?;
        budget.charge(1).map_err(PlanError::Exhausted)?;
        if body
            .edge(o)
            .is_some_and(|x| matches!(x.shape(), EdgeShape::Collapsed))
        {
            // a face of `e` that closes to a point at `v` has no one normal to read there
            if shares_face(body, e, o) {
                return none;
            }
            continue;
        }
        let smooth = smooth_at(body, o, v, &closing, budget, stop)?;
        if !smooth.value || smooth.retried.is_some() {
            return none;
        }
        beside += usize::from(shares_face(body, e, o));
    }
    // one more edge on each of its faces
    if beside != 2 {
        return none;
    }
    for o in on {
        if past_both_stays(body, v, e, o, (reach, cut), budget, stop)? != Some(true) {
            return none;
        }
    }
    Ok(Retried::clean(Some(first)))
}

/// Whether no face past `v` ends the round of `e` run on there along `o`, which shares no face with
/// it, `o` read against each face of `e` by [`run_on_leaves`]'s rule: `Some(true)` where `e` bends
/// at `v` and it is shown that `o` does not turn away from it across either face. `Some(false)`
/// where the round run on is shown to run out of the part across one (the faces past `v` cut it
/// there, row `PF982`), and where `e` runs straight on over the shorter of the two edges, to half the
/// accuracy: the round goes on along that line, and faces that turn out over it cut it. `None` where
/// it is not decided.
///
/// The pin asks that it runs out across both, whatever `e` does. Across one is enough: a face that
/// falls away from the round run on ends it, whatever the other one does.
fn past_both_stays(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    o: EdgeId,
    (reach, cut): (Reach, &CutEdges),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, PlanError> {
    let supports: Vec<FaceId> = body
        .edge(e)
        .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect());
    let flat = 0.5 * body.resolution().approx().mm();
    let (mut all, mut bends) = (Some(true), false);
    for a in supports {
        let Some(r) = run_on_read_on(body, v, (e, o), a, cut, budget, stop)? else {
            all = None;
            continue;
        };
        let [_, second, third] = r.e;
        bends |= (second * r.span * r.span).abs() > flat
            || (third * r.span * r.span * r.span).abs() > flat;
        match leaves_shown(body, &r, reach) {
            Some(true) => return Ok(Some(false)),
            Some(false) => {}
            None => all = None,
        }
    }
    Ok(if bends { all } else { Some(false) })
}

/// The edges at `v` but `e`, in id order, each paid for before it is kept.
fn star_but(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeId>, PlanError> {
    let mut others = Vec::new();
    for x in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
        stop.check().map_err(|_| PlanError::Stopped)?;
        budget.charge(1).map_err(PlanError::Exhausted)?;
        if x.id() != e {
            others.push(x.id());
        }
    }
    Ok(others)
}

/// Whether a round of radius `r` along `e` ends at `v` on a cap square to `e` for an edge between
/// two faces that continue both of `e`'s ([`at_smooth`]'s second case), told from the body alone.
/// `false` also where that is not decided. Each edge at `v` is paid for.
///
/// # Errors
///
/// [`PlanError::Exhausted`] and [`PlanError::Stopped`], and an edge that is not read.
pub(crate) fn capped_past_both(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let reach = Reach {
        foot: (r > 0.0).then(|| r.recip()),
    };
    let Character::Sharp(mine) = character(body, e, r, budget, stop)? else {
        return Ok(false);
    };
    let others = star_but(body, v, e, budget, stop)?;
    let cut = CutEdges::default();
    for &o in &others {
        stop.check().map_err(|_| PlanError::Stopped)?;
        budget.charge(1).map_err(PlanError::Exhausted)?;
        let past = runs_past_both(body, v, e, o, budget, stop)?;
        if !past.value || past.retried.is_some() {
            continue;
        }
        let on = bend_runs_on(body, v, e, o, mine, r, budget, stop)?;
        if on.value
            && on.retried.is_none()
            && past_both_stays(body, v, e, o, (reach, &cut), budget, stop)? == Some(true)
        {
            return Ok(true);
        }
    }
    Ok(
        dies_past_both(body, v, e, &others, (reach, &cut), budget, stop)?
            .value
            .is_some(),
    )
}

/// Whether `a` and `b` are links of one closed chain, asked as one.
///
/// # Errors
///
/// [`PlanError::Exhausted`] and [`PlanError::Stopped`]: the look and each chain found after the first are
/// paid for before they are read.
fn one_closed_chain(
    ctx: &Ctx<'_>,
    [a, b]: [EdgeId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    if ctx.ask_of.get(&a).is_none() || ctx.ask_of.get(&a) != ctx.ask_of.get(&b) {
        return Ok(false);
    }
    over::step(budget, stop)?;
    for (n, i) in ctx.over.chains(a).enumerate() {
        if n > 0 {
            over::step(budget, stop)?;
        }
        if ctx.chains.get(i).is_some_and(|p| p.chain().is_closed()) && ctx.over.has(i, b) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `o` is a seam of a face both `blended` edges run along: both its fins on that one
/// face (row `PF4882`). The face lies on both sides of it, so it stands between no two of the
/// corner's faces.
fn shared_seam(body: &Brep, o: EdgeId, blended: &[EdgeId]) -> bool {
    let Some(edge) = body.edge(o) else {
        return false;
    };
    let mut fins = edge.fins().map(|f| f.face);
    let (Some(f), Some(g), None) = (fins.next(), fins.next(), fins.next()) else {
        return false;
    };
    f == g
        && blended.iter().all(|&e| {
            body.edge(e)
                .is_some_and(|x| x.fins().any(|fin| fin.face == f))
        })
}

/// Whether `o` stands between two faces each of which one of the two `blended` edges runs
/// along, the other on the other (row `PF5210`): the two pieces of the support both rounds
/// share, where it is split.
fn split_support(body: &Brep, o: EdgeId, blended: &[EdgeId]) -> bool {
    let faces = |e: EdgeId| -> Option<Vec<FaceId>> {
        body.edge(e).map(|x| x.fins().map(|f| f.face).collect())
    };
    let &[a, b] = blended else {
        return false;
    };
    let (Some(of_o), Some(on_a), Some(on_b)) = (faces(o), faces(a), faces(b)) else {
        return false;
    };
    let [f, g] = of_o[..] else {
        return false;
    };
    f != g && ((on_a.contains(&f) && on_b.contains(&g)) || (on_a.contains(&g) && on_b.contains(&f)))
}

/// Whether the two rounds of `blended` at `v` cross the split `o` of the support they share
/// ([`split_support`]) at one point, within the approximation tolerance and the crossings'
/// bounds (row `PF5210`, the pin's `adjust_topology_nx2`: rails hitting the side edge at one
/// point need no adjustment, the turn's mitre takes them there; apart, the pin splits the
/// vertex, a stepped turn). Each round's crossing is its traced rail's leave across `o` at
/// its run's end at `v`; a round with none there does not cross it.
///
/// Two rounds whose rib is the line on both ([`crate::turn::slight::turns`], row `PF7802`) reach
/// the split `r (1 / cos a - 1)` apart at a turn `a`: one point to the pin up to its corner
/// tolerance ([`crate::turn::corner_tol`]), and to that rib alone. `None` where they do not
/// cross it at one point, else whether the rib is that line.
fn rails_cross_once(
    body: &Brep,
    v: VertexId,
    o: EdgeId,
    blended: &[EdgeId],
    over: &[Vec<over::Found<'_>>],
    ctx: &Ctx<'_>,
) -> Result<Option<bool>, PlanError> {
    let &[a, b] = blended else {
        return Ok(None);
    };
    let crossing = |i: usize, e: EdgeId| -> Result<Option<(&Run, Leave)>, PlanError> {
        for f in over.get(i).into_iter().flatten() {
            let Some(ls) = f.planned.leaves().get(f.at[1]) else {
                continue;
            };
            let ev = ends(body, e)?;
            if let Some(l) = ls
                .iter()
                .find(|l| l.edge() == o && ev.get(l.end()) == Some(&v))
            {
                return Ok(Some((f.run, *l)));
            }
        }
        Ok(None)
    };
    let (Some((ra, la)), Some((rb, lb))) = (crossing(0, a)?, crossing(1, b)?) else {
        return Ok(None);
    };
    let apart = (la.on_edge() - lb.on_edge()).length();
    let line = crate::turn::slight::turns(body, v, o, [a, b], [ra, rb]);
    let within = if line {
        ctx.tolerance.max(crate::turn::corner_tol(body, [a, b]))
    } else {
        ctx.tolerance
    };
    Ok((apart <= within + la.gap() + lb.gap()).then_some(line))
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
/// test: `leave_e . leave_o < -cos(tangency)`; [`crate::chain::within_tangency`]). Two edges leaving the same way meet in a
/// cusp, which nothing continues; a closed edge or one with no tangent there leaves no way.
pub(crate) fn continues_at(body: &Brep, e: EdgeId, o: EdgeId, v: VertexId) -> bool {
    let closed = |x: EdgeId| body.edge(x).is_none_or(|x| x.start().id() == x.end().id());
    if closed(e) || closed(o) {
        return false;
    }
    match (
        crate::runout::leaving(body, e, v),
        crate::runout::leaving(body, o, v),
    ) {
        (Some(a), Some(b)) => crate::chain::within_tangency(a, -b),
        _ => false,
    }
}

/// Whether another edge at `v` runs on from `e` there ([`continues_at`]) along a face of `e`.
pub(crate) fn runs_on_beside(body: &Brep, e: EdgeId, v: VertexId) -> bool {
    body.vertex(v).is_some_and(|x| {
        x.edges().any(|o| {
            o.id() != e && shares_face(body, e, o.id()) && continues_at(body, e, o.id(), v)
        })
    })
}

/// Whether the blend of `run` ends at `seam`, a rail's crossing of a smooth seam, where the
/// other rail runs out (row `PF936`): at the open end `v` an edge that is not asked continues
/// the run's edge and turns into the face they share, so the blend runs out of the part
/// ([`run_on_shown`]: not where that is not shown), and the seam is the vertex's other edge, both between a support and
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
    let e = run.at_vertex(body, v);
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
    let others = others_at(body, v, &[(e, Reach::of_run(run))])?;
    if others.iter().any(|o| bend_of.contains_key(o)) {
        return Ok(Retried::clean(false));
    }
    let mut retried = None;
    for o in others {
        if bend_runs_on(body, v, e, o, mine, size, budget, stop)?.owing(&mut retried)
            && run_on_shown(body, v, (e, o), run, budget, stop)? == Some(true)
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

/// The one face `e` and `o` share, whose heights [`run_on_leaves`] compares; `None` by the
/// body's topology where they share none or two, or `o` has every face of `e` (one face round
/// the vertex: the round run on would follow the edge).
fn run_on_face(body: &Brep, e: EdgeId, o: EdgeId) -> Result<Option<FaceId>, PlanError> {
    let faces = |x: EdgeId| -> Result<Vec<FaceId>, PlanError> {
        let edge = body.edge(x).ok_or(PlanError::Read {
            edge: x,
            cause: TraceError::NoEdge { edge: x },
        })?;
        Ok(edge.fins().map(|f| f.face).collect())
    };
    let (fe, fo) = (faces(e)?, faces(o)?);
    if fe.iter().all(|f| fo.contains(f)) {
        return Ok(None);
    }
    let shared: Vec<FaceId> = fe.iter().copied().filter(|f| fo.contains(f)).collect();
    Ok(match shared.as_slice() {
        &[a] => Some(a),
        _ => None,
    })
}

/// [`run_on_leaves`]'s reading ([`RunOnRead`]); `None` where it reads nothing to compare
/// (no face to compare on ([`run_on_face`]), a curve with no speed there, no span).
fn run_on_read<'a>(
    body: &'a Brep,
    v: VertexId,
    e: EdgeId,
    o: EdgeId,
    cut: &CutEdges,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RunOnRead<'a>>, PlanError> {
    match run_on_face(body, e, o)? {
        Some(a) => run_on_read_on(body, v, (e, o), a, cut, budget, stop),
        None => Ok(None),
    }
}

/// [`run_on_read`] with the heights taken into the support `a` of `e`, whether or not `o` lies
/// on it ([`past_both_stays`]).
fn run_on_read_on<'a>(
    body: &'a Brep,
    v: VertexId,
    (e, o): (EdgeId, EdgeId),
    a: FaceId,
    cut: &CutEdges,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RunOnRead<'a>>, PlanError> {
    let read_err = |edge: EdgeId| move |cause: TraceError| plan_read(edge, cause);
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
        .find_map(|(&f, into)| (f == a).then_some(into))
    else {
        return Ok(None);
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
        return Ok(None);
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
    let (Some(eh), Some(oh)) = (
        heights(je.d[0], je.d[1], je.d[2]),
        heights(jo.d[0], jo.d[1], jo.d[2]),
    ) else {
        return Ok(None);
    };
    // over the shorter of the two edges' chords from v
    let at = body
        .vertex(v)
        .ok_or(PlanError::Read {
            edge: e,
            cause: TraceError::NoEdge { edge: e },
        })?
        .point();
    let (mut span, mut was) = (f64::INFINITY, f64::INFINITY);
    for x in [e, o] {
        let far = other_end(body, x, v)?;
        if far != v
            && let Some(p) = body.vertex(far)
        {
            let chord = (p.point() - at).length();
            span = span.min(chord);
            // an edge an earlier pass cut short, as far as it ran before (row PF11647)
            was = was.min(cut.reach(x, v).map_or(chord, |reach| reach.max(chord)));
        }
    }
    if !(span > 0.0 && span.is_finite()) {
        return Ok(None);
    }
    Ok(Some(RunOnRead {
        e: eh,
        o: oh,
        span,
        was,
        ce,
        te,
        e_start,
        co,
        to,
        o_start,
        along,
        d,
        flat: body.edge(o).is_some_and(|x| {
            x.fins().filter(|f| f.face != a).all(|f| {
                body.face(f.face)
                    .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
            })
        }),
    }))
}

/// What [`run_on_leaves`] reads of `e` and `o` at their vertex: their heights' first three
/// terms over the distance past the vertex along `e`'s tangent, into the face they share, the
/// span they are read over, and the curves for the higher orders.
struct RunOnRead<'a> {
    e: [f64; 3],
    o: [f64; 3],
    span: f64,
    /// That span on the body before the first pass of the blend ([`CutEdges`]): the one the
    /// round's running out of the part is decided over. `span` where no pass cut either short.
    was: f64,
    ce: &'a Curve,
    te: f64,
    e_start: bool,
    co: &'a Curve,
    to: f64,
    o_start: bool,
    along: Vec3,
    d: Vec3,
    /// Whether `o`'s faces but the shared one are planes: the end face the run-on's cut
    /// crosses is flat along it ([`Reach`]).
    flat: bool,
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
/// their derivatives there, over the shorter of the two edges' chords from `v` (of those in `cut`,
/// which an earlier pass cut short, as they were before it), against the
/// resolution: first the bend (`o` leaving under `e` continued, deeper than the tolerance,
/// keeps the part across the run-on and the cap), then the second orders where they differ
/// more than both third orders, else `o`'s third order.
pub(crate) fn run_on_leaves(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    o: EdgeId,
    (reach, cut): (Reach, &CutEdges),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    Ok(run_on_read(body, v, e, o, cut, budget, stop)?.is_some_and(|r| leaves(body, &r, reach)))
}

/// What a round's run-on past a smooth vertex may take off (row `PF4137`), from its section
/// and size: material under it no deeper than the zone, where its rib across that material
/// is built with the corner the cut turns where it leaves the rail line
/// ([`crate::rib_march::Touch`]) or crosses it without one; elsewhere no deeper than half the
/// accuracy, which the cut closes across (row PF4046).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Reach {
    /// The section's curvature at its foot, where it meets the face it runs on (in 1/mm): a
    /// circle's, `1 / r`; a chord's, zero (it crosses the face, so its cut crosses the
    /// material's face with no corner). `None` for every other section (a net's, a conic's,
    /// a varying size's): its cut closes across the material.
    foot: Option<f64>,
}

impl Reach {
    /// The reach of an ask's round.
    pub(crate) fn of_ask(a: &BlendAsk) -> Self {
        let foot = match (a.section, &a.size) {
            (Section::Circle, Size::Radius(r)) if r.mm() > 0.0 => Some(1.0 / r.mm()),
            (Section::Chord, _) => Some(0.0),
            _ => None,
        };
        Self { foot }
    }

    /// The reach of a run's round, as its ask's ([`Self::of_ask`]).
    pub(crate) fn of_run(run: &Run) -> Self {
        use scx_surface::blend::Size as Held;
        let blend = run.blend();
        let foot = match (blend.section(), blend.size()) {
            (Section::Circle, Held::Constant(r)) if r.mm() > 0.0 => Some(1.0 / r.mm()),
            (Section::Chord, _) => Some(0.0),
            _ => None,
        };
        Self { foot }
    }

    /// [`Self::tol`] at every slope `first` holds: the least and the largest it may be, the
    /// test of the slope rounded outward.
    fn tols(self, body: &Brep, first: Ivl, flat: bool) -> [f64; 2] {
        let res = body.resolution();
        let (half, zone) = (0.5 * res.approx().mm(), res.zone().mm());
        let Some(k) = self.foot.filter(|_| flat) else {
            return [half; 2];
        };
        // the curvature is the size's, rounded once
        let k = if k > 0.0 {
            Ivl::new(k.next_down(), k.next_up())
        } else {
            Ivl::from(k)
        };
        let steep = size(first);
        let slant = |f: f64| {
            let f = Ivl::from(f);
            f / (f.square() + Ivl::from(1.0)).sqrt() * Ivl::from(scx_curve::BOUNDED_SCALE_PARTS)
        };
        if slant(steep.lo).lo >= k.hi {
            [zone; 2]
        } else if slant(steep.hi).hi < k.lo {
            [half; 2]
        } else {
            [half.min(zone), half.max(zone)]
        }
    }

    /// The radius of the ball that rolls the round, where one does ([`Self::of_ask`]'s circle).
    pub(crate) fn ball(self) -> Option<f64> {
        self.foot.filter(|k| *k > 0.0).map(f64::recip)
    }

    /// The deepest material the run-on takes off, where the edge it runs on along leaves
    /// the round's edge continued at the slope `first` (its height's first order over the
    /// distance past the vertex, [`run_on_leaves`]'s reading): the zone where the cut's
    /// corner at the material's far end, where it leaves the rail line square, turns no
    /// tighter than the radius test's tolerance (test 14, the pin's `bounded_scale`: a
    /// ten-thousandth of the curve's speed, [`scx_curve::BOUNDED_SCALE_PARTS`]; the cut's
    /// parameter runs at about unit speed, [`crate::rib_march::Touch`]). Its radius is the
    /// two surfaces' crossing's, `sin(slant) / k`, `k` the section's curvature at its foot,
    /// where the end face is a plane (`flat`, as [`run_on_read`] reads it). Elsewhere half the
    /// accuracy.
    fn tol(self, body: &Brep, first: f64, flat: bool) -> f64 {
        let res = body.resolution();
        let half = 0.5 * res.approx().mm();
        let Some(k) = self.foot.filter(|_| flat) else {
            return half;
        };
        let slant = first.abs() / fmath::hypot(first, 1.0);
        if slant * scx_curve::BOUNDED_SCALE_PARTS >= k {
            res.zone().mm()
        } else {
            half
        }
    }
}

/// [`run_on_leaves`] from its reading.
fn leaves(body: &Brep, r: &RunOnRead<'_>, reach: Reach) -> bool {
    let ([e1c, e2c, e3c], [o1c, o2c, o3c], span) = (r.e, r.o, r.was);
    let side = |start: bool| {
        if start {
            Approach::Above
        } else {
            Approach::Below
        }
    };
    // the zone (the pin's `zone_tol3d` in `run_on_leaves_the_part`, row PF4137): material
    // under the run-on no deeper than this is one place with the round's support continued
    // (12-10 (a)), so the run-on takes it off, reported as removed ([`run_on_fin`], row
    // PF4136), where its rib across it is built ([`Reach`]); deeper, the cap keeps it (a
    // wall kinked by `eps` past a radius-10 arc's tangent end leaves a fin `5 eps^2` deep:
    // a round of radius 1 runs on to eps 1.41e-3, capped from 1.42e-3)
    let tol = reach.tol(body, o1c - e1c, r.flat);
    // the bend: o leaving under e continued, deeper than the tolerance, keeps the part
    // across the round run on
    if depth_under(o1c - e1c, o2c - e2c, span) > tol {
        return false;
    }
    let second = (o2c - e2c) * span * span;
    if second.abs() > (o3c.abs() + e3c.abs()) * span * span * span {
        return second > tol;
    }
    let third = o3c * span * span * span;
    if third.abs() > tol {
        return third > tol;
    }
    // o flat to its third order at v: the edge of a Gⁿ round, which meets its support with
    // contact of order n + 1 (a G2 front round's end profile, row PF2002). The first higher
    // order at which it stands off e continued by more than the tolerance over the span says
    // where it turns, as the orders above do; none (o along e continued to every order read,
    // as one circle's two arcs), and the cap stays
    let series = |c: &Curve, t: f64, start: bool| {
        let d = c.jet::<HIGHEST_ORDER>(t, side(start)).d;
        height_series(&d, r.along, r.d, |x| {
            (x != 0.0 && !x.is_nan()).then_some(x > 0.0)
        })
        .filter(|h| h.iter().all(|c| c.is_finite()))
    };
    let (Some(co_k), Some(ce_k)) = (series(r.co, r.to, r.o_start), series(r.ce, r.te, r.e_start))
    else {
        return false;
    };
    let mut reach = span * span * span;
    for (ok, ek) in co_k.iter().zip(ce_k).skip(4) {
        reach *= span;
        let term = (ok - ek) * reach;
        if term.abs() > tol {
            return term > tol;
        }
    }
    false
}

/// [`run_on_leaves`] as the site [`Owed::EndReads`] asks it for `run` past `v` from its edge
/// `e` along `o`: its answer where it is shown ([`leaves_shown`]), `None` where neither answer
/// is, so that neither polarity rests on a comparison the rounding can turn. Its Sample arm
/// reads it in `f64`.
fn run_on_shown(
    body: &Brep,
    v: VertexId,
    (e, o): (EdgeId, EdgeId),
    run: &Run,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, PlanError> {
    if run_on_face(body, e, o)?.is_none() {
        // by topology: the round would follow `o`
        return Ok(Some(false));
    }
    let reach = Reach::of_run(run);
    let sampled = ends_read(run.proofs()).is_some();
    let Some(r) = run_on_read(body, v, e, o, run.cut(), budget, stop)? else {
        // the pin's reading takes an edge it cannot compare for one that keeps the part
        return Ok(sampled.then_some(false));
    };
    Ok(if sampled {
        Some(leaves(body, &r, reach))
    } else {
        leaves_shown(body, &r, reach)
    })
}

/// The answer of [`leaves`]' rule where every value its terms can have gives the same one;
/// `None` where they do not.
///
/// The rule is a local one, and this shows that rule's answer, not where `o` lies along the
/// span: it compares the terms of the two edges' series at the vertex, to the order
/// [`HIGHEST_ORDER`], in the frame [`run_on_read`] took there (the direction along `e` and the
/// one into the face, as they are) over the span it read. The remainders past those terms are
/// not bounded. The terms' values are enclosed, with both tolerances where [`Reach`]'s test of
/// the slope is not certain and both branches where which order decides is not.
fn leaves_shown(body: &Brep, r: &RunOnRead<'_>, reach: Reach) -> Option<bool> {
    let series = |c: &Curve, t: f64, start: bool| {
        let side = if start {
            Approach::Above
        } else {
            Approach::Below
        };
        let d = c.jet_over::<Ivl, HIGHEST_ORDER>(Ivl::from(t), side).d;
        height_series(&d, r.along.map(Ivl::from), r.d.map(Ivl::from), |x| {
            (x.lo > 0.0 || x.hi < 0.0).then_some(x.lo > 0.0)
        })
    };
    decided(
        &series(r.ce, r.te, r.e_start)?,
        &series(r.co, r.to, r.o_start)?,
        r.was,
        |first| reach.tols(body, first, r.flat),
    )
}

/// [`leaves_shown`]'s comparison of the heights' terms `e` and `o` (coefficient `k` of the
/// distance's power `k`) over `span`, against the least and the largest tolerance `tols` may
/// take at the difference of the first ones.
fn decided(
    e: &[Ivl; HIGHEST_ORDER + 1],
    o: &[Ivl; HIGHEST_ORDER + 1],
    span: f64,
    tols: impl Fn(Ivl) -> [f64; 2],
) -> Option<bool> {
    let [_, e1, e2, e3, ..] = *e;
    let [_, o1, o2, o3, ..] = *o;
    let (first, second) = (o1 - e1, o2 - e2);
    if !(first.is_finite() && second.is_finite() && span > 0.0) {
        return None;
    }
    let [least, most] = tols(first);
    let span = Ivl::from(span);
    // the answers some value of the terms gives
    let (mut leaves, mut stays) = (false, false);
    let under = depth_over(first, second, span);
    if !under.is_finite() {
        return None;
    }
    // the bend: deeper than the tolerance, the part is kept
    stays |= under.hi > least;
    if under.lo <= most {
        let cube = span * span.square();
        let rise = second * span.square();
        let higher = (size(o3) + size(e3)) * cube;
        // the second orders decide where they differ more than both third orders
        if rise.mag() > higher.lo {
            leaves |= rise.hi > least;
            stays |= rise.lo <= most;
        }
        // else the first order from the third up that stands off by more than the tolerance
        let mut open = rise.mig() <= higher.hi;
        let above = o.iter().zip(e).skip(4).map(|(&ok, &ek)| ok - ek);
        let mut reach = cube;
        for term in core::iter::once(o3).chain(above) {
            if !open {
                break;
            }
            let height = term * reach;
            if !height.is_finite() {
                return None;
            }
            leaves |= height.hi > least;
            stays |= height.lo < -least;
            open = height.mig() <= most;
            reach = reach * span;
        }
        // none does: the cap stays
        stays |= open;
    }
    match (leaves, stays) {
        (true, false) => Some(true),
        (false, true) => Some(false),
        _ => None,
    }
}

/// Every size a value of `x` has.
fn size(x: Ivl) -> Ivl {
    Ivl::new(x.mig(), x.mag())
}

/// [`depth_under`] for every value of its terms: it falls as either grows.
fn depth_over(first: Ivl, second: Ivl, span: Ivl) -> Ivl {
    let at = |f: f64, s: f64| {
        let zero = Ivl::from(0.0);
        if f >= 0.0 {
            return zero;
        }
        let (f, two) = (zero - Ivl::from(f), Ivl::from(2.0));
        if s <= 0.0 {
            return f * span;
        }
        let s = Ivl::from(s);
        // the parabola's own depth, or what it is at the span's end where that is first
        let (turn, own) = (f / (two * s), f.square() / (two * two * s));
        let end = f * span - s * span.square();
        if turn.hi <= span.lo {
            own
        } else if turn.lo >= span.hi {
            end
        } else {
            own.hull(end)
        }
    };
    Ivl::new(at(first.hi, second.hi).lo, at(first.lo, second.lo).hi)
}

/// The material a round of `e` run on past `v` along `o` takes off, where
/// [`run_on_leaves`] holds and `o` bends under `e` continued (row `PF4136`): the fin between
/// `o`'s face and `e`'s support continued, as deep as the bend takes `o` under `e` continued
/// (at most the zone there, or the run-on does not leave the part), and as long as `o` stays
/// under it, over the span. `None` where the run-on does not leave the part or takes nothing.
pub(crate) fn run_on_fin(
    body: &Brep,
    v: VertexId,
    e: EdgeId,
    o: EdgeId,
    (reach, cut): (Reach, &CutEdges),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Fin>, PlanError> {
    let Some(r) = run_on_read(body, v, e, o, cut, budget, stop)? else {
        return Ok(None);
    };
    if !leaves(body, &r, reach) {
        return Ok(None);
    }
    let (first, second) = (r.o[0] - r.e[0], r.o[1] - r.e[1]);
    let depth = depth_under(first, second, r.span);
    // none at all where the depth is the vertex's rounding (a tangent edge read in a far,
    // tilted frame)
    let size = body.vertex(v).map_or(0.0, |x| x.point().max_dimension());
    if depth.is_nan() || within_contact_tol(depth, Length::ZERO, size) {
        return Ok(None);
    }
    // `o` stands `first x + second x^2` over `e` continued: under it until that is zero again
    let length = if second > 0.0 {
        (-first / second).min(r.span)
    } else {
        r.span
    };
    // `o` over the run's tangent, to the third order: where it comes back to `e` continued
    let [o1, o2, o3] = r.o;
    let across = r.along * length + r.d * (length * (o1 + length * (o2 + length * o3)));
    Ok(Some(Fin {
        depth,
        length,
        across,
        slope: first.abs(),
    }))
}

/// Each fin a blend of `asks` takes off `body` where a round runs on past an end of its edge
/// (row `PF4136`): at an asked edge's end that no other asked edge reaches, each edge not
/// asked that continues it there ([`continues_at`]) with a fin ([`run_on_fin`]). Each with the
/// face of that edge the asked edge has not (the fin is of it) and the ask's size's scale.
///
/// # Errors
///
/// The reading's ([`run_on_fin`]) and the budget's.
pub(crate) fn run_on_fins(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<RunOnFin>, PlanError> {
    let asked: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let mut out = Vec::new();
    for ask in asks {
        for &e in &ask.edges {
            let [a, b] = ends(body, e)?;
            for v in if a == b { vec![a] } else { vec![a, b] } {
                let vertex = body.vertex(v).ok_or(PlanError::NoVertex { vertex: v })?;
                let at: Vec<EdgeId> = vertex.edges().map(scx_brep::Edge::id).collect();
                if at.iter().any(|&x| x != e && asked.contains(&x)) {
                    continue;
                }
                for &o in at.iter().filter(|&&o| o != e) {
                    if !continues_at(body, e, o, v) {
                        continue;
                    }
                    let Some(fin) = run_on_fin(
                        body,
                        v,
                        e,
                        o,
                        (Reach::of_ask(ask), CutEdges::none()),
                        budget,
                        stop,
                    )?
                    else {
                        continue;
                    };
                    let of_e =
                        |f: FaceId| body.edge(e).is_some_and(|x| x.fins().any(|g| g.face == f));
                    let Some(face) = body
                        .edge(o)
                        .and_then(|x| x.fins().map(|g| g.face).find(|&f| !of_e(f)))
                    else {
                        continue;
                    };
                    out.push(RunOnFin {
                        vertex: v,
                        face,
                        fin,
                        scale: ask.size.scale().mm(),
                    });
                }
            }
        }
    }
    Ok(out)
}

/// A fin a blend's run-on takes off ([`run_on_fins`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RunOnFin {
    /// The vertex the round runs on past.
    pub(crate) vertex: VertexId,
    /// The face the fin is of.
    pub(crate) face: FaceId,
    /// The fin.
    pub(crate) fin: Fin,
    /// The round's size's scale ([`Size::scale`]), in mm.
    pub(crate) scale: f64,
}

/// A fin a run-on takes off ([`run_on_fin`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Fin {
    /// How deep it is, square to `e` continued, in mm.
    pub(crate) depth: f64,
    /// How far past the vertex it runs, along `e`'s tangent, in mm: to where `o` comes back to
    /// `e` continued by the second order of the two, or over the span read, if that is shorter.
    pub(crate) length: f64,
    /// From the vertex to `o` at that length, by `o`'s first three orders.
    pub(crate) across: Vec3,
    /// The slope `o` leaves `e` continued at. It comes back at that slope only where both are
    /// parabolas and the span reaches so far.
    pub(crate) slope: f64,
}

/// The highest order [`run_on_leaves`] reads an edge's height to: a G4 round's edge, the
/// highest order of [`scx_surface::blend::SmoothOrder`], meets its support with contact of
/// order 5, so its height's first term that does not vanish is of order 6.
const HIGHEST_ORDER: usize = 6;

/// The Taylor coefficients `c[k]` of a curve's height `h = Σ c[k] x^k` over the distance `x`
/// past its point along the unit `along`, in the unit direction `d` (square to `along`),
/// from its derivatives `d1[k] = C^(k+1)(t)` there ([`run_on_leaves`]): the series of `x(s)`
/// and `h(s)` in the parameter step `s` (turned to run along `along`), `s(x)` by reversion
/// and `h(s(x))` composed, all truncated at order [`HIGHEST_ORDER`]. `ahead` says whether a
/// value is above zero, `None` where it may be zero: `None` where the curve's speed along
/// `along` is so.
fn height_series<T: Ring>(
    d1: &[Vec3<T>; HIGHEST_ORDER],
    along: Vec3<T>,
    d: Vec3<T>,
    ahead: impl Fn(T) -> Option<bool>,
) -> Option<[T; HIGHEST_ORDER + 1]> {
    const N: usize = HIGHEST_ORDER + 1;
    let zero = T::lift(0.0);
    let mul = |a: &[T; N], b: &[T; N]| {
        let mut out = [zero; N];
        for (i, &ai) in a.iter().enumerate() {
            for (j, &bj) in b.iter().enumerate().take(N - i) {
                if let Some(o) = out.get_mut(i + j) {
                    *o = *o + ai * bj;
                }
            }
        }
        out
    };
    // x(s) and h(s): coefficient k is C^(k) . along / k! (and . d)
    let (mut xs, mut hs) = ([zero; N], [zero; N]);
    let mut fact = 1.0;
    for (k, dk) in d1.iter().enumerate() {
        fact *= (k + 1) as f64;
        if let (Some(x), Some(h)) = (xs.get_mut(k + 1), hs.get_mut(k + 1)) {
            *x = dk.dot(along) / T::lift(fact);
            *h = dk.dot(d) / T::lift(fact);
        }
    }
    // the parameter turned to run past the point along `along`: the odd orders change sign
    if !ahead(xs.get(1).copied()?)? {
        for (k, (x, h)) in xs.iter_mut().zip(hs.iter_mut()).enumerate() {
            if k % 2 == 1 {
                *x = zero - *x;
                *h = zero - *h;
            }
        }
    }
    let x1 = xs.get(1).copied()?;
    let unit = {
        let mut u = [zero; N];
        if let Some(one) = u.get_mut(1) {
            *one = T::lift(1.0);
        }
        u
    };
    // s(x) = (x - Σ_{k>=2} xs[k] s^k) / x1, each pass right to one more order
    let mut sx = unit.map(|v| v / x1);
    for _ in 1..N {
        let mut next = unit;
        let mut pow = sx;
        for &xk in xs.iter().skip(2) {
            pow = mul(&pow, &sx);
            for (n, p) in next.iter_mut().zip(pow) {
                *n = *n - xk * p;
            }
        }
        sx = next.map(|v| v / x1);
    }
    // h(s(x))
    let mut out = [zero; N];
    let mut pow = [zero; N];
    if let Some(one) = pow.first_mut() {
        *one = T::lift(1.0);
    }
    for &hk in hs.iter().skip(1) {
        pow = mul(&pow, &sx);
        for (o, p) in out.iter_mut().zip(pow) {
            *o = *o + hk * p;
        }
    }
    Some(out)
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

/// Where a rail of `run` crosses a smooth seam onto a face F and the other leaves at the same
/// end through a vertex that F holds beside the rail's own face, that leave is read onto F
/// (row `PF7913`). [`crate::leave::through_vertex`] takes the face that does not hold the run's
/// end first, an overflow; but the end face both rails reach cuts the round here
/// ([`cut_at_seam`]), from the seam to that corner of its boundary: an end wall's top edge
/// rounded as wide as the side round it runs into, whose end arc comes down to the wall's foot.
/// A rolling ball's round only: a curvature round that runs on tangentially into one of its own
/// size refuses by name, as the pin's does
/// (`every-fillet-after-fillet-curvature-front-then-side-r3-partial-chain`).
fn through_corners(body: &Brep, run: &Run, ls: &mut [Leave]) {
    if !matches!(run.blend().section(), Section::Circle) {
        return;
    }
    let seams: Vec<Leave> = ls.iter().filter(|l| l.smooth()).copied().collect();
    for seam in &seams {
        for m in ls.iter_mut() {
            let (Some(v), Some(&own)) = (m.vertex(), run.faces().get(m.rail())) else {
                continue;
            };
            if m.end() != seam.end()
                || m.rail() == seam.rail()
                || m.smooth()
                || m.onto() == seam.onto()
            {
                continue;
            }
            let Some(vertex) = body.vertex(v) else {
                continue;
            };
            let Some(x) = one_between(body, [own, seam.onto()], v, |x| run.covers(x)) else {
                continue;
            };
            let Ok((_, [a, b])) = curve_of(body, x.id()) else {
                continue;
            };
            m.edge = x.id();
            m.at = if x.start().id() == v { a } else { b };
            m.on_edge = vertex.point();
            m.gap = (vertex.point() - m.point).length().next_up();
            m.onto = seam.onto();
        }
    }
}

/// The edge at `v` between the two `faces`, `skip`ped ones aside; `None` where they share none
/// there, or another edge anywhere: which of them a rail's leave is read onto is then not told
/// by the faces, nor by [`cut_at_seam`], which reads the end face's surface alone.
fn one_between(
    body: &Brep,
    faces: [FaceId; 2],
    v: VertexId,
    skip: impl Fn(EdgeId) -> bool,
) -> Option<scx_brep::Edge<'_>> {
    let mut shared = body
        .edges()
        .filter(|x| !skip(x.id()) && faces.iter().all(|f| x.fins().any(|fin| fin.face == *f)));
    let (x, more) = (shared.next()?, shared.next());
    (more.is_none() && x.ends().contains(&v)).then_some(x)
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
/// crosses the plane first. Closed form; no solve. Row `PF7438`: or `F` is a net, the
/// rail's first crossing of it between the two proved on the net ([`crate::runout::exit_net`]).
/// Else, row `PF1160`, where it lies past
/// the continuation of a tangent seam between its support and `F` ([`past_tangent_seam`]).
/// Else, row `PF9698`, where `F` is a cylinder the rail is proved to cross once between the two, not
/// past the far end of the edge `F` has on the rail's support, a plane ([`crate::end_sheet::ends_on_cylinder`]),
/// and the other rail (of `leaves`) leaves onto `F` too.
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
    leaves: &[Leave],
    l: &Leave,
    v: VertexId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<Past>>, PlanError> {
    let Ok((curve, [t0, t1])) = run.along(body).and_then(|e| e.curve(body)) else {
        return Ok(Retried::clean(None));
    };
    let mid_t = 0.5 * (t0 + t1);
    // past the vertex along the spine
    let [lo, hi] = l.t();
    let past = match l.end() {
        0 => hi < t0,
        _ => lo > t1,
    };
    let Some(vertex) = body.vertex(v) else {
        return Ok(Retried::clean(None));
    };
    let others: Vec<EdgeId> = vertex
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&x| !run.covers(x))
        .collect();
    let supports = run.faces();
    // a face the round rolled off stands for the support beyond (row PF1186)
    let support = |x| crate::tangent_roll::support_of(rolled, run.at_vertex(body, v), &supports, x);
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
    let sides = [(sa, *a), (sb, *b)];
    // before the vertex along the spine, only a tangent seam whose line the rail crosses past the vertex
    // ends it (scx #3699): a face no higher there than the blend is wide
    if !past {
        let seam = past_tangent_seam(body, run, (l, past), (v, mid_t), sides, tol, budget, stop)?;
        return Ok(Retried {
            value: seam.value.then_some(Past::Seam),
            retried: seam.retried,
        });
    }
    let plane_first = match end_plane(body, run, f, tol, budget, stop)? {
        Some(plane) => {
            let n = Vec3::from(plane.normal(Point2::ORIGIN));
            let at = vertex.point();
            let side = |p: Point3| n.dot(p - at);
            let mid = side(curve.point(mid_t));
            let out = side(l.point());
            mid.abs() > tol && out.abs() > l.bound() + tol && (mid > 0.0) != (out > 0.0)
        }
        _ => false,
    };
    if plane_first {
        return Ok(Retried::clean(Some(Past::EndFace(None))));
    }
    // row PF7438: a net end face, the first crossing proved on the net itself. A ball's round only:
    // the feet of a chamfer on nets are not held to its size yet (row PF6008), so a chamfer
    // stays refused by name rather than built off
    if matches!(run.blend().section(), Section::Circle)
        && let Some(s) = run.blend().supports().get(l.rail())
    {
        // from the edge's middle to the last parameter on the face, the rail known everywhere
        // between to its run's bound
        let on = if l.end() == 0 { hi } else { lo };
        let clear = run.bound().max(l.bound()) + tol;
        let end = ([vertex.point(), curve.point(mid_t)], tol);
        let ts = [mid_t, on];
        match crate::runout::exit_net(body, f, end, s, (ts, clear), budget, stop) {
            Ok(Some(exit)) => {
                return Ok(Retried::clean(Some(Past::EndFace(Some(Arc::new(exit))))));
            }
            Ok(None) => {}
            Err(crate::runout::Missed::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
            Err(_) => return Err(PlanError::Stopped),
        }
    }
    let seam = past_tangent_seam(body, run, (l, past), (v, mid_t), sides, tol, budget, stop)?;
    // row PF9698: a cylinder as written, which the rail is proved to cross once, before the
    // leave's window. A leave that is a contact and no crossing says nothing of the end. The
    // other rail must leave onto the cylinder's face itself: where that rail runs past the face
    // onto the next, the round ends on both and not on the cylinder carried on
    let other_on = |x: &Leave| x.end() == l.end() && x.rail() != l.rail() && x.onto() == f;
    if !seam.value
        && leaves.iter().any(other_on)
        && let Some(Surface::Cylinder(c)) = body.face(f).map(scx_brep::Face::surface)
        && l.contact().is_none()
        && let Some(s) = run.blend().supports().get(l.rail())
    {
        // the end face's own edge on this support
        let own = supports
            .get(l.rail())
            .and_then(|k| sides.iter().find(|(x, _)| x == k))
            .and_then(|(_, x)| body.edge(*x));
        if let Some(own) = own
            && let EdgeShape::Curve {
                curve: side,
                interval: over,
            } = own.shape()
            && let [start, end] = own.ends()
            && (start == v) != (end == v)
        {
            let on = if l.end() == 0 { hi } else { lo };
            let clear = run.bound().max(l.bound()) + tol;
            let ts = [mid_t, on];
            let mid = (curve.point(mid_t), clear);
            let own = (side, *over, start == v);
            match crate::end_sheet::ends_on_cylinder(s, ts, mid, c, own, budget, stop) {
                Ok(true) => {
                    return Ok(Retried {
                        value: Some(Past::Cylinder),
                        retried: seam.retried,
                    });
                }
                Ok(false) => {}
                Err(crate::runout::Missed::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
                Err(_) => return Err(PlanError::Stopped),
            }
        }
    }
    Ok(Retried {
        value: seam.value.then_some(Past::Seam),
        retried: seam.retried,
    })
}

/// The plane of end face `f` of `run` where the run is cut by it as by a plane: `f` stored as one,
/// or, for a held chamfer with a curved wall, the plane its whole net is (row `PF1992`: its rail on
/// a flat net runs on as far as on the plane, `room::flat_past`). A round past a net is cut by the
/// crossing proved on the net itself (row `PF7438`), and a blend between nets that are planes is
/// made on those planes ([`crate::flat::corner_flats`]).
fn end_plane(
    body: &Brep,
    run: &Run,
    f: FaceId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<scx_surface::Plane>, PlanError> {
    if let Some(Surface::Plane(plane)) = body.face(f).map(scx_brep::Face::surface) {
        return Ok(Some(*plane));
    }
    if !run.blend().held_along() {
        return Ok(None);
    }
    for wall in run.faces() {
        if crate::flat::whole_plane(body, wall, tol, budget, stop)?.is_none() {
            let read = crate::flat::whole_plane(body, f, tol, budget, stop)?;
            return Ok(read.map(|(plane, _)| plane));
        }
    }
    Ok(None)
}

/// How a leave lies past its end face ([`past_end_face`]).
#[derive(Debug, Clone, PartialEq)]
enum Past {
    /// Past the end face's surface (row `BL23`): a plane as written, or a net, with the rail's
    /// proved first crossing of it (row `PF7438`, [`crate::runout::exit_net`]).
    EndFace(Option<Arc<crate::end_sheet::SheetExit>>),
    /// Past a cylinder that ends the rail ([`crate::end_sheet::ends_on_cylinder`], row `PF9698`).
    Cylinder,
    /// Past a tangent seam's continuation on its support ([`past_tangent_seam`], row `PF1160`).
    Seam,
    /// On the far side of a round end face whose arc turned back
    /// ([`crate::runout::turned_away`], row `PF7421`): the rail runs out there instead. The end
    /// face and its side edge there.
    Turned(FaceId, EdgeId),
    /// Past the end face's surface carried on, on a support split at the vertex ([`past_split`]).
    Split,
    /// Past the crown of the end face's edge, over which it leaves only behind it ([`crate::runout::crown_before`]).
    Crown,
}

/// Rows `PF7673`, `PF7884`: whether leave `l` of `run` lies past the end face `F` at the edge's end
/// `v` where the rail's support is split at the vertex, the face past the split carrying it on
/// ([`crate::free_cap::ledge_sides`]: a block's end and a log's end disc on one plane, left two
/// faces). `F` meets the continuation, not the support, so the rail runs on over the support beside
/// `F`, and leaves it wherever that face happens to stop. The end is `F`'s surface carried on
/// ([`crate::runout::end_shape`]): where the rail is found to cross it before it leaves, the leave
/// is behind the end, whether or not the trace got so far.
///
/// `F` is a ledge as [`crate::free_cap`] reads one: curved, the edge convex, and `F` running off to
/// the open side of the whole support, the wall ([`crate::free_cap::falls_behind`]). A flat end, or one
/// that stands in the way of the blend, ends it as it did.
///
/// The crossing is the first one detected: a change of side between two of the 32 steps from the
/// edge's middle to the leave, or, where there is none, a dip through the surface at the rail's
/// nearest approach beside the least of them ([`crate::runout::end_surface_dip`]). One not read is
/// none: the leave stays, and a chamfer's end is refused there
/// ([`crate::free_cap::follows_past_split`]).
///
/// # Errors
///
/// The budget's and the stop's.
fn past_split(
    body: &Brep,
    (ask_of, bend_of): (&BTreeMap<EdgeId, usize>, &BTreeMap<EdgeId, Bend>),
    run: &Run,
    l: &Leave,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    // a pair a seam parts has another blended edge at each end: none of the splits read here
    let Some(e) = run.pieces().single() else {
        return Ok(false);
    };
    let (Some(edge), Some(vertex)) = (body.edge(e), body.vertex(v)) else {
        return Ok(false);
    };
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Ok(false);
    };
    // past the vertex along the spine; the rail's last parameter on its face
    let [lo, hi] = l.t();
    let (past, inside) = match l.end() {
        0 => (hi < interval.min(), hi),
        _ => (lo > interval.max(), lo),
    };
    if !past || bend_of.get(&e) != Some(&Bend::Convex) {
        return Ok(false);
    }
    let others: Vec<EdgeId> = vertex
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&x| !run.covers(x))
        .collect();
    if others.len() != 3 || others.iter().any(|x| ask_of.contains_key(x)) {
        return Ok(false);
    }
    let sides = crate::free_cap::ledge_sides(body, v, e, &others, budget, stop);
    let (end, sides) = match sides {
        Ok(Some(found)) => found,
        Err(scx_surface::SurfaceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(scx_surface::SurfaceError::Stopped) => return Err(PlanError::Stopped),
        Ok(None) | Err(_) => return Ok(false),
    };
    let support = run.faces().get(l.rail()).copied();
    if !sides
        .iter()
        .any(|s| s.on != s.support && Some(s.support) == support)
    {
        return Ok(false);
    }
    // a flat end cuts the blend by its plane, and a short edge beside it has its own ends
    let Some(acc) = Accuracy::new(body.resolution().approx()) else {
        return Ok(false);
    };
    if crate::flat::proved_plane(body, end, acc, budget, stop)?.is_some() {
        return Ok(false);
    }
    match crate::free_cap::falls_behind(body, v, &others, (end, sides), budget, stop) {
        Ok(true) => {}
        Err(scx_surface::SurfaceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(scx_surface::SurfaceError::Stopped) => return Err(PlanError::Stopped),
        Ok(false) | Err(_) => return Ok(false),
    }
    let span = [interval.mid(), inside];
    match crate::runout::end_surface_dip(run, l.rail(), body, end, span, budget, stop) {
        Ok(found) => Ok(found.is_some()),
        Err(crate::runout::Missed::Exhausted(x)) => Err(PlanError::Exhausted(x)),
        Err(crate::runout::Missed::Stopped) => Err(PlanError::Stopped),
        Err(_) => Ok(false),
    }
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
/// Where that foot is on the edge again, or the leave is not `past` the vertex along the spine, the
/// foot tells nothing: the rail has passed the vertex and run on beside the edge to a far side of its
/// face, or it crosses the seam askew (scx #3699). There every place where the rail can cross the seam's
/// line is bounded ([`crate::seam_passed`]), and the leave is past only where the seam is straight and all
/// of them lie past the vertex by more than `tol`.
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
    (l, past): (&Leave, bool),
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
    // a leave before the vertex is asked beside a straight seam only
    if !past && !matches!(curve, Curve::Line(_)) {
        return Ok(Retried::clean(false));
    }
    let approx = body.resolution().approx();
    let seam = crate::runout::seam_continued(curve, *interval, approx.mm(), budget, stop);
    let (curve, interval) = match seam {
        Ok(Some(seam)) => seam,
        Err(crate::runout::Missed::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(crate::runout::Missed::Stopped) => return Err(PlanError::Stopped),
        Ok(None) | Err(_) => return Ok(Retried::clean(false)),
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
    let surface = support.surface();
    // off the edge itself, past the vertex end; where the leave's foot is on the edge again, or the leave
    // lies before the vertex, every place where the rail can cross the seam's line must be past the vertex
    // (scx #3699). Only a straight seam is asked
    if !past || interval.contains_value(to, 0.0) {
        let Some(seam) = crate::seam_passed::Seam::of(curve, *interval, near) else {
            return Ok(Retried::clean(false));
        };
        let [lo, hi] = l.t();
        let span = [mid, if l.end() == 0 { hi } else { lo }];
        let rail = (surface, support.rail());
        let bound = run.bound_paid(budget, stop)?;
        let at = crate::seam_passed::crossings(rail, span, &seam, bound, budget, stop)?;
        let Some([_, greatest]) = at.filter(|&[least, _]| least > tol) else {
            return Ok(Retried::clean(false));
        };
        to = seam.at(greatest);
    }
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
    let mid = surface.point(support.rail().point(mid));
    let mid = seam_side(surface, curve, mid, budget, stop)?;
    let out = seam_side(surface, curve, l.point(), budget, stop)?;
    Ok(Retried::clean(matches!((mid, out), (Some(m), Some(o))
        if m.abs() > tol && o.abs() > l.bound() + tol && (m > 0.0) != (o > 0.0))))
}

/// The side of a seam's `curve` on the support `surface` that `p` lies on, by how far; `None` where a
/// foot is decided missing.
fn seam_side(
    surface: &Surface,
    curve: &Curve,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, PlanError> {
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
        Err(scx_curve::CurveError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
        Err(scx_curve::CurveError::Stopped) => return Err(PlanError::Stopped),
        Err(_) => return Ok(None),
    };
    let Some(tau) = curve.tangent_dir(at, Approach::Above) else {
        return Ok(None);
    };
    let (n, tau) = (Vec3::from(n), Vec3::from(tau));
    Ok(Some((p - curve.point(at)).dot(n.cross(tau))))
}

/// Bisections of a stretch of the rail: to the spine's rounding from any start.
const BISECTIONS: u32 = 60;

/// Samples of the rail's distance from a side edge past an end's section, before the golden
/// section refines the least.
const TOUCH_SAMPLES: usize = 32;

/// The golden section's ratio, for the least distance to the side edge.
const PHI: f64 = 0.618_033_988_749_894_8;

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
/// Row `PF3589`: the leave's foot is dropped on the edge's interval, as the pin's drop is
/// ([`dropped`]): a leave far past the end's section is past it, not only one within the
/// tolerance of it; the side edge's nearest point is read on its interval too, never on its
/// curve's extension. A rail that comes to the side edge only at its far vertex (the face's
/// corner there, as the #19092 chamfer's rail along the notch's top edge) does not cross it:
/// its leave is judged as it is, as on main, where it builds exact with the pin's volume
/// (the pin trims the rail at that vertex, `side_edge_ends` reading a leave through a side
/// edge's vertex as across it, to the same body).
///
/// Sampled, owed [`Owed::RailEnd`] (the pin's `calc_rail_x_edge_with_ops`): the meeting is the
/// least of the rail's distances to the side edge at samples past the section, refined by
/// golden section, within the tolerance; a tangent meeting has no change of side to bisect,
/// and no proof that it is the only one is made.
fn beyond_end_section(
    body: &Brep,
    run: &Run,
    l: &Leave,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Leave>, PlanError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let Ok((curve, [t0, t1])) = run.along(body).and_then(|e| e.curve(body)) else {
        return Ok(None);
    };
    let Some(interval) = &scx_num::extent1d::Extent1d::new(t0, t1) else {
        return Ok(None);
    };
    let tol = body.resolution().approx().mm();
    let end = vertex.point();
    // the edge's end whose cross section `p` lies on or beyond, if any
    let past_end = |p: Point3, budget: &mut Budget| -> Result<Option<f64>, PlanError> {
        // a failed inversion is the step's refusal, not no foot (row `PF1555`; the pin
        // refuses it too, `LeavePointDoesNotDropOnEdge`)
        let inversion =
            crate::foot::on_curve(curve.invert_within(p, Some(interval), budget, stop))?;
        let at = curve.point(dropped(curve, interval, p, inversion));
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
        if run.covers(x.id()) || !x.fins().any(|f| f.face == face) {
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
            Ok(inversion) => {
                let at = dropped(&side_curve, &side_interval, p, inversion);
                let q = side_curve.point(at);
                Ok(Some(((q - p).length(), at, q)))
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
    // only at the side edge's far vertex: past the face's corner, not across its side edge
    if [side_interval.min(), side_interval.max()].contains(&at) && (on_edge - end).length() > tol {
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
        owed: Some(Owed::RailEnd),
        contact: None,
        beside: None,
    }))
}

/// The parameter of the point of `curve` over `interval` nearest `p`, from `curve`'s
/// inversion of `p` on `interval`: the pin drops a point on an edge over its interval, and its
/// drop stays in it (`Curve::drop_point`, the line's `drop_point_fast` clamping the foot to
/// the interval). A foot outside the interval (the curve's nearest point lies past an end) is
/// the end nearer `p`: over an interval that holds no local least distance the least lies
/// at an end (row `PF3589`).
fn dropped(
    curve: &Curve,
    interval: &scx_num::extent1d::Extent1d,
    p: Point3,
    inversion: scx_curve::Inversion,
) -> f64 {
    match inversion {
        scx_curve::Inversion::Inside(f) => f.at,
        scx_curve::Inversion::Outside(_) => {
            let [lo, hi] = [interval.min(), interval.max()];
            if (curve.point(lo) - p).length() <= (curve.point(hi) - p).length() {
                lo
            } else {
                hi
            }
        }
    }
}

/// Rows `BL16-cove` and `PF953`: whether leave `l`, at end vertex `v`, is its rail's run past
/// its end face onto the face beyond, the other rail's leave (of `ls`) onto its own end face
/// ([`crate::corner::end_chain`], the end faces one or more). With two end faces (three
/// other edges, row `BL16-cove`) topology only. Otherwise the face beyond may continue its end
/// face smoothly across the edge they share, to the pin's tangency (its walk past tangent edges
/// round the vertex, `make_nx1_corner_topology`), or turn from it at a crease (an end wall
/// folded within the round's depth): each face cuts the round in turn, up to their edge, where
/// the crease trim is not asked and the fold is met inside the round ([`cut_in_turn`]); one that
/// comes further forward than the end face's plane is not cut: the round stops at that plane
/// ([`crate::turned_back`]), or the leave stays an overflow. A face that folds back along its end face there ends nothing, and one on the end face's own
/// surface is a split of it (row `PF953` B's roll-on), not this end. A side that `rolled` over is read at the vertex by the face it
/// rolled off (row `PF8622`): the end faces go round from that one.
fn past_end_faces(
    body: &Brep,
    rolled: &[crate::tangent_roll::RolledOver],
    run: &Run,
    ls: &[Leave],
    l: &Leave,
    v: VertexId,
    bend_of: &BTreeMap<EdgeId, Bend>,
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
        .filter(|&x| !run.covers(x))
        .collect();
    let mut onto = [l.onto(); 2];
    if let Some(slot) = onto.get_mut(other.rail()) {
        *slot = other.onto();
    }
    let supports = crate::tangent_roll::at_ends(rolled, run.lead(), run.faces());
    let Some((faces, edges)) = crate::corner::end_chain(body, &others, supports, onto) else {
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
            if n0.cross(n1).length() > sin {
                // at a hollow fold the face beyond comes forward of the end face's plane, where
                // the round stops, as in a request the crease trim takes
                let size = (l.point - other.point).length();
                if !convex(body, x, size, budget, stop)? {
                    let Some(&first) = near else {
                        return Ok(false);
                    };
                    let ends = [first, l.onto()];
                    return fills_to_both(body, bend_of, run, [l, other], ends, v, budget, stop);
                }
                let over = rolled.iter().any(|r| run.covers(r.edge));
                return cut_in_turn(body, bend_of, (run, over), [l, other], x, v, budget, stop);
            }
            Ok(b0.dot(b1) <= 0.0)
        }
        Err(TraceError::Exhausted(e)) => Err(PlanError::Exhausted(e)),
        Err(TraceError::Stopped) => Err(PlanError::Stopped),
        Err(_) => Ok(false),
    }
}

/// Row `PF14242`: whether a fill ends on both of `ends`, the flat end face at `v` and the flat one
/// beyond it that `l` leaves onto across a hollow fold: two walls of an inner corner, their feet
/// chamfered by different sizes. Each flat is carried on under the fill up to the line the two
/// meet in. What a fill adds reaches the further of the two everywhere, where a cut at such a fold
/// stops at the first.
///
/// So where
/// - the edge that ends at `v` is the one asked there, straight, and hollow;
/// - both end faces are planes, or nets proved to be one, and neither runs along the edge nor is square to
///   it: a level end beside which the part rises is the end style's to decide (row `PF12983`);
/// - their line, carried on, crosses the fill's section once, strictly between its rails.
///
/// The flats' heights along the edge differ by a linear function, zero on that line, so with the
/// crossing between the rails each rail ends on its own flat, the further one there. A floor
/// square to the edge beside one chamfer meets it in a line along the wall, which never comes
/// under the fill: that end stays the chamfer's alone.
#[allow(clippy::too_many_arguments)]
fn fills_to_both(
    body: &Brep,
    asked: &BTreeMap<EdgeId, Bend>,
    run: &Run,
    ls: [&Leave; 2],
    ends: [FaceId; 2],
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(false);
    };
    let mut on = None;
    for x in vertex.edges().map(scx_brep::Edge::id) {
        stop.check()?;
        budget.charge(1)?;
        if asked.contains_key(&x) && on.replace(x).is_some() {
            return Ok(false);
        }
    }
    let (Some(e), Some(Curve::Line(spine))) = (on, run.blend().spine().single()) else {
        return Ok(false);
    };
    if !run.covers(e) || asked.get(&e) != Some(&Bend::Concave) {
        return Ok(false);
    }
    let zone = body.resolution().zone().mm();
    let d = spine.direction() * (1.0 / spine.direction().length());
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape) else {
        return Ok(false);
    };
    // along the edge, out of its end
    let out = if d.dot(vertex.point() - curve.point(interval.mid())) > 0.0 {
        d
    } else {
        -d
    };
    let reach = (ls[0].point - ls[1].point).length();
    let mut planes = Vec::with_capacity(2);
    for f in ends {
        let Some((p, _)) = crate::flat::whole_plane(body, f, zone, budget, stop)? else {
            return Ok(false);
        };
        let n = crate::chain::outward(body, f, Vec3::from(p.normal(Point2::ORIGIN)));
        let Some(n) = n.filter(|n| n.dot(out) > 0.0) else {
            return Ok(false);
        };
        if n.cross(out).length() * reach <= zone {
            return Ok(false);
        }
        planes.push((n, p.frame().origin()));
    }
    let &[(n0, p0), (n1, p1)] = planes.as_slice() else {
        return Ok(false);
    };
    let [a, b] = ls.map(|l| l.point);
    // the height of each flat over a point, along the edge: their difference is linear across it
    let (s0, s1) = (n0.dot(out), n1.dot(out));
    let apart = |q: Point3| n0.dot(p0 - q) / s0 - n1.dot(p1 - q) / s1;
    let (ha, hb) = (apart(a), apart(b));
    Ok(ha.abs() > zone && hb.abs() > zone && (ha > 0.0) != (hb > 0.0))
}

/// Row `PF9585`: `l`, where it runs on over a hollow edge past the end of the blend beside `run` at `v`,
/// the two faces there cutting it in turn ([`crate::past_first::at`]).
fn past_first_blend(
    body: &Brep,
    run: &Run,
    leaves: (&[Leave], &Leave),
    v: VertexId,
    sizes: (f64, f64, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<crate::past_first::PastFirst>, PlanError> {
    let e = run.at_vertex(body, v);
    crate::past_first::at(body, (run, e), leaves, v, sizes, budget, stop)
}

/// Whether the end faces the two rails of `run` leave onto at `v` (`ls`), folded along `fold`, cut
/// the blend in turn, each up to the fold:
/// - the blend ends at `v`: at a turn onto another of the `asked` edges, the turn ends the rail;
/// - the crease trim, which otherwise cuts a rail that leaves across a crease, does not take some
///   corner of the request ([`crate::crease::takes_corner`]), or a side of the run rolled over
///   (the second of `run`): that trim's ball stays between the edge's own faces (row `PF10980`);
/// - `fold` is a line that meets the blend once, strictly between its rails.
///
/// `false` too where the last is not read in closed form: a blend that is no plane or cylinder
/// along a line, or a curved fold.
#[allow(clippy::too_many_arguments)]
fn cut_in_turn(
    body: &Brep,
    asked: &BTreeMap<EdgeId, Bend>,
    (run, over): (&Run, bool),
    ls: [&Leave; 2],
    fold: EdgeId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    // the edges at a vertex, the asked ones and the rest
    let at = |v: VertexId| -> (Vec<EdgeId>, Vec<EdgeId>) {
        let edges = body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges);
        edges
            .map(scx_brep::Edge::id)
            .partition(|e| asked.contains_key(e))
    };
    let trimmed = asked
        .keys()
        .filter_map(|&e| body.edge(e))
        .flat_map(scx_brep::Edge::ends)
        .all(|w| {
            let (on, others) = at(w);
            crate::crease::takes_corner(body, &on, &others, w)
        });
    if (trimmed && !over) || !matches!(at(v).0[..], [e] if run.covers(e)) {
        return Ok(false);
    }
    let (
        Some(EdgeShape::Curve {
            curve: line @ Curve::Line(_),
            interval,
        }),
        Some(Curve::Line(spine)),
        Some(round),
    ) = (
        body.edge(fold).map(scx_brep::Edge::shape),
        run.blend().spine().single(),
        run.exact(),
    )
    else {
        return Ok(false);
    };
    let surface = round.surface();
    let [a, b] = ls.map(|l| l.point);
    let d = spine.direction() * (1.0 / spine.direction().length());
    let across = |w: Vec3| w - d * w.dot(d);
    // the arc's side of its chord; a chamfer is its chord
    let out = match &surface {
        Surface::Cylinder(c) => across(a - c.frame().origin()) + across(b - c.frame().origin()),
        Surface::Plane(_) => Vec3::ZERO,
        _ => return Ok(false),
    };
    let mut uv = Vec::with_capacity(4);
    for q in [a, b, line.point(interval.min()), line.point(interval.max())] {
        match surface.invert(q, None, None, budget, stop) {
            Ok(i) => uv.push(i.foot().at),
            Err(scx_surface::SurfaceError::Exhausted(e)) => return Err(PlanError::Exhausted(e)),
            Err(scx_surface::SurfaceError::Stopped) => return Err(PlanError::Stopped),
            Err(_) => return Ok(false),
        }
    }
    let Some(region) = Extent2d::hull(uv).and_then(|r| crate::geom::padded(&r)) else {
        return Ok(false);
    };
    // the whole turn: a foot's angle says nothing of the arc's side of the seam
    let turn = surface.domain().u.period();
    let Some(region) = turn.map_or(Some(region), |p| {
        let y = region.y_interval();
        Extent2d::from_bounds(0.0, y.min(), p, y.max())
    }) else {
        return Ok(false);
    };
    let res = body.resolution();
    let hits =
        match scx_surface::intersect_curve(line, interval, &surface, &region, res, budget, stop) {
            Ok(hits) => hits,
            Err(scx_surface::SurfaceError::Exhausted(e)) => return Err(PlanError::Exhausted(e)),
            Err(scx_surface::SurfaceError::Stopped) => return Err(PlanError::Stopped),
            Err(_) => return Ok(false),
        };
    let (chord, reach) = (across(b - a), res.zone().mm());
    let between = |q: Point3| {
        let (x, y) = (across(q - a), across(q - b));
        x.dot(chord) > reach * chord.length()
            && -y.dot(chord) > reach * chord.length()
            && x.dot(out) >= -reach * out.length()
    };
    let inside = hits.iter().filter(|h| match h {
        scx_surface::CurveSurfaceHit::Point { point, .. } => between(*point),
        scx_surface::CurveSurfaceHit::Overlap { .. } => true,
    });
    Ok(inside.count() == 1
        && hits
            .iter()
            .all(|h| matches!(h, scx_surface::CurveSurfaceHit::Point { .. })))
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
    let Some(rb) =
        crate::turned_back::rolled_turns_back(body, rolled, run.at_vertex(body, v), onto, v)
    else {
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
        if j == k || !stretch_ends(body, other.pieces())?.contains(&v) {
            continue;
        }
        // row PF2363: or, this rail rolled over too, off the other piece of the surface this
        // rail rolled off, the two meeting along a split at `v` (one kept along that
        // surface's seam, as the pin keeps it): both rails rolled on meet across the split
        let off_split = |off: FaceId| {
            rolled
                .iter()
                .filter(|r| run.covers(r.edge) && r.onto == from)
                .any(|own| {
                    crate::split_support::splits_at(body, v).any(|e| {
                        let mut fins = e.fins().map(|f| f.face);
                        matches!((fins.next(), fins.next()), (Some(a), Some(b))
                            if (a == own.off && b == off) || (a == off && b == own.off))
                    })
                })
        };
        if rolled.iter().any(|r| {
            other.covers(r.edge) && (r.off == from || off_split(r.off)) && r.onto == l.onto()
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
    if v != join || run.covers(link) || l.edge() == link {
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
    (index, ask): (usize, &BlendAsk),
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
    let (own, k) = match (first, last) {
        (Some(l), _) if l.covers(link) => (l.pieces(), 1),
        (_, Some(l)) if l.covers(link) => (l.pieces(), links.len() - 2),
        _ => return Ok(None),
    };
    let Some(before) = links.get(k) else {
        return Ok(None);
    };
    // the end link's vertices: the join with the link before, and the chain's end
    let [s, t] = stretch_ends(body, own)?;
    let join = if stretch_ends(body, before.pieces())?.contains(&s) {
        s
    } else {
        t
    };
    let end = if join == s { t } else { s };
    // each rail of the run before crosses a side edge of its support at the chain's end
    // ([`side_crossing`], asked of the traced run below): a support with no edge there but the
    // end link has none to cross, and the chain is not traced for it (row PF5493: a notch's
    // second pass, whose end arc leaves the rib's side behind)
    let has_side = |support: FaceId| {
        body.vertex(end).is_some_and(|v| {
            v.edges()
                .any(|x| !own.covers(x.id()) && x.fins().any(|f| f.face == support))
        })
    };
    if !before.pieces().faces(body).all(has_side) {
        return Ok(None);
    }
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
        // a link the trace does not read yet, not one it cannot run past the end (row PF7118)
        Err(cause @ TraceError::SeveralEdges { .. }) => {
            return Err(PlanError::trace(index, cause));
        }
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
    let Some(run) = trace
        .runs()
        .iter()
        .find(|r| before.pieces().same(r.pieces()))
    else {
        return Ok(None);
    };
    // the end of the run before at the join
    let end_at = usize::from(stretch_ends(body, run.pieces())?[1] == join);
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
    let (_, [t0, t1]) = run.along(body).ok()?.curve(body).ok()?;
    let [lo, hi] = l.t();
    let station = if l.end() == 0 { t0 } else { t1 };
    if w == v {
        return None;
    }
    let at_station = lo.min(hi) <= station && station <= lo.max(hi);
    let at = body.vertex(v)?;
    let x = at.edges().find(|x| {
        let ends = [x.start().id(), x.end().id()];
        !run.covers(x.id()) && ends.contains(&w) && x.fins().any(|f| f.face == face)
    })?;
    let mut across = x.fins().map(|f| f.face).filter(|&f| f != face);
    let beyond = across.next()?;
    if across.next().is_some() {
        return None;
    }
    // row PF2359: at the station itself the end face ends the rail there only where its
    // plane holds the end's whole section
    if at_station
        && !(exits_at_corner(body, run.at_vertex(body, v), face, x.id(), w, v)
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

/// Row `PF2602`: whether every rail of a lone edge's run leaves onto a face holding the
/// vertex at that end (an end face, which cuts the round there), plane or not (row PF5487: a
/// screw blade's helicoid flanks), or across an inner loop on the plane where the
/// middle was in a hole. A rail that leaves past the edge's end at a corner of the blend is cut there
/// by the round it meets, and says nothing of this one (row PF13352: a narrow arc past an inward
/// kink, its rail's circle run on behind the kink to the end face again). One that leaves through a corner
/// of an end face is cut by that face, whichever face beside it was read ([`through_end_corner`]). A leave
/// not settled is the plan's [`Overflow::Unsettled`] as on any run.
///
/// # Errors
///
/// Those of reading the run's leaves ([`crate::leave::leaves_read`]).
fn lone_on_end_faces(
    body: &Brep,
    t: &Trace,
    opening: Option<FaceId>,
    asks: &[BlendAsk],
    bridged_at: &BTreeSet<VertexId>,
    neighbours: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let [run] = t.runs() else {
        return Ok(false);
    };
    let Some((ev, [t0, t1])) = run.along(body).ok().and_then(|e| {
        let (_, over) = e.curve(body).ok()?;
        Some((e.ends(body).ok()?, over))
    }) else {
        return Ok(false);
    };
    let bridged = ev.map(|v| bridged_at.contains(&v) || open_at(body, v));
    let got = crate::leave::leaves_read(body, run, neighbours, bridged, budget, stop)?;
    for l in &got.read {
        let Some(&v) = ev.get(l.end()) else {
            return Ok(false);
        };
        let through = opening.is_some_and(|wall| {
            run.faces().get(l.rail()) == Some(&wall)
                && body
                    .edge(l.edge())
                    .is_some_and(|e| e.uses_on(|f| f.id() == wall).any(|u| u.lp().index() > 0))
        });
        if through
            || face_holds_paid(body, l.onto(), v, budget, stop)?
            || through_end_corner(body, run, l, v, budget, stop)?
        {
            continue;
        }
        let [lo, hi] = l.t();
        let past = if l.end() == 0 { hi < t0 } else { lo > t1 };
        if !(past && asked_beside(body, asks, run.lead(), v, budget, stop)?) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether leave `l` of `run` goes through a vertex ([`Leave::vertex`]) at which an end face ends the round:
/// a face, other than the two the round stands on, that meets the rail's face all the way from `v`, the run's
/// end there, to that vertex ([`meets_along`]; row PF13352: the arc's round exactly as large as the arc
/// leaves room for, its rail out through the corner of the slanted cut and the wall above the arc). A face
/// that holds both somewhere else, on the rims of two of its holes, is none. Paid as it is read.
fn through_end_corner(
    body: &Brep,
    run: &Run,
    l: &Leave,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let (Some(w), Some(&rail)) = (l.vertex(), run.faces().get(l.rail())) else {
        return Ok(false);
    };
    for e in body.vertex(w).iter().flat_map(|w| w.edges()) {
        pay_walk(1, budget, stop)?;
        for fin in e.fins() {
            pay_walk(1, budget, stop)?;
            if !run.faces().contains(&fin.face)
                && meets_along(body, [fin.face, rail], [v, w], budget, stop)?
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether a loop of face `end` runs from `v` to `w`, either way round, over edges of face `rail` alone.
fn meets_along(
    body: &Brep,
    [end, rail]: [FaceId; 2],
    [v, w]: [VertexId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    for lp in body.face(end).iter().flat_map(|f| f.loops()) {
        // the one of the two the loop came through last, with edges of `rail` alone since
        let mut from = None;
        // twice round: the way between them may lead over the loop's start
        let met = any_use(lp, 2, budget, stop, |u| {
            let at = u.start().id();
            if at == v || at == w {
                if v == w || from.is_some_and(|f| f != at) {
                    return true;
                }
                from = Some(at);
            }
            if !u.edge().fins().any(|x| x.face == rail) {
                from = None;
            }
            false
        })?;
        if met {
            return Ok(true);
        }
    }
    Ok(false)
}

/// [`face_holds`], paid as it is read.
fn face_holds_paid(
    body: &Brep,
    face: FaceId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    for lp in body.face(face).iter().flat_map(|f| f.loops()) {
        if any_use(lp, 1, budget, stop, |u| u.start().id() == v)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// How many uses or edges are read between two looks at the stop.
const READ_AT_ONCE: usize = 64;

/// Whether `has` holds of a use of `lp`, gone over `rounds` times in loop order. A unit for the loop before its
/// uses are counted, then one for each use, [`READ_AT_ONCE`] at a time, before they are read.
fn any_use<'a>(
    lp: scx_brep::Loop<'a>,
    rounds: usize,
    budget: &mut Budget,
    stop: &Stop,
    mut has: impl FnMut(scx_brep::Use<'a>) -> bool,
) -> Result<bool, Halt> {
    pay_walk(1, budget, stop)?;
    let mut left = rounds * lp.len();
    let mut uses = lp.uses().cycle();
    while left > 0 {
        let now = left.min(READ_AT_ONCE);
        pay_walk(now, budget, stop)?;
        if uses.by_ref().take(now).any(&mut has) {
            return Ok(true);
        }
        left -= now;
    }
    Ok(false)
}

/// `n` units of a walk, the stop looked at first.
fn pay_walk(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    #[cfg(test)]
    crate::trace::sets_the_stop(stop, budget.used());
    crate::flat::pay(n as u64, budget, stop)
}

/// Whether an edge asked in `asks` other than `e` ends at `v`, one of `e`'s ends. Each edge there is
/// paid against every asked one before it is looked for, [`READ_AT_ONCE`] at a time.
fn asked_beside(
    body: &Brep,
    asks: &[BlendAsk],
    e: EdgeId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    for o in body.vertex(v).iter().flat_map(|v| v.edges()) {
        pay_walk(1, budget, stop)?;
        if o.id() == e {
            continue;
        }
        for a in asks {
            pay_walk(1, budget, stop)?;
            for some in a.edges.chunks(READ_AT_ONCE) {
                pay_walk(some.len(), budget, stop)?;
                if some.contains(&o.id()) {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Row `PF2602`: whether edge `e` ends at a vertex where another edge asked, one of `ask_of`, ends (a
/// corner of the blend).
fn at_a_corner(body: &Brep, ask_of: &BTreeMap<EdgeId, usize>, e: EdgeId) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    [edge.start(), edge.end()].iter().any(|v| {
        v.edges()
            .any(|o| o.id() != e && ask_of.contains_key(&o.id()))
    })
}

/// Row `PF4438`: whether leave `l` of `run` is its rail's end at a side edge of the chain's
/// end corner, before the run's own end: the rail crosses an edge `x` at an end vertex `v`
/// of the open chain, `x` not the end link's edge, and `x` bounds both the rail's face and
/// the end link's (the pin's `make_nx1_corner_topology`: a tangent chain is one solver, whose
/// rail ends where it meets the side edge use beside the filleted one at the corner,
/// wherever along the chain that is). The end face beyond `x` cuts the round there.
fn at_end_corner_side(body: &Brep, chain: &Chain, run: &Run, l: &Leave) -> bool {
    if chain.is_closed() {
        return false;
    }
    let (Some(first), Some(last)) = (chain.links().first(), chain.links().last()) else {
        return false;
    };
    let Some(face) = run.faces().get(l.rail()).copied() else {
        return false;
    };
    let x = l.edge();
    let Some(side) = body.edge(x) else {
        return false;
    };
    if !side.fins().any(|f| f.face == face) {
        return false;
    }
    let end_of = |link: &crate::chain::Link, start: bool| {
        let own = link.end_piece(!start);
        body.edge(own).map(|e| {
            let v = if start == link.is_forward() {
                e.start().id()
            } else {
                e.end().id()
            };
            (own, v, e.fins().any(|f| f.face == face))
        })
    };
    [end_of(first, true), end_of(last, false)]
        .into_iter()
        .flatten()
        .any(|(link, v, on_face)| {
            on_face && x != link && (side.start().id() == v || side.end().id() == v)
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

/// Whether two asks' radii are one ([`crate::corner::same_radius`], as every corner reads them):
/// their links are then one chain, rolled at the first ask's radius, no join of two sizes.
fn one_radius(sizes: [&Size; 2]) -> bool {
    matches!(sizes, [Size::Radius(x), Size::Radius(y)]
        if crate::corner::same_radius(x.mm(), y.mm()))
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

/// Row `PF4290`, the pin's `refuse_irregular_balls` (asked of every blend before it is
/// built, whatever its overflow): a chain off its face from the start (`off`, the link the
/// trace stopped at) whose ask the overflow does not roll, not a circular round of a radius
/// (a chamfer's or a chord's, [`crate::RollWhy::Section`]), has each other link's ball judged
/// on its own, as the trace judges a whole run: the first refused (a face tighter toward the
/// ball than its offset, a ball folding along its edge) is the chain's refusal, ahead of its
/// overflow's. A link whose trace fails otherwise (off its face too, say) judges nothing here.
/// `None` for a round, a chain of one link, or where every ball is regular.
// perf: only on a chain off its face from the start that no overflow builds (refused either
// way); one trace per other link
#[allow(clippy::too_many_arguments)] // the plan's inputs, each read
fn irregular_link(
    body: &Brep,
    chain: &Chain,
    (ask, a): (usize, &BlendAsk),
    off: EdgeId,
    tolerance: Length,
    rims: &crate::closed::Rims<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<TraceError>, PlanError> {
    if matches!((&a.size, a.section), (Size::Radius(_), Section::Circle)) || chain.links().len() < 2
    {
        return Ok(None);
    }
    for link in chain.links() {
        if link.covers(off) {
            continue;
        }
        let edges: Vec<EdgeId> = link.pieces().iter().collect();
        let one = Chain::new(body, &edges).map_err(|cause| PlanError::trace(ask, cause))?;
        match trace_on_rims(
            body, &one, &a.size, a.section, tolerance, rims, budget, stop,
        ) {
            Err(
                cause @ (TraceError::TooTight { .. }
                | TraceError::BallFolds { .. }
                | TraceError::SeveralEdges { .. }),
            ) => {
                return Ok(Some(cause));
            }
            Err(TraceError::Exhausted(x)) => return Err(PlanError::Exhausted(x)),
            Err(TraceError::Stopped) => return Err(PlanError::Stopped),
            Ok(_) | Err(_) => {}
        }
    }
    Ok(None)
}

impl scx_brep::Located for CornerKind {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::End(c0) => c0.loci(),
            Self::Join(..) | Self::Turn | Self::Mixed | Self::Meet { .. } | Self::Bridge => {
                Vec::new()
            }
        }
    }
}

impl scx_brep::Located for EndKind {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::AtSmooth { edge } => edge.loci(),
            Self::OnRound { round } => round.loci(),
            Self::OnEndFace | Self::RunsOut | Self::Vanishes | Self::Open => Vec::new(),
        }
    }
}

impl scx_brep::Located for Overflow {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Leaves { leave, .. } => leave.loci(),
            Self::Off { edge, face, .. } => [edge.loci(), face.loci()].concat(),
            Self::Unsettled { cause, open, .. } => [cause.loci(), open.loci()].concat(),
            Self::End {
                vertex, face, met, ..
            } => [vertex.loci(), face.loci(), met.loci()].concat(),
            Self::Crosses { face, at, .. } => [face.loci(), at.loci()].concat(),
            Self::UsesUp { edge, .. } => edge.loci(),
            Self::Touches { vertex, .. } | Self::Cusp { vertex, .. } => vertex.loci(),
        }
    }
}

#[cfg(test)]
mod back_tests;

#[cfg(test)]
mod closing_tests;

#[cfg(test)]
mod tests {
    use super::{
        BTreeMap, CLEAR_PIECES, EdgeId, EndPlane, HIGHEST_ORDER, Halt, PlanError, SectionWall,
        clear_over, decided, dropped, faces_round, height_series, lifted, one_between, turn_of_two,
    };
    use scx_brep::Document;
    use scx_curve::{Circle, Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::frame::Sense;
    use scx_num::interval::Ivl;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made;
    use scx_testkit::bodies::made::Hole;

    /// A face and a vertex.
    type On = (scx_brep::FaceId, scx_brep::VertexId);

    /// A plate with `holes` round holes, its face above, that face's corners in loop order, and of each hole the
    /// wall and the vertex on the rim above.
    fn holed(
        holes: u32,
    ) -> (
        scx_brep::Brep,
        scx_brep::FaceId,
        Vec<scx_brep::VertexId>,
        Vec<On>,
    ) {
        let at = |k: u32| Hole {
            centre: [1.0 + f64::from(k), 2.0],
            radius: 0.25,
        };
        let all: Vec<Hole> = (0..holes).map(at).collect();
        let size = [f64::from(holes) + 1.0, 4.0];
        let (mm, doc) = (Length::from_mm, Document::default());
        let body = made::plate(&Frame::WORLD, size, mm(3.0), &all, &doc)
            .unwrap()
            .body;
        let above = body
            .faces()
            .find(|f| f.loops().len() > 1 && f.uses().all(|u| u.start().point().z > 2.0))
            .unwrap();
        let (mut corners, mut rims) = (Vec::new(), Vec::new());
        for lp in above.loops() {
            if lp.len() == 4 {
                corners = lp.uses().map(|u| u.start().id()).collect();
            } else {
                let u = lp.uses().next().unwrap();
                let wall = u.edge().fins().find(|x| x.face != above.id()).unwrap();
                rims.push((wall.face, u.start().id()));
            }
        }
        assert_eq!((corners.len(), rims.len()), (4, holes as usize));
        let above = above.id();
        (body, above, corners, rims)
    }

    /// Row PF13352: an end face ends a rail through a corner only where it meets the rail's face from the
    /// edge's end to that corner. Rims of two holes of one face, a rim and a corner of its outline, and two
    /// corners with another side between them are no such place, though the face holds both.
    #[test]
    fn a_face_that_holds_both_ends_elsewhere_ends_no_rail() {
        let (body, above, corners, rims) = holed(3);
        let side = |k: usize| {
            let (a, b) = (corners[k], corners[(k + 1) % 4]);
            let on = body
                .face(above)
                .unwrap()
                .uses()
                .find(|u| u.start().id() == a && u.end().id() == b);
            let fin = on.unwrap().edge().fins().find(|x| x.face != above);
            (fin.unwrap().face, a, b)
        };
        let meets = |rail, v, w| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            super::meets_along(&body, [above, rail], [v, w], &mut budget, &stop).unwrap()
        };
        for k in 0..4 {
            let (wall, a, b) = side(k);
            let across = corners[(k + 2) % 4];
            assert!(meets(wall, a, b) && meets(wall, b, a), "side {k}");
            assert!(
                !meets(wall, a, across) && !meets(wall, across, a),
                "side {k}"
            );
            assert!(!meets(side((k + 1) % 4).0, a, b), "side {k}");
        }
        let [(wall, one), (_, other), _] = rims[..] else {
            panic!("{rims:?}");
        };
        assert!(!meets(wall, one, other) && !meets(wall, other, one));
        assert!(!meets(wall, one, corners[0]) && !meets(wall, corners[0], one));
        let holds = |v| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            super::face_holds_paid(&body, above, v, &mut budget, &stop).unwrap()
        };
        assert!(holds(one) && holds(other) && holds(corners[0]));
    }

    /// A vertex the face does not hold is missed only after its last hole. Both walks pay a unit for each loop and
    /// each use they read, so four times the holes cost four times as much; every shorter grant is spent, and a
    /// stop set on the way is heard before the next loop.
    #[test]
    fn a_late_miss_on_a_face_of_many_holes_is_paid_and_stopped_on_the_way() {
        for holes in [30, 120] {
            let (body, above, corners, rims) = holed(holes);
            let below = body
                .vertices()
                .map(|v| (v.id(), v.point().z))
                .find(|&(_, z)| z < 1.0)
                .unwrap()
                .0;
            let walks = |both: bool, budget: &mut Budget, stop: &Stop| {
                if both {
                    super::meets_along(&body, [above, rims[0].0], [corners[0], below], budget, stop)
                } else {
                    super::face_holds_paid(&body, above, below, budget, stop)
                }
            };
            let (loops, uses) = (u64::from(holes) + 1, u64::from(holes) + 4);
            for (both, work) in [(false, loops + uses), (true, loops + 2 * uses)] {
                let mut all = Budget::unlimited();
                assert!(!walks(both, &mut all, &Stop::new()).unwrap());
                assert_eq!(all.used(), work, "{holes} {both}");
                assert!(!walks(both, &mut Budget::new(work), &Stop::new()).unwrap());
                for short in 0..work {
                    let got = walks(both, &mut Budget::new(short), &Stop::new());
                    assert!(matches!(got, Err(Halt::Exhausted(_))), "{short}: {got:?}");
                }
                let mut budget = Budget::unlimited();
                let at = work / 2;
                let got = crate::trace::stops_after(at, |stop| walks(both, &mut budget, stop));
                assert!(matches!(got, Err(Halt::Stopped)), "{holes} {both}: {got:?}");
                // no more than the payment that was under way: a loop's own uses, eight at the most
                assert!(budget.used() < at + 9, "{holes} {both}: {}", budget.used());
            }
        }
    }

    /// The two edges share one face. Reading the first edge spends
    /// one unit per side, even before comparing their heights.
    #[test]
    fn a_short_run_on_read_reports_its_budget() {
        let body = made::block(
            &Frame::WORLD,
            [Length::from_mm(10.0); 3],
            &Document::default(),
        )
        .unwrap()
        .body;
        let edge = body.faces().next().unwrap().uses().next().unwrap();
        let read = |budget: &mut Budget| {
            super::run_on_read(
                &body,
                edge.end().id(),
                edge.edge().id(),
                edge.next().edge().id(),
                &super::CutEdges::default(),
                budget,
                &Stop::new(),
            )
        };
        assert!(read(&mut Budget::unlimited()).is_ok());
        for limit in [0, 1] {
            assert!(matches!(
                read(&mut Budget::new(limit)),
                Err(PlanError::Exhausted(_))
            ));
        }
    }

    /// PF11516: a run's sections are held to a wall all the way, not at its ends alone: a hole
    /// between them cuts it, off the middle too. A wall a millionth of a micron past the tolerance is shown clear well within the bound on the pieces. The
    /// walk is paid for as it goes, and a short grant and a stop end it.
    #[test]
    #[allow(clippy::unwrap_used, clippy::indexing_slicing)]
    fn a_run_is_held_to_a_wall_all_the_way() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let body = made::block(&Frame::WORLD, [mm(10.0), mm(8.0), mm(8.0)], &doc)
            .unwrap()
            .body;
        let on = |p: Point3| p.y.abs() < 1e-9 && (p.z - 8.0).abs() < 1e-9;
        let edge = body
            .edges()
            .find(|e| on(e.start().point()) && on(e.end().point()))
            .unwrap()
            .id();
        let traced = crate::trace(
            &body,
            &crate::Chain::new(&body, &[edge]).unwrap(),
            &crate::Size::Radius(mm(2.0)),
            scx_surface::blend::Section::Circle,
            mm(1e-4),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let run = &traced.runs()[0];
        let (_, over) = run.along(&body).unwrap().curve(&body).unwrap();
        let read = |wall: &SectionWall, tol, grant, stop: &Stop| {
            let mut budget = Budget::new(grant);
            clear_over(run.blend(), over, wall, tol, &mut budget, stop).map(|x| (x, budget.used()))
        };
        let end = |x: f64| SectionWall::Plane {
            origin: Point3::new(x, 0.0, 0.0),
            out: Vec3::X.map(Ivl::from),
        };
        let hole = |y: f64| SectionWall::Cylinder {
            origin: Point3::new(3.3, y, 0.0),
            axis: Vec3::Z.map(Ivl::from),
            radius: 0.5,
            within: false,
        };
        let (tol, free) = (1e-5, Stop::new());
        for (wall, clear) in [
            (end(12.0), true),
            (end(5.0), false),
            (end(10.0 + tol + 1e-9), true),
            (end(10.0 + tol - 1e-9), false),
            (hole(1.0), false),
            (hole(-1.5), true),
        ] {
            let (is, used) = read(&wall, tol, 1000, &free).unwrap();
            assert_eq!(is, clear, "{wall:?}");
            assert!(used < CLEAR_PIECES as u64 / 2, "{wall:?}: {used}");
            for grant in [0, used - 1] {
                let short = read(&wall, tol, grant, &free);
                assert!(matches!(short, Err(PlanError::Exhausted(_))), "{short:?}");
            }
        }
        let stop = Stop::new();
        stop.set();
        let stopped = read(&end(12.0), tol, 1000, &stop);
        assert!(matches!(stopped, Err(PlanError::Stopped)), "{stopped:?}");
    }

    /// PF11516 (t2 1379D): the faces round a corner are read once each, in the order its edges give them,
    /// and paid for before they are read; a short grant and a stop end the walk.
    #[test]
    #[allow(clippy::unwrap_used, clippy::indexing_slicing)]
    fn the_faces_round_a_corner_are_read_once_and_paid_for() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let body = made::block(&Frame::WORLD, [mm(1.0), mm(2.0), mm(3.0)], &doc)
            .unwrap()
            .body;
        let v = body.vertices().next().unwrap();
        let mut order = Vec::new();
        for f in v
            .edges()
            .flat_map(|e| e.fins().map(|x| x.face).collect::<Vec<_>>())
        {
            if !order.contains(&f) {
                order.push(f);
            }
        }
        let read = |skip, grant, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let out = faces_round(&body, v.id(), skip, &mut budget, stop);
            out.map(|x| x.map(|x| x.into_iter().map(|(f, _)| f).collect::<Vec<_>>()))
                .map(|x| (x, budget.used()))
        };
        // three edges of two fins each
        let all = |skip| read(skip, 9, &Stop::new()).unwrap();
        assert_eq!(all([order[0]; 3]), (Some(order[1..].to_vec()), 9));
        assert_eq!(all([order[0], order[1], order[2]]), (None, 9));
        let short = read([order[0]; 3], 8, &Stop::new());
        assert!(matches!(short, Err(PlanError::Exhausted(_))), "{short:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = read([order[0]; 3], 9, &stop);
        assert!(matches!(stopped, Err(PlanError::Stopped)), "{stopped:?}");
    }

    /// Row PF7913 (review 1259Y): a rail's leave is read onto the end face only over the one edge
    /// that face shares with the rail's own. A bow's flat wall and its curved one meet along both
    /// uprights: neither is told, but where the run covers the other. A cap and a wall share one.
    #[test]
    #[allow(clippy::unwrap_used, clippy::indexing_slicing)]
    fn an_edge_between_two_faces_is_taken_only_where_there_is_one() {
        use scx_brep::op::PlainCx;
        use scx_num::vector2d::Point2;
        use scx_planar::{Region, Segment};
        let p = Point2::new;
        let bow = vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::cubic(p(10.0, 0.0), p(9.0, 5.0), p(1.0, 5.0), p(0.0, 0.0)),
        ];
        let doc = Document::default();
        let region = Region::new(bow, vec![], doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
        let mut plain = PlainCx::new();
        let body = scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc))
            .unwrap()
            .body;
        let faces = |e: scx_brep::Edge<'_>| {
            let f: Vec<_> = e.fins().map(|x| x.face).collect();
            [f[0], f[1]]
        };
        let upright = |e: &scx_brep::Edge<'_>| {
            let d = e.end().point() - e.start().point();
            d.x.abs() < 1e-9 && d.z.abs() > 1.0
        };
        let ups: Vec<_> = body.edges().filter(upright).collect();
        assert_eq!(ups.len(), 2);
        let (walls, v) = (faces(ups[0]), ups[0].ends()[0]);
        assert!(one_between(&body, walls, v, |_| false).is_none());
        let other = ups[1].id();
        let only = one_between(&body, walls, v, |x| x == other);
        assert_eq!(only.map(scx_brep::Edge::id), Some(ups[0].id()));
        let rim = body.edges().find(|e| !upright(e)).unwrap();
        let got = one_between(&body, faces(rim), rim.ends()[0], |_| false);
        assert_eq!(got.map(scx_brep::Edge::id), Some(rim.id()));
        let off = body
            .vertices()
            .find(|x| !rim.ends().contains(&x.id()))
            .unwrap()
            .id();
        assert!(one_between(&body, faces(rim), off, |_| false).is_none());
    }

    /// Row `PF6638`: two walls on a block, each foot rounded 1.7 on its outer side, both feet's
    /// rails run on past the walls' ends to the block's back edge, 5 away. Asked to run out one
    /// of the two leaves, the plan runs out that one, and the other chain's stays an overflow.
    #[test]
    fn only_the_leaves_asked_for_run_out() {
        use super::{BlendAsk, Overflow, RunOut, plan_run_out, plan_under};
        use crate::Size;
        use scx_boolean::{BooleanOp, boolean};
        use scx_brep::Brep;
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        use scx_num::cert::Proofs;
        use scx_surface::blend::Section;
        let doc = Document::default();
        let mm = Length::from_mm;
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let block = |at: [f64; 3], size: [f64; 3]| {
            let o = Point3::new(at[0], at[1], at[2]);
            let f = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
            made::block(&f, size.map(mm), &doc).unwrap().body
        };
        let mut body = block([-20.0, -10.0, -5.0], [20.0, 20.0, 5.0]);
        for y in [-6.0, 4.0] {
            let wall = block([-15.0, y, 0.0], [7.0, 2.0, 6.0]);
            body = boolean(&body, &wall, BooleanOp::Union, &mut cx)
                .unwrap()
                .body;
        }
        let foot = |b: &Brep, y: f64| {
            let on = |p: Point3| p.z.abs() <= 1e-9 && (p.y - y).abs() <= 1e-9;
            b.edges()
                .find(|e| e.ends().iter().all(|v| on(b.vertex(*v).unwrap().point())))
                .unwrap()
                .id()
        };
        let asks = [BlendAsk {
            edges: vec![foot(&body, -6.0), foot(&body, 6.0)],
            size: Size::Radius(mm(1.7)),
            section: Section::Circle,
        }];
        let tolerance = doc.resolution().approx();
        let mut budget = Budget::unlimited();
        let first = plan_under(
            &body,
            &asks,
            tolerance,
            &mut budget,
            &stop,
            Proofs::Prove.into(),
        )
        .unwrap();
        let [one, other] = first.overflows() else {
            panic!("{:?}", first.overflows());
        };
        for o in [one, other] {
            assert!(
                matches!(o, Overflow::Leaves { chain, run, leave }
                    if first.beyond(*chain, *run, leave)),
                "{o:?}"
            );
        }
        let mut left = |ends: RunOut<'_>| {
            let p = Proofs::Prove;
            plan_run_out(
                &body,
                &asks,
                tolerance,
                &first,
                ends,
                &mut budget,
                &stop,
                p.into(),
                false,
            )
            .unwrap()
            .overflows()
            .to_vec()
        };
        assert_eq!(left(RunOut::These(&[*one])), [*other]);
        assert_eq!(left(RunOut::These(&[*other])), [*one]);
        assert!(left(RunOut::Every).is_empty());
    }

    /// `curve`'s point over `interval` nearest `p`, as `beyond_end_section` drops it.
    fn drop_on(curve: &Curve, interval: &Extent1d, p: Point3) -> Point3 {
        let mut budget = Budget::unlimited();
        let inversion = curve
            .invert_within(p, Some(interval), &mut budget, &Stop::new())
            .unwrap();
        curve.point(dropped(curve, interval, p, inversion))
    }

    /// Row `PF3589`: the pin drops a leave on its edge over the edge's interval, and its drop
    /// stays in it (the line's `drop_point_fast` clamps the foot). A point far past a line
    /// edge's end, in a turned frame, drops on that end, not on the line's extension; a point
    /// beside the edge drops square onto it; and past an arc of more than a half turn, the
    /// point drops on the end it is nearer, the pin's #16654 reading.
    #[test]
    fn a_point_past_an_edge_s_end_drops_on_that_end() {
        let turned = Frame::new(
            Point3::new(3.0, -2.0, 7.0),
            Vec3::new(1.0, 2.0, 2.0),
            Vec3::new(2.0, -2.0, 1.0),
        )
        .unwrap();
        let (o, d) = (turned.origin(), turned.x().as_vec());
        let line = Curve::Line(Line::new(o, d).unwrap());
        let edge = Extent1d::new(0.0, 4.0).unwrap();
        let side = turned.y().as_vec();
        // far past the end at 4, off to the side: the end itself
        for (along, off) in [(4.5, 0.0), (40.0, 3.0), (1e3, -25.0)] {
            let p = o + d * along + side * off;
            let at = drop_on(&line, &edge, p);
            assert!(
                (at - (o + d * 4.0)).length() < 1e-12,
                "{along} {off}: {at:?}"
            );
        }
        // far before the start: the start
        let at = drop_on(&line, &edge, o - d * 30.0 + side * 2.0);
        assert!((at - o).length() < 1e-12, "{at:?}");
        // beside the edge: square onto it
        let at = drop_on(&line, &edge, o + d * 1.5 + side * 2.0);
        assert!((at - (o + d * 1.5)).length() < 1e-12, "{at:?}");

        // an arc of radius 5 over 1.5 turns of a half (0 to 3 pi / 2) in the turned frame
        let arc = Curve::Circle(Circle::new(turned, Length::from_mm(5.0), Sense::Forward).unwrap());
        let sweep = Extent1d::new(0.0, 1.5 * core::f64::consts::PI).unwrap();
        let (x, y) = (turned.x().as_vec(), turned.y().as_vec());
        let on = |a: f64| o + (x * scx_num::fmath::cos(a) + y * scx_num::fmath::sin(a)) * 5.0;
        // past the end at 3 pi / 2, nearer it than the start: the end
        let at = drop_on(&arc, &sweep, on(1.6 * core::f64::consts::PI));
        assert!(
            (at - on(1.5 * core::f64::consts::PI)).length() < 1e-9,
            "{at:?}"
        );
        // past it toward the start (at 1.9 pi): the start
        let at = drop_on(&arc, &sweep, on(1.9 * core::f64::consts::PI));
        assert!((at - on(0.0)).length() < 1e-9, "{at:?}");
        // inside the arc: its own foot
        let at = drop_on(&arc, &sweep, on(0.7 * core::f64::consts::PI));
        assert!(
            (at - on(0.7 * core::f64::consts::PI)).length() < 1e-9,
            "{at:?}"
        );
    }

    /// A block's corner is a turn of two asked rounds (row `PF3781`) unless it is a link of
    /// one chain, where the two run on into each other: a stall toward the join there is not
    /// settled as a turn's run-out, so it refuses by name (row `PF1602`).
    #[test]
    fn a_link_of_one_chain_is_not_a_turn_of_two() {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let body = made::block(&frame, [Length::from_mm(10.0); 3], &Document::default())
            .unwrap()
            .body;
        let v = body.vertices().next().unwrap();
        let at: Vec<EdgeId> = v.edges().map(scx_brep::Edge::id).collect();
        assert_eq!(at.len(), 3);
        let asked = [at[0], at[1]];
        let mut links = BTreeMap::new();
        assert!(turn_of_two(&body, v.id(), at[0], &asked, &links).unwrap());
        links.insert(v.id(), [at[0], at[1]]);
        assert!(!turn_of_two(&body, v.id(), at[0], &asked, &links).unwrap());
    }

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
            let c = height_series(&d, Vec3::X, Vec3::Y, |x| Some(x > 0.0)).expect("a series");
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
        let c = height_series(&d, Vec3::X, Vec3::Y, |x| Some(x > 0.0)).expect("a series");
        let want = [0.0, 0.0, 0.0, 0.0, 1.0, -4.0, 14.0];
        for (k, (got, want)) in c.iter().zip(want).enumerate() {
            assert!((got - want).abs() <= 1e-12, "order {k}: {got} vs {want}");
        }
    }

    /// Row `PF7319`: a crossing is held to the plane the end face's points are on, not to the
    /// one square to its frame's Z. The face's stored X leans `2^-49` to Z, and `2^30` along it
    /// from the origin its points stand `2^-19 = 1.9e-6` off that plane, down or up. The
    /// crossing's own uncertainty counts against it.
    #[test]
    fn a_crossing_is_held_to_the_plane_of_the_end_face_s_points() {
        // 2^30, and 2^-19: so far along, a lean of 2^-49 comes to that
        let (far, off) = (1_073_741_824.0, 1.0 / 524_288.0);
        let p = Point3::new(0.0, 1.0, 0.0);
        for lean in [-1.0, 1.0] {
            for (side, flip) in [(1.0, false), (-1.0, true)] {
                let past = |h: f64, stands: f64| {
                    let x = Vec3::new(1.0, 0.0, side * lean * off / far);
                    let o = Point3::new(-far, 0.0, side * h);
                    let plane = scx_surface::Plane::new(Frame::from_axes(o, x, Vec3::Z).unwrap());
                    let over = plane.point(scx_num::vector2d::Point2::new(far, 1.0));
                    let room = h + lean * off;
                    assert!(((over - p).length() - room).abs() < 1e-12);
                    let end = EndPlane::of(&scx_surface::Surface::Plane(plane), flip).unwrap();
                    end.is_past(lifted(p), Ivl::new(-stands, stands), 5e-6)
                };
                // the face at 4.1e-6 or 7.9e-6, the plane square to Z at 6e-6
                assert_eq!(past(6e-6, 1e-9), lean > 0.0, "{lean} {side}");
                // the face at 2.1e-6 or 5.9e-6, that plane at 4e-6
                assert_eq!(past(4e-6, 1e-9), lean > 0.0, "{lean} {side}");
                // both past the tolerance, and neither
                assert!(past(8e-6, 1e-9), "{lean} {side}");
                assert!(!past(2e-6, 1e-9), "{lean} {side}");
                // the face at 6.1e-6 or 9.9e-6, less the crossing's own 5e-6
                assert!(!past(8e-6, 5e-6), "{lean} {side}");
            }
        }
    }

    /// Row `PF7319`: the run-on's rule over every value its terms can have. Each answer is given
    /// only where all of them give it: a rise at the tolerance, a bend as deep as it, and a
    /// tolerance that may be either of two leave both open. A straight edge's own terms are zero.
    #[test]
    fn a_run_on_is_shown_only_where_every_value_agrees() {
        let straight = [Ivl::from(0.0); HIGHEST_ORDER + 1];
        let rise = |terms: &[(usize, f64, f64)]| {
            let mut o = straight;
            for &(k, lo, hi) in terms {
                o[k] = Ivl::new(lo, hi);
            }
            o
        };
        let one = |_| [1e-6, 1e-6];
        let at = |terms: &[(usize, f64, f64)]| decided(&straight, &rise(terms), 2.0, one);
        // the second order, then the third, then one above
        assert_eq!(at(&[(2, 0.1, 0.1)]), Some(true));
        assert_eq!(at(&[(2, -0.1, -0.1)]), Some(false));
        assert_eq!(at(&[(2, -0.1, 0.1)]), None);
        assert_eq!(at(&[(2, 2e-7, 3e-7)]), None);
        assert_eq!(at(&[(3, 0.1, 0.1)]), Some(true));
        assert_eq!(at(&[(3, -0.1, -0.1)]), Some(false));
        // a second order that is rounding decides in the rule where it is not zero, and outward
        // rounding leaves no zero: a higher order alone shows that `o` stays, not that it leaves
        assert_eq!(at(&[(4, 0.1, 0.1)]), None);
        assert_eq!(at(&[(2, -1e-16, 1e-16), (4, 0.1, 0.1)]), None);
        assert_eq!(at(&[(2, -1e-16, 1e-16), (4, -0.1, -0.1)]), Some(false));
        assert_eq!(at(&[(5, -0.1, 0.1)]), None);
        // along the edge continued to every order: the cap stays
        assert_eq!(at(&[]), Some(false));
        assert_eq!(at(&[(2, -1e-16, 1e-16), (6, -1e-15, 1e-15)]), Some(false));
        // which of two orders decides is not certain, and they answer apart
        assert_eq!(at(&[(2, 0.1, 0.1), (3, -0.06, -0.04)]), None);
        // a bend under the edge, `first^2 / (4 second)` deep: 2.5e-7, 2.5e-5, and about 1e-6
        assert_eq!(at(&[(1, -1e-4, -1e-4), (2, 0.01, 0.01)]), Some(true));
        assert_eq!(at(&[(1, -1e-3, -1e-3), (2, 0.01, 0.01)]), Some(false));
        assert_eq!(at(&[(1, -2.1e-4, -1.9e-4), (2, 0.01, 0.01)]), None);
        // two tolerances: a rise of 4e-6 passes the one and not the other
        let two = |_| [1e-6, 1e-5];
        let low = rise(&[(2, 1e-6, 1e-6)]);
        assert_eq!(decided(&straight, &low, 2.0, one), Some(true));
        assert_eq!(decided(&straight, &low, 2.0, two), None);
        let nan = rise(&[(2, f64::NAN, f64::NAN)]);
        assert_eq!(decided(&straight, &nan, 2.0, one), None);
    }

    /// Rows PF4311 and PF5308: a capped stall is settled by a leave on the End's cap or past
    /// it. F21's leave of 130 at V92 (on the pin's F20) lies 0.0245 mm before the square
    /// plane, on the held cap's plane through the vertex: it settles; so does E132's at V88
    /// on ruling D59's F20, 0.132 mm past a square cap. One 0.5 mm before the square plane and
    /// 0.47 mm before the held one is the rail's own leave back along the round: it does
    /// not; nor does one past the square plane under a held cap, or one before a square cap.
    #[test]
    fn a_leave_before_the_cap_does_not_settle_the_stall() {
        let tol = 1e-6;
        let within_cap = |ahead: f64, held: Option<f64>, tol| {
            super::within_cap(Ivl::from(ahead), held.map(Ivl::from), tol)
        };
        assert!(within_cap(0.0245, Some(0.0), tol));
        assert!(within_cap(0.0, None, tol));
        assert!(within_cap(0.01, Some(0.002), tol));
        assert!(within_cap(-0.132, None, tol));
        assert!(!within_cap(0.5, Some(-0.47), tol));
        assert!(!within_cap(-0.01, Some(0.01), tol));
        assert!(!within_cap(0.0245, None, tol));
    }

    /// The body `polyhedron` makes of `corners` and `rings`, for the end-face tests.
    fn made_polyhedron(corners: &[Point3], rings: &[Vec<usize>]) -> scx_brep::Brep {
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_make::polyhedron(corners, rings, &mut cx).unwrap().body
    }

    /// The cube `[0, 20]^3` as a polyhedron, corners numbered x + 2 y + 4 z.
    fn cube20() -> (Vec<Point3>, Vec<Vec<usize>>) {
        let c = (0..8)
            .map(|i: u32| {
                let bit = |b: u32| f64::from(i >> b & 1) * 20.0;
                Point3::new(bit(0), bit(1), bit(2))
            })
            .collect();
        let rings = vec![
            vec![0, 2, 3, 1],
            vec![4, 5, 7, 6],
            vec![0, 1, 5, 4],
            vec![2, 6, 7, 3],
            vec![0, 4, 6, 2],
            vec![1, 3, 7, 5],
        ];
        (c, rings)
    }

    fn edge_between(body: &scx_brep::Brep, a: Point3, b: Point3) -> EdgeId {
        let near = |x: Point3, y: Point3| (x - y).length() < 1e-7;
        body.edges()
            .find(|e| {
                let [s, t] = [e.start().point(), e.end().point()];
                (near(s, a) && near(t, b)) || (near(s, b) && near(t, a))
            })
            .map(scx_brep::Edge::id)
            .unwrap()
    }

    /// The face on edge `e` of `body` other than `other`.
    fn face_with(body: &scx_brep::Brep, e: EdgeId, other: scx_brep::FaceId) -> scx_brep::FaceId {
        body.edge(e)
            .unwrap()
            .fins()
            .map(|f| f.face)
            .find(|&f| f != other)
            .unwrap()
    }

    /// The upright `(20, 20, 0)`-`(20, 20, 20)` of `body`, its vertex at the top, its faces
    /// in fin order (the rails' order) and the other edges at the vertex.
    fn upright(
        body: &scx_brep::Brep,
    ) -> (
        EdgeId,
        scx_brep::VertexId,
        [scx_brep::FaceId; 2],
        Vec<EdgeId>,
    ) {
        let top = Point3::new(20.0, 20.0, 20.0);
        let e = edge_between(body, Point3::new(20.0, 20.0, 0.0), top);
        let v = body
            .vertices()
            .find(|x| (x.point() - top).length() < 1e-7)
            .unwrap();
        let faces: Vec<_> = body.edge(e).unwrap().fins().map(|f| f.face).collect();
        let others = v
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&x| x != e)
            .collect();
        (e, v.id(), [faces[0], faces[1]], others)
    }

    /// Row `PF5638` (t2 1218zzB9b, negative control): an End of two end faces (three other
    /// edges at the vertex), each meeting its face beyond along a crease. The cube's top
    /// corner cut by the plane `z = 20 - (x - y) / 2` over `x > y`: the end faces round the
    /// upright's top are the top `T` (on `y = 20`'s side) and the cut `G` (on `x = 20`'s),
    /// with the ridge between; past `T` lies the wall `x = 0`, past `G` the wall `y = 0`,
    /// both at right angles. [`crate::corner::end_chain`] takes either (the topology-only
    /// answer of [`super::past_end_faces`] with three other edges), but neither rail crosses
    /// onto a face that continues its own end face, nor onto the other end face's.
    #[test]
    fn a_creased_face_beyond_a_two_face_end_does_not_cut_the_round() {
        let (mut c, _) = cube20();
        c[5] = Point3::new(20.0, 0.0, 10.0);
        let rings = vec![
            vec![0, 2, 3, 1],
            vec![0, 1, 5, 4],
            vec![1, 3, 7, 5],
            vec![3, 2, 6, 7],
            vec![2, 0, 4, 6],
            vec![4, 7, 6],
            vec![4, 5, 7],
        ];
        let body = made_polyhedron(&c, &rings);
        let (e, v, supports, others) = upright(&body);
        assert_eq!(others.len(), 3);
        let (round, _) = crate::corner::faces_round(&body, &others, supports).unwrap();
        assert_eq!(round.len(), 2);
        let corner = Point3::new(20.0, 20.0, 20.0);
        // the top T along y = 20, the cut G along x = 20, and the wall beyond each
        let off = |x: EdgeId| face_with(&body, x, supports[0]);
        let not_support = |x: EdgeId| {
            let f = off(x);
            if supports.contains(&f) {
                face_with(&body, x, f)
            } else {
                f
            }
        };
        let t = not_support(edge_between(&body, corner, Point3::new(0.0, 20.0, 20.0)));
        let g = not_support(edge_between(&body, corner, Point3::new(20.0, 0.0, 10.0)));
        assert!(round.contains(&t) && round.contains(&g) && t != g);
        let top_left = Point3::new(0.0, 0.0, 20.0);
        let x0 = face_with(
            &body,
            edge_between(&body, top_left, Point3::new(0.0, 20.0, 20.0)),
            t,
        );
        let y0 = face_with(
            &body,
            edge_between(&body, top_left, Point3::new(20.0, 0.0, 10.0)),
            g,
        );
        let rail_of = |f: scx_brep::FaceId| usize::from(round.first() != Some(&f));
        let (rt, rg) = (rail_of(t), rail_of(g));
        assert_ne!(rt, rg);
        // the topology alone takes each rail past its end face
        let mut onto = [t, g];
        onto[rt] = x0;
        onto[rg] = g;
        assert!(crate::corner::end_chain(&body, &others, supports, onto).is_some());
        let mut onto = [t, g];
        onto[rg] = y0;
        onto[rt] = t;
        assert!(crate::corner::end_chain(&body, &others, supports, onto).is_some());
        let (mut budget, stop) = (Budget::new(50_000_000), Stop::new());
        let none = super::Reach { foot: None };
        let mut cuts = |rail, face| {
            super::own_beyond_continues(
                &body,
                (e, none),
                supports,
                rail,
                face,
                v,
                &mut budget,
                &stop,
            )
            .unwrap()
        };
        // a crease to each rail's own face beyond, the other rail's face beyond (no edge
        // with this rail's end face), and the end faces and supports themselves
        assert!(!cuts(rt, x0));
        assert!(!cuts(rg, y0));
        assert!(!cuts(rt, y0));
        assert!(!cuts(rg, x0));
        for f in [t, g, supports[0], supports[1]] {
            assert!(!cuts(rt, f) && !cuts(rg, f));
        }
    }

    /// Row `PF5638` (t2 1218zzB9b, the asymmetric pair and its positive control): one end
    /// face, the cube's top `T` at the upright's top corner, whose far edge `x = 0` is
    /// rounded (r 3), so `T` runs on smoothly into the round `R`. A rail onto `R` crosses onto
    /// its own face beyond, which continues `T`: it is cut. A rail onto `T` itself is on its
    /// end face, not past it, though [`crate::corner::end_chain`] chains `[T, R]` with the
    /// other rail onto `R` (the join [`super::past_end_faces`] reads for either rail there):
    /// it does not borrow the other rail's join. Onto the wall `y = 0`, past `T` along a
    /// crease, nothing is cut.
    #[test]
    fn a_rail_onto_its_end_face_does_not_borrow_the_other_rail_s_join() {
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        let (c, rings) = cube20();
        let cube = made_polyhedron(&c, &rings);
        let far = edge_between(
            &cube,
            Point3::new(0.0, 0.0, 20.0),
            Point3::new(0.0, 20.0, 20.0),
        );
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [crate::BlendAsk {
            edges: vec![far],
            size: crate::Size::Radius(Length::from_mm(3.0)),
            section: scx_surface::blend::Section::Circle,
        }];
        let body = crate::blend(&cube, &asks, &mut cx).unwrap().done.body;
        let (e, v, supports, others) = upright(&body);
        assert_eq!(others.len(), 2);
        let (round, _) = crate::corner::faces_round(&body, &others, supports).unwrap();
        let [t] = round[..] else { panic!("{round:?}") };
        let joined = edge_between(
            &body,
            Point3::new(3.0, 0.0, 20.0),
            Point3::new(3.0, 20.0, 20.0),
        );
        let r = face_with(&body, joined, t);
        assert!(!matches!(
            body.face(r).unwrap().surface(),
            scx_surface::Surface::Plane(_)
        ));
        let y0 = face_with(
            &body,
            edge_between(
                &body,
                Point3::new(3.0, 0.0, 20.0),
                Point3::new(20.0, 0.0, 20.0),
            ),
            t,
        );
        let (mut budget, stop) = (Budget::new(50_000_000), Stop::new());
        for rail in [0, 1] {
            // the pair: this rail onto T, the other onto R, chained by the topology
            let mut onto = [r; 2];
            onto[rail] = t;
            assert!(crate::corner::end_chain(&body, &others, supports, onto).is_some());
            let none = super::Reach { foot: None };
            let mut cuts = |face| {
                super::own_beyond_continues(
                    &body,
                    (e, none),
                    supports,
                    rail,
                    face,
                    v,
                    &mut budget,
                    &stop,
                )
                .unwrap()
            };
            assert!(!cuts(t), "rail {rail} onto its end face");
            assert!(cuts(r), "rail {rail} onto R");
            assert!(!cuts(y0), "rail {rail} past a crease");
        }
    }

    /// A pyramid of `n` sides, its top at (0, 0, 9): each side leans past the next.
    fn pyramid(n: usize) -> scx_brep::Brep {
        let mut corners: Vec<Point3> = (0..n)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let a = core::f64::consts::TAU * i as f64 / n as f64;
                let (sin, cos) = scx_num::fmath::sin_cos(a);
                Point3::new(10.0 * cos, 10.0 * sin, 0.0)
            })
            .collect();
        corners.push(Point3::new(0.0, 0.0, 9.0));
        let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect()];
        rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n]));
        made_polyhedron(&corners, &rings)
    }

    /// PF11307: the edges at a vertex are paid for as they are gathered, before any is looked at: the
    /// charge grows as their number, each short grant is a spent one, and a stop is a stop.
    #[test]
    fn a_large_star_is_paid_for_as_it_is_gathered() {
        let mut spent = Vec::new();
        for n in [40, 160] {
            let body = pyramid(n);
            let top = body.vertices().find(|v| v.edges().count() == n).unwrap();
            let e = top.edges().next().unwrap().id();
            let star = |limit: u64| {
                let mut budget = Budget::new(limit);
                let got = super::star_but(&body, top.id(), e, &mut budget, &Stop::new());
                (got, budget.used())
            };
            let all = n as u64;
            assert_eq!(star(all).0.unwrap().len(), n - 1);
            assert_eq!(star(all).1, all);
            for limit in [0, 1, all / 2, all - 1] {
                let (got, used) = star(limit);
                assert!(
                    matches!(got, Err(PlanError::Exhausted(_))),
                    "{limit}: {got:?}"
                );
                assert_eq!(used, limit + 1);
            }
            // no edge here runs on from another: the whole question, and every grant under its cost
            let ask = |limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let got = super::capped_past_both(&body, top.id(), e, 1.0, &mut budget, stop);
                (got, budget.used())
            };
            let (got, used) = ask(u64::MAX, &Stop::new());
            assert!(!got.unwrap());
            assert!(!ask(used, &Stop::new()).0.unwrap());
            for limit in 0..used {
                let got = ask(limit, &Stop::new()).0;
                assert!(
                    matches!(got, Err(PlanError::Exhausted(_))),
                    "{limit}: {got:?}"
                );
            }
            let stop = Stop::new();
            stop.set();
            let got = ask(u64::MAX, &stop).0;
            assert!(matches!(got, Err(PlanError::Stopped)), "{got:?}");
            spent.push(used);
        }
        let [few, many] = spent[..] else { panic!() };
        assert!(many > 3 * few && many < 5 * few, "{few}, {many}");
    }

    /// Half a cone of radius 5 at `z` = 0, its tip at (0, 0, 8), on the side `y` over 0.
    fn half_cone() -> scx_brep::Brep {
        use scx_brep::op::PlainCx;
        let mm = Length::from_mm;
        let doc = Document::default();
        let mut own = PlainCx::new();
        let mut cx = own.cx(&doc);
        let whole = scx_make::cone(&Frame::WORLD, [mm(5.0), mm(0.0)], mm(8.0), &mut cx)
            .unwrap()
            .body;
        let corner = Point3::new(-10.0, -20.0, -10.0);
        let at = Frame::new(corner, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let half = made::block(&at, [mm(20.0), mm(20.0), mm(30.0)], &doc)
            .unwrap()
            .body;
        scx_boolean::boolean(&whole, &half, scx_boolean::BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body
    }

    /// PF11307: a half cone's side edge is a crease all along, and read as one at its foot; at the cone's
    /// tip the cone has no normal, so nothing is said there, and no blend is capped on its account.
    #[test]
    fn an_end_that_is_not_read_is_no_crease() {
        let body = half_cone();
        let tip = Point3::new(0.0, 0.0, 8.0);
        let e = edge_between(&body, tip, Point3::new(5.0, 0.0, 0.0));
        let edge = body.edge(e).unwrap();
        let at = |p: Point3| {
            [edge.start(), edge.end()]
                .into_iter()
                .find(|v| (v.point() - p).length() < 1e-7)
                .unwrap()
                .id()
        };
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        assert!(matches!(
            super::character(&body, e, 1.0, budget, stop),
            Ok(super::Character::Sharp(_))
        ));
        let foot = at(Point3::new(5.0, 0.0, 0.0));
        assert_eq!(
            super::crease_at(&body, e, foot, budget, stop).unwrap(),
            Some(true)
        );
        assert_eq!(
            super::crease_at(&body, e, at(tip), budget, stop).unwrap(),
            None
        );
        assert!(!super::capped_past_both(&body, at(tip), e, 1.0, budget, stop).unwrap());
    }
}
