// Written for solidcorex. Apache-2.0.
//! Blend overflow (research 80, row `BL16`): where a rail leaves its face, the round is
//! built across, never refused for it.
//!
//! **Construction.** The round keeps its definition (the same supports, size and section)
//! and is trimmed where it meets the face across the one it overflows: the supports run on
//! past their faces' edges and the face it rolled off is consumed. This is the pin's cliff
//! overflow (`fillet_cliff_overflow`) as the one behaviour, with its flag retired. The
//! blending literature (Vida, Martin and Várady's survey; Hoschek and Lasser's blending
//! chapter) and Parasolid's documentation separate this overflow, which keeps the round's
//! cross-section, from the one that rolls the ball along the far edge (a different
//! definition, Open here). It keeps the round analytic, so
//! [`MadeFace::blend`](crate::MadeFace::blend) stays the definition the face is.
//!
//! **Built now (analytic).** An [`Overflow::Off`] chain of one line edge `E` between two
//! planes, where the face `F` the rail leaves is a strip of four line edges `E, s0, E2,
//! s1` with `E2` along `E`, and each end of `E` is an end face (a plane at a vertex of three
//! edges). The round's surface is its cylinder; its rail on the face it keeps is a line,
//! its other rail the line where the cylinder crosses the plane across `E2` (the closed form
//! `B ± w sqrt(r² - h²)`, the root on the ball's arc between its feet), and it is cut by the
//! end planes. Convex and concave edges are one topology: the face across is trimmed back
//! or run on to the crossing.
//!
//! **Rims (row `BL36`).** A closed circular rim between a plane and a coaxial cylinder band,
//! rolled off the band onto a plane square to the axis (a disc's or a hole's rim whose round
//! runs past its wall): the strip's closed forms in one meridian, swept about the axis. The
//! round is its torus; its rails are the circle on the kept plane and the circle where the
//! torus crosses the plane across; its seam is the ball's arc at the rim's vertex. The band
//! and its seam edge are consumed and the far rim is replaced by the crossing. Every other
//! edge of the body must stay clear of the `(rho, z)` box the roll changes.
//!
//! **Tangent roll-over (rows `BL25`, `PF80`).** Where the strip's far edge `E2` runs on
//! smoothly into the face beyond (a rounded rim, a boss, an earlier round), the ball rolls
//! over onto it along the whole edge, as the pin's whole-length tangent roll-over does
//! (`roll_over_tangent_edges`: the support beyond replaces the strip's before the trace).
//! The plan decides it and the trace puts that side on the face beyond
//! ([`crate::tangent_roll`]); here each such side is a [`Roll`] with no closed form, whose
//! strip is consumed in the same topology (its far edge replaced by the traced rail, its
//! side edges and far vertices removed, the face across re-ended at the round's ends, or at
//! a join onto the next strip rolled off). Its round is the chain's traced face; a face beyond
//! whose offset by the ball is not proved unfolded over the whole face (a convex ball larger
//! than the cylinder it would roll inside) is not rolled onto, and the ball off its strip is
//! refused as [`RollWhy::Folds`] (the pin refuses the size as without the roll-over). One larger
//! than any that touches both faces is refused as [`RollWhy::Outgrown`], with an upper bound of the radius.
//!
//! **Checks.** Every refusal is decided before the draft is written, by name
//! ([`RollWhy`]): each region the roll changes (on the kept face, the face across and each
//! end face) is a convex quad, and no other edge of that face may cross it; each new end
//! must lie on the edge it trims.
//!
//! **Open.** [`Overflow::Leaves`] (a rail leaving partway) is built by the crease trim
//! (`crease.rs`, row `BL36c`) when every overflow of the plan is a convex straight-edge
//! leave between planes; here it is still refused as [`RollWhy::Partway`] for the plans
//! that trim does not take. An [`Overflow::Off`] this roll refuses (other than
//! [`RollWhy::Blocked`]) goes to the same trim (row `BL36d`). Strips of curved edges and
//! curved supports go to the NURBS rows.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::fmt;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Brep, Draft, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::blend::{Blend, ExactRound, Section, Size, Support};
use scx_surface::{Closed, Plane, Surface, pcurve_of};

use crate::chain::{decide_sides, read};
use crate::flat::Halt;
use crate::geom::padded;
use crate::{
    BlendAsk, BlendFace, CornerKind, EndKind, FaceEnd, FaceRail, GeomError, InsertError, JoinKind,
    Leave, Overflow, Plan, PlanError, Rib, Run,
};

#[cfg(test)]
mod rim_tests;
#[cfg(test)]
mod tests;

/// How far a prismatic support's direction may lean off the far edge's (row `PF1871`): the
/// pin's `fillet_tangent_rollover::DIR_TOL`, ported as it is.
const DIR_TOL: f64 = 1.0e-9;

/// Why the pin refuses an overflow it classifies before building it ([`InsertError::NoRoom`],
/// the pin's `choose_cliff_overflow` and its `NoRoomReason`s, row `PF4427`): a refusal of the
/// overflow as asked, typed as the pin types it, decided in [`plan_overflow`] where the roll
/// here does not build the overflow either.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum NoRoomWhy {
    /// A blend that adds material (a concave edge's) overflows its face: the pin's
    /// `ConcaveOverflow`, "the blend is larger than the faces allow, and adds material".
    ConcaveOverflow,
    /// A rail leaves its face while the blend ends at a vertex of more than three edges whose
    /// side edges share its convexity, where the pin's end corner hands the end to its global
    /// merge (`make_nx1_corner_topology`): the pin's `OverflowWithGlobalMerge`, "the fillet
    /// ends on more than one face (not supported together)".
    /// The blend runs on past such faces and is cut at each (row `PF13001`, pin #39523); this is
    /// the answer where that is not built.
    OverflowWithGlobalMerge {
        /// The end's vertex.
        vertex: VertexId,
    },
}

impl fmt::Display for NoRoomWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::ConcaveOverflow => {
                "a rail leaves the face it rolls on (the blend is larger than the faces allow, \
                 and adds material)"
            }
            Self::OverflowWithGlobalMerge { .. } => {
                "a rail leaves the face it rolls on, and the blend ends on more than one face \
                 (not supported together)"
            }
        })
    }
}

/// The pin's class of a rail off its face ([`NoRoomWhy`], `choose_cliff_overflow` in the
/// pin's order) for an [`Overflow::Off`] chain the roll here does not build: a chain that adds
/// material is its `ConcaveOverflow`; a convex one, where no asked chain adds material, no
/// rail rolls over and an end merges globally ([`merges_globally`]), its
/// `OverflowWithGlobalMerge`. `None` for every other overflow (left as the roll's refusal).
/// The pin's `wraps` (`RailLeavesFace`) and `round_into_material` classes, which it judges
/// first, are not read here (ledger: `choose_cliff_overflow` partial).
///
/// # Errors
///
/// A stop or a spent budget reading an edge's convexity.
pub(crate) fn no_room(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    chain: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<NoRoomWhy>, InsertError> {
    let Some(planned) = plan.chains().get(chain) else {
        return Ok(None);
    };
    if planned.bend() == crate::Bend::Concave {
        return Ok(Some(NoRoomWhy::ConcaveOverflow));
    }
    if plan
        .chains()
        .iter()
        .any(|c| c.bend() == crate::Bend::Concave)
        || !plan.rolled_over().is_empty()
    {
        return Ok(None);
    }
    Ok(merges_globally(body, plan, asks, chain, budget, stop)?
        .map(|vertex| NoRoomWhy::OverflowWithGlobalMerge { vertex }))
}

/// An end of open `chain` that the pin's end corner hands to its global merge
/// (`make_nx1_corner_topology`, `fillet_corner/topology.rs`: an Nx1 corner, `!mixed &&
/// corner_total > 3`): a vertex where the chain's edge is the one blended edge, of more than
/// three edges, whose side edges (the other edge at the vertex of each of the blended edge's
/// faces) are of the blended edge's convexity or smooth. The pin's walk past a tangent side
/// edge (WR-457), which can bring the count to three, is not ported (ledger: partial).
///
/// # Errors
///
/// A stop or a spent budget reading an edge's convexity.
fn merges_globally(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    chain: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<VertexId>, InsertError> {
    let Some(planned) = plan.chains().get(chain) else {
        return Ok(None);
    };
    if planned.chain().is_closed() {
        return Ok(None);
    }
    let Some(size) = asks.get(planned.ask()).map(|a| a.size.scale().mm()) else {
        return Ok(None);
    };
    let edges: Vec<EdgeId> = planned
        .chain()
        .links()
        .iter()
        .flat_map(|l| l.pieces().iter())
        .collect();
    for &e in &edges {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        for v in edge.ends() {
            // a chain end: no other link at the vertex
            let others = edges
                .iter()
                .filter(|&&x| x != e && body.edge(x).is_some_and(|y| y.ends().contains(&v)))
                .count();
            if others > 0 || plan.corner(v).is_some_and(|c| c.blended().len() != 1) {
                continue;
            }
            let Some(vertex) = body.vertex(v) else {
                continue;
            };
            let mut at: Vec<EdgeId> = vertex.edges().map(scx_brep::Edge::id).collect();
            at.sort_unstable();
            at.dedup();
            if at.len() <= 3 {
                continue;
            }
            let mut mixed = false;
            for face in edge.fins().map(|fin| fin.face) {
                let Some(f) = body.face(face) else {
                    continue;
                };
                for u in f.uses() {
                    let side = u.edge();
                    if side.id() == e || !side.ends().contains(&v) {
                        continue;
                    }
                    let character = crate::plan::character(body, side.id(), size, budget, stop)
                        .map_err(InsertError::Plan)?;
                    mixed |= matches!(character, crate::plan::Character::Sharp(b) if b != planned.bend());
                }
            }
            if !mixed {
                return Ok(Some(v));
            }
        }
    }
    Ok(None)
}

/// Why the round on a cone wall does not run ([`RollWhy::ConeWall`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum WallCause {
    /// The ball's centres (on the hyperbola where the offset plane meets the offset cone)
    /// fold back along the edge at its parameter `t`, within the run the trace would march
    /// (the edge and the reach past each end): no ball touches both faces beyond `t`.
    /// Decided in closed form before any march.
    Folds {
        /// The edge's parameter at the fold (it may lie past an end, within the reach).
        t: f64,
        /// The ball's centre there, the hyperbola's point whose station is extreme.
        centre: Point3,
    },
}

impl fmt::Display for WallCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Folds { t, .. } => {
                write!(f, "the ball's centres fold back along the edge at {t}")
            }
        }
    }
}

/// What holds back a plan traced across its faces' smooth seams ([`RollWhy::AcrossSeams`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SeamsHeld {
    /// A rail's crossing out of its face does not settle there.
    Unsettled,
    /// A rail leaves only past the round's planar end face, and the chain cut there does not
    /// plan.
    NotRunOut,
    /// The round is off a face there too: wider than the face all across.
    Off {
        /// The face.
        face: FaceId,
    },
    /// The round meets or leaves a face there.
    Meets {
        /// The face it runs onto.
        face: FaceId,
        /// Where, if it is at a point.
        at: Option<Point3>,
    },
}

impl SeamsHeld {
    /// What `overflow` of the plan across seams holds back.
    pub(crate) const fn by(overflow: &Overflow) -> Self {
        match *overflow {
            // a circle's own two are read when a plan is inserted, never in one
            Overflow::Unsettled { .. }
            | Overflow::UsesUp { .. }
            | Overflow::Touches { .. }
            | Overflow::Cusp { .. } => Self::Unsettled,
            Overflow::Leaves { leave, .. } => Self::Meets {
                face: leave.onto(),
                at: Some(leave.point()),
            },
            Overflow::Crosses { face, at, .. } => Self::Meets { face, at: Some(at) },
            Overflow::Off { face, .. } => Self::Off { face },
            Overflow::End { face, .. } => Self::Meets { face, at: None },
        }
    }
}

/// Why an overflow is not built yet (every one is row `BL16`'s, named for the step that
/// takes it).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum RollWhy {
    /// A rail leaves its face partway along the edge ([`Overflow::Leaves`]): the face across
    /// must be cut where the rail leaves it.
    Partway,
    /// The chain is more than one edge.
    Chain,
    /// The chain rolled off a face on its own faces, and its trace across their smooth seams,
    /// which finds where the round runs on, is not one the insert builds on (row `PF6638`).
    AcrossSeams {
        /// What holds that trace back.
        held: SeamsHeld,
    },
    /// The chain's bend is not one the crease trim takes: a mix of convex and concave chains,
    /// or a concave chain cut other than at end planes and mitres (the crease trim adds a
    /// concave round's region, row `BL36d`).
    Concave,
    /// The ball leaves its face and rolls on that face's far edge ([`crate::on_edge`]), and the
    /// round there is not built.
    FarEdge {
        /// The far edge the ball rolls on.
        edge: EdgeId,
    },
    /// The blend is wider than the end face its edge ends on (a bevel), and its cap at that
    /// face's foot is not built with the request's other corners (row `PF8578`): the crease
    /// trim makes that cap for convex chains alone, and the blend on the part filled to the foot
    /// (row `PF8811`) did not build. Cut on the face's plane carried on, the blend would take
    /// too much.
    NarrowEnd {
        /// The end face.
        face: FaceId,
    },
    /// A face the roll changes is not a plane.
    NotPlane {
        /// The face.
        face: FaceId,
    },
    /// The face beyond a straight edge the ball rolls past is a cone holding the edge as one
    /// of its rulings (the pin's `continued_surface` continuing the cone as itself, row
    /// `PT17`). The round there (or the chamfer, row `PF1290`: its chord joins the feet of the
    /// same ball at the chamfer's offsets) is a pipe about a hyperbola (the offset plane
    /// meeting the offset cone), so its section changes along the edge and the crease region
    /// is no extrusion: [`crate::cone_wall`] builds it where it can. `cause` is why the run on
    /// the cone continued past
    /// its face does not hold, decided in closed form before any march ([`WallCause`]);
    /// `None` where the centres do not fold within the run and only the region is missing.
    ConeWall {
        /// The cone's face.
        face: FaceId,
        /// Why the round's run on the continued cone does not hold, if it does not.
        cause: Option<WallCause>,
    },
    /// A support of a round along a straight edge is a wall no closed form takes: a NURBS or
    /// procedural face holding the edge (an extruded profile's wall, a loft's), or a cone
    /// holding it as a ruling whose other support is not a plane (PF1302, the pin's cliff side
    /// patch on a side face of any surface, `create_cliff_roll_over_side_fg`). The round's
    /// region is built from its sheet traced on the supports continued past their faces
    /// ([`crate::cone_wall`]); this stands where that is not built.
    TracedWall {
        /// The wall's face.
        face: FaceId,
    },
    /// A rail is off its face from the start, and whether its band there runs over a wall's foot,
    /// a concave edge of that face along a curve or on a face no plane, is not decided (row
    /// `PF6951`): built on, the blend could cut the wall from below.
    WallFoot {
        /// The wall's foot.
        edge: EdgeId,
    },
    /// The blend is wider than the face between its edge and `edge`, where the round at a wall's
    /// foot begins, and it turns into another asked edge (row `PF12542`): rolled on over the foot
    /// it is not built together with the corner. A blend no wider than that face builds.
    PastFoot {
        /// The edge where the round at the wall's foot begins.
        edge: EdgeId,
    },
    /// The rounds of a closed ring of edges about `face`, a net, leave it across its rim (row
    /// `PF7501`): the crease trim of their sheet, its corners made on the net traced past the
    /// rim (`crease_sheet`'s ring), is not built.
    NetRing {
        /// The face the edges ring.
        face: FaceId,
    },
    /// The rails of a closed chain leave `face`, a face of every link (a hole's wall under
    /// a rim chamfered past the wall's foot), partway round the chain at `at` onto `onto`,
    /// or off it from the start (`None` for both, [`Overflow::Off`]) (row `PF5366`): the
    /// crease trim of the sheet traced past `face` ([`crate::crease_sheet::sheet_trim`]) does
    /// not take it.
    RunsOff {
        /// The face the rails leave.
        face: FaceId,
        /// Where a rail leaves it, where it leaves partway.
        at: Option<Point3>,
        /// The face it leaves onto, where it leaves partway.
        onto: Option<FaceId>,
    },
    /// The chain ends on `face` where its foot changes support, so `face` cuts the section the
    /// change is at between its two feet (#2724): the sheet of the pieces on either side, run on
    /// past `face` ([`crate::crease_sheet::cut_seam`]), is not one its trim takes.
    PartedEnd {
        /// The end face.
        face: FaceId,
    },
    /// The ball along `edge` rolls on over a crease that falls away from the face it is off, onto
    /// the face beyond, and the round that ends there was not built (row `PF13998`): cut off at that
    /// face it would end in a sharp edge.
    CreaseAhead {
        /// The edge asked for.
        edge: EdgeId,
    },
    /// An edge the roll trims or checks against is not a line.
    NotLine {
        /// The edge.
        edge: EdgeId,
    },
    /// The face the rail leaves is not a strip of four edges whose far edge runs along the
    /// rounded one (for a closed rim: not a coaxial cylinder band of the rim, a far rim and
    /// at most a seam line).
    NotStrip {
        /// The face.
        face: FaceId,
    },
    /// A vertex the roll re-ends has more than three edges, or the chain's end there is not
    /// on an end face.
    Crowded {
        /// The vertex.
        vertex: VertexId,
    },
    /// The ball's arc between its feet does not cross the face across the strip once.
    NoCrossing,
    /// The blend's contact on a wall comes level with the flat face `face` the wall ends at,
    /// neither shown past it nor short of it by the part's tolerance: whether the blend runs
    /// past the face is not decided (row `PF7084`).
    Level {
        /// The flat face.
        face: FaceId,
    },
    /// The new boundary on `face` would cross another of its edges, or a new end falls off
    /// the edge it trims (as where both rails leave their faces).
    Blocked {
        /// The face.
        face: FaceId,
    },
    /// The blend would run on past an end of its edge on several faces, and `face` is not proved to
    /// stand clear of its section there: a wall that leans back over it farther on (row `PF13001`).
    Leans {
        /// The face.
        face: FaceId,
    },
    /// Another chain's edge bounds a face the roll changes: their order is not settled.
    Interacts {
        /// The other chain.
        chain: usize,
    },
    /// The round is not the analytic cylinder the roll is built on.
    NotExact,
    /// A crease's end on rail 0 lies past the support's face, where the support's
    /// continuation and the face across nearly coincide (row `PF2397`), and the rail's own
    /// crossing of the support's boundary is not on the shared edge within its records: the
    /// corner's vertex is not placed.
    CornerApart,
    /// The ask is not a circular round of a radius (chords, chamfers and chord widths
    /// overflow in a later step).
    Section,
    /// The corner at the vertex is neither a turn of two rounds nor an end face the crease
    /// trim cuts its round at (row `BL36c`).
    Corner {
        /// The vertex.
        vertex: VertexId,
    },
    /// The two rounds turning at the vertex are not mirror images in their mitre plane, so
    /// no plane closes them (row `BL36c`).
    NotMirror {
        /// The vertex.
        vertex: VertexId,
    },
    /// A rail of a round ending at an end face crosses that face's plane off the face's
    /// edges at the vertex: the rail ends elsewhere, so the face is not its cap (row `BL36c`).
    Cap {
        /// The vertex.
        vertex: VertexId,
    },
    /// Whether a rail of a round ends on the end face at the vertex is not read: the nearest point
    /// of an edge there is not found, no other edge holds the rail's end, and nothing else shows where
    /// the rail goes. An edge not read is by itself no ground to run the round on.
    EndUnread {
        /// The vertex.
        vertex: VertexId,
    },
    /// The edge is too short for its round's two end planes: they cross within its section
    /// (row `BL36c`).
    Short {
        /// The edge.
        edge: EdgeId,
    },
    /// The face a round is off runs on smoothly across `edge` into the next face: the ball
    /// rolls over onto it there (the pin's tangent rollover, a different definition from the
    /// crease trim's cliff), row `BL36d`.
    Rollover {
        /// The smooth edge.
        edge: EdgeId,
    },
    /// The ball, off its face past a smooth edge, would roll over onto `face` beyond, whose
    /// offset by the ball is not proved unfolded (a convex ball larger than the round beyond,
    /// inside which it would roll): no ball of the asked size rolls on there (row `PF80`,
    /// the pin's `carried`). A refusal of the asked size, not a step to come.
    Folds {
        /// The face beyond.
        face: FaceId,
    },
    /// The ball, off its face past a smooth edge, is larger than any that touches both `face`
    /// beyond and the flat face its other side stays on. `most` is an upper bound for this pair, in
    /// mm: half the depth between the two where they are level with each other. That a ball of that
    /// size touches both, or builds, is not shown. A refusal of the asked size, not a step to come.
    Outgrown {
        /// The face beyond.
        face: FaceId,
        /// The upper bound of the radius, in mm.
        most: f64,
    },
    /// Taking the blend's region away leaves more separate solids than the body had: what
    /// stood only on the part cut off (a boss on the corner of an end face) would be left
    /// loose (row `PF819`). A refusal of the asked size, not a step to come.
    Loose {
        /// The edge.
        edge: EdgeId,
    },
    /// Taking the blend's region away leaves the body in pieces across a strip of it thinner
    /// than the part resolves: the edge `strip` runs along the round within the coincidence
    /// distance, on the side it keeps (row `PF1290`, the pin's `StripBelowResolution`,
    /// #2404). `fits` is the size that keeps the strip (the pin's fit: the least constant size
    /// less its margin), `None` where every ask is a law. A refusal of the asked size.
    StripBelowResolution {
        /// The edge.
        edge: EdgeId,
        /// The body's edge along the round.
        strip: EdgeId,
        /// The size that keeps the strip, in mm.
        fits: Option<f64>,
    },
    /// Taking the blend's region away leaves nothing of the body: the chamfer or round
    /// takes the whole part (the pin's `OverflowKeepsNothing`). A refusal of the asked size,
    /// named by the faces' fit where one reads.
    KeepsNothing {
        /// The edge.
        edge: EdgeId,
    },
    /// The ball of a concave round rolling on the far edge of the face it is off (row
    /// `LP1-NG2`) has its foot on the kept `face`'s surface but off the face itself, past its
    /// boundary (the pin's `rolled_rails_on_their_faces`): no ball of the asked size touches
    /// both there. A refusal of the asked size, not a step to come.
    OffFace {
        /// The kept face.
        face: FaceId,
    },
    /// The blend uses up the straight edge at its arc's end and would run on along the same
    /// circle into `edge`, an arc that is not asked (row `PF6404`, the pin's
    /// `ContinuesInto`): asking for that arc too builds it. A refusal of the asked edges, not
    /// a step to come.
    RunsInto {
        /// The arc not asked.
        edge: EdgeId,
    },
    /// Whether the blend along an arc of a circle uses up `edge`, the straight edge at the
    /// arc's end, is not decided: what is left of it is within the error the body's own
    /// surfaces leave of the resolution (row `PF6404`). Only at a size within that error of
    /// the one that leaves a zone of the edge.
    ReachUndecided {
        /// The straight edge.
        edge: EdgeId,
    },
    /// Whether a face of the round of a circle is made along its arc `edge` is not decided: the
    /// face goes one zone into the arc's turn, or up to its middle, to within the rounding of
    /// the coordinates (row `PF6404`).
    BesideUndecided {
        /// The arc.
        edge: EdgeId,
    },
    /// The round's ball is larger than the circle its centre runs along, so its tube crosses its
    /// own axis (a spindle torus), whose turned region is not built (row `PF6404`).
    PastAxis {
        /// The arc.
        edge: EdgeId,
    },
    /// The rounds of two circles that touch at `vertex` meet in a sharp line there, and the
    /// Boolean does not cross them (row `PF6453`; the line is owed, row `PF6404`), or a corner
    /// other than that line is asked for there. Never the ball rolled over the touch in its place
    /// (decision D97).
    TouchUncut {
        /// Where the circles touch.
        vertex: VertexId,
    },
    /// The blends of two circles of one ball only just cross, and the sharp line they meet in is
    /// not told from a touch: the lens between two rounds is no deeper than two zones (row
    /// `PF7547`) and they are not cut in closed form, or the rims pass each other by an edge's
    /// width (row `PF8508`). A smaller size keeps them apart.
    LensUnresolved {
        /// An arc of the one circle.
        edge: EdgeId,
        /// An arc of the other.
        other: EdgeId,
    },
}

impl RollWhy {
    /// The same reason with the asked edge it names as `to` gives it: the edge of a body made for
    /// the blend as the picked edge it is a piece of.
    #[must_use]
    pub(crate) fn on(mut self, to: &dyn Fn(EdgeId) -> EdgeId) -> Self {
        if let Self::FarEdge { edge, .. }
        | Self::WallFoot { edge, .. }
        | Self::PastFoot { edge }
        | Self::NotLine { edge, .. }
        | Self::CreaseAhead { edge, .. }
        | Self::Short { edge, .. }
        | Self::Rollover { edge, .. }
        | Self::Loose { edge, .. }
        | Self::StripBelowResolution { edge, .. }
        | Self::KeepsNothing { edge, .. }
        | Self::RunsInto { edge, .. }
        | Self::ReachUndecided { edge, .. }
        | Self::BesideUndecided { edge, .. }
        | Self::PastAxis { edge, .. }
        | Self::LensUnresolved { edge, .. } = &mut self
        {
            *edge = to(*edge);
        }
        if let Self::StripBelowResolution { strip: other, .. }
        | Self::LensUnresolved { other, .. } = &mut self
        {
            *other = to(*other);
        }
        self
    }
}

impl RollWhy {
    /// Whether the overflow is refused as asked (no round of that size exists there), not
    /// left to a later step.
    #[must_use]
    pub const fn refuses(self) -> bool {
        matches!(
            self,
            Self::Folds { .. }
                | Self::Outgrown { .. }
                | Self::Loose { .. }
                | Self::StripBelowResolution { .. }
                | Self::KeepsNothing { .. }
                | Self::OffFace { .. }
                | Self::RunsInto { .. }
        )
    }
}

impl fmt::Display for RollWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Partway => write!(f, "a rail leaves its face partway along the edge"),
            Self::Chain => write!(f, "the chain is more than one edge"),
            Self::AcrossSeams { held } => match held {
                SeamsHeld::Unsettled => write!(
                    f,
                    "the round runs on across a smooth seam, and where a rail leaves its face \
                     there is not settled"
                ),
                SeamsHeld::NotRunOut => write!(
                    f,
                    "the round runs on across a smooth seam and past its end face, and cut there \
                     it is not planned"
                ),
                SeamsHeld::Off { .. } => write!(
                    f,
                    "the round is wider than its face, and where it runs on across a smooth seam \
                     it is still off a face"
                ),
                SeamsHeld::Meets { at: Some(at), .. } => write!(
                    f,
                    "the round runs on across a smooth seam, and it meets a face at ({:.3}, \
                     {:.3}, {:.3}) where no trim is built",
                    at.x, at.y, at.z
                ),
                SeamsHeld::Meets { at: None, .. } => write!(
                    f,
                    "the round runs on across a smooth seam onto a face where no trim is built"
                ),
            },
            Self::Concave => write!(f, "the chain is concave"),
            Self::FarEdge { .. } => {
                write!(
                    f,
                    "the ball rolls on the face's far edge, and that is not built"
                )
            }
            Self::NotPlane { .. } => write!(f, "the face is not a plane"),
            Self::ConeWall {
                cause: Some(cause), ..
            } => {
                write!(
                    f,
                    "the round on the cone wall along the edge does not run: {cause}"
                )
            }
            Self::ConeWall { cause: None, .. } => {
                write!(f, "the round on the cone wall along the edge is not built")
            }
            Self::TracedWall { .. } => {
                write!(f, "the round on the wall along the edge is not built")
            }
            Self::NetRing { .. } => {
                write!(
                    f,
                    "the rounds round the face leave it across its rim, and the trim there is not built"
                )
            }
            Self::RunsOff { at: Some(at), .. } => write!(
                f,
                "a rail runs off the face of every edge of the chain at ({:.3}, {:.3}, {:.3}) \
                 onto the face beyond, and the trim there is not built",
                at.x, at.y, at.z
            ),
            Self::RunsOff { at: None, .. } => write!(
                f,
                "a rail runs off the face of every edge of the chain, and the trim there is not \
                 built"
            ),
            Self::PartedEnd { .. } => write!(
                f,
                "the end face cuts the blend where its contact line passes from one face to the \
                 next, and the trim there is not built"
            ),
            Self::NotLine { .. } => write!(f, "the edge is not a line"),
            Self::CreaseAhead { .. } => write!(
                f,
                "the round reaches past a crease of the face beside its edge, and a round that \
                 runs out on the face beyond that crease could not be built here"
            ),
            Self::NotStrip { .. } => write!(f, "the face is not a strip along the edge"),
            Self::Crowded { .. } => {
                write!(f, "the vertex is not a corner of three edges")
            }
            Self::NoCrossing => write!(f, "the ball does not cross the face across once"),
            Self::Blocked { .. } => write!(f, "the new boundary on the face is blocked"),
            Self::Leans { .. } => {
                write!(
                    f,
                    "a face at the end may lean back over the blend run on past it"
                )
            }
            Self::Interacts { chain } => write!(f, "chain {chain} changes the same faces"),
            Self::NotExact => write!(f, "the round is not its cylinder"),
            Self::CornerApart => {
                write!(
                    f,
                    "a crease's end and the rail's crossing of its face are apart"
                )
            }
            Self::Section => write!(f, "the ask is not a circular round of a radius"),
            Self::Corner { .. } => {
                write!(
                    f,
                    "the corner at the vertex is no turn of two rounds or end face"
                )
            }
            Self::NotMirror { .. } => {
                write!(
                    f,
                    "the rounds at the vertex are not mirror images in their mitre"
                )
            }
            Self::Cap { .. } => {
                write!(f, "a rail does not end on the end face at the vertex")
            }
            Self::EndUnread { .. } => write!(
                f,
                "whether a rail ends on the end face at the vertex could not be read off its edges"
            ),
            Self::WallFoot { .. } => write!(
                f,
                "whether the blend runs in under the wall standing at the edge is not decided"
            ),
            Self::PastFoot { .. } => write!(
                f,
                "the blend is wider than the face between its edge and the rounded foot of the wall \
                 beside it, and rolled on over that foot it is not built together with a corner of \
                 the request"
            ),
            Self::NarrowEnd { .. } => write!(
                f,
                "the blend is wider than the face its edge ends on, and its stop at that face's \
                 foot is not built together with a corner of the request"
            ),
            Self::Short { .. } => write!(f, "the edge is too short for its end planes"),
            Self::Folds { .. } => write!(
                f,
                "the face beyond the smooth edge does not carry the ball: its offset folds"
            ),
            Self::Outgrown { most, .. } => write!(
                f,
                "the round is too large for the part: a ball that touches both of its faces there \
                 has a radius no larger than {most:.6} mm (approximate, to six decimals), a bound \
                 for this pair of faces and not a size that is known to build"
            ),
            Self::Rollover { .. } => {
                write!(
                    f,
                    "the face the round is off runs on smoothly across the edge"
                )
            }
            Self::Level { .. } => write!(
                f,
                "the blend comes level with a flat face its walls end at, and whether it runs past \
                 the face is not decided"
            ),
            Self::Loose { .. } => {
                write!(f, "the part cut off leaves a piece of the body loose")
            }
            Self::StripBelowResolution { fits: Some(_), .. } => write!(
                f,
                "the blend would leave a strip of the body along an edge thinner than the part \
                 resolves: a smaller blend keeps it"
            ),
            Self::StripBelowResolution { fits: None, .. } => write!(
                f,
                "the blend would leave a strip of the body along an edge thinner than the part \
                 resolves; no size shown to build is named"
            ),
            Self::KeepsNothing { .. } => write!(f, "the blend keeps nothing of the body"),
            Self::RunsInto { .. } => write!(
                f,
                "the blend runs on past the end of its arc into the next arc of the circle, \
                 which is not blended"
            ),
            Self::PastAxis { .. } => write!(
                f,
                "the round's radius is larger than the circle its ball's centre runs along, so \
                 the round crosses its own axis"
            ),
            Self::TouchUncut { .. } => write!(
                f,
                "the rounds of two circles that touch at a point are to meet in a sharp line \
                 there, and their crossing is not made at this size or with the corner asked for"
            ),
            Self::LensUnresolved { .. } => write!(
                f,
                "the blends of two circles only just cross, by less than the part resolves, so \
                 the sharp line they meet in is not made; a smaller size keeps them apart"
            ),
            Self::ReachUndecided { .. } => write!(
                f,
                "whether the blend uses up the straight edge at its arc's end is not decided: \
                 what is left of the edge is too near the resolution"
            ),
            Self::BesideUndecided { .. } => write!(
                f,
                "whether a face of the blend is made along this arc is not decided: \
                 how far it reaches into the arc's turn is within rounding of the limit"
            ),
            Self::OffFace { .. } => {
                write!(
                    f,
                    "the ball rolling on the far edge touches the kept face off its boundary"
                )
            }
        }
    }
}

/// One overflow built across: the round of chain [`Roll::chain`]'s one edge, continued past
/// the face [`Roll::off`] it rolled off and trimmed on the face [`Roll::onto`] across it.
/// A closed-form roll carries its round ([`Roll::face`]); a side the plan rolled over and
/// traced on the face beyond (row `PF80`, [`crate::tangent_roll`]) carries only the strip's
/// changes, its round being the chain's traced face.
#[derive(Debug, Clone, PartialEq)]
pub struct Roll {
    chain: usize,
    edge: EdgeId,
    off: FaceId,
    onto: FaceId,
    far: EdgeId,
    far_reversed: bool,
    /// The strip's side edges (a band's seam, if it has one).
    sides: Vec<EdgeId>,
    /// The far edge's vertices.
    far_ends: Vec<VertexId>,
    /// The face across's edges re-ended at the far vertices (none for a band).
    trims: Vec<EdgeId>,
    /// The end faces, each with the side edge it lets go (none for a band, nor at a join
    /// onto the next strip rolled off).
    ends: Vec<(FaceId, EdgeId)>,
    /// The rounded edge's end vertices, where the trims' new ends are made.
    at: [VertexId; 2],
    /// Per end, whether the rail rolled onto the face across ends inside it, its end face's
    /// edge `N` there turning back at the far vertex (the pin's `rolled_rail_turns_back`,
    /// [`crate::turned_back::rolled_turns_back`]): that far vertex stays and `N` is not
    /// re-ended; the insert's cap edge from the rail's end runs along `N`'s curve continued
    /// back to it.
    turned: [bool; 2],
    /// Per end, where the face rolled off runs on past the end face (row `PF1871`, [`Open`]):
    /// that end has no side edge, far vertex or trim; the far edge is cut where it crosses
    /// the end face and only its piece between the ends is consumed.
    open: [Option<Open>; 2],
    /// Per end, where the face rolled off ends on two end faces (row `PF10874`, [`Split`]).
    split: [Option<Split>; 2],
    /// The arcs of a closed rim in more than one ([`RimArc`]), from the rim's vertex `at` round
    /// the ring; empty for every other roll.
    arcs: Vec<RimArc>,
    /// The closed form's round and face; `None` for a traced roll.
    closed: Option<(Blend, BlendFace)>,
}

/// One arc of a closed rim that is rounded in more than one (row `PF11236`): the far rim is one
/// edge, so it is cut into as many pieces, one for each arc's rail to take the place of.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct RimArc {
    edge: EdgeId,
    /// Its piece of the far rim, counted along it.
    piece: usize,
    /// Whether the far rim runs against it.
    far_reversed: bool,
}

/// An end of a rolled-off face that is no strip there (row `PF1871`, the pin's
/// `rolled_cap_split`, `fillet_corner/topology/nx1_end.rs`, #25320): the face rolled off runs
/// on past the end face, so the end face's edge `side` on it, at the rounded edge's vertex,
/// leads away from the far edge, and the far edge (straight) crosses the end face's plane
/// inside its run. The roll consumes the face only between the rounded edge, the far edge
/// and the end face: the far edge is cut at the crossing `point` (its parameter `t`), `side`
/// is re-ended there and stays, the face rolled off stays, and the end face takes a new
/// edge from the crossing to the rail's end on the face rolled onto (the pin's
/// `split_rolled_cap`: the cap edge in two pieces, one on each support).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Open {
    side: EdgeId,
    end_face: FaceId,
    t: f64,
    point: Point3,
}

/// An end of a rolled-off face on two end faces in turn (row `PF10874`: the round left of a
/// block's upright edge, under a cut whose own round's tangent line crosses its top). The side
/// edge at the rounded edge's vertex runs on the first end face to `inner`, `side` on the second,
/// `face`, from there to the far edge's vertex, and `between` parts the two end faces from `inner`
/// on. The rail on the face rolled onto leaves onto `face`, so all of the face rolled off lies in
/// the round: both side edges and `inner` go, and `between` is re-ended where the round's cuts by
/// the two end faces meet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Split {
    inner: VertexId,
    side: EdgeId,
    face: FaceId,
    between: EdgeId,
}

/// The vertex an [`Open`] end's cut made on the far edge (row `PF1871`), for the insert:
/// `side` re-ends at it (it is a new vertex made at the rounded edge's vertex `key` on the
/// face rolled off), and a new edge runs from it to the rail's end on `onto` along `onto`
/// and the end face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct OpenCut {
    pub(crate) key: VertexId,
    pub(crate) vertex: VertexId,
    pub(crate) point: Point3,
    pub(crate) off: FaceId,
    pub(crate) onto: FaceId,
    pub(crate) end_face: FaceId,
    pub(crate) far: EdgeId,
}

/// What [`OverflowPlan::clear`] cut (row `PF1871`): each open end's cut, and each far edge
/// cut with the piece of it the roll consumes.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Cleared {
    pub(crate) cuts: Vec<OpenCut>,
    pub(crate) pieces: Vec<(EdgeId, EdgeId)>,
    /// The piece of the far rim each arc of a closed rim in several takes the place of
    /// ([`RimArc`]), by the face its side rolled onto and the arc: a rim may roll on both sides.
    arcs: BTreeMap<(FaceId, EdgeId), EdgeId>,
    /// The vertices that cut those far rims.
    cuts_between: Vec<VertexId>,
}

impl Cleared {
    /// The piece of far edge `far` a roll consumes: `far` itself unless it was cut.
    fn consumed(&self, far: EdgeId) -> EdgeId {
        self.pieces.iter().find(|p| p.0 == far).map_or(far, |p| p.1)
    }
}

impl Roll {
    /// Whether [`OverflowPlan::clear`] removes the face rolled off: it keeps it where an end
    /// is open (row `PF1871`).
    fn removes_off(&self) -> bool {
        self.open.iter().all(Option::is_none)
    }

    /// The chain's index in [`Plan::chains`].
    #[must_use]
    pub const fn chain(&self) -> usize {
        self.chain
    }

    /// The rounded edge.
    #[must_use]
    pub const fn edge(&self) -> EdgeId {
        self.edge
    }

    /// The face the rail leaves, consumed by the round.
    #[must_use]
    pub const fn off(&self) -> FaceId {
        self.off
    }

    /// The face across it, trimmed back (or run on) to the round's crossing.
    #[must_use]
    pub const fn onto(&self) -> FaceId {
        self.onto
    }

    /// The round's definition: between the kept face and the one it rolled off, continued;
    /// `None` for a traced roll.
    #[must_use]
    pub fn blend(&self) -> Option<&Blend> {
        self.closed.as_ref().map(|c| &c.0)
    }

    /// The face: rail 0 on the kept face, rail 1 the crossing on [`Roll::onto`], cut by the
    /// end faces; `None` for a traced roll, whose face is the chain's.
    #[must_use]
    pub fn face(&self) -> Option<&BlendFace> {
        self.closed.as_ref().map(|c| &c.1)
    }
}

/// The overflows of a plan, each built across in plan order ([`plan_overflow`]).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct OverflowPlan {
    rolls: Vec<Roll>,
    slivers: Vec<Sliver>,
    /// The roll of each rounded edge's side, by the face rolled onto and the edge.
    sides: BTreeMap<(FaceId, EdgeId), RollSide>,
}

/// One side of a rounded edge that rolls over: its roll in [`OverflowPlan::rolls`], whether the edge
/// the rail takes the place of runs against it, and whether that is a piece of a far rim cut for
/// the arcs of a rim in several ([`RimArc`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct RollSide {
    roll: usize,
    far_reversed: bool,
    piece: bool,
}

/// A side rolled over whole off a face that is no strip (row `PF1495`, the pin's #15767
/// case 2): the face's far edge `far`, smooth into the face rolled onto, runs from the
/// rounded edge's end `w` (no side edge there), and at the edge's other end `v` the chain's
/// next link rolls on over `far` onto the same face ([`crate::plan`]'s `joins_rolled_link`).
/// Only the sliver the edge, `far` from `w` to that crossing and the next link's rail bound
/// is consumed: the face rolled off stays, losing the edge; `far` is re-ended at the
/// crossing (the vertex made at `v`), `w` goes, and the edge's rail on the face rolled onto
/// is spliced between the next link's piece and the rail at `w`.
///
/// Two-ended (row `PF2361`, [`SliverEnds::Both`]): `far` runs from neither of the edge's
/// ends, and at both of them the chain's next link rolls on over `far` onto the same face.
/// The consumed region is bounded by the edge, the two next links' rails down to their
/// crossings on `far`, and `far` between the crossings: `far` is notched there (its middle
/// leaves both its faces), the rails rolled on are spliced into the face rolled onto between
/// the notch's ends, and the face rolled off, which the region now crosses from `far` to the
/// rounded edge, falls into its two sides ([`crate::insert`]'s `notched_slivers`).
///
/// Ended on an end face ([`SliverEnds::Strip`]): one end is a strip's, where the side edge and
/// its far vertex go and the end face's edge on the face rolled onto is re-ended at the rail,
/// and at the other the next link rolls on over `far`, which is re-ended at the crossing.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Sliver {
    edge: EdgeId,
    off: FaceId,
    onto: FaceId,
    far: EdgeId,
    ends: SliverEnds,
}

/// Where a [`Sliver`]'s far edge meets the rounded edge's ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SliverEnds {
    /// The far edge runs from the rounded edge's end `w`; at its other end `v` the next
    /// link rolls on over it.
    One { v: VertexId, w: VertexId },
    /// Row `PF2361`: the far edge runs from neither end; at both the next link rolls on over
    /// it.
    Both,
    /// The rounded edge ends on an end face as a strip's does, the far edge running from the
    /// side edge's far vertex; at its other end `v` the next link rolls on over it.
    Strip { v: VertexId, end: StripEnd },
}

/// A strip's end on an end face ([`At::strip_end`]): the rounded edge's vertex `v`, the side
/// edge `s` and its far vertex `w`, the end face `g`, its edge `t` on the kept face and its
/// edge `u` on the face across, and whether the rail turns back at `w` ([`Roll::turned`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct StripEnd {
    v: VertexId,
    s: EdgeId,
    w: VertexId,
    g: FaceId,
    t: EdgeId,
    u: EdgeId,
    turned: bool,
}

/// A two-ended sliver's edges and faces (row `PF2361`, [`SliverEnds::Both`]), for the
/// insert: the far edge is notched at the rails' crossings, the rails on `onto` are spliced
/// in its middle's place, and `off` falls into its two sides.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Notched {
    pub(crate) edge: EdgeId,
    pub(crate) off: FaceId,
    pub(crate) onto: FaceId,
    pub(crate) far: EdgeId,
}

impl Sliver {
    /// The strip's end on an end face, where the sliver has one.
    const fn strip_end(&self) -> Option<StripEnd> {
        match self.ends {
            SliverEnds::Strip { end, .. } => Some(end),
            SliverEnds::One { .. } | SliverEnds::Both => None,
        }
    }
}

impl OverflowPlan {
    /// The rolls, in plan order.
    #[must_use]
    pub fn rolls(&self) -> &[Roll] {
        &self.rolls
    }

    /// Chain `chain`'s roll in closed form, where it overflows.
    #[must_use]
    pub fn roll(&self, chain: usize) -> Option<&Roll> {
        self.rolls
            .iter()
            .find(|r| r.chain == chain && r.closed.is_some())
    }

    /// The plan of `rolls` and `slivers`, each roll's sides told by the face rolled onto and the
    /// edge. Two rolls of one edge onto one face are the first's, but not where either is a ring's
    /// arc: which far rim's piece such a rail replaces is not told, so it is refused.
    fn new(
        rolls: Vec<Roll>,
        slivers: Vec<Sliver>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut sides = BTreeMap::new();
        for (k, r) in rolls.iter().enumerate() {
            let own = [(r.edge, r.far_reversed)];
            let arcs = r.arcs.iter().map(|a| (a.edge, a.far_reversed));
            let whole = r.arcs.is_empty().then_some(own).into_iter().flatten();
            for (edge, far_reversed) in whole.chain(arcs) {
                budget.charge(1)?;
                stop.check()?;
                let side = RollSide {
                    roll: k,
                    far_reversed,
                    piece: !r.arcs.is_empty(),
                };
                let first: &mut RollSide = sides.entry((r.onto, edge)).or_insert(side);
                if first.roll != k && (first.piece || side.piece) {
                    return Err(InsertError::Unrolled {
                        overflow: Box::new(Overflow::Off {
                            chain: r.chain,
                            edge,
                            face: r.off,
                        }),
                        why: RollWhy::NotStrip { face: r.off },
                    });
                }
            }
        }
        Ok(Self {
            rolls,
            slivers,
            sides,
        })
    }

    /// The edge on `face` a rail of `edge` takes the place of, and whether it runs against
    /// the rail: the far edge on a roll's face across, else `edge` itself.
    /// A far edge cut at an open end (row `PF1871`), or for a rim's arcs (row `PF11236`), is
    /// replaced by its piece `cleared` names.
    ///
    /// # Errors
    ///
    /// [`InsertError::Loop`] where `cleared` holds no piece for an arc's side.
    pub(crate) fn replaced(
        &self,
        face: FaceId,
        edge: EdgeId,
        cleared: &Cleared,
    ) -> Result<(EdgeId, bool), InsertError> {
        let Some(side) = self.sides.get(&(face, edge)) else {
            return Ok((edge, false));
        };
        let missing = InsertError::Loop { face };
        let old = if side.piece {
            *cleared.arcs.get(&(face, edge)).ok_or(missing)?
        } else {
            cleared.consumed(self.rolls.get(side.roll).ok_or(missing)?.far)
        };
        Ok((old, side.far_reversed))
    }

    /// Whether `edge`'s rail on `face` is a sliver's (row `PF1495`): spliced into the face's
    /// loop once the far edge is re-ended, not put in place of an edge of it.
    pub(crate) fn sliver_rail(&self, face: FaceId, edge: EdgeId) -> bool {
        self.slivers
            .iter()
            .any(|s| s.edge == edge && s.onto == face)
    }

    /// Whether `face` is a sliver's face rolled off (row `PF2489`).
    pub(crate) fn sliver_off(&self, face: FaceId) -> bool {
        self.slivers.iter().any(|s| s.off == face)
    }

    /// Whether `face` is a sliver's face rolled onto (row `PF1495`).
    pub(crate) fn sliver_onto(&self, face: FaceId) -> bool {
        self.slivers.iter().any(|s| s.onto == face)
    }

    /// The vertex the far edge `x` of a sliver is re-ended at in place of `w` (row
    /// `PF1495`): the rounded edge's other end, where the next link's piece crosses `x`.
    pub(crate) fn sliver_reend(&self, x: EdgeId, w: VertexId) -> Option<VertexId> {
        self.slivers.iter().find_map(|s| match s.ends {
            SliverEnds::One { v, w: at } if s.far == x && at == w => Some(v),
            _ => None,
        })
    }

    /// The two-ended slivers (row `PF2361`): each far edge notched at its two crossings.
    pub(crate) fn notched(&self) -> impl Iterator<Item = Notched> + '_ {
        self.slivers
            .iter()
            .filter(|s| s.ends == SliverEnds::Both)
            .map(|s| Notched {
                edge: s.edge,
                off: s.off,
                onto: s.onto,
                far: s.far,
            })
    }

    /// Whether [`OverflowPlan::clear`] removes `face` from the draft: the face a roll with no
    /// open end rolled off (row `PF1871`'s open ends keep theirs, as do slivers', row
    /// `PF1495`).
    pub(crate) fn removes_face(&self, face: FaceId) -> bool {
        self.rolls.iter().any(|r| r.off == face && r.removes_off())
    }

    /// The side edges the rolls consume on their end faces, not the edges that stay on an end after
    /// the trim (an open end's side stays): each as the rounded edge, its vertex at that end, the
    /// end face and the side edge. An end's own side edge starts at the vertex; only a second end
    /// face's does not (row `PF10874`, [`Split`]), and it belongs to its own end alone. Every roll
    /// is paid for.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(crate) fn consumed_sides(
        &self,
        body: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BTreeSet<(EdgeId, VertexId, FaceId, EdgeId)>, InsertError> {
        let mut out = BTreeSet::new();
        let starts = |s: EdgeId, v: VertexId| body.edge(s).is_some_and(|x| x.ends().contains(&v));
        for r in &self.rolls {
            stop.check()?;
            budget.charge(1)?;
            for (v, split) in r.at.into_iter().zip(r.split) {
                let own = r.ends.iter().filter(|(_, s)| starts(*s, v));
                out.extend(own.map(|&(g, s)| (r.edge, v, g, s)));
                out.extend(split.map(|x| (r.edge, v, x.face, x.side)));
            }
        }
        for s in &self.slivers {
            stop.check()?;
            budget.charge(1)?;
            out.extend(s.strip_end().map(|x| (s.edge, x.v, x.g, x.s)));
        }
        Ok(out)
    }

    /// Whether a roll removes `edge` with the face it rolled off.
    pub(crate) fn removes(&self, edge: EdgeId) -> bool {
        self.rolls
            .iter()
            .any(|r| r.sides.contains(&edge) || r.far == edge)
            || self
                .slivers
                .iter()
                .any(|s| s.strip_end().is_some_and(|x| x.s == edge))
    }

    /// Each re-end a roll adds: the face across's edge at a far vertex, that vertex, and the
    /// old vertex of the rounded edge its new end is made at. A sliver ended on an end face
    /// adds its far edge too, re-ended where the next link's piece crosses it.
    pub(crate) fn reends(&self) -> Vec<(EdgeId, VertexId, VertexId)> {
        let mut out = Vec::with_capacity(2 * (self.rolls.len() + self.slivers.len()));
        for s in &self.slivers {
            let SliverEnds::Strip { v, end } = s.ends else {
                continue;
            };
            out.push((s.far, end.w, v));
            if !end.turned {
                out.push((end.u, end.w, end.v));
            }
        }
        for r in &self.rolls {
            // the trims and far vertices are the full ends', in end order (an open end has
            // neither, row PF1871)
            let mut full = r.trims.iter().zip(r.far_ends.iter().copied());
            for ((v, turned), open) in r.at.into_iter().zip(r.turned).zip(r.open) {
                if open.is_some() {
                    continue;
                }
                let Some((u, w)) = full.next() else { break };
                // two strips joined at `v` share the edge between their faces across
                if !turned && !out.contains(&(*u, w, v)) {
                    out.push((*u, w, v));
                }
            }
            for (v, x) in r.at.into_iter().zip(r.split) {
                out.extend(x.map(|x| (x.between, x.inner, v)));
            }
        }
        out
    }

    /// Clears the draft for the rolls before their rails are written: each face rolled off
    /// goes, and each end face lets go of the strip's side edge. A roll with an open end (row
    /// `PF1871`) cuts its far edge where it crosses each open end's face and keeps the face
    /// rolled off, which lets go of the rounded edge, the side edges and the far edge's
    /// consumed piece; what it cut is returned.
    pub(crate) fn clear(
        &self,
        draft: &mut Draft,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Cleared, InsertError> {
        let mut cleared = Cleared::default();
        // a sliver's face rolled off stays, letting go of the rounded edge (row PF1495), and
        // at a strip's end of the side edge, as the end face there does
        for s in &self.slivers {
            let end = s.strip_end();
            let side = end.map(|x| x.s);
            for face in core::iter::once(s.off).chain(end.map(|x| x.g)) {
                draft
                    .edit_face(face, |rec| {
                        for l in &mut rec.loops {
                            l.uses.retain(|u| u.edge != s.edge && Some(u.edge) != side);
                        }
                    })
                    .ok_or(InsertError::Loop { face })?;
            }
        }
        for r in &self.rolls {
            if r.removes_off() {
                draft
                    .remove_face(r.off)
                    .ok_or(InsertError::Loop { face: r.off })?;
                cut_between(draft, r, &mut cleared, budget, stop)?;
            } else {
                let consumed = open_cut(draft, r, &mut cleared)?;
                let gone: Vec<EdgeId> = [r.edge, consumed]
                    .into_iter()
                    .chain(r.sides.iter().copied())
                    .collect();
                let joined = draft
                    .edit_face(r.off, |rec| {
                        let joined = join_loops(&mut rec.loops, r.edge, consumed);
                        for l in &mut rec.loops {
                            l.uses.retain(|u| !gone.contains(&u.edge));
                        }
                        joined
                    })
                    .ok_or(InsertError::Loop { face: r.off })?;
                if !joined {
                    return Err(InsertError::Loop { face: r.off });
                }
            }
            for &(g, s) in &r.ends {
                draft
                    .edit_face(g, |rec| {
                        for l in &mut rec.loops {
                            l.uses.retain(|u| u.edge != s);
                        }
                    })
                    .ok_or(InsertError::Loop { face: g })?;
            }
        }
        Ok(cleared)
    }

    /// Removes what the rolls leave unused: the strips' far and side edges and far vertices
    /// (a sliver's far edge stays).
    pub(crate) fn sweep(
        &self,
        draft: &mut Draft,
        cleared: &Cleared,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), InsertError> {
        // two strips joined share a side edge and a far vertex, removed once
        let mut edges = BTreeSet::new();
        let mut vertices = Vec::new();
        for r in &self.rolls {
            let far = cleared.consumed(r.far);
            for x in core::iter::once(far).chain(r.sides.iter().copied()) {
                if edges.insert(x) {
                    draft.remove_edge(x);
                }
            }
            let full = r
                .turned
                .into_iter()
                .zip(r.open)
                .filter(|(_, o)| o.is_none())
                .map(|(t, _)| t);
            for (w, turned) in r.far_ends.iter().copied().zip(full) {
                if !turned && !vertices.contains(&w) {
                    vertices.push(w);
                    draft.remove_vertex(w);
                }
            }
            for x in r.split.iter().flatten() {
                draft.remove_vertex(x.inner);
            }
        }
        for &piece in cleared.arcs.values() {
            budget.charge(1)?;
            stop.check()?;
            if edges.insert(piece) {
                draft.remove_edge(piece);
            }
        }
        for &v in &cleared.cuts_between {
            budget.charge(1)?;
            stop.check()?;
            draft.remove_vertex(v);
        }
        for end in self.slivers.iter().filter_map(Sliver::strip_end) {
            draft.remove_edge(end.s);
            if !end.turned {
                draft.remove_vertex(end.w);
            }
        }
        Ok(())
    }
}

/// Cuts the far rim of a closed rim in several arcs into a piece for each ([`RimArc`]). Where it is
/// cut says nothing: every piece goes, its arc's rail in its place. The cuts are made in one pass
/// over the loops of the face across ([`Draft::split_edge_at`]; the ring itself is gone), paid
/// for before it runs.
fn cut_between(
    draft: &mut Draft,
    r: &Roll,
    cleared: &mut Cleared,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let n = r.arcs.len();
    if n == 0 {
        return Ok(());
    }
    let [at, _] = r.at;
    let cut = || InsertError::Trim {
        edge: r.far,
        vertex: at,
    };
    let across = draft.face(r.onto).ok_or_else(cut)?.record();
    budget.charge((across.loops.len() + n) as u64)?;
    stop.check()?;
    let uses: usize = across.loops.iter().map(|l| l.uses.len()).sum();
    budget.charge(uses as u64)?;
    stop.check()?;
    let over = match draft.edge(r.far).and_then(scx_brep::Edge::shape) {
        Some(EdgeShape::Curve { interval, .. }) => *interval,
        _ => return Err(cut()),
    };
    let places: Vec<f64> = (1..n)
        .map(|k| over.min() + over.length() * k as f64 / n as f64)
        .collect();
    let cuts = draft.split_edge_at(r.far, &places).map_err(|_| cut())?;
    let pieces: Vec<EdgeId> = (core::iter::once(r.far))
        .chain(cuts.iter().map(|x| x.1))
        .collect();
    cleared.cuts_between.extend(cuts.iter().map(|x| x.0));
    for a in &r.arcs {
        budget.charge(1)?;
        stop.check()?;
        let piece = *pieces.get(a.piece).ok_or_else(cut)?;
        // each arc has one piece on each side
        if cleared.arcs.insert((r.onto, a.edge), piece).is_some() {
            return Err(cut());
        }
    }
    Ok(())
}

/// Where the rounded edge `e` and the far edge's consumed piece `far` lie on two loops of the
/// face rolled off (row `PF1871` with both ends open: a slot's rim inside the face, the seam
/// on its outer loop), the roll joins them: `e`'s loop, run from the use after `e` round to
/// the one before it, takes the place of `far`'s use, and its own loop goes. Both loops run
/// with the face on their left, so the run after `e` starts at the end of `e` whose side
/// edge re-ends at the cut `far`'s use reaches first. `true` where both lie on one loop or
/// the loops are joined; `false` where either use is missing.
fn join_loops(loops: &mut Vec<scx_brep::LoopRecord>, e: EdgeId, far: EdgeId) -> bool {
    let find = |loops: &[scx_brep::LoopRecord], x: EdgeId| {
        loops
            .iter()
            .enumerate()
            .find_map(|(li, l)| l.uses.iter().position(|u| u.edge == x).map(|k| (li, k)))
    };
    let (Some((le, ke)), Some((lf, _))) = (find(loops, e), find(loops, far)) else {
        return false;
    };
    if le == lf {
        return true;
    }
    let mut run = loops.remove(le).uses;
    run.rotate_left(ke + 1);
    let Some((lf, kf)) = find(loops, far) else {
        return false;
    };
    if let Some(l) = loops.get_mut(lf) {
        l.uses.splice(kf..=kf, run);
    }
    true
}

/// Cuts roll `r`'s far edge where it crosses each open end's face (row `PF1871`), each cut
/// recorded in `cleared` with the vertex made there; returns the piece the roll consumes,
/// the one between the ends (a full end's far vertex, an open end's cut), recorded too
/// where it is not the far edge itself. The higher cut is made first, so the far edge keeps
/// its start throughout ([`Draft::split_edge`]).
fn open_cut(draft: &mut Draft, r: &Roll, cleared: &mut Cleared) -> Result<EdgeId, InsertError> {
    let mut cuts: Vec<(usize, Open)> = r
        .open
        .iter()
        .enumerate()
        .filter_map(|(k, o)| o.map(|o| (k, o)))
        .collect();
    cuts.sort_by(|a, b| b.1.t.total_cmp(&a.1.t));
    let mut consumed = r.far;
    for (k, o) in cuts {
        let key = r.at.get(k).copied().ok_or(InsertError::Full)?;
        let (vertex, new) = draft
            .split_edge(r.far, o.t)
            .map_err(|_| InsertError::Trim {
                edge: r.far,
                vertex: key,
            })?;
        // the end whose far parameter is the lower bounds the consumed piece from below
        if (k == 0) != r.far_reversed {
            consumed = new;
        }
        let point = draft
            .vertex(vertex)
            .map_or(o.point, scx_brep::Vertex::point);
        cleared.cuts.push(OpenCut {
            key,
            vertex,
            point,
            off: r.off,
            onto: r.onto,
            end_face: o.end_face,
            far: r.far,
        });
    }
    if consumed != r.far {
        cleared.pieces.push((r.far, consumed));
    }
    Ok(consumed)
}

/// Whether `leave` of the chain's run `run` is at a smooth vertex's cap ([`EndKind::AtSmooth`],
/// row `BL10`) or a set-back join of unequal rounds (row `BL14e`), and past it: its window
/// starts at or beyond the vertex's spine parameter.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn past_cap(
    body: &Brep,
    plan: &Plan,
    (chain, run, leave): (usize, usize, &Leave),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let Some((v, edge, _)) = run_end(body, plan, chain, run, leave) else {
        return Ok(false);
    };
    let ends = matches!(
        plan.corner(v).map(crate::Corner::kind),
        Some(CornerKind::End(EndKind::OnEndFace))
    );
    let cap = if ends {
        crate::free_cap::free_cap(body, plan, (v, edge), budget, stop)?.unwrap_or(None)
    } else {
        None
    };
    // a free cap's chained spoke (row PF4356): the rail ends on the edge the spoke runs on
    // along, where it leaves its support onto the face the cap is built into, so a leave on
    // that edge whose window reaches the end is the cap's
    let chained = |_, _| {
        cap.as_ref()
            .and_then(|cap| cap.spokes.get(leave.rail))
            .is_some_and(|s| {
                matches!(s.kind, crate::corner::SpokeKind::Chain { on, .. } if on == leave.edge)
            })
    };
    if reaches_end(body, plan, chain, run, leave, chained) {
        return Ok(true);
    }
    Ok(past(body, plan, chain, run, leave, |v, _| {
        // a join of unequal rounds is set back from the vertex (row `BL14e`): past it the
        // round is cut away, as at a cap
        match plan.corner(v).map(crate::Corner::kind) {
            // the second pass's 3x2 end on a finished round (row PF2005): the corner's rib
            // ends the round at the vertex's spine parameter on T
            Some(
                CornerKind::End(EndKind::AtSmooth { .. } | EndKind::OnRound { .. })
                | CornerKind::Join(JoinKind::Unequal),
            ) => true,
            // a crowded end's free cap (rows BL14i, BL38a)
            Some(CornerKind::End(EndKind::OnEndFace)) => {
                cap.is_some()
                    // the rail on the support that runs on, clipped by the one curved end
                    // face's surface (row PF6777): that rail's leave alone
                    || clipped(plan, chain, run, leave, v)
            }
            _ => false,
        }
    }))
}

/// Whether `leave` of the chain's run `run`, at the end `v`, is the running rail's that the
/// construction ends at the held end face's surface ([`crate::free_cap::running_rail`]).
fn clipped(plan: &Plan, chain: usize, run: usize, leave: &Leave, v: VertexId) -> bool {
    let Some(planned) = plan.chains().get(chain) else {
        return false;
    };
    let (Some(r), Some(leaves)) = (
        planned.trace().and_then(|t| t.runs().get(run)),
        planned.leaves().get(run),
    ) else {
        return false;
    };
    crate::free_cap::running_rail(plan, r, leaves, (v, leave.end()))
        .is_some_and(|(_, rail)| rail == leave.rail())
}

/// Whether `leave` of the chain's run `run` is past a concave N x N corner (row `PT67h`, the
/// pin's `FilletCornerKind::ConcaveNByN`): its window starts at or beyond the vertex's spine
/// parameter. The corner's face cuts the rail off at its crossing on the face before the
/// vertex, so the part past it is never built; the pin has no overflow there.
pub(crate) fn past_nxn(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    chain: usize,
    run: usize,
    leave: &Leave,
) -> bool {
    past(body, plan, chain, run, leave, |v, _| {
        plan.corner(v)
            .is_some_and(|c| crate::corner::concave_nxn(plan, asks, c))
    })
}

/// Whether a rail of the plan leaves past `v` (row `PT67h`): an [`Overflow::Leaves`] whose
/// window starts at or beyond `v`'s spine parameter.
pub(crate) fn leaves_past(body: &Brep, plan: &Plan, v: VertexId) -> bool {
    plan.overflows().iter().any(|o| match *o {
        Overflow::Leaves { chain, run, leave } => {
            past(body, plan, chain, run, &leave, |at, _| at == v)
        }
        _ => false,
    })
}

/// Whether `leave` of the chain's run `run` lies past the vertex it leaves at, a vertex `at`
/// accepts (given with the run's edge).
/// Whether `leave` of the chain's run `run` is at its end vertex as `at` reads it, its window
/// reaching the end of the run's edge.
fn reaches_end(
    body: &Brep,
    plan: &Plan,
    chain: usize,
    run: usize,
    leave: &Leave,
    at: impl FnOnce(VertexId, EdgeId) -> bool,
) -> bool {
    let Some((v, edge, interval)) = run_end(body, plan, chain, run, leave) else {
        return false;
    };
    let [a, b] = leave.t();
    at(v, edge)
        && if leave.end() == 0 {
            a.min(b) <= interval.min()
        } else {
            a.max(b) >= interval.max()
        }
}

fn past(
    body: &Brep,
    plan: &Plan,
    chain: usize,
    run: usize,
    leave: &Leave,
    at: impl FnOnce(VertexId, EdgeId) -> bool,
) -> bool {
    let Some((v, edge, interval)) = run_end(body, plan, chain, run, leave) else {
        return false;
    };
    let [a, b] = leave.t();
    at(v, edge)
        && if leave.end() == 0 {
            a.max(b) <= interval.min()
        } else {
            a.min(b) >= interval.max()
        }
}

/// The vertex at `leave`'s end of the chain's run `run`, the run's edge and its interval.
fn run_end(
    body: &Brep,
    plan: &Plan,
    chain: usize,
    run: usize,
    leave: &Leave,
) -> Option<(VertexId, EdgeId, Extent1d)> {
    let r = plan
        .chains()
        .get(chain)
        .and_then(crate::Planned::trace)
        .and_then(|t| t.runs().get(run))?;
    leave_end(body, r, leave)
}

/// The vertex at `leave`'s end of the run `r`, the run's edge there and its interval.
fn leave_end(body: &Brep, r: &Run, leave: &Leave) -> Option<(VertexId, EdgeId, Extent1d)> {
    let along = r.along(body).ok()?;
    let ([start, end], (_, [t0, t1])) = (along.ends(body).ok()?, along.curve(body).ok()?);
    let v = if leave.end() == 0 { start } else { end };
    Some((v, r.at_vertex(body, v), Extent1d::new(t0, t1)?))
}

/// A rail's way off the face it rolled onto: the rounded edge and its vertex `v`, the face `onto`
/// the rail lies on, the end `w` of the far edge the boundary it crosses starts from, and the end
/// face `face` across that boundary.
struct Exit {
    edge: EdgeId,
    v: VertexId,
    onto: FaceId,
    w: VertexId,
    face: FaceId,
}

/// Whether a rail makes the exit `x` (row `PF10874`): of a run along the edge itself, on the
/// support it rolled onto, at the run's end at `x.v`. Another run of the chain, the same run's
/// other end or its other rail may leave across the same boundary, and tells nothing of this end.
/// `leaves` holds one list a run. Every edge of a run and every leave looked at is paid for.
///
/// # Errors
///
/// A spent budget or a stop.
fn rail_leaves(
    body: &Brep,
    (runs, leaves): (&[Run], &[Vec<Leave>]),
    x: &Exit,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    for (run, leaves) in runs.iter().zip(leaves) {
        let mut own = false;
        for e in run.pieces().iter() {
            stop.check()?;
            budget.charge(1)?;
            own |= e == x.edge;
        }
        if !own {
            continue;
        }
        for l in leaves {
            stop.check()?;
            budget.charge(1)?;
            let crosses = l.onto() == x.face
                && run.faces().get(l.rail()) == Some(&x.onto)
                && body.edge(l.edge()).is_some_and(|e| e.ends().contains(&x.w))
                && body.edge_faces(l.edge()).contains(&x.onto);
            let there = || leave_end(body, run, l).is_some_and(|(v, e, _)| (v, e) == (x.v, x.edge));
            if crosses && there() {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The plan's overflows built across, in plan order (rows `BL16`, research 80): each
/// [`Overflow::Off`] chain's roll, solved in closed form from the body and the plan (an off
/// chain has no trace, so this reads the body, not the trace's leaves). An
/// [`Overflow::Unsettled`] run is left to the faces' step, which refuses it.
///
/// # Errors
///
/// [`InsertError::Unrolled`] with its [`RollWhy`] for an overflow not built yet, and a
/// [`InsertError::Geom`] or [`InsertError::Plan`] cause where a closed form or the reading
/// fails.
pub fn plan_overflow(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    tol: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<OverflowPlan, InsertError> {
    if let Some(read) =
        crate::touching::read(asks, budget, stop).map_err(crate::insert::asks_unread)?
    {
        return plan_overflow(body, plan, &read.asks, tol, res, budget, stop)
            .map_err(|e| read.refused(e));
    }
    let mut rolls = Vec::new();
    let mut slivers = Vec::new();
    for o in plan.overflows() {
        let refuse = |why| InsertError::Unrolled {
            overflow: Box::new(*o),
            why,
        };
        match *o {
            Overflow::Unsettled { .. } => {}
            // a rail leaving past a smooth vertex's cap is cut off by the cap (row BL10)
            Overflow::Leaves { chain, run, leave }
                if past_cap(body, plan, (chain, run, &leave), budget, stop)? => {}
            // a rail leaving past a concave N x N corner is cut off by its face (row PT67h)
            Overflow::Leaves { chain, run, leave }
                if past_nxn(body, plan, asks, chain, run, &leave) => {}
            // an end's overflow is found after the faces are solved, never in a plan
            Overflow::Leaves { .. }
            | Overflow::End { .. }
            | Overflow::Crosses { .. }
            | Overflow::UsesUp { .. }
            | Overflow::Touches { .. }
            | Overflow::Cusp { .. } => {
                return Err(refuse(RollWhy::Partway));
            }
            Overflow::Off { chain, edge, face } => {
                budget.charge(1)?;
                let at = At {
                    body,
                    plan,
                    chain,
                    edge,
                    off: face,
                    tol,
                    res,
                };
                match at.roll(asks, budget, stop)? {
                    Ok(r) => rolls.push(r),
                    Err(why) => return Err(refuse(why)),
                }
            }
        }
    }
    // the sides traced on the face beyond (row PF80): the strip each rolled off goes, its
    // far edge replaced by the rail
    let mut groups: BTreeMap<RolledSide, RolledGroup> = BTreeMap::new();
    for r in plan.rolled_over() {
        budget.charge(1)?;
        stop.check()?;
        let group = groups.entry((r.off, r.onto, r.far)).or_default();
        group.rim.insert(r.edge);
    }
    // the first chain that runs over each edge, read once however many sides roll over
    let owners = if groups.is_empty() {
        BTreeMap::new()
    } else {
        let edges = plan.chains().iter().enumerate().flat_map(|(chain, c)| {
            let edges = c.chain().links().iter().flat_map(|l| l.pieces().iter());
            edges.map(move |e| (chain, e))
        });
        owners(edges, budget, stop)?
    };
    for r in plan.rolled_over() {
        budget.charge(1)?;
        stop.check()?;
        let mut group = groups.get_mut(&(r.off, r.onto, r.far));
        // the side's ring went whole with another of its arcs
        if group.as_ref().is_some_and(|g| g.ring == Some(true)) {
            continue;
        }
        let Some(&chain) = owners.get(&r.edge) else {
            continue;
        };
        let o = Overflow::Off {
            chain,
            edge: r.edge,
            face: r.off,
        };
        let refuse = |why| InsertError::Unrolled {
            overflow: Box::new(o),
            why,
        };
        budget.charge(1)?;
        let at = At {
            body,
            plan,
            chain,
            edge: r.edge,
            off: r.off,
            tol,
            res,
        };
        // a closed rim rolled off its ring (rows PF1272, PF11236), in one edge or several: the ring
        // goes whole, its far rim's place on the face across taken by the rails, as in the closed
        // form's `rim`. A closed chain of several links that is no such rim is rolled strip by strip
        let links = plan.chains().get(chain).map(crate::Planned::chain);
        let links = links.filter(|c| c.is_closed()).map(|c| c.links().len());
        let ring = match (links, &mut group) {
            (Some(1), _) => {
                let rim = BTreeSet::from([r.edge]);
                Some(ring(&at, &rim, r.far, budget, stop)?.map_err(refuse)?)
            }
            // asked once for a side, whichever of its arcs comes first
            (Some(_), Some(g)) if g.ring.is_none() => {
                let made = ring(&at, &g.rim, r.far, budget, stop)?.ok();
                g.ring = Some(made.is_some());
                made
            }
            _ => None,
        };
        if let Some(b) = ring {
            // the face across's own edge at the far rim's vertex (a cylinder's seam line) is
            // re-ended at the rail's vertex
            let gone = [Some(r.far), b.seam];
            let trims = trims_at(&at, b.w0, gone, r.onto, budget, stop)?.map_err(refuse)?;
            rolls.push(Roll {
                chain,
                edge: r.edge,
                off: r.off,
                onto: r.onto,
                far: r.far,
                far_reversed: b.far_reversed,
                sides: b.seam.into_iter().collect(),
                far_ends: vec![b.w0],
                trims,
                ends: Vec::new(),
                at: [b.v0, b.v0],
                turned: [false; 2],
                open: [None; 2],
                split: [None; 2],
                arcs: b.arcs,
                closed: None,
            });
            continue;
        }
        // a far edge from the rounded edge's own end (row PF1495): the sliver, decided from
        // the topology up front
        let [e0, e1] = at.ends(r.edge).map_err(refuse)?;
        let far_ends = at.ends(r.far).map_err(refuse)?;
        // row PF2361: a far edge from neither end, the next link rolling on over it at both
        if let Some(ends) = match (far_ends.contains(&e0), far_ends.contains(&e1)) {
            (true, false) => Some(SliverEnds::One { v: e1, w: e0 }),
            (false, true) => Some(SliverEnds::One { v: e0, w: e1 }),
            (false, false) => at.sliver_ends([e0, e1], r, budget, stop)?.map_err(refuse)?,
            (true, true) => None,
        } {
            slivers.push(Sliver {
                edge: r.edge,
                off: r.off,
                onto: r.onto,
                far: r.far,
                ends,
            });
            continue;
        }
        let strip = match at.strip(Some(r.far), budget, stop)? {
            Ok(x) if x.far == r.far && x.onto == r.onto => x,
            Ok(_) => return Err(refuse(RollWhy::NotStrip { face: r.off })),
            // at a turn into another asked edge the strip is not read: what ends it is named
            Err(RollWhy::Crowded { .. }) if rounded_foot(body, r.onto) => {
                return Err(refuse(RollWhy::PastFoot { edge: r.far }));
            }
            Err(why) => return Err(refuse(why)),
        };
        // an open end (row PF1871) has no side edge, far vertex or trim: the end face keeps
        // its edge on the face rolled off
        let full = |k: usize| strip.open.get(k).is_some_and(Option::is_none);
        let fulls = |xs: [EdgeId; 2]| -> Vec<EdgeId> {
            xs.into_iter()
                .enumerate()
                .filter(|(k, _)| full(*k))
                .map(|(_, x)| x)
                .collect()
        };
        rolls.push(Roll {
            chain,
            edge: r.edge,
            off: r.off,
            onto: r.onto,
            far: r.far,
            far_reversed: strip.far_reversed,
            sides: fulls(strip.s)
                .into_iter()
                .chain(strip.split.iter().flatten().map(|x| x.side))
                .collect(),
            far_ends: strip
                .w
                .into_iter()
                .enumerate()
                .filter(|(k, _)| full(*k))
                .map(|(_, w)| w)
                .collect(),
            trims: fulls(strip.u),
            ends: strip
                .g
                .iter()
                .zip(strip.s)
                .enumerate()
                .filter(|(k, _)| full(*k))
                .filter_map(|(_, (g, s))| g.map(|g| (g, s)))
                .chain(strip.split.iter().flatten().map(|x| (x.face, x.side)))
                .collect(),
            at: strip.v,
            turned: strip.turned,
            open: strip.open,
            split: strip.split,
            arcs: Vec::new(),
            closed: None,
        });
    }
    OverflowPlan::new(rolls, slivers, budget, stop)
}

/// One side of a chain that rolls over: the face rolled off, the face rolled onto and the far edge
/// between them. A rim may roll over on both sides, each its own.
type RolledSide = (FaceId, FaceId, EdgeId);

/// The edges of one [`RolledSide`], and once asked whether they are a ring's whole rim ([`ring`]).
#[derive(Default)]
struct RolledGroup {
    rim: BTreeSet<EdgeId>,
    ring: Option<bool>,
}

/// The first chain that runs over each edge of `edges`, the chains' edges in order, each paid for
/// and the stop read at it.
fn owners(
    edges: impl Iterator<Item = (usize, EdgeId)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<EdgeId, usize>, InsertError> {
    let mut first = BTreeMap::new();
    for (chain, e) in edges {
        budget.charge(1)?;
        stop.check()?;
        first.entry(e).or_insert(chain);
    }
    Ok(first)
}

/// Whether the face `f` is hollow, a cylinder with its material outside: the round at a wall's foot.
fn rounded_foot(body: &Brep, f: FaceId) -> bool {
    scx_bodyq::cylinder_face(body, f).is_ok_and(|c| !c.material_toward_axis)
}

/// The edge of the face `onto` at the vertex `v` other than those `gone`, if there is one; more are
/// refused ([`RollWhy::Crowded`]). Each edge of the vertex and each of its faces is paid for and the
/// stop read at it.
fn trims_at(
    at: &At<'_>,
    v: VertexId,
    gone: [Option<EdgeId>; 2],
    onto: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Vec<EdgeId>, RollWhy>, InsertError> {
    let crowded = RollWhy::Crowded { vertex: v };
    let Some(vertex) = at.body.vertex(v) else {
        return Ok(Err(crowded));
    };
    let mut trims: Vec<EdgeId> = Vec::new();
    for e in vertex.edges() {
        budget.charge(1)?;
        stop.check()?;
        if gone.contains(&Some(e.id())) {
            continue;
        }
        for f in e.fins() {
            budget.charge(1)?;
            stop.check()?;
            if f.face == onto {
                if !trims.is_empty() {
                    return Ok(Err(crowded));
                }
                trims.push(e.id());
                break;
            }
        }
    }
    Ok(Ok(trims))
}

/// One off chain being rolled.
struct At<'a> {
    body: &'a Brep,
    plan: &'a Plan,
    chain: usize,
    edge: EdgeId,
    off: FaceId,
    tol: f64,
    res: Resolution,
}

/// A strip's topology ([`At::strip`]): per end of the edge, its vertex `v`, the side edge
/// `s`, the far vertex `w`, the edge `t` on the kept face and `u` on the face across, and the
/// end face `g` (`t` and `g` none at a join onto the next strip rolled off); the far edge,
/// whether it runs against the edge, and the face across.
struct StripAt {
    v: [VertexId; 2],
    s: [EdgeId; 2],
    w: [VertexId; 2],
    far: EdgeId,
    far_reversed: bool,
    t: [Option<EdgeId>; 2],
    u: [EdgeId; 2],
    g: [Option<FaceId>; 2],
    onto: FaceId,
    /// Per end, whether the rail rolled onto `onto` turns back there ([`Roll::turned`]).
    turned: [bool; 2],
    /// Per end, an open end (row `PF1871`, [`Open`]): its `w` is `v` and its `u` the edge,
    /// standing for nothing; its `s` is the end face's edge on the face rolled off, kept.
    open: [Option<Open>; 2],
    /// Per end, the second of two end faces the strip ends on (row `PF10874`, [`Split`]).
    split: [Option<Split>; 2],
}

/// A closed rim's band ([`At::band`]): the rim's circle and span and its vertex `v0`, the
/// band's seam line if it has one, the far rim, its circle, its height `z_far` along the rim's
/// axis and its vertex `w0`, the face across the far rim, and the band's cylinder.
struct BandAt {
    circle: scx_curve::Circle,
    span: Extent1d,
    v0: VertexId,
    seam: Option<EdgeId>,
    far: EdgeId,
    far_circle: scx_curve::Circle,
    z_far: f64,
    w0: VertexId,
    onto: FaceId,
    cylinder: scx_surface::Cylinder,
}

/// A traced roll's ring ([`ring`]): the rim's vertex `v0`, the far rim's `w0`, the seam
/// between them if the ring is cut, and whether the far rim runs against the rim.
struct RingAt {
    v0: VertexId,
    w0: VertexId,
    seam: Option<EdgeId>,
    far_reversed: bool,
    /// The rim's arcs from `v0` round the ring, where it is in several.
    arcs: Vec<RimArc>,
}

/// What the roll is refused for, or the error it stops on.
type Rolled = Result<Result<Roll, RollWhy>, InsertError>;

/// `Err(why)` out of a [`Rolled`].
macro_rules! why {
    ($e:expr) => {
        match $e {
            Ok(x) => x,
            Err(why) => return Ok(Err(why)),
        }
    };
}

impl At<'_> {
    fn geom(&self, cause: GeomError) -> InsertError {
        InsertError::Geom {
            chain: self.chain,
            cause,
        }
    }

    fn pcurve(&self, c: &Curve, s: &Surface, over: Extent1d) -> Result<Curve2, InsertError> {
        pcurve_of(c, s, over, self.res).map_err(|cause| {
            self.geom(GeomError::Pcurve {
                edge: self.edge,
                cause,
            })
        })
    }

    fn ends(&self, e: EdgeId) -> Result<[VertexId; 2], RollWhy> {
        self.body
            .edge(e)
            .map(scx_brep::Edge::ends)
            .ok_or(RollWhy::NotLine { edge: e })
    }

    fn line(&self, e: EdgeId) -> Result<(Line, Extent1d), RollWhy> {
        match self.body.edge(e).map(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve {
                curve: Curve::Line(l),
                interval,
            }) => Ok((*l, *interval)),
            _ => Err(RollWhy::NotLine { edge: e }),
        }
    }

    /// The edge's two end points.
    fn segment(&self, e: EdgeId) -> Result<[Point3; 2], RollWhy> {
        let (l, i) = self.line(e)?;
        Ok([l.point(i.min()), l.point(i.max())])
    }

    fn plane(&self, f: FaceId) -> Result<Plane, RollWhy> {
        match self.body.face(f).map(scx_brep::Face::surface) {
            Some(Surface::Plane(p)) => Ok(*p),
            _ => Err(RollWhy::NotPlane { face: f }),
        }
    }

    fn surface(&self, f: FaceId) -> Result<Surface, RollWhy> {
        self.plane(f).map(Surface::Plane)
    }

    fn point(&self, v: VertexId) -> Result<Point3, RollWhy> {
        self.body
            .vertex(v)
            .map(scx_brep::Vertex::point)
            .ok_or(RollWhy::Crowded { vertex: v })
    }

    /// Every edge of `f`'s loops.
    fn face_edges(&self, f: FaceId) -> Vec<EdgeId> {
        let mut out: Vec<EdgeId> = self.body.face(f).map_or_else(Vec::new, |face| {
            face.uses().map(|u| u.record().edge).collect()
        });
        out.sort_unstable();
        out.dedup();
        out
    }

    /// [`Self::face_edges`], each use paid for.
    fn paid_edges(
        &self,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<EdgeId>, InsertError> {
        let mut out = Vec::new();
        for u in self.body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
            stop.check()?;
            budget.charge(1)?;
            out.push(u.record().edge);
        }
        out.sort_unstable();
        out.dedup();
        Ok(out)
    }

    /// `v`'s edges, refused unless three; no more than four are read.
    fn three(&self, v: VertexId) -> Result<Vec<EdgeId>, RollWhy> {
        // a vertex lists each of its edges once, in id order
        let es: Vec<EdgeId> = self
            .body
            .vertex(v)
            .into_iter()
            .flat_map(|x| x.edges().take(4).map(scx_brep::Edge::id))
            .collect();
        if es.len() == 3 {
            Ok(es)
        } else {
            Err(RollWhy::Crowded { vertex: v })
        }
    }

    /// The one edge of `among` other than `not` that ends at `v`.
    fn at(&self, among: &[EdgeId], not: &[EdgeId], v: VertexId) -> Result<EdgeId, RollWhy> {
        let got: Vec<EdgeId> = among
            .iter()
            .copied()
            .filter(|x| !not.contains(x) && self.ends(*x).is_ok_and(|e| e.contains(&v)))
            .collect();
        match got.as_slice() {
            [x] => Ok(*x),
            _ => Err(RollWhy::Crowded { vertex: v }),
        }
    }

    /// The strip the face rolled off is along the chain's one edge, and its neighbours: the side
    /// edges, the far edge and its vertices, the corners' edges on the kept face and the face
    /// across, the end faces and the face across (the strip's topology, which a closed-form
    /// roll and a traced one change alike).
    fn strip(
        &self,
        far_hint: Option<EdgeId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<StripAt, RollWhy>, InsertError> {
        let (body, e, off) = (self.body, self.edge, self.off);
        let [v0, v1] = why!(self.ends(e));
        // the strip: E, s0 at v0, E2, s1 at v1
        let strip = self.paid_edges(off, budget, stop)?;
        let one_loop = body.face(off).is_some_and(|f| f.loops().len() == 1);
        // an end on two end faces in turn (row PF10874) adds one side edge: a strip has four
        // edges, and one or two more only so
        let mut split = [None; 2];
        if let (Some(far), true, 5 | 6) = (far_hint, one_loop, strip.len()) {
            for (slot, v) in split.iter_mut().zip([v0, v1]) {
                *slot = self.split_end(&strip, v, far, budget, stop)?;
            }
        }
        let sides = 2 + split.iter().flatten().count();
        let whole = one_loop && strip.len() == 2 + sides && strip.contains(&e);
        // a face that is no strip may be rolled off part of the way (row PF1871): the far
        // edge is the plan's, and the face's other loops (a slot's rim) stay as they are
        let partial = !whole && strip.contains(&e) && far_hint.is_some();
        if !(whole || partial) {
            return Ok(Err(RollWhy::NotStrip { face: off }));
        }
        let s0 = why!(self.at(&strip, &[e], v0));
        let s1 = why!(self.at(&strip, &[e], v1));
        let far = if whole && sides == 2 {
            strip.iter().copied().find(|x| ![e, s0, s1].contains(x))
        } else {
            far_hint.filter(|x| strip.contains(x) && ![e, s0, s1].contains(x))
        };
        let Some(far) = far else {
            return Ok(Err(RollWhy::NotStrip { face: off }));
        };
        let other_end = |s: EdgeId, v: VertexId| -> Result<VertexId, RollWhy> {
            match self.ends(s)? {
                [a, b] if a == v && b != v => Ok(b),
                [a, b] if b == v && a != v => Ok(a),
                _ => Err(RollWhy::NotStrip { face: off }),
            }
        };
        let far_ends = why!(self.ends(far));
        let onto = self.body.edge_faces(far).into_iter().find(|f| *f != off);
        let Some(onto) = onto else {
            return Ok(Err(RollWhy::NotStrip { face: off }));
        };
        // per end, the far vertex at the side edge's other end, or (row PF1871) an open end
        let mut ws = [v0, v1];
        let mut open = [None; 2];
        let mut at_far = [0.0; 2];
        let far_span = match body.edge(far).map(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve { interval, .. }) => *interval,
            _ => return Ok(Err(RollWhy::NotLine { edge: far })),
        };
        for (k, (v, s)) in [(v0, s0), (v1, s1)].into_iter().enumerate() {
            let mut w = why!(other_end(s, v));
            if let Some(x) = split.get(k).copied().flatten().filter(|_| whole) {
                w = why!(other_end(x.side, x.inner));
            }
            let (wk, ok, pk) = if far_ends.first() == Some(&w) {
                (w, None, far_span.min())
            } else if far_ends.get(1) == Some(&w) {
                (w, None, far_span.max())
            } else if partial {
                let o = why!(self.open_end(v, s, far, onto));
                (v, Some(o), o.t)
            } else {
                return Ok(Err(RollWhy::NotStrip { face: off }));
            };
            if let (Some(a), Some(b), Some(c)) = (ws.get_mut(k), open.get_mut(k), at_far.get_mut(k))
            {
                *a = wk;
                *b = ok;
                *c = pk;
            }
        }
        // a part-way roll has an open end; one closed at both ends is a strip or nothing
        if partial && open.iter().all(Option::is_none) {
            return Ok(Err(RollWhy::NotStrip { face: off }));
        }
        let [w0, w1] = ws;
        let far_reversed = match at_far {
            [a, b] if a < b => false,
            [a, b] if a > b => true,
            _ => return Ok(Err(RollWhy::NotStrip { face: off })),
        };
        for v in [v0, v1] {
            why!(self.three(v));
        }
        // each end: an end face at v, with t on the kept face and u on the face across, or
        // (row `PF80`) a join of the chain onto the next strip rolled off, whose side edge
        // both strips share and whose far edge meets this one's at w beside u, the edge
        // between the two faces across
        let mut t = [None; 2];
        let mut u = [e; 2];
        let mut g = [None; 2];
        let mut turned = [false; 2];
        for (k, (v, (s, w))) in [(v0, (s0, w0)), (v1, (s1, w1))].into_iter().enumerate() {
            let c = self.plan.corner(v);
            let next = self.body.edge_faces(s).into_iter().find(|f| *f != off);
            let Some(next) = next else {
                return Ok(Err(RollWhy::NotStrip { face: off }));
            };
            // an open end (row PF1871): its end face's other edge at `v`, the end face being
            // the open cut's ([`At::open_end`] checked the corner)
            if open.get(k).copied().flatten().is_some() {
                let tk = c.and_then(|c| c.others().iter().copied().find(|x| *x != s));
                let Some(tk) = tk.filter(|x| self.body.edge_faces(*x).contains(&next)) else {
                    return Ok(Err(RollWhy::Crowded { vertex: v }));
                };
                if let (Some(ts), Some(gs)) = (t.get_mut(k), g.get_mut(k)) {
                    *ts = Some(tk);
                    *gs = Some(next);
                }
                continue;
            }
            let joined = c.is_some_and(|c| matches!(c.kind(), CornerKind::Join(_)))
                && self.plan.rolled_over().iter().any(|r| r.off == next);
            let (uk, tk, gk) = if joined {
                let next_edges = self.paid_edges(next, budget, stop)?;
                let at_w = why!(self.edges_at(w));
                let next_far = at_w
                    .iter()
                    .copied()
                    .find(|x| *x != s && next_edges.contains(x));
                let rest: Vec<EdgeId> = at_w
                    .iter()
                    .copied()
                    .filter(|x| ![s, far].contains(x) && Some(*x) != next_far)
                    .collect();
                let (4, Some(_), [uk]) = (at_w.len(), next_far, rest.as_slice()) else {
                    return Ok(Err(RollWhy::Crowded { vertex: w }));
                };
                if !self.body.edge_faces(*uk).contains(&onto) {
                    return Ok(Err(RollWhy::NotStrip { face: off }));
                }
                (*uk, None, None)
            } else {
                let at = split.get(k).copied().flatten().filter(|_| whole);
                let end = why!(self.strip_end(v, s, w, far, onto, at));
                if let Some(slot) = turned.get_mut(k) {
                    *slot = end.turned;
                }
                (end.u, Some(end.t), Some(end.g))
            };
            if let (Some(us), Some(ts), Some(gs)) = (u.get_mut(k), t.get_mut(k), g.get_mut(k)) {
                *us = uk;
                *ts = tk;
                *gs = gk;
            }
        }
        let split = if whole { split } else { [None; 2] };
        let parted = || split.iter().flatten();
        let faces: Vec<FaceId> = [off, onto]
            .into_iter()
            .chain(g.into_iter().flatten())
            .chain(parted().map(|x| x.face))
            .collect();
        let ws: Vec<VertexId> = [w0, w1]
            .into_iter()
            .chain(parted().map(|x| x.inner))
            .collect();
        why!(self.apart(&faces, &ws, budget, stop)?);
        Ok(Ok(StripAt {
            v: [v0, v1],
            s: [s0, s1],
            w: [w0, w1],
            far,
            far_reversed,
            t,
            u,
            g,
            onto,
            turned,
            open,
            split,
        }))
    }

    /// The second end face of the strip's end at the rounded edge's vertex `v` (row `PF10874`,
    /// [`Split`]), among `of_off`, the few edges of the face rolled off: the side edge at `v` stops
    /// short of the far edge `far` at a vertex of three edges, the face's next edge there runs to an
    /// end of `far`, and the edge's own rail there leaves onto the next edge's end face
    /// ([`rail_leaves`]). `None` for any other end: one a rail leaves onto the first end face is an
    /// open end's ([`Self::open_end`]).
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn split_end(
        &self,
        of_off: &[EdgeId],
        v: VertexId,
        far: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Split>, InsertError> {
        let Some((at, onto, w)) = self.parted_end(of_off, v, far) else {
            return Ok(None);
        };
        let Some(planned) = self.plan.chains().get(self.chain) else {
            return Ok(None);
        };
        let runs = planned.trace().map_or(&[][..], crate::Trace::runs);
        let asked = Exit {
            edge: self.edge,
            v,
            onto,
            w,
            face: at.face,
        };
        let leaves = rail_leaves(self.body, (runs, planned.leaves()), &asked, budget, stop)?;
        Ok(leaves.then_some(at))
    }

    /// [`Self::split_end`]'s topology, with the face across `far` and the end of `far` there.
    fn parted_end(
        &self,
        of_off: &[EdgeId],
        v: VertexId,
        far: EdgeId,
    ) -> Option<(Split, FaceId, VertexId)> {
        let next = |x: EdgeId, v: VertexId| {
            let [a, b] = self.ends(x).ok()?;
            (a != b).then_some(if a == v { b } else { a })
        };
        let across = |x: EdgeId| {
            let on = self.body.edge_faces(x);
            on.into_iter().find(|f| *f != self.off)
        };
        let first = self.at(of_off, &[self.edge], v).ok()?;
        let far_ends = self.ends(far).ok()?;
        let inner = next(first, v).filter(|m| first != far && !far_ends.contains(m))?;
        let round = self.three(inner).ok()?;
        let side = self.at(of_off, &[first], inner).ok()?;
        let between = self.at(&round, &[first, side], inner).ok()?;
        let w = next(side, inner).filter(|w| far_ends.contains(w))?;
        let (g, face, onto) = (across(first)?, across(side)?, across(far)?);
        let parts = self.body.edge_faces(between);
        let at = Split {
            inner,
            side,
            face,
            between,
        };
        (g != face && parts.contains(&g) && parts.contains(&face)).then_some((at, onto, w))
    }

    /// Refused where another chain changes one of `faces` or a vertex of `ws` too: it comes first
    /// or after, which is not settled. Every edge of the other chains is paid for.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn apart(
        &self,
        faces: &[FaceId],
        ws: &[VertexId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<(), RollWhy>, InsertError> {
        for (c, other) in self.plan.chains().iter().enumerate() {
            if c == self.chain {
                continue;
            }
            for x in other.chain().links().iter().flat_map(|l| l.pieces().iter()) {
                stop.check()?;
                budget.charge(1)?;
                let touches = self.body.edge_faces(x).iter().any(|f| faces.contains(f))
                    || self.ends(x).is_ok_and(|e| e.iter().any(|v| ws.contains(v)));
                if touches {
                    return Ok(Err(RollWhy::Interacts { chain: c }));
                }
            }
        }
        Ok(Ok(()))
    }

    /// The strip's end at the rounded edge's vertex `v` on the end face across the side edge
    /// `s`, whose far vertex `w` the far edge `far` onto face `onto` ends at; with `split`, `w` is
    /// the far vertex of its second side edge, and the edge on `onto` there is its end face's.
    fn strip_end(
        &self,
        v: VertexId,
        s: EdgeId,
        w: VertexId,
        far: EdgeId,
        onto: FaceId,
        split: Option<Split>,
    ) -> Result<StripEnd, RollWhy> {
        let not = RollWhy::NotStrip { face: self.off };
        let crowded = RollWhy::Crowded { vertex: v };
        let c = self.plan.corner(v).ok_or(crowded)?;
        let g = self
            .body
            .edge_faces(s)
            .into_iter()
            .find(|f| *f != self.off)
            .ok_or(not)?;
        // on its end face, or a run-out end cut by that one face, the face beyond the strip's
        // side (row PF1186, the pin's #18411 pocket rims)
        let on_end = c.kind() == CornerKind::End(EndKind::OnEndFace)
            || (c.kind() == CornerKind::End(EndKind::RunsOut)
                && crate::runout::plain_end_face(self.body, self.plan, v, self.edge) == Some(g));
        if !(on_end && c.others().len() == 2 && c.others().contains(&s)) {
            return Err(crowded);
        }
        let t = c
            .others()
            .iter()
            .copied()
            .find(|x| *x != s)
            .ok_or(crowded)?;
        // a rail rolled onto the face across that turns back at `w` (the pin's
        // `rolled_rail_turns_back`): `u` is the end face's edge `N` there, and `w` may hold the
        // face across's own seam too, which stays with it
        let back = crate::turned_back::rolled_turns_back(
            self.body,
            self.plan.rolled_over(),
            self.edge,
            onto,
            v,
        )
        .filter(|b| b.side == s && b.far == w);
        let turned = back.is_some();
        let u = if let Some(b) = back {
            let own_seam = |x: EdgeId| self.body.edge_faces(x).iter().all(|f| *f == onto);
            if self.edges_at(w)?.iter().filter(|&&x| !own_seam(x)).count() != 3 {
                return Err(RollWhy::Crowded { vertex: w });
            }
            b.along
        } else {
            self.at(&self.three(w)?, &[split.map_or(s, |x| x.side), far], w)?
        };
        let last = split.map_or(g, |x| x.face);
        let on = |x: EdgeId, f: FaceId| self.body.edge_faces(x).contains(&f);
        if !(on(t, g) && on(u, last)) {
            return Err(not);
        }
        Ok(StripEnd {
            v,
            s,
            w,
            g,
            t,
            u,
            turned,
        })
    }

    /// How the sliver of side `r` ends, its far edge from neither of the rounded edge's `ends`:
    /// the next link rolls on over it at both, or at one with a strip's end on an end face at
    /// the other. `None` where the next link rolls on over it at neither, or the far edge runs
    /// on past the end face: a strip's, whole or part of the way ([`At::strip`]).
    fn sliver_ends(
        &self,
        ends: [VertexId; 2],
        r: &crate::tangent_roll::RolledOver,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<Option<SliverEnds>, RollWhy>, InsertError> {
        let [e0, e1] = ends;
        let (v, base) = match ends.map(|v| self.joins_on(v)) {
            [true, true] => return Ok(Ok(Some(SliverEnds::Both))),
            [true, false] => (e0, e1),
            [false, true] => (e1, e0),
            [false, false] => return Ok(Ok(None)),
        };
        why!(self.three(base));
        let of_off = self.paid_edges(self.off, budget, stop)?;
        let s = why!(self.at(&of_off, &[self.edge], base));
        let w = match why!(self.ends(s)) {
            [a, b] if a == base => b,
            [a, _] => a,
        };
        if !why!(self.ends(r.far)).contains(&w) {
            return Ok(Ok(None));
        }
        let end = why!(self.strip_end(base, s, w, r.far, r.onto, None));
        why!(self.apart(&[self.off, r.onto, end.g], &[w], budget, stop)?);
        Ok(Ok(Some(SliverEnds::Strip { v, end })))
    }

    /// The open end at the rounded edge's vertex `v` (row `PF1871`, [`Open`]; the pin's
    /// `rolled_cap_split`): `v` an end on one end face `g` (or run out to it; two other
    /// edges, `s` on the face rolled off and one more on `g`), `g` a plane, the far edge straight and crossing
    /// `g`'s plane strictly inside its run (one at its end vertex is a strip's far vertex,
    /// the pin's `cap_boundary_vertex_exists`), the crossing at the far edge's parameter
    /// `t`. Decided from the topology and closed forms, before anything is written.
    fn open_end(&self, v: VertexId, s: EdgeId, far: EdgeId, onto: FaceId) -> Result<Open, RollWhy> {
        let off = self.off;
        let not = RollWhy::NotStrip { face: off };
        let g = self
            .body
            .edge_faces(s)
            .into_iter()
            .find(|f| *f != off)
            .ok_or(not)?;
        // an end on its end face, or a run-out end cut by that one face (row PF1186), as a
        // strip's end
        let c = self.plan.corner(v).ok_or(RollWhy::Crowded { vertex: v })?;
        let on_end = match c.kind() {
            CornerKind::End(EndKind::OnEndFace) => true,
            CornerKind::End(EndKind::RunsOut) => {
                crate::runout::plain_end_face(self.body, self.plan, v, self.edge) == Some(g)
            }
            _ => false,
        };
        if !(on_end && c.others().len() == 2 && c.others().contains(&s)) {
            return Err(RollWhy::Crowded { vertex: v });
        }
        if g == onto {
            return Err(not);
        }
        let plane = self.plane(g)?;
        let (curve, span) = match self.body.edge(far).map(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve { curve, interval }) => (curve, *interval),
            _ => return Err(RollWhy::NotLine { edge: far }),
        };
        let (o, d) =
            crate::flat::line_of(curve, span, self.tol).ok_or(RollWhy::NotLine { edge: far })?;
        let fr = plane.frame();
        let n: Vec3 = fr.z().into();
        let den = n.dot(d);
        // a far edge along the end face's plane never crosses it
        if !(den.abs() > 0.0) {
            return Err(not);
        }
        let point = o + d * (n.dot(fr.origin() - o) / den);
        // the face rolled onto is prismatic along the far edge and its section leaves out the
        // rounded edge's vertex (the pin's `prismatic_support_contains_point` `Some(false)`):
        // two pieces of one cylinder, or a support outside the plane and cylinder classes,
        // are not split there by the pin, nor here
        let at = self.point(v)?;
        if !self.prismatic_off(onto, d, at) {
            return Err(not);
        }
        let foot = *curve.invert(point, None).map_err(|_| not)?.foot();
        let (a, b) = (curve.point(span.min()), curve.point(span.max()));
        let tol = self.tol;
        if !(foot.distance <= tol
            && span.min() < foot.at
            && foot.at < span.max()
            && (point - a).length() > tol
            && (point - b).length() > tol)
        {
            return Err(not);
        }
        Ok(Open {
            side: s,
            end_face: g,
            t: foot.at,
            point,
        })
    }

    /// Whether face `f`'s surface is a plane or a circular cylinder prismatic along the unit
    /// `d` (a plane holding `d`, a cylinder whose axis runs along it) whose section square to
    /// `d` leaves out `at` by more than the tolerance (row `PF1871`, the pin's
    /// `fillet_tangent_rollover::prismatic_support_contains_point`, here in closed form).
    fn prismatic_off(&self, f: FaceId, d: Vec3, at: Point3) -> bool {
        let tol = self.tol;
        match self.body.face(f).map(scx_brep::Face::surface) {
            Some(Surface::Plane(p)) => {
                let n: Vec3 = p.frame().z().into();
                n.dot(d).abs() <= DIR_TOL && n.dot(at - p.frame().origin()).abs() > tol
            }
            Some(Surface::Cylinder(c)) => {
                let z: Vec3 = c.frame().z().into();
                let r = at - c.frame().origin();
                let off_axis = (r - z * z.dot(r)).length();
                z.cross(d).length() <= DIR_TOL && (off_axis - c.radius().mm()).abs() > tol
            }
            _ => false,
        }
    }

    /// Row `PF2361`: whether the rounded edge's end `v` joins the chain's next link there, an
    /// edge of the face rolled off too that is not itself rolled off it (two strips joined are
    /// row `PF80`'s): that link's rail on the face leaves it over the far edge and ends at
    /// `v`'s section on the face rolled onto ([`crate::plan`]'s `joins_rolled_link`).
    /// Decided from the topology up front, as the one-ended sliver.
    fn joins_on(&self, v: VertexId) -> bool {
        let Some(c) = self.plan.corner(v) else {
            return false;
        };
        let next = match c.blended() {
            [a, b] if *a == self.edge => *b,
            [a, b] if *b == self.edge => *a,
            _ => return false,
        };
        matches!(c.kind(), CornerKind::Join(_))
            && self.body.edge_faces(next).contains(&self.off)
            && !self
                .plan
                .rolled_over()
                .iter()
                .any(|r| r.edge == next && r.off == self.off)
    }

    /// `v`'s edges, each once.
    fn edges_at(&self, v: VertexId) -> Result<Vec<EdgeId>, RollWhy> {
        let mut es: Vec<EdgeId> = self
            .body
            .vertex(v)
            .ok_or(RollWhy::Crowded { vertex: v })?
            .edges()
            .map(scx_brep::Edge::id)
            .collect();
        es.sort_unstable();
        es.dedup();
        Ok(es)
    }

    fn roll(&self, asks: &[BlendAsk], budget: &mut Budget, stop: &Stop) -> Rolled {
        let (body, e, off, tol) = (self.body, self.edge, self.off, self.tol);
        let planned = self
            .plan
            .chains()
            .get(self.chain)
            .ok_or_else(|| self.geom(GeomError::NoChain { chain: self.chain }))?;
        if planned.chain().links().len() == 1 && planned.chain().is_closed() {
            return self.rim(planned, asks, budget, stop);
        }
        if planned.chain().links().len() != 1 || planned.chain().is_closed() {
            return Ok(Err(RollWhy::Chain));
        }
        let ask = asks
            .get(planned.ask())
            .ok_or_else(|| InsertError::Plan(PlanError::NoEdges { ask: planned.ask() }))?;
        let (Some(r), Section::Circle) = (ask.size.radius(), ask.section) else {
            return Ok(Err(RollWhy::Section));
        };
        let rr = r.mm();
        let (l, span) = why!(self.line(e));
        let StripAt {
            v: [v0, v1],
            s: [s0, s1],
            w: [w0, w1],
            far,
            far_reversed,
            t,
            u,
            g,
            onto,
            turned,
            open,
            split: _,
        } = why!(self.strip(None, budget, stop)?);
        // a closed form takes a whole strip only (an open end is a traced roll's, row PF1871)
        if open.iter().any(Option::is_some) {
            return Ok(Err(RollWhy::NotStrip { face: off }));
        }
        let ([Some(t0), Some(t1)], [Some(g0), Some(g1)]) = (t, g) else {
            return Ok(Err(RollWhy::Chain));
        };
        // a turned-back end is a traced roll's (row PF80), never the closed form's
        if let Some(&w) = [w0, w1]
            .iter()
            .zip(turned)
            .find_map(|(w, t)| t.then_some(w))
        {
            return Ok(Err(RollWhy::Crowded { vertex: w }));
        }
        let (t, g) = ([t0, t1], [g0, g1]);
        // the feet: the ball's centre is `rr` off both planes on their sides
        let tm = span.mid();
        let reading = read(body, e, tm, budget, stop)
            .map_err(|cause| InsertError::Plan(PlanError::trace(planned.ask(), cause)))?;
        let (sides, _) = decide_sides(body, e, &reading, rr)
            .map_err(|cause| InsertError::Plan(PlanError::trace(planned.ask(), cause)))?;
        let kon = match reading.faces {
            [a, b] if b == off && a != off => 0,
            [a, b] if a == off && b != off => 1,
            _ => return Ok(Err(RollWhy::NotStrip { face: off })),
        };
        let on = reading.faces.get(kon).copied().unwrap_or(off);
        let [n0, n1] = reading.n;
        let [g0s, g1s] = sides.map(scx_surface::blend::Side::sign);
        let gram = n0.dot(n1);
        let det = 1.0 - gram * gram;
        if !(det.abs() > 1e-12) {
            return Ok(Err(RollWhy::NotExact));
        }
        let alpha = rr * (g0s - gram * g1s) / det;
        let beta = rr * (g1s - gram * g0s) / det;
        let lift = n0 * alpha + n1 * beta;
        let (f0, f1) = (lift - n0 * (g0s * rr), lift - n1 * (g1s * rr));
        let pm = l.point(tm);
        let axis = pm + lift;
        let dir = l.direction();
        let du = dir / dir.length();
        let (lift_on, lift_off) = if kon == 0 { (f0, f1) } else { (f1, f0) };
        let rail_on = why!(Line::new(l.origin() + lift_on, dir).map_err(|_| RollWhy::NotExact));
        let rail_off = why!(Line::new(l.origin() + lift_off, dir).map_err(|_| RollWhy::NotExact));
        let (cross, n3) =
            why!(self.plane_crossing(onto, off, axis, du, pm, lift, [lift_on, lift_off], &l));
        // the new ends, where each rail meets the end planes
        let [g0, g1] = g;
        let gp = [why!(self.plane(g0)), why!(self.plane(g1))];
        let meet = |line: &Line, p: &Plane| -> Result<f64, RollWhy> {
            let n: Vec3 = p.frame().z().into();
            let den = line.direction().dot(n);
            let t = (p.frame().origin() - line.origin()).dot(n) / den;
            if den.abs() > 1e-9 && t.is_finite() {
                Ok(t)
            } else {
                Err(RollWhy::Blocked { face: off })
            }
        };
        let [ga, gb] = gp;
        let [t0, t1] = t;
        let [u0, u1] = u;
        let over = |line: &Line| -> Result<Extent1d, RollWhy> {
            let (a, b) = (meet(line, &ga)?, meet(line, &gb)?);
            Extent1d::new(a, b)
                .filter(|x| x.length() > tol)
                .ok_or(RollWhy::Blocked { face: g0 })
        };
        let o_on = why!(over(&rail_on));
        let o_x = why!(over(&cross));
        let rail_pts = [rail_on.point(o_on.min()), rail_on.point(o_on.max())];
        let cross_pts = [cross.point(o_x.min()), cross.point(o_x.max())];
        let [p0, p1, q0, q1] = [
            why!(self.point(v0)),
            why!(self.point(v1)),
            why!(self.point(w0)),
            why!(self.point(w1)),
        ];
        let [r0, r1] = rail_pts;
        let [c0, c1] = cross_pts;
        // the regions the roll changes, clear of every other edge of their faces
        let n_on: Vec3 = why!(self.plane(on)).frame().z().into();
        why!(self.clear_of(on, n_on, [p0, p1, r1, r0], &[e, t0, t1]));
        why!(self.clear_of(onto, n3, [q0, q1, c1, c0], &[far, u0, u1]));
        let corners = [
            (g0, ga, [r0, p0, q0, c0], [s0, t0, u0], [v0, w0]),
            (g1, gb, [r1, p1, q1, c1], [s1, t1, u1], [v1, w1]),
        ];
        for (gk, pk, quad, [sk, tk, uk], [vk, wk]) in corners {
            let n: Vec3 = pk.frame().z().into();
            let [rk, _, _, ck] = quad;
            why!(self.clear_of(gk, n, quad, &[sk, tk, uk]));
            // each new end on the edge it trims: t from v, u from w (run on past w allowed)
            why!(self.lies_on(tk, vk, rk, false, on));
            why!(self.lies_on(uk, wk, ck, true, onto));
        }
        // the definition, continued: supports in the order kept, rolled off
        let s_on = why!(self.surface(on));
        let s_off = why!(self.surface(off));
        let side_on = sides
            .get(kon)
            .copied()
            .unwrap_or(scx_surface::blend::Side::Front);
        let side_off = sides
            .get(1 - kon)
            .copied()
            .unwrap_or(scx_surface::blend::Side::Front);
        let c_on = Curve::Line(rail_on);
        let c_off = Curve::Line(rail_off);
        let c_x = Curve::Line(cross);
        let all = Extent1d::new(span.min().min(o_on.min()), span.max().max(o_on.max()))
            .ok_or_else(|| self.geom(GeomError::Empty { edge: e }))?;
        let supports = [
            Support::new(
                Arc::new(s_on.clone()),
                side_on,
                self.pcurve(&c_on, &s_on, all)?,
            ),
            Support::new(
                Arc::new(s_off.clone()),
                side_off,
                self.pcurve(&c_off, &s_off, all)?,
            ),
        ];
        let blend = why!(
            Blend::new(supports, Curve::Line(l), Size::Constant(r), Section::Circle)
                .map_err(|_| RollWhy::NotExact)
        );
        let Some(round @ ExactRound::Cylinder(cyl)) = blend.exact() else {
            return Ok(Err(RollWhy::NotExact));
        };
        let za: Vec3 = cyl.frame().z().into();
        let off_axis = axis - cyl.frame().origin();
        let off_axis = off_axis - za * off_axis.dot(za);
        if !(off_axis.length() <= tol && (cyl.radius().mm() - rr).abs() <= tol) {
            return Ok(Err(RollWhy::NotExact));
        }
        let surface = round.surface();
        let s_onto = why!(self.surface(onto));
        let rails = [
            FaceRail {
                face: on,
                on_blend: self.pcurve(&c_on, &surface, o_on)?,
                on_support: self.pcurve(&c_on, &s_on, o_on)?,
                curve: c_on,
                over: o_on,
                closed_form: true,
                bound: Some(0.0),
                pole: false,
            },
            FaceRail {
                face: onto,
                on_blend: self.pcurve(&c_x, &surface, o_x)?,
                on_support: self.pcurve(&c_x, &s_onto, o_x)?,
                curve: c_x,
                over: o_x,
                closed_form: true,
                bound: Some(0.0),
                pole: false,
            },
        ];
        let mut ends = Vec::with_capacity(2);
        for (v, gk, rk, ck) in [(v0, g0, r0, c0), (v1, g1, r1, c1)] {
            budget.charge(1)?;
            let rib = self.cut(&surface, &rails, gk, [rk, ck])?;
            ends.push(FaceEnd::Cut {
                vertex: v,
                face: gk,
                rib,
            });
        }
        let ends: [FaceEnd; 2] = ends
            .try_into()
            .map_err(|_| self.geom(GeomError::Empty { edge: e }))?;
        let ball = crate::turn::circle_of(&blend);
        Ok(Ok(Roll {
            chain: self.chain,
            edge: e,
            off,
            onto,
            far,
            far_reversed,
            sides: vec![s0, s1],
            far_ends: vec![w0, w1],
            trims: u.to_vec(),
            ends: vec![(g0, s0), (g1, s1)],
            at: [v0, v1],
            turned: [false; 2],
            open: [None; 2],
            split: [None; 2],
            arcs: Vec::new(),
            closed: Some((
                blend,
                BlendFace {
                    edges: e.into(),
                    surface,
                    exact: Some(round),
                    ball,
                    proof: None,
                    sampled: None,
                    rails,
                    ends,
                    turned: [None, None],
                    ends_owed: crate::geom::EndSlots::default(),
                    meet: [[None; 2]; 2],
                    against: false,
                    surface_group: [None; 2],
                    moved: 0.0,
                    joints: Vec::new(),
                    pieces: Vec::new(),
                    later: Vec::new(),
                },
            )),
        }))
    }

    /// A closed circular rim rolled off a coaxial cylinder band onto the plane across it
    /// (row `BL36`): the rim of a disc or a hole whose round runs past the wall. The round is
    /// its torus; rail 0 the circle on the kept plane, rail 1 the circle where the torus
    /// crosses the plane across (the strip's closed form in the meridian, swept about the
    /// axis); its seam the ball's arc between them at the rim's vertex. The band (and its
    /// seam edge) is consumed and the far rim is replaced by the crossing.
    fn rim(
        &self,
        planned: &crate::Planned,
        asks: &[BlendAsk],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Rolled {
        let (body, e, off, tol) = (self.body, self.edge, self.off, self.tol);
        let ask = asks
            .get(planned.ask())
            .ok_or_else(|| InsertError::Plan(PlanError::NoEdges { ask: planned.ask() }))?;
        let (Some(r), Section::Circle) = (ask.size.radius(), ask.section) else {
            return Ok(Err(RollWhy::Section));
        };
        let rr = r.mm();
        // the closed form here is a cylinder band's; any other ring ([`ring`]) is rolled
        // over only by the plan's tangent roll ([`crate::tangent_roll`])
        if !matches!(
            body.face(off).map(scx_brep::Face::surface),
            Some(Surface::Cylinder(_))
        ) {
            return Ok(Err(RollWhy::NotPlane { face: off }));
        }
        let BandAt {
            circle: c,
            span,
            v0,
            seam,
            far,
            far_circle: c2,
            z_far,
            w0,
            onto,
            cylinder: cy,
        } = why!(self.band());
        let fr = c.frame();
        let (o, a): (Point3, Vec3) = (fr.origin(), fr.z().into());
        let not_band = RollWhy::NotStrip { face: off };
        // another chain changing these faces comes first or after: not settled
        let on_face = self.body.edge_faces(e).into_iter().find(|f| *f != off);
        for (k, other) in self.plan.chains().iter().enumerate() {
            if k == self.chain {
                continue;
            }
            for link in other.chain().links() {
                let fs = self.body.edge_faces(link.lead());
                if fs
                    .iter()
                    .any(|f| *f == off || *f == onto || Some(*f) == on_face)
                {
                    return Ok(Err(RollWhy::Interacts { chain: k }));
                }
            }
        }
        // the meridian at the rim's middle: the strip's closed forms
        let tm = span.mid();
        let reading = read(body, e, tm, budget, stop)
            .map_err(|cause| InsertError::Plan(PlanError::trace(planned.ask(), cause)))?;
        let (sides, _) = decide_sides(body, e, &reading, rr)
            .map_err(|cause| InsertError::Plan(PlanError::trace(planned.ask(), cause)))?;
        let kon = match reading.faces {
            [x, y] if y == off && x != off => 0,
            [x, y] if x == off && y != off => 1,
            _ => return Ok(Err(not_band)),
        };
        let on = reading.faces.get(kon).copied().unwrap_or(off);
        let p_on = why!(self.plane(on));
        let p3 = why!(self.plane(onto));
        let (n_on, n3): (Vec3, Vec3) = (p_on.frame().z().into(), p3.frame().z().into());
        if !(n_on.cross(a).length() <= 1e-9 && n3.cross(a).length() <= 1e-9) {
            return Ok(Err(RollWhy::NotPlane { face: onto }));
        }
        let [n0, n1] = reading.n;
        let [g0s, g1s] = sides.map(scx_surface::blend::Side::sign);
        let gram = n0.dot(n1);
        let det = 1.0 - gram * gram;
        if !(det.abs() > 1e-12) {
            return Ok(Err(RollWhy::NotExact));
        }
        let alpha = rr * (g0s - gram * g1s) / det;
        let beta = rr * (g1s - gram * g0s) / det;
        let lift = n0 * alpha + n1 * beta;
        let (ft0, ft1) = (lift - n0 * (g0s * rr), lift - n1 * (g1s * rr));
        let pm = c.point(tm);
        let centre = pm + lift;
        let (lift_on, lift_off) = if kon == 0 { (ft0, ft1) } else { (ft1, ft0) };
        let h = (centre - p3.frame().origin()).dot(n3);
        let s2 = rr * rr - h * h;
        if !(s2 > tol * rr) {
            return Ok(Err(RollWhy::NoCrossing));
        }
        // the crossing in the meridian: `B ± w sqrt(r² - h²)`, w the radial way
        let base = centre - n3 * h;
        let du = {
            let d = (pm - o) - a * (pm - o).dot(a);
            a.cross(d)
        };
        let Some(du) = du.normalized() else {
            return Ok(Err(RollWhy::NotExact));
        };
        let w = du.cross(n3);
        let (a_on, a_off) = (lift_on - lift, lift_off - lift);
        let on_arc = |x: Point3| {
            let v = x - centre;
            let (aa, ab, bb) = (a_on.dot(a_on), a_on.dot(a_off), a_off.dot(a_off));
            let (va, vb) = (v.dot(a_on), v.dot(a_off));
            let d = aa * bb - ab * ab;
            let c1 = (va * bb - vb * ab) / d;
            let c2 = (vb * aa - va * ab) / d;
            c1 >= -1e-9 && c2 >= -1e-9
        };
        let roots = [base + w * s2.sqrt(), base - w * s2.sqrt()];
        let hits: Vec<Point3> = roots.into_iter().filter(|x| on_arc(*x)).collect();
        let [x] = hits.as_slice() else {
            return Ok(Err(RollWhy::NoCrossing));
        };
        // (rho, z) about the rim's axis
        let rz = |q: Point3| {
            let d = q - o;
            let z = d.dot(a);
            ((d - a * z).length(), z)
        };
        let (rho_on, z_on) = rz(pm + lift_on);
        let (rho_off, z_off) = rz(pm + lift_off);
        let (rho_x, z_x) = rz(*x);
        let (rho_c, z_c) = rz(centre);
        let rho_e = c.radius().mm();
        if !(rho_on > tol && rho_x > tol && (z_x - z_far).abs() <= 4.0 * tol) {
            return Ok(Err(RollWhy::NoCrossing));
        }
        let ring = |rho: f64, z: f64| -> Result<scx_curve::Circle, RollWhy> {
            let frame =
                scx_num::frame::Frame::new(o + a * z, a, fr.x().into()).ok_or(RollWhy::NotExact)?;
            scx_curve::Circle::new(frame, Length::from_mm(rho), c.sense())
                .map_err(|_| RollWhy::NotExact)
        };
        let c_on = Curve::Circle(why!(ring(rho_on, z_on)));
        let c_off = Curve::Circle(why!(ring(rho_off, z_off)));
        let c_x = Curve::Circle(why!(ring(rho_x, z_x)));
        // the region the roll changes, clear of every other edge of the body
        let rho_lo = rho_e.min(rho_on).min(rho_x);
        let rho_hi = rho_e.max(rho_on).max(rho_x);
        let (z_lo, z_hi) = (z_on.min(z_x), z_on.max(z_x));
        let skip = [Some(e), Some(far), seam];
        for x in body.edges() {
            if skip.contains(&Some(x.id())) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = x.shape() else {
                continue;
            };
            let enters = match curve {
                Curve::Line(l) => seg_enters(
                    [l.point(interval.min()), l.point(interval.max())],
                    (o, a),
                    [rho_lo, rho_hi],
                    [z_lo, z_hi],
                    tol,
                ),
                Curve::Circle(k) => {
                    let d = k.frame().origin() - o;
                    let z = d.dot(a);
                    if !(Vec3::from(k.frame().z()).cross(a).length() <= 1e-9
                        && (d - a * z).length() <= tol)
                    {
                        return Ok(Err(RollWhy::NotLine { edge: x.id() }));
                    }
                    let rho = k.radius().mm();
                    rho > rho_lo + tol && rho < rho_hi - tol && z >= z_lo - tol && z <= z_hi + tol
                }
                _ => return Ok(Err(RollWhy::NotLine { edge: x.id() })),
            };
            if enters {
                return Ok(Err(RollWhy::Blocked { face: onto }));
            }
        }
        // the definition, continued: supports in the order kept, rolled off
        let s_on = Surface::Plane(p_on);
        let s_off = Surface::Cylinder(cy);
        let side = |k: usize| {
            sides
                .get(k)
                .copied()
                .unwrap_or(scx_surface::blend::Side::Front)
        };
        let supports = [
            Support::new(
                Arc::new(s_on.clone()),
                side(kon),
                self.pcurve(&c_on, &s_on, span)?,
            ),
            Support::new(
                Arc::new(s_off.clone()),
                side(1 - kon),
                self.pcurve(&c_off, &s_off, span)?,
            ),
        ];
        let blend = why!(
            Blend::new(
                supports,
                Curve::Circle(c),
                Size::Constant(r),
                Section::Circle
            )
            .map_err(|_| RollWhy::NotExact)
        );
        // a ring torus, or a spindle torus's apple band (row `PF4988`: the ball's centre
        // circle nearer the axis than the ball, the pin's torus of major radius under its
        // minor, as a disc's rim rounded past both its wall and the axis's reach)
        let Some(round) = blend.exact() else {
            return Ok(Err(RollWhy::NotExact));
        };
        let (frame_t, major_t, minor_t) = match &round {
            ExactRound::Torus(t) => (*t.frame(), t.major().mm(), t.minor().mm()),
            ExactRound::Spindle(k) => (*k.frame(), k.major().mm(), k.minor().mm()),
            _ => return Ok(Err(RollWhy::NotExact)),
        };
        let (rho_t, z_t) = rz(frame_t.origin());
        if !(rho_t <= tol
            && (z_t - z_c).abs() <= tol
            && Vec3::from(frame_t.z()).cross(a).length() <= 1e-9
            && (major_t - rho_c).abs() <= tol
            && (minor_t - rr).abs() <= tol)
        {
            return Ok(Err(RollWhy::NotExact));
        }
        let surface = round.surface();
        let s_onto = Surface::Plane(p3);
        let rails = [
            FaceRail {
                face: on,
                on_blend: self.pcurve(&c_on, &surface, span)?,
                on_support: self.pcurve(&c_on, &s_on, span)?,
                curve: c_on,
                over: span,
                closed_form: true,
                bound: Some(0.0),
                pole: false,
            },
            FaceRail {
                face: onto,
                on_blend: self.pcurve(&c_x, &surface, span)?,
                on_support: self.pcurve(&c_x, &s_onto, span)?,
                curve: c_x,
                over: span,
                closed_form: true,
                bound: Some(0.0),
                pole: false,
            },
        ];
        // the seam: the ball's arc at the rim's vertex, from the kept rail to the crossing
        budget.charge(1)?;
        let pv = c.point(span.min());
        let Some(radial) = ((pv - o) - a * (pv - o).dot(a)).normalized() else {
            return Ok(Err(RollWhy::NotExact));
        };
        let at = |rho: f64, z: f64| o + radial * rho + a * z;
        let (bc, f0, f1) = (at(rho_c, z_c), at(rho_on, z_on), at(rho_x, z_x));
        let (va, vb) = (f0 - bc, f1 - bc);
        let angle = scx_num::fmath::atan2(va.cross(vb).length(), va.dot(vb));
        let frame = why!(scx_num::frame::Frame::new(bc, va.cross(vb), va).ok_or(RollWhy::NotExact));
        let arc =
            why!(scx_curve::Circle::new(frame, r, Sense::Forward).map_err(|_| RollWhy::NotExact));
        let over =
            Extent1d::new(0.0, angle).ok_or_else(|| self.geom(GeomError::Empty { edge: e }))?;
        let curve = Curve::Circle(arc);
        let rib = Rib {
            grown: None,
            on_blend: self.pcurve(&curve, &surface, over)?,
            curve,
            over,
            on_face: None,
            sampled: None,
            stands: None,
            standoff: None,
            corner: None,
        };
        let far_reversed = turn(&c2).dot(turn(&c)) < 0.0;
        let ball = crate::turn::circle_of(&blend);
        Ok(Ok(Roll {
            chain: self.chain,
            edge: e,
            off,
            onto,
            far,
            far_reversed,
            sides: seam.into_iter().collect(),
            far_ends: vec![w0],
            trims: Vec::new(),
            ends: Vec::new(),
            at: [v0, v0],
            turned: [false; 2],
            open: [None; 2],
            split: [None; 2],
            arcs: Vec::new(),
            closed: Some((
                blend,
                BlendFace {
                    edges: e.into(),
                    surface,
                    exact: Some(round),
                    ball,
                    proof: None,
                    sampled: None,
                    rails,
                    ends: [
                        FaceEnd::Join {
                            vertex: v0,
                            rib: rib.clone(),
                        },
                        FaceEnd::Join { vertex: v0, rib },
                    ],
                    turned: [None, None],
                    ends_owed: crate::geom::EndSlots::default(),
                    meet: [[None; 2]; 2],
                    against: false,
                    surface_group: [None; 2],
                    moved: 0.0,
                    joints: Vec::new(),
                    pieces: Vec::new(),
                    later: Vec::new(),
                },
            )),
        }))
    }

    /// The band the closed rim `edge` rolls off (row `BL36`): `off` is a cylinder about the
    /// rim's axis of its radius, bounded by the rim, one far rim (a closed circle on the same
    /// axis and radius) and at most a seam line from the rim's vertex to the far rim's.
    fn band(&self) -> Result<BandAt, RollWhy> {
        let (body, e, off, tol) = (self.body, self.edge, self.off, self.tol);
        let (c, span) = self.circle(e)?;
        let [v0, _] = self.ends(e)?;
        let fr = c.frame();
        let (o, a): (Point3, Vec3) = (fr.origin(), fr.z().into());
        let not_band = RollWhy::NotStrip { face: off };
        let Some(Surface::Cylinder(cy)) = body.face(off).map(scx_brep::Face::surface) else {
            return Err(RollWhy::NotPlane { face: off });
        };
        let cylinder = *cy;
        let cz: Vec3 = cylinder.frame().z().into();
        let co = cylinder.frame().origin() - o;
        if !((cylinder.radius().mm() - c.radius().mm()).abs() <= tol
            && cz.cross(a).length() <= 1e-9
            && (co - a * co.dot(a)).length() <= tol)
        {
            return Err(not_band);
        }
        let mut far = None;
        let mut seam = None;
        for x in self.face_edges(off).into_iter().filter(|x| *x != e) {
            match body.edge(x).map(scx_brep::Edge::shape) {
                Some(EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }) if seam.is_none() => seam = Some(x),
                Some(EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }) if far.is_none() => far = Some(x),
                _ => return Err(not_band),
            }
        }
        let far = far.ok_or(not_band)?;
        let (c2, _) = self.circle(far)?;
        let f2 = c2.frame();
        let d2 = f2.origin() - o;
        let z_far = d2.dot(a);
        // a cylinder's far rim is of the rim's radius
        if !((c2.radius().mm() - c.radius().mm()).abs() <= tol
            && Vec3::from(f2.z()).cross(a).length() <= 1e-9
            && (d2 - a * z_far).length() <= tol)
        {
            return Err(not_band);
        }
        let [w0, w1] = self.ends(far)?;
        if w0 != w1 {
            return Err(not_band);
        }
        if let Some(s) = seam
            && !(self
                .ends(s)
                .is_ok_and(|x| x.contains(&v0) && x.contains(&w0)))
        {
            return Err(not_band);
        }
        let onto = self
            .body
            .edge_faces(far)
            .into_iter()
            .find(|f| *f != off)
            .ok_or(not_band)?;
        Ok(BandAt {
            circle: c,
            span,
            v0,
            seam,
            far,
            far_circle: c2,
            z_far,
            w0,
            onto,
            cylinder,
        })
    }

    fn circle(&self, e: EdgeId) -> Result<(scx_curve::Circle, Extent1d), RollWhy> {
        match self.body.edge(e).map(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            }) => Ok((*c, *interval)),
            _ => Err(RollWhy::NotLine { edge: e }),
        }
    }

    /// Refused unless the convex quad `quad` on face `f` (normal `n`) is crossed by no edge
    /// of `f` but `skip`, which must all be lines; touching its boundary is no crossing.
    fn clear_of(
        &self,
        f: FaceId,
        n: Vec3,
        quad: [Point3; 4],
        skip: &[EdgeId],
    ) -> Result<(), RollWhy> {
        let blocked = RollWhy::Blocked { face: f };
        let m = convex_inward(quad, n).ok_or(blocked)?;
        for x in self.face_edges(f) {
            if skip.contains(&x) {
                continue;
            }
            let [a, b] = self.segment(x)?;
            if crosses(&quad, &m, a, b, self.tol) {
                return Err(blocked);
            }
        }
        Ok(())
    }

    /// Refused unless `p` lies on line edge `x` from its end `v` (past its far end is not
    /// allowed; before `v` only where `run_on`), not at `v`.
    fn lies_on(
        &self,
        x: EdgeId,
        v: VertexId,
        p: Point3,
        run_on: bool,
        f: FaceId,
    ) -> Result<(), RollWhy> {
        let blocked = RollWhy::Blocked { face: f };
        let [a, b] = self.segment(x)?;
        let ends = self.ends(x)?;
        let (from, to) = if ends.first() == Some(&v) {
            (a, b)
        } else {
            (b, a)
        };
        let d = to - from;
        let len2 = d.dot(d);
        let lam = (p - from).dot(d) / len2;
        let off_line = (from + d * lam - p).length();
        let eps = self.tol / len2.sqrt();
        let along = if run_on {
            lam.abs() > eps && lam < 1.0 - eps
        } else {
            lam > eps && lam < 1.0 - eps
        };
        if along && off_line <= 4.0 * self.tol {
            Ok(())
        } else {
            Err(blocked)
        }
    }

    /// The round cut by end face `g`: the closed-form piece through `ends`, between them.
    fn cut(
        &self,
        surface: &Surface,
        rails: &[FaceRail; 2],
        g: FaceId,
        ends: [Point3; 2],
    ) -> Result<Rib, InsertError> {
        let general = self.geom(GeomError::RibNeedsGeneral {
            edge: self.edge,
            face: g,
        });
        let face = self.body.face(g).ok_or_else(|| general.clone())?;
        let gs = face.surface();
        let Surface::Plane(gp) = gs else {
            return Err(general);
        };
        // the end face's box and the new ends on it (a run-on end lies outside the face)
        let fr = gp.frame();
        let uv = |p: Point3| {
            let d = p - fr.origin();
            Point2::new(d.dot(fr.x().into()), d.dot(fr.y().into()))
        };
        let mut pts: Vec<Point2> = ends.iter().map(|p| uv(*p)).collect();
        if let Some(b) = face.uv_box() {
            let (x, y) = (b.x_interval(), b.y_interval());
            pts.push(Point2::new(x.min(), y.min()));
            pts.push(Point2::new(x.max(), y.max()));
        }
        let fe = Extent2d::hull(pts)
            .and_then(|b| padded(&b))
            .ok_or_else(|| general.clone())?;
        let mut on = Vec::with_capacity(6);
        for r in rails {
            let o = r.over();
            for t in [o.min(), o.mid(), o.max()] {
                on.push(r.on_blend().point(t));
            }
        }
        let re = Extent2d::hull(on)
            .and_then(|b| padded(&b))
            .ok_or_else(|| general.clone())?;
        let reach = 4.0 * self.tol;
        let Closed::Solved(Intersection::Pieces { curves, .. }) =
            analytic::intersect(surface, &re, gs, &fe, [Accuracy::ZERO; 2], self.res)
        else {
            return Err(general);
        };
        for piece in curves {
            // A near pair's curve is no section to the zone, and a rib records no distance.
            if piece.near > Length::ZERO {
                continue;
            }
            let feet = ends.map(|q| piece.curve.invert(q, None).ok().map(|i| *i.foot()));
            let [Some(a), Some(b)] = feet else { continue };
            if !(a.distance <= reach && b.distance <= reach) {
                continue;
            }
            let (ta, mut tb) = (a.at, b.at);
            if matches!(piece.curve, Curve::Circle(_) | Curve::Ellipse(_)) {
                let tau = core::f64::consts::TAU;
                while tb - ta > 0.5 * tau {
                    tb -= tau;
                }
                while ta - tb > 0.5 * tau {
                    tb += tau;
                }
            }
            let Some(over) = Extent1d::new(ta.min(tb), ta.max(tb)).filter(|x| x.length() > 0.0)
            else {
                continue;
            };
            let on_blend = self.pcurve(&piece.curve, surface, over)?;
            let on_face = self.pcurve(&piece.curve, gs, over)?;
            return Ok(Rib {
                grown: None,
                curve: piece.curve,
                over,
                on_blend,
                on_face: Some(on_face),
                sampled: None,
                stands: None,
                standoff: None,
                corner: None,
            });
        }
        Err(general)
    }
}

impl At<'_> {
    /// Where the round of the strip crosses the plane across it (the plane case of
    /// [`At::roll`]): `B ± w sqrt(r² - h²)`, the root on the ball's arc between its feet,
    /// and the plane's normal.
    #[allow(clippy::too_many_arguments)]
    fn plane_crossing(
        &self,
        onto: FaceId,
        off: FaceId,
        axis: Point3,
        du: Vec3,
        pm: Point3,
        lift: Vec3,
        [lift_on, lift_off]: [Vec3; 2],
        l: &Line,
    ) -> Result<(Line, Vec3), RollWhy> {
        let rr = (lift_on - lift).length();
        let tol = self.tol;
        let p3 = self.plane(onto)?;
        let n3: Vec3 = p3.frame().z().into();
        let q3 = p3.frame().origin();
        if !(n3.dot(du).abs() <= 1e-9) {
            return Err(RollWhy::NotStrip { face: off });
        }
        let h = (axis - q3).dot(n3);
        let s2 = rr * rr - h * h;
        if !(s2 > tol * rr) {
            return Err(RollWhy::NoCrossing);
        }
        let base = axis - n3 * h;
        let w = du.cross(n3);
        let (a_on, a_off) = (lift_on - lift, lift_off - lift);
        let on_arc = |x: Point3| {
            let v = x - axis;
            let (aa, ab, bb) = (a_on.dot(a_on), a_on.dot(a_off), a_off.dot(a_off));
            let (va, vb) = (v.dot(a_on), v.dot(a_off));
            let d = aa * bb - ab * ab;
            let c1 = (va * bb - vb * ab) / d;
            let c2 = (vb * aa - va * ab) / d;
            c1 >= -1e-9 && c2 >= -1e-9
        };
        let roots = [base + w * s2.sqrt(), base - w * s2.sqrt()];
        let hits: Vec<Point3> = roots.into_iter().filter(|x| on_arc(*x)).collect();
        let [x] = hits.as_slice() else {
            return Err(RollWhy::NoCrossing);
        };
        let cross =
            Line::new(l.origin() + (*x - pm), l.direction()).map_err(|_| RollWhy::NotExact)?;
        Ok((cross, n3))
    }
}

/// Each side's inward normal of the convex quad `q` in the plane of normal `n`, or `None`
/// where it is not convex (or folds to a line).
fn convex_inward(q: [Point3; 4], n: Vec3) -> Option<[Vec3; 4]> {
    let [a, b, c, d] = q;
    let sides = [b - a, c - b, d - c, a - d];
    let [s0, s1, s2, s3] = sides;
    let turns = [s0.cross(s1), s1.cross(s2), s2.cross(s3), s3.cross(s0)].map(|t| t.dot(n));
    let sign = if turns.iter().all(|t| *t > 0.0) {
        1.0
    } else if turns.iter().all(|t| *t < 0.0) {
        -1.0
    } else {
        return None;
    };
    Some(sides.map(|s| n.cross(s) * sign))
}

/// Whether segment `a b` runs into the open quad `q` (inward normals `m`) deeper than `tol`
/// (Cyrus-Beck clipping).
fn crosses(q: &[Point3; 4], m: &[Vec3; 4], a: Point3, b: Point3, tol: f64) -> bool {
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    let d = b - a;
    for (qk, mk) in q.iter().zip(m) {
        let margin = tol * mk.length();
        let num = mk.dot(a - *qk) - margin;
        let den = mk.dot(d);
        if den == 0.0 {
            if num <= 0.0 {
                return false;
            }
            continue;
        }
        let at = -num / den;
        if den > 0.0 {
            lo = lo.max(at);
        } else {
            hi = hi.min(at);
        }
        if lo >= hi {
            return false;
        }
    }
    lo < hi
}

/// The ring the closed rim `rim` (one edge or several) bounds with the closed edge `far`, for a
/// traced roll: a face of those edges, and of one seam between them if it is cut. Read from the
/// topology alone, so the ring may be of any surface: a wall (row `PF1272`), a flat ring (row
/// `PF1919`, the pin's #26154: a shaft's shoulder rounded past the ring an inner round
/// leaves), an earlier round (row `PF11236`). What the roll needs of the shapes is decided
/// before ([`crate::tangent_roll`]: the ball is off the ring all along) and by the trace on
/// the face across.
///
/// Each use of the face is paid for twice and each arc twice more, a face that is no ring's as far as
/// it was read, and the stop is read at each.
fn ring(
    at: &At<'_>,
    rim: &BTreeSet<EdgeId>,
    far: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<RingAt, RollWhy>, InsertError> {
    let not_ring = RollWhy::NotStrip { face: at.off };
    let face = why!(at.body.face(at.off).ok_or(not_ring));
    let [w0, w1] = why!(at.ends(far));
    if w0 != w1 {
        return Ok(Err(not_ring));
    }
    // the rim's uses as the face runs round them, each with the vertices it runs between, each edge
    // once and from where the one before it ends; and the far rim's one use
    let mut near: Vec<(EdgeId, Sense, [VertexId; 2])> = Vec::new();
    let mut once = BTreeSet::new();
    let mut across = None;
    let mut seam = None;
    for l in face.loops() {
        // each use, and whether it is of the rim; the first of the rim after another edge's
        let mut uses: Vec<(EdgeId, Sense, bool)> = Vec::new();
        let mut first = None;
        for u in l.uses() {
            budget.charge(1)?;
            stop.check()?;
            let x = u.edge().id();
            let of_rim = rim.contains(&x);
            if of_rim && first.is_none() && uses.last().is_some_and(|w| !w.2) {
                first = Some(uses.len());
            }
            uses.push((x, u.sense(), of_rim));
        }
        // (the loop's own first use, where it starts with the rim or the rim is all of it)
        let whole = |k: Option<&(EdgeId, Sense, bool)>| k.is_some_and(|w| w.2);
        if whole(uses.first()) && !whole(uses.last()) {
            first = Some(0);
        }
        let first = first.unwrap_or(0);
        for &(x, sense, of_rim) in uses.iter().skip(first).chain(uses.iter().take(first)) {
            budget.charge(1)?;
            stop.check()?;
            let [a, b] = why!(at.ends(x));
            if of_rim {
                let ends = match sense {
                    Sense::Forward => [a, b],
                    Sense::Reversed => [b, a],
                };
                let joined = near.last().is_none_or(|p| p.2[1] == ends[0]);
                if !(joined && once.insert(x)) {
                    return Ok(Err(not_ring));
                }
                near.push((x, sense, ends));
            } else if x == far {
                if across.replace(sense).is_some() {
                    return Ok(Err(not_ring));
                }
            } else if seam.replace((x, [a, b])).is_some_and(|(y, _)| y != x) {
                return Ok(Err(not_ring));
            }
        }
    }
    let across = why!(across.ok_or(not_ring));
    // each of the rim's edges (they are its own, and none came twice), and round to the start
    let n = near.len();
    let closed = near.first().zip(near.last());
    if n != rim.len() || closed.is_none_or(|(p, q)| q.2[1] != p.2[0]) {
        return Ok(Err(not_ring));
    }
    // the rim's vertex the far one's goes with: the seam's other end, or the nearest; the arcs
    // are taken from there
    let other = match seam {
        Some((_, [a, b])) if a == w0 => Some(b),
        Some((_, [a, b])) if b == w0 => Some(a),
        Some(_) => return Ok(Err(not_ring)),
        None => None,
    };
    let w = why!(at.point(w0));
    let mut start: Option<(f64, usize, VertexId)> = None;
    for (k, &(_, _, [v, _])) in near.iter().enumerate() {
        budget.charge(1)?;
        stop.check()?;
        let d = match other {
            Some(o) if o != v => continue,
            Some(_) => 0.0,
            None => (why!(at.point(v)) - w).length(),
        };
        if start.is_none_or(|(least, ..)| d < least) {
            start = Some((d, k, v));
        }
    }
    let (_, start, v0) = why!(start.ok_or(not_ring));
    // the face runs round its two rims opposite ways, so an arc and the far rim run alike
    // where one is used forward and the other back; the far rim's pieces, counted along it
    // from `w0`, come in the arcs' order where it is used back
    let mut arcs = Vec::with_capacity(n);
    let round = near.iter().skip(start).chain(near.iter().take(start));
    for (k, &(edge, sense, _)) in round.enumerate() {
        budget.charge(1)?;
        stop.check()?;
        arcs.push(RimArc {
            edge,
            piece: match across {
                Sense::Reversed => k,
                Sense::Forward => n - 1 - k,
            },
            far_reversed: sense == across,
        });
    }
    let far_reversed = arcs.first().is_some_and(|a| a.far_reversed);
    Ok(Ok(RingAt {
        v0,
        w0,
        seam: seam.map(|x| x.0),
        far_reversed,
        // one arc takes the far rim whole
        arcs: if n > 1 { arcs } else { Vec::new() },
    }))
}

/// The way a circle runs about its frame's axis.
fn turn(c: &scx_curve::Circle) -> Vec3 {
    let z: Vec3 = c.frame().z().into();
    match c.sense() {
        Sense::Forward => z,
        Sense::Reversed => -z,
    }
}

/// Whether segment `ends` enters the open annulus `rho` in `(lo, hi)` about the axis
/// `(o, a)` (`a` unit) within the closed slab `z` in `[z_lo, z_hi]`, each by `tol`. Along a
/// line `z` is linear and the radial offset `r0 + s dr` is too, so `rho` is least at the
/// clamped foot `s = -(r0 . dr) / |dr|²` and most at an end of the piece in the slab.
fn seg_enters(
    ends: [Point3; 2],
    (o, a): (Point3, Vec3),
    [lo, hi]: [f64; 2],
    [z_lo, z_hi]: [f64; 2],
    tol: f64,
) -> bool {
    let [p, q] = ends;
    let (d0, dd) = (p - o, q - p);
    let (z0, dz) = (d0.dot(a), dd.dot(a));
    let (r0, dr) = (d0 - a * z0, dd - a * dz);
    let (mut s0, mut s1) = (0.0_f64, 1.0_f64);
    if dz.abs() <= f64::EPSILON {
        if z0 < z_lo - tol || z0 > z_hi + tol {
            return false;
        }
    } else {
        let (a0, a1) = ((z_lo - tol - z0) / dz, (z_hi + tol - z0) / dz);
        s0 = s0.max(a0.min(a1));
        s1 = s1.min(a0.max(a1));
        if s0 > s1 {
            return false;
        }
    }
    let rho = |s: f64| (r0 + dr * s).length();
    let dd2 = dr.dot(dr);
    let foot = if dd2 > 0.0 {
        (-r0.dot(dr) / dd2).clamp(s0, s1)
    } else {
        s0
    };
    let most = rho(s0).max(rho(s1));
    let least = rho(foot).min(rho(s0)).min(rho(s1));
    most > lo + tol && least < hi - tol
}

impl scx_brep::Located for NoRoomWhy {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::OverflowWithGlobalMerge { vertex } => vertex.loci(),
            Self::ConcaveOverflow => Vec::new(),
        }
    }
}

impl scx_brep::Located for RollWhy {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotPlane { face }
            | Self::NarrowEnd { face }
            | Self::AcrossSeams {
                held: SeamsHeld::Meets { face, .. } | SeamsHeld::Off { face },
            }
            | Self::TracedWall { face }
            | Self::NetRing { face }
            | Self::PartedEnd { face }
            | Self::NotStrip { face }
            | Self::Blocked { face }
            | Self::Leans { face }
            | Self::Level { face }
            | Self::Folds { face }
            | Self::Outgrown { face, .. }
            | Self::OffFace { face } => face.loci(),
            Self::ConeWall { face, cause } => [face.loci(), cause.loci()].concat(),
            Self::RunsOff { face, onto, .. } => {
                [face.loci(), onto.map_or_else(Vec::new, |g| g.loci())].concat()
            }
            Self::NotLine { edge }
            | Self::CreaseAhead { edge }
            | Self::FarEdge { edge }
            | Self::WallFoot { edge }
            | Self::PastFoot { edge }
            | Self::Short { edge }
            | Self::RunsInto { edge }
            | Self::PastAxis { edge }
            | Self::ReachUndecided { edge }
            | Self::BesideUndecided { edge }
            | Self::Rollover { edge }
            | Self::Loose { edge }
            | Self::KeepsNothing { edge } => edge.loci(),
            Self::LensUnresolved { edge, other } => [edge.loci(), other.loci()].concat(),
            Self::Crowded { vertex }
            | Self::Corner { vertex }
            | Self::NotMirror { vertex }
            | Self::Cap { vertex }
            | Self::EndUnread { vertex }
            | Self::TouchUncut { vertex } => vertex.loci(),
            Self::StripBelowResolution { edge, strip, .. } => [edge.loci(), strip.loci()].concat(),
            Self::Partway
            | Self::Chain
            | Self::AcrossSeams { .. }
            | Self::Concave
            | Self::NoCrossing
            | Self::Interacts { .. }
            | Self::NotExact
            | Self::CornerApart
            | Self::Section => Vec::new(),
        }
    }
}

impl scx_brep::Located for WallCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Folds { centre, .. } => centre.loci(),
        }
    }
}
