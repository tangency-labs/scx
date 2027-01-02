// Written for solidcorex. Apache-2.0.
//! Corners (row `BL9`; research 80 §5.6, R11-R17): [`classify`] routes every planned corner
//! to the builder that takes it, [`setbacks`] gives the setback distances along each round
//! at a corner in closed form, and the corner solves (crate-private) trim the rounds at a
//! mitre or a ball and give the ribs and faces they meet on.
//!
//! **Routes.** [`classify`] is total: an exhaustive match on the plan's [`CornerKind`], with
//! no arm that refuses. A corner is [`CornerRoute::Built`] where this row builds it: an end
//! cut by one end face at a vertex of three edges, a plain join, a turn of two equal plane
//! rounds meeting on one sharp edge (a mitre: the two cylinders meet on their bisector plane,
//! in one ellipse), and three equal plane rounds of one convexity meeting at a vertex of
//! three edges (a ball: the sphere of the same radius about the point the three axes meet,
//! the zero-setback case; or, where two equal rounds `r` meet a larger round `R >= 2 r`
//! square to both, a suitcase corner: the torus the small ball sweeps about the large round's
//! axis, row `BL13`; or four or more equal plane rounds of one convexity at a vertex of no
//! other edge whose supports one ball touches, row `BL29b`, the shrunk solid's corner a
//! point, where without one ball the corner splits and goes to the setback vertex blend
//! (`BL29c`); or three equal rounds beside faces of which one or more is a cylinder, a cone or
//! a sphere, on the ball that touches all three, row `PF898`), and a corner where rounds of both convexities meet, built in two
//! passes, the concave rounds first and the convex ones on that body (row `BL11`: each
//! pass's corners are of one convexity, and the convex round ends on the fillet's tangent
//! line, an end or a smooth end the passes build in closed form). A corner the vertex blend
//! fills (row `BL14d`) is [`CornerRoute::ViaSetback`], with why it cannot take a closed form
//! ([`SetbackWhy`]). A corner another row builds without a setback is
//! [`CornerRoute::Unsupported`] with that row (`BL10`: ends that run out, and smooth ends
//! other than the plane round along a line, whose plane cap is built here; `BL12`: a cliff
//! other than two concave rounds run on onto plane cliffs meeting on a
//! line in their shared support, which is built here;
//! `BL22b`: a chord's or a chamfer's corner off the closed forms `BL15` and `BL22` build,
//! the mitre of two, the facet and the apex of three or more). A corner where a
//! round sized by a law or a chord width ([`SetbackWhy::SizeNotRadius`]) or a Smooth or Conic
//! round ([`SetbackWhy::Section`]) meets is the vertex blend's: a law's rail tilts by its
//! slope and its surface is the net's, so no sphere or bisector plane meets it tangentially
//! (research 80 `BL17c`). But two rounds by a width, or by two distances, that turn there run on to
//! their mitre (row `PF12367`), and a width between faces at one angle is read as its radius before
//! any corner is classified ([`crate::by_radius`]). Blends of both convexities whose rails cross across a cusp before
//! the corner are [`CornerRoute::RailsCross`], refused by that cause.
//!
//! **Setbacks.** For a corner of plane rounds on line edges, each round's rail lies
//! `r cot(φ/2)` into each face (`φ` the wedge the round sits in). On a face between round `i`
//! and edge `j` (a round or a sharp edge, whose rail is zero) at angle `θ`, the least
//! distance along `i` at which `i`'s section clears `j`'s rail is
//! `(rail_j + rail_i cos θ) / sin θ`; the default is `max(1.5 r, least + r/4)`, the
//! distances measured on the app's three-edge corners (research 80, `BL21`). An asked
//! [`SetBack`] overrides the default and is refused below the least, and past the edge's
//! room: its length less the far end's claim (the setback asked there, else the far corner's
//! own least, where its rails cut the round) and a margin of a thousand edge tolerances.
//!
//! Any size the trace takes has rails at the wedge (`BL17c`): a ball's `r cot(φ/2)` (any
//! section of radius `r`), a chord width's `w / 2 sin(φ/2)`, a chamfer's own setbacks per
//! face. A linear law's rail is a straight line `ρ(x) = α + β x` in each face, and the rails
//! of `i` and `j` meet where `x (sin θ - β_i cos θ - β_j cos θ - β_i β_j sin θ) =
//! α_j + α_i cos θ + β_j α_i sin θ`, closed form; rails that run apart never clear
//! ([`SetbackError::NeverClears`]), and a law that is not linear has no straight rail
//! ([`SetbackError::LawNotLinear`]). The default's `r` is the round's radius at the vertex.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

mod across;
pub(crate) mod bevel_rim;
pub(crate) mod curved;
pub(crate) mod curved_rim;
mod hang;
pub(crate) mod leaning_rim;
pub(crate) mod quadric_ball;
pub(crate) mod saddle;
mod support_ball;
mod swept;
pub(crate) mod used_up_edge;

use core::cmp::Ordering;
use core::convert::Infallible;
use core::f64::consts::{FRAC_PI_2, TAU};
use core::fmt;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_bodyq::BodyqError;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, ShellId, UseGeom, VertexId};
use scx_curve::{Circle, Curve, Curve2, Ellipse, Line, Line2};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Basis, Owed, Proofs, Recorded};
use scx_num::error::ErrorKind;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_ssi::SsiError;
use scx_surface::blend::{ExactRound, Measure, NetFit, Section};
use scx_surface::{Aim, PcurveError, Plane, Sphere, Surface, curve_surface_gap, pcurve_of};

pub use swept::SweptRefusal;
pub(crate) use swept::out_of_reach;
pub(crate) use swept::swept_turn;

use crate::flat::Halt;
use crate::made_corner::CornerShape;
use crate::mixed::MixedError;
use crate::pole_fault::over_pole;
use crate::retried::Retried;
use crate::rib_march::Miss;
use crate::size::{Chamfer, Size, SizeError};
use crate::{
    Bend, BlendAsk, BlendFace, Corner, CornerKind, EndKind, FaceEnd, FaceRail, JoinKind, Overflow,
    Plan, Rib,
};
use crate::{PlanError, Run, TraceEnd, TraceError};

/// How a turn of two rounds is built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TurnKind {
    /// The two rounds meet on their bisector plane; two chords or chamfers, on the line their
    /// planes meet in (row `BL15`).
    Mitre,
    /// The two rounds end apart, each on its own free cap square to its edge, the caps
    /// meeting on the one edge their supports share at the vertex: an opening in their
    /// shared floor starts at the vertex (row `BL38b`, the pin's separate ends).
    Apart,
    /// Two equal rounds end on their sections through the sharp side edge, and the corner
    /// is the end section revolved about that edge: a horn torus G1 to both rounds and to
    /// their shared face (row `PT8b`, the pin's Swept turn; [`TurnChoice`]).
    Swept,
}

impl fmt::Display for TurnKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Mitre => "a mitre turn",
            Self::Apart => "a turn of rounds ending apart",
            Self::Swept => "a swept turn",
        })
    }
}

/// How a turn of two rounds is asked to be built (the pin's `TurnChoice`, row `PT8b`).
///
/// The default is [`TurnChoice::Auto`] (row `PF505`), the rolling ball's corner: where the
/// side edge and the rounds differ in convexity (a convex top's rounds across an L prism's
/// concave upright edge, a boss base's concave rounds about its convex upright edge) the ball
/// swings round the edge and the corner is the swept turn's horn torus, which the mitre on
/// the bisector plane misses (gouging past the ball, or filling short of it). Where they
/// agree no ball passes the edge and the mitre is the corner. The pin's default is the
/// mitre everywhere.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum TurnChoice {
    /// The mitre, or whatever closed form or fill the turn routes to without the choice.
    Mitre,
    /// The swept turn ([`TurnKind::Swept`]); a turn it does not build is refused by why
    /// ([`SweptRefusal`]).
    Swept,
    /// The swept turn where it is built, else as [`TurnChoice::Mitre`] (the default). A turn
    /// with a setback asked at its vertex, along a round or its sharp edge, takes the setback
    /// fill where that setback can be honoured (its hole is laid out: the setback within its
    /// least and its room, the sharp edge long enough), as the mitre does with it; where it
    /// cannot, the turn is as without the setback, swept where that is built, and the setback
    /// is named ([`NotHonoured::SetbackAtSweptTurn`](scx_brep::op::NotHonoured)), not refused
    /// (row `PF3149`).
    #[default]
    Auto,
    /// Every turn [`TurnChoice::Mitre`]; only where that blend is refused (a size too large
    /// included) is it built again on the untouched body with [`TurnChoice::Auto`]'s turns
    /// (the pin's `Turn::MitreFirst`, #27140, row `PF2086`; [`crate::blend_with`]). That second
    /// run is the pin's own retry, recorded owing
    /// [`Owed::PinRetry`](scx_num::cert::Owed::PinRetry). Where both are refused the refusal is
    /// the mitre's, or of two [`InsertError::TooLarge`](crate::InsertError::TooLarge) the one
    /// whose `fits` is larger. Blends that are not all rounds are mitred. A corner reading this
    /// choice reads it as the mitre, but for the setback corner style, which takes the turn as
    /// under [`TurnChoice::Auto`] (row `PF5594`).
    MitreFirst,
}

impl TurnChoice {
    /// The pin's tie order between choices of one group (`resolve_turn_choice`,
    /// `EdgeEndTurns::max_turn`): `Mitre < MitreFirst < Auto < Swept`.
    const fn rank(self) -> u8 {
        match self {
            Self::Mitre => 0,
            Self::MitreFirst => 1,
            Self::Auto => 2,
            Self::Swept => 3,
        }
    }

    /// This choice with [`TurnChoice::MitreFirst`] made `to` (the pin's `mitre_first_as`).
    const fn mitre_first_as(self, to: Self) -> Self {
        match self {
            Self::MitreFirst => to,
            t => t,
        }
    }
}

/// One asked edge's turn rule when one blend re-runs edges from several earlier operations
/// together (the pin's `EdgeTurn`, `blend_with_turns`, row `PF1268`): at a turn of two rounds,
/// the corner takes the [`TurnChoice`] of whichever blended edge meeting there carries the
/// highest `group`, ties going `Mitre < Auto < Swept`. So earlier rounds keep their own
/// choice at the corners they formed, and corners formed by or meeting a later group take
/// that group's. A turn none of whose edges has a rule takes [`BlendOptions::turn`].
///
/// A rule may hold at one end of its edge only ([`EdgeTurn::vertex`], the pin's
/// `EdgeEndTurns`): where the blend first takes out the splits between two asked edges and
/// joins them into one ([`crate::own_splits`], the pin's `without_splits_with_ends`), each end of
/// the joined edge keeps the rule of the asked edge it was the end of.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EdgeTurn {
    /// The asked edge.
    pub edge: EdgeId,
    /// How the turns this edge's group owns are built.
    pub turn: TurnChoice,
    /// The chronological precedence group: higher wins where two groups meet at one turn.
    pub group: u32,
    /// The end of the edge the rule holds at; `None`: both ends.
    pub vertex: Option<VertexId>,
}

impl EdgeTurn {
    /// The rule `turn` in `group` at both ends of `edge`.
    #[must_use]
    pub const fn new(edge: EdgeId, turn: TurnChoice, group: u32) -> Self {
        Self {
            edge,
            turn,
            group,
            vertex: None,
        }
    }
}

/// How three or more chords or chamfers meeting at a corner are built (rows `BL15`,
/// `BL22`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum ChamferCorner {
    /// Each chamfer's plane runs on until it meets the others: the corner is the polyhedron
    /// the chamfers' planes cut, each face ending on a chain of ridges with its neighbours
    /// (one apex for three, row `BL22` for any number).
    #[default]
    Mitre,
    /// The plane through the points where the chamfers' rails cross on the supports: a
    /// polygon at the corner, each chamfer ending on one straight edge of it. Four or more
    /// chamfers take it only where their crossings lie on one plane.
    Facet,
}

/// What two chamfers on both edges of a flat leave where together they are wider than it: a ridge
/// where the two meet, or one plane in place of the flat (row `PF8849`, Brett D159 12-25).
/// Chamfers that both fit on the flat are two chamfers either way, and rounds do not read it: they
/// go on as one round across the corner.
///
/// A new chamfer is a ridge. **A caller replaying a saved design must set it**, and write it with
/// every design it saves: a file without it says nothing by itself. Designs saved on scx before the
/// choice existed were built with one plane, designs saved on solidcore with the ridge.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum ChamfersMeet {
    /// Each chamfer stands as asked and the two meet in a ridge, at every size and every lean of
    /// the faces beside the flat (solidcore's body). A chamfer so large that it leaves
    /// nothing of the other at one end is refused as too large, naming that size, though between
    /// edges that are not parallel some of the other would be left at its far end.
    #[default]
    Ridge,
    /// One plane in place of the flat and both its edges, set back the size asked from the flat's
    /// own edges, where the sizes are equal and the faces beside the flat meet in a corner over it
    /// (row `PF4028`). Where those faces are parallel there is no such corner, and equal chamfers
    /// leave the ridge.
    OnePlane,
}

impl ChamfersMeet {
    /// Whether this is [`ChamfersMeet::Ridge`].
    #[must_use]
    pub const fn is_ridge(&self) -> bool {
        matches!(self, Self::Ridge)
    }
}

/// How the corner of a filling (concave) and a cutting (convex) chamfer made in one blend is
/// closed where the vertex's one other edge stays sharp (row `PF7424`, Brett D127 12-23). Both
/// give a proper solid; chamfers made one after another are not read by it.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum MixedChamfers {
    /// The fill is made first and the cut runs through it: no new face, and the cut's bevel
    /// stops on the fill's.
    #[default]
    FillFirst,
    /// One flat face through the points where the two bevels end, so both reach the sharp
    /// edge's line (the pin's corner, #23136, #35872), where it fits
    /// (`crate::mixed::chamfer_pair`). Where it does not, the corner is built as
    /// [`MixedChamfers::FillFirst`] and a warning names its vertex and why
    /// ([`NotHonoured::FlatChamferCorner`](scx_brep::op::NotHonoured::FlatChamferCorner)).
    Flat,
}

impl MixedChamfers {
    /// Whether this is [`MixedChamfers::FillFirst`], the default (a saved form's
    /// `skip_serializing_if`).
    #[must_use]
    pub const fn is_fill_first(&self) -> bool {
        matches!(self, Self::FillFirst)
    }
}

/// The event a corner is, as its builder names it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CornerEvent {
    /// One chain ends.
    End(EndKind),
    /// Two faces of one chain, or two chains running on into each other.
    Join(JoinKind),
    /// Two rounds of one convexity turn at a vertex with one sharp edge.
    Turn(TurnKind),
    /// Three rounds of one convexity meet at a ball: three equal rounds on a sphere, or two
    /// equal rounds and a larger one square to both on a torus (a suitcase corner, row
    /// `BL13`); or four or more equal rounds whose supports one ball touches, on its sphere
    /// (row `BL29b`; where none does, the corner splits and the setback vertex blend fills
    /// it, row `BL29c`). The
    /// one builder reads which from the rounds' radii.
    Ball,
    /// Rounds of both convexities meet: built concave first (row `BL11`).
    Mixed,
    /// Three or more chords or chamfers meet on the plane through their rails' crossings
    /// ([`ChamferCorner::Facet`], rows `BL15`, `BL22`).
    Facet,
    /// Three or more chords or chamfers run on until their planes meet
    /// ([`ChamferCorner::Mitre`], row `BL22`).
    Apex,
    /// Rounds meet where no closed form takes them: the vertex blend's.
    Setback,
    /// A chain's round runs into a corner cylinder tighter than its ball: the flanks end on
    /// planes through the arc's ends and one patch bridges the arc (row `PF102`, the `tight`
    /// module docs).
    Bridge,
}

impl fmt::Display for CornerEvent {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::End(end) => write!(f, "{end}"),
            Self::Join(join) => write!(f, "{join}"),
            Self::Turn(turn) => write!(f, "{turn}"),
            Self::Ball => f.write_str("a ball corner of equal rounds"),
            Self::Mixed => f.write_str("a meeting of a convex and a concave round"),
            Self::Facet => f.write_str("a facet corner of chords or chamfers"),
            Self::Apex => f.write_str("an apex corner of chords or chamfers"),
            Self::Setback => f.write_str("a corner no closed form takes"),
            Self::Bridge => f.write_str("a round bridged over a tighter corner cylinder"),
        }
    }
}

/// Why a corner goes to the vertex blend.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SetbackWhy {
    /// The rounds are of different sizes.
    UnequalSizes,
    /// A round is not between two planes along a line.
    NotPlanar,
    /// The vertex has more edges than the closed form takes.
    Crowded,
    /// A setback was asked at the corner ([`BlendOptions::setbacks`]).
    AskedSetback,
    /// Rounds of both convexities meet.
    MixedConvexity,
    /// No end surface could be established for the two side edges the round ends between: both
    /// lean off the plane square to the edge, at least one is a curve, and no end face's surface
    /// was found to hold the other's (row `PF6777`). It does not prove that none exists.
    NoEndSurface,
    /// The end face does not cut both rails: the round's end needs a cap.
    CapNeedsFill,
    /// A round's size is not one radius: a chord width, or a law varying along the edge
    /// (research 80 `BL17c`). Its rail tilts or its radius follows the wedge, so neither the
    /// sphere nor the mitre's bisector plane meets it tangentially.
    SizeNotRadius,
    /// A round's section is not a circle (Smooth or Conic): its surface is the net's, with
    /// no closed form for a sphere or a plane to meet (research 80 `BL17c`); or a chord or
    /// chamfer meets a round, whose ball no plane face meets tangentially (row `BL15`).
    Section,
    /// Two equal rounds `r` meet a larger round `R` square to both, but `R < 2 r`: the torus
    /// the small ball sweeps about the large round's axis would be a spindle torus, whose
    /// tube crosses the axis (row `BL13`).
    SpindleTorus,
    /// Rounds that run to zero at the vertex (an end where their faces meet tangentially, or
    /// a law's zero) leave rails on a face they share that are not proved apart there: they
    /// would need a corner between them, however narrow (row PF1255).
    RailsNotApart,
    /// Two chamfers of held distances end where the two walls of their edges turn tangent, and
    /// near the vertex both run along one line of a wall they share: nothing of the wall is
    /// left between them, and they meet in an edge there (row `PF7293`). Refused where their rails
    /// as built are not proved one line (row `PF8082`).
    ChamfersMeetAlong {
        /// The wall both chamfers run along.
        face: FaceId,
    },
    /// A setback was asked at a vertex where its round ends rather than meets another: the
    /// blend sets back only corners of blended edges, so the setback has nothing to set back
    /// (the pin refuses it as `CornerRefused`, its argument check after #3145; a chamfer's
    /// setback there is refused as unsupported).
    AtEnd,
    /// The setback corner was asked at the vertex ([`CornerChoice::Setback`], row `PF5508`)
    /// where a closed form would take it otherwise.
    SetbackStyle,
}

impl fmt::Display for SetbackWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::UnequalSizes => "the rounds are of different sizes",
            Self::NotPlanar => "a round is not between two planes along a line",
            Self::Crowded => "the vertex has more edges than the closed form takes",
            Self::AskedSetback => "a setback was asked at the corner",
            Self::MixedConvexity => "rounds of both convexities meet",
            Self::NoEndSurface => "could not establish an end surface for these side edges",
            Self::CapNeedsFill => "the end face does not cut both rails",
            Self::SizeNotRadius => "a round's size is not one radius",
            Self::Section => "a round's section is not a circle",
            Self::SpindleTorus => "the torus of the small ball would be a spindle torus",
            Self::AtEnd => "a setback was asked where its round ends, not at a corner",
            Self::RailsNotApart => "the rounds' rails at the vertex are not proved apart",
            Self::ChamfersMeetAlong { .. } => {
                "the two chamfers run into each other along a face where its wall and the next turn tangent"
            }
            Self::SetbackStyle => "the setback corner was asked",
        })
    }
}

/// What the vertex blend falls back on where it refuses a corner.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Fallback {
    /// Round the concave edges first, then the convex ones on the result: each pass's
    /// corners are of one convexity.
    ConcaveFirst {
        /// The concave rounds, first.
        concave: Vec<EdgeId>,
        /// The convex rounds, after.
        convex: Vec<EdgeId>,
    },
}

/// Which builder takes a corner ([`classify`]).
#[derive(Debug, Clone, PartialEq)]
pub enum CornerRoute {
    /// [`blend`](crate::blend) builds it, in closed form.
    Built(CornerEvent),
    /// The vertex blend fills it (row `BL14d`), from the setbacks ([`setbacks`]).
    ViaSetback {
        /// The event.
        event: CornerEvent,
        /// Why no closed form takes it.
        why: SetbackWhy,
        /// What the fill falls back on where it refuses the corner.
        fallback: Option<Fallback>,
    },
    /// Two blends of opposite convexity that leave the vertex along one tangent, so their
    /// common face closes to a cusp there and their rails cross on it before the vertex
    /// (the tangent peg's front edge and concave arc, research 80 "`BL35j` as built"). Their
    /// corner is the pin's Mixed corner of two Coons patches, which nothing here builds
    /// with a certificate yet: refused as
    /// [`InsertError::RailsCross`](crate::InsertError::RailsCross).
    RailsCross {
        /// The two blended edges, as the plan lists them.
        edges: [EdgeId; 2],
    },
    /// Two rounds of opposite convexity and one unblended edge at the vertex: the pin's 3x2
    /// mixed corner (`fillet_corner::topology::mixed_3x2`, row `PT11e`). One round crosses
    /// the other's rail on their common face, the other runs on past it to the unblended
    /// edge's extension, and one three-sided patch between them closes the corner
    /// ([`crate::mixed::three_two`]).
    ThreeTwo {
        /// The two blended edges, as the plan lists them.
        edges: [EdgeId; 2],
    },
    /// A filling and a cutting chamfer and one sharp edge at the vertex, closed by one flat
    /// face where [`MixedChamfers::Flat`] is asked and it fits (row `PF7424`,
    /// `crate::mixed::chamfer_pair`). Decided from all of a blend's corners together, so
    /// [`classify`] alone never answers it.
    ChamferPair {
        /// The chamfer that ends on the sharp edge, then the one that ends on its line past the
        /// vertex.
        edges: [EdgeId; 2],
    },
    /// Every edge at the vertex rounded, of both convexities, where the plan's order fills the
    /// corner instead of wrapping it (`crate::mixed_order`): the pin's concave N x N corner
    /// (`FilletCornerKind::ConcaveNByN`; `fillet_corner::topology::concave_nxn` and the
    /// default corner patch), blended in one pass with all the rounds (row `PT67g'a`).
    /// Its corner face is one tangent Coons patch (rows `PT67g'b1`, `PT67g'b2`,
    /// `crate::mixed::concave_nxn`).
    ConcaveNxN,
    /// Two ball rounds and a chord or a chamfer of one convexity along lines between planes,
    /// every edge at the vertex blended, so no ball meets them all (rows `PF2442`, `PF8825`):
    /// taken only where no order of passes ends the rounds on the chamfer
    /// ([`bevel_rim`], row `PF9001`), with a warning
    /// ([`NotHonoured::RoundsNotOnChamfer`](scx_brep::op::NotHonoured::RoundsNotOnChamfer)): the pin's convex N x N corner (`FilletCornerKind::ConvexNByN`, of one
    /// convexity whichever it is; `fillet_corner::topology::make_convex_nxn_corner_topology`
    /// and `create_corner_patch_default_with`'s three-sided patch), one face between the
    /// three rails' crossings ([`crate::mixed::convex_nxn`]). Also more than four ball rounds
    /// of both convexities, every edge at the vertex blended and no face's corner there
    /// concave (row `PF5933`, [`mixed_convex_nxn`]): the same corner, its patch the pin's
    /// n-sided one through the rails' crossings ([`crate::mixed::convex_nxn::fill`]).
    ConvexNxN,
    /// A swept turn asked ([`TurnChoice::Swept`]) where it is not built, by why (row
    /// `PT8b`): refused as [`InsertError::TurnRefused`](crate::InsertError::TurnRefused).
    TurnRefused(SweptRefusal),
    /// Another row builds it, without a setback.
    Unsupported {
        /// The event.
        event: CornerEvent,
        /// The row that builds it.
        row: &'static str,
    },
    /// Whether one ball touches the corner's faces was not read, for `cause`: neither the ball's
    /// corner nor another's (row `PF9898`). Refused as
    /// [`InsertError::BallCorner`](crate::InsertError::BallCorner).
    BallUnread {
        /// The query's cause.
        cause: BodyqError,
    },
    /// The rolling ball's corner was asked ([`CornerChoice::RollingBall`]) where no rolling
    /// ball builds it (rows `PF5508`, Brett D65, D66): refused as
    /// [`FillError::RollingBall`](crate::FillError::RollingBall), naming the vertex and why.
    RollingBallRefused(crate::rolling_corner::RollingBallWhy),
    /// The setback corner was asked ([`CornerChoice::Setback`]) at a corner of rounds the
    /// setback fill does not take (row `PF5890`, Brett D85 12-19): refused as
    /// [`FillError::Setback`](crate::FillError::Setback), naming the vertex and why, never
    /// built by `Auto`'s route in its place.
    SetbackRefused(SetbackStyleWhy),
}

/// Why the setback corner ([`CornerChoice::Setback`]) is not built at a corner of two or
/// more rounds (row `PF5890`, Brett D85 12-19: an explicit corner style that cannot build
/// refuses; only [`CornerChoice::Auto`] chooses another corner). Decided from the corner as
/// planned on the body given, before any pass takes it apart (`classify`); each offers `Auto`
/// to try instead, which may build the corner another way or refuse it too.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SetbackStyleWhy {
    /// Rounds of both convexities meet: the setback fill of circle rounds bends one way only
    /// (`PlanarFillRefusal::MixedConvexity`); `Auto` builds them in two passes (row `BL11`).
    Mixed,
    /// The turn was asked explicitly ([`TurnChoice::Mitre`] or [`TurnChoice::Swept`]), which
    /// the setback corner would replace.
    ExplicitTurn,
    /// The rounds end at the vertex rather than meet ([`CornerKind::End`]).
    End,
    /// A round runs into a corner cylinder tighter than its ball ([`CornerKind::Bridge`]),
    /// bridged by one patch to the arc's other end, which no setback lays out.
    Bridge,
    /// Two rounds join where both supports bend, each across one of the two other edges, so
    /// the rounds share no support and meet on a mitre (the pin's bevel N x 2 corner, #19144;
    /// `auto_route`'s crossed cliff): no mitre was asked there, and the setback corner does
    /// not lay it out.
    CrossedCliff,
}

impl SetbackStyleWhy {
    /// The kind.
    #[must_use]
    pub const fn kind(self) -> ErrorKind {
        match self {
            Self::Mixed | Self::ExplicitTurn | Self::End | Self::Bridge | Self::CrossedCliff => {
                ErrorKind::Unsupported
            }
        }
    }

    /// The stable name of the reason.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Mixed => "mixed",
            Self::ExplicitTurn => "explicit_turn",
            Self::End => "end",
            Self::Bridge => "bridge",
            Self::CrossedCliff => "crossed_cliff",
        }
    }
}

impl fmt::Display for SetbackStyleWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Mixed => {
                "rounds of both convexities meet there, which the setback fill does not bend \
                 both ways; try Auto"
            }
            Self::ExplicitTurn => {
                "the turn there was asked as a mitre or a swept turn, which the setback corner \
                 would replace; try Auto"
            }
            Self::End => "the rounds end there rather than meet; try Auto",
            Self::Bridge => {
                "a round runs into a tighter corner cylinder there, which no setback lays out; \
                 try Auto"
            }
            Self::CrossedCliff => {
                "the two rounds share no support there and meet on a mitre, which the setback \
                 corner does not lay out; try Auto"
            }
        })
    }
}

/// A setback asked along one round.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SetBack {
    /// The round's edge.
    pub edge: EdgeId,
    /// The corner it is asked at; `None` for both ends.
    pub vertex: Option<VertexId>,
    /// The distance from the vertex along the edge.
    pub distance: Length,
}

/// The choices [`blend_with`](crate::blend_with) takes besides the asks.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BlendOptions {
    /// Setbacks asked along single rounds, overriding the default at their corners. A corner
    /// with one goes to the vertex blend.
    pub setbacks: Vec<SetBack>,
    /// What a net face's spans may spend (row BL26): exact, reduce or taper, the caller's
    /// choice, with no retry. An exact round (a cylinder or a torus) has no net and is
    /// the same under every fit. A Gⁿ section asked with reduce or taper answers
    /// [`GeomError::Net`](crate::GeomError::Net) naming
    /// [`NetError::ContactNeedsExact`](scx_surface::blend::NetError::ContactNeedsExact).
    pub fit: NetFit,
    /// How three or more chords or chamfers meet at a corner (rows `BL15`, `BL22`).
    pub chamfer_corner: ChamferCorner,
    /// How a filling and a cutting chamfer of this blend close the corner they share where its
    /// third edge stays sharp (row `PF7424`, Brett D127): the fill first and the cut through it
    /// (the default, what every design saved before the choice has), or one flat face where it
    /// fits, which a new feature asks for and saves.
    pub mixed_chamfers: MixedChamfers,
    /// What two chamfers on both edges of a flat, together wider than it, leave (row `PF8849`,
    /// Brett D159): a ridge (the default, for a new chamfer) or one plane in the flat's place. A
    /// caller replaying a saved design must set it ([`ChamfersMeet`]).
    pub chamfers_meet: ChamfersMeet,
    /// How a turn of two rounds is built (row `PT8b`), where no edge of the turn has a rule
    /// in [`BlendOptions::edge_turns`].
    pub turn: TurnChoice,
    /// Per-edge turn rules (row `PF1268`, the pin's `blend_with_turns`): a turn takes the rule
    /// of its edge in the highest group ([`EdgeTurn`]). Empty: every turn takes
    /// [`BlendOptions::turn`].
    pub edge_turns: Vec<EdgeTurn>,
    /// How the order-2 fill of a corner of Gⁿ rounds between planes is built (row
    /// `PF2650`): the pin's planar fill unless the caller asks otherwise.
    pub order2_fill: Order2Fill,
    /// What becomes of an asked edge that a wider round of the same request, going first,
    /// takes away whole (row `PF3045`): carried (the default) or left out.
    pub taken_whole: TakenWhole,
    /// What a lone round bigger than a face beside its edge does at that face's far edge
    /// (row `PF3892`, the pin's `EdgeOverflow`): keeps it (the default) or rolls past it.
    pub edge_overflow: EdgeOverflow,
    /// Whether a refusal as too large names its fit only where the fit is shown to build
    /// (the default) or names the kernel's estimate unbuilt, for a caller that searches the
    /// sizes itself (row `PF4351`, [`crate::fit_search`]).
    pub named_fit: NamedFit,
    /// How selected rounds close where two or more meet at a vertex (rows `PF5190`, `PF5508`,
    /// Brett 12-17, 12-18): as each corner's kind builds it today (the default), set back
    /// with one patch, or the rolling ball's. [`BlendOptions::corner_at`] overrides it per
    /// vertex.
    pub corner: CornerChoice,
    /// Per-vertex corner styles (row `PF5508`): a corner at a listed vertex takes its style
    /// there, else [`BlendOptions::corner`]. Each vertex is listed at most once: blend input
    /// with a vertex listed twice is refused before anything is built
    /// ([`crate::InsertError::CornerPick`], [`crate::CornerPickWhy::Twice`]), as is a vertex
    /// not in the body or where no blended edge ends. Every entry is a pick, taken as the
    /// user's: one of the setback's or the rolling ball's corner at a vertex with nothing to
    /// style (one blended edge ending there, or chords and chamfers alone) is refused
    /// ([`crate::CornerPickWhy::Inapplicable`], row `PF5890`, Brett D90), where
    /// [`BlendOptions::corner`] leaves it alone. An `Auto` entry is never refused so.
    pub corner_at: Vec<CornerAt>,
    /// What a convex blend does where its band reaches the foot of a wall standing on a face
    /// it rolls on (row `PF5612`, Brett D69 12-18): one setting for rounds and chamfers of
    /// every section, one value per blend call.
    pub wall_foot: WallFoot,
    /// What a blend does where its band reaches a closed cavity inside the part (row
    /// `PF7217`): opens the cavity into its face (the default) or is refused.
    pub voids: crate::Voids,
    /// Which construction lays the patch of a corner of three edges, two rounds that bend
    /// opposite ways and one edge left sharp (row `PF8439`): today's, but to read a recorded
    /// body.
    pub mixed_patch: MixedPatch,
    /// Where a convex round ends at a wall that stands on a curved face, and that face stops at
    /// the wall: what closes the round's end behind it (row `PF6136`, Brett D120 12-23). One
    /// value per blend call, for its rounds alone: a chamfer's body is the same under either.
    pub surface_extension: SurfaceExtension,
    /// Whether a held chamfer's faces bend over the small turns of their edge. The blend sets it;
    /// not for callers.
    #[doc(hidden)]
    pub small_turns: SmallTurns,
    /// Whether the part is one the blend filled past a flat face itself. The blend sets it; not for
    /// callers.
    #[doc(hidden)]
    pub past_side: PastSide,
    /// The pairs of vertices that opening a line two rounds touch along made of one (row `PF10807`):
    /// the new vertices made at the two of a pair stay two. The blend sets it; not for callers.
    #[doc(hidden)]
    pub opened: Vec<[VertexId; 2]>,
    /// The vertices at which the blend of a smooth chain ends though the chain runs on: a wall's
    /// foot touches the edges there, and the wall takes the blend's whole width. The blend sets it;
    /// not for callers.
    #[doc(hidden)]
    pub pinched: Vec<VertexId>,
    /// The choice of single edges (row `PF9455`): a round of a listed edge ends as listed, any other
    /// as [`BlendOptions::surface_extension`]. For a blend that makes rounds of earlier operations
    /// again with a new one: each keeps the choice it was made with. Refused before anything is
    /// built ([`crate::InsertError::EndPick`]): an edge listed twice (but once for each of its two
    /// ends), one not in the body, and one no ask blends.
    pub edge_extensions: Vec<EdgeExtension>,
    /// How the blend ends where a picked edge stops and the part goes on past it (row `PF7967`,
    /// Brett D166): by the rule before it (the default, [`crate::EndStyle::AsBefore`]), square at the
    /// edge's end, or run on straight along the edge's line. For every end [`BlendOptions::end_at`] does not list; an end with no choice
    /// ([`crate::EndChoice::None`]) is left alone.
    pub ends: crate::EndStyle,
    /// The style at single ends, over [`BlendOptions::ends`]. Each is a pick: one that can't be
    /// taken is refused before anything is built ([`crate::InsertError::EndStyle`]).
    pub end_at: Vec<crate::EndAt>,
    /// The ends that keep the rule before D166 in a request that asks another style at some end, each a
    /// picked edge and its vertex. The blend sets it itself; what a caller gives is not read.
    #[doc(hidden)]
    pub old_ends: Vec<(EdgeId, VertexId)>,
    /// The ends from which the blend, once it is made, is built on up to the top that rises beside them
    /// ([`crate::EndStyle::RunOn`]), each a picked edge and its vertex, in order. The blend sets it itself; what a
    /// caller gives is not read.
    #[doc(hidden)]
    pub built_on: Vec<(EdgeId, VertexId)>,
    /// How near the net of a blend's face is fitted to the blend. The blend sets it; not for
    /// callers.
    #[doc(hidden)]
    pub net_goal: NetGoal,
    /// Which wedge an ask means of an edge that more than two faces share (scx#3251): one entry for
    /// each wedge of it an ask blends. Without one such an edge is refused
    /// ([`crate::InsertError::Wedge`]), and the refusal lists its wedges. What the other options say of
    /// the edge holds for every wedge of it asked.
    pub wedges: Vec<crate::WedgePick>,
    /// What an upright edge picked with the short edge at its top becomes, where a rim's rounds meet
    /// there (row `PF13349`, scx#4081): the rule before it (the default, [`crate::RimCorner::AsBefore`],
    /// what every design saved without the choice has), or the ball rolled on along the short edge
    /// wherever it fits, which a new feature asks for and saves.
    pub rim_corner: crate::RimCorner,
}

/// How near the net of a blend's face is fitted to the blend ([`BlendOptions`], issue 1087). The
/// blend sets it; not for callers.
#[doc(hidden)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum NetGoal {
    /// Within the approximation tolerance.
    #[default]
    Approx,
    /// Within a tenth of it: a face another blend's face is cut with where the two cross at a
    /// small angle, which moves the crossing by many times what the nets are off.
    Tenth,
}

impl NetGoal {
    /// The goal where the approximation tolerance is `approx`.
    pub(crate) fn within(self, approx: Length) -> Length {
        match self {
            Self::Approx => approx,
            Self::Tenth => approx * 0.1,
        }
    }
}

impl BlendOptions {
    /// The style asked for the end of `edge` at `vertex`: its own ([`Self::end_at`]), else the one
    /// for every end ([`Self::ends`]). Asked of the options a blend is built by, whose ends are in order
    /// ([`crate::ends::own_style`]).
    pub(crate) fn style_at(&self, edge: EdgeId, vertex: VertexId) -> crate::EndStyle {
        crate::ends::own_style(&self.end_at, (edge, vertex)).unwrap_or(self.ends)
    }
}

/// What a chamfer held from its edge does at a small turn of that edge ([`BlendOptions`], row
/// `PF7141`). The blend sets it; not for callers.
#[doc(hidden)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum SmallTurns {
    /// Its face runs over the turn as one.
    #[default]
    Bend,
    /// Its face ends there, in an edge: a closing groove's two chamfers on a host
    /// ([`scx_surface::blend::Blend::keeping_creases`]).
    Crease,
}

/// Whether a law's round may be carried on past a flat face's far edge ([`BlendOptions`], row
/// `PF10879`). The blend sets it; not for callers.
#[doc(hidden)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum PastSide {
    /// A column is filled there.
    #[default]
    Fills,
    /// The part is filled already: a rail that still passes an edge is refused.
    Filled,
}

/// The [`SurfaceExtension`] of one asked edge ([`BlendOptions::edge_extensions`], row `PF9455`). A
/// chamfer does not read it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EdgeExtension {
    /// The asked edge.
    pub edge: EdgeId,
    /// What closes its round's end.
    pub extension: SurfaceExtension,
    /// The end it holds at; `None`: both ends. A blend that joins two asked edges into one lists
    /// the joined edge so, each end as the edge it was the end of.
    pub vertex: Option<VertexId>,
}

impl EdgeExtension {
    /// `extension` at both ends of `edge`.
    #[must_use]
    pub const fn new(edge: EdgeId, extension: SurfaceExtension) -> Self {
        Self {
            edge,
            extension,
            vertex: None,
        }
    }
}

/// The choice for the end of `edge` at `v`: `all` where nothing is listed, else what is listed for it.
/// `None` where others are listed and this one is not: a pass that gave the edge a new name did not
/// carry its choice, and there is no telling which it was.
pub(crate) fn extension_at(
    all: SurfaceExtension,
    listed: &[EdgeExtension],
    edge: EdgeId,
    v: VertexId,
) -> Option<SurfaceExtension> {
    let Ok(own) = extension_at_by(all, listed, edge, v, || Ok::<_, Infallible>(()));
    own
}

/// [`extension_at`] for a caller that pays: `pay` is asked before each listed choice is read.
///
/// # Errors
///
/// The one `pay` gives, which ends the search.
pub(crate) fn extension_at_by<E>(
    all: SurfaceExtension,
    listed: &[EdgeExtension],
    edge: EdgeId,
    v: VertexId,
    mut pay: impl FnMut() -> Result<(), E>,
) -> Result<Option<SurfaceExtension>, E> {
    if listed.is_empty() {
        return Ok(Some(all));
    }
    for x in listed {
        pay()?;
        if x.edge == edge && x.vertex.is_none_or(|w| w == v) {
            return Ok(Some(x.extension));
        }
    }
    Ok(None)
}

/// The entries of `edge`, its ends with the choice of each: one for both where they agree, none for an
/// end without one.
fn both_ends(
    edge: EdgeId,
    ends: [(VertexId, Option<SurfaceExtension>); 2],
) -> impl Iterator<Item = EdgeExtension> {
    let [(_, a), (_, b)] = ends;
    let one = |vertex, x: Option<SurfaceExtension>| {
        x.map(|extension| EdgeExtension {
            edge,
            extension,
            vertex,
        })
    };
    let each = if a == b {
        [one(None, a), None]
    } else {
        ends.map(|(v, x)| one(Some(v), x))
    };
    each.into_iter().flatten()
}

/// Why an entry of [`BlendOptions::edge_extensions`] is refused
/// ([`InsertError::EndPick`](crate::InsertError::EndPick), row `PF9455`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum EndPickWhy {
    /// The edge, or the one end of it, is listed twice.
    Twice,
    /// The edge is not in the body.
    NoEdge,
    /// No ask blends the edge.
    NotBlended,
    /// The vertex listed is no end of the edge.
    NotItsEnd,
}

impl EndPickWhy {
    /// The stable code.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::Twice => "blend_end_pick_twice",
            Self::NoEdge => "blend_end_pick_no_edge",
            Self::NotBlended => "blend_end_pick_not_blended",
            Self::NotItsEnd => "blend_end_pick_not_its_end",
        }
    }
}

impl fmt::Display for EndPickWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Twice => "the edge is listed twice",
            Self::NoEdge => "the edge is not in the body",
            Self::NotBlended => "the edge is not blended here",
            Self::NotItsEnd => "the vertex is no end of the edge",
        })
    }
}

/// The constructions of the patch between two rounds that bend opposite ways and one sharp
/// edge ([`BlendOptions::mixed_patch`], row `PF8439`). They differ where a round of the corner
/// is stored by its definition, by up to 0.025 mm.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum MixedPatch {
    /// Today's, the pin's (row `PF7352`), and the default.
    #[default]
    Current,
    /// The one before it, whose rib on the round that runs past the vertex was the round's cut
    /// by a plane. Its patch can fold. It is here so that a patch in a body recorded then is
    /// known for the kernel's own, not one shaped by hand (scx-offset's check before an edit). The
    /// option lets any caller ask for it; a new body has no reason to.
    PlaneRib,
}

/// What closes a convex round's end where its edge ends on a curved face that stops at the
/// wall the round runs into, so that no face of the body lies under the round behind the wall
/// (row `PF6136`, Brett D120 12-23: "'Tangent' as the default, since it's generally solvable.
/// With a 'Follow' option available that would attempt to follow the curvature of the surface,
/// but fail if it cannot").
///
/// The caller's pick is the construction used. Nothing tests whether the face comes out again
/// behind the part, and a pick that cannot be built is refused, never swapped for the other
/// (but for the one case [`SurfaceExtension::Tangent`] names, with a warning).
/// A face that is there under the whole round is the round's end under either.
///
/// **Rounds only.** A chamfer does not read this: its end is the face carried on, as solidcore's, or
/// the flat ledge of a level nose (row `PF6133`), under either value. So a chamfer and a round of one
/// edge can end differently on the same nose. Past a turn close to that end the flat ledge goes on, is refused or
/// is dropped as [`SurfaceExtension::Tangent`] says of a round's plane.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum SurfaceExtension {
    /// The face's tangent plane at the wall, straight on from it (new designs). Where the
    /// face's slope changes along the wall (a cone under a flat wall) no one plane does, and
    /// where that plane leans to a curved edge no end on it is built yet: the
    /// round still follows the face there for now, as under [`SurfaceExtension::Follow`]. A
    /// warning on its edge says so
    /// ([`NotHonoured::EndFollowsFace`](scx_brep::op::NotHonoured::EndFollowsFace)), or that it
    /// could not be told ([`NotHonoured::EndNotVerified`](scx_brep::op::NotHonoured::EndNotVerified)).
    ///
    /// Where the picked edges turn close to that end a round's plane goes on past the turn, as long as it leads
    /// away from the next edge; where that cannot be established, as along a curved next edge, the round is refused
    /// as soon as the plane comes to the turn
    /// ([`InsertError::EndPlaneStays`](crate::InsertError::EndPlaneStays)). Under
    /// [`EndStyle::AsBefore`](crate::EndStyle::AsBefore) the plane ends at the turn, as it did, and a warning
    /// says so ([`NotHonoured::EndPlaneDropped`](scx_brep::op::NotHonoured::EndPlaneDropped)).
    #[default]
    Tangent,
    /// The face's own surface carried on under the round (solidcore's end). Refused where the
    /// surface ends or turns upright before the round is covered.
    Follow,
    /// As [`SurfaceExtension::Follow`], but flat where the face is level: tangent, all along a
    /// straight side edge, to the plane square to the rounded edge (a box's edge into a boss's side, a
    /// full half-round nose; row `PF6133`). The end every round had before the choice existed (row
    /// `PF9502`), kept so that one made then is built again as it was: a round recorded with no value
    /// reads as this ([`SurfaceExtension::saved`]). A new round has no reason to ask for it: it turns
    /// by a jump where the face leaves the level.
    FollowUnlessLevel,
}

impl SurfaceExtension {
    /// Whether a round ends on the face carried on wherever that face is not level.
    pub(crate) const fn follows(self) -> bool {
        matches!(self, Self::Follow | Self::FollowUnlessLevel)
    }

    /// The choice of a saved round: what was written with it, and for a round saved before the
    /// choice existed [`SurfaceExtension::FollowUnlessLevel`], the end it had, never the default of
    /// new rounds. Write the value with every round, the default too.
    #[must_use]
    pub const fn saved(written: Option<Self>) -> Self {
        match written {
            Some(x) => x,
            None => Self::FollowUnlessLevel,
        }
    }
}

/// What a convex blend does where its band, from the edge to its contact or setback line on a
/// face it rolls on, reaches the foot of a wall standing on that face (row `PF5612`, Brett D69
/// 12-18). One setting for rounds and chamfers of every section. In either, a blend whose edge
/// ends on a wall runs as far as the wall really stands: where the wall turns back from its own
/// plane the blend ends on the corner, never on the plane short of it (row `PF6593`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum WallFoot {
    /// The blend stops on the wall carried on down through the face: the material under the
    /// wall's foot stays. (A lone blend whose far boundary on that face is the wall's foot all along the
    /// edge ends at the foot instead, under [`EdgeOverflow::KeepEdges`]: it has not reached the
    /// wall. Row `PF7858`, Brett D134.) (a wall that leans goes on along its own surface, row `PF6778`, Brett
    /// D113; the pin's rounds; new designs, and saved designs reopened). For a boss inside the
    /// band that is planes, cylinders, cones, balls, ring tori and nets, a net past its end along
    /// its end tangents (row `PF7036`); a wall with no such continuation down to the blend is
    /// refused, [`crate::KeepError::SidesDoNotClose`] or [`crate::KeepError::SidesNotTold`], never
    /// cut under.
    #[default]
    Stop,
    /// The blend's exact section is cut under the wall's foot too, the wall standing whole
    /// over it (the pin's chamfers, the owner's ruling d7 of 2026-10-30).
    CutUnder,
}

impl WallFoot {
    /// Whether this is [`WallFoot::Stop`], the default (a saved form's `skip_serializing_if`).
    #[must_use]
    pub const fn is_stop(&self) -> bool {
        matches!(self, Self::Stop)
    }
}

/// A corner style asked at one vertex ([`BlendOptions::corner_at`], row `PF5508`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CornerAt {
    /// The corner's vertex on the body blended.
    pub vertex: VertexId,
    /// Its style.
    pub corner: CornerChoice,
}

/// How selected rounds close at a vertex where two or more meet (rows `PF5190`, `PF5508`,
/// Brett 12-17, 12-18: a user parameter of the blend, read by [`classify`] before anything is
/// built; beyond the pin, which has no setback corner by choice and refuses the rolling
/// ball's). Each style has one construction per corner kind, or a typed refusal naming it.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum CornerChoice {
    /// The corner each kind builds by default, as before the choice existed: a ball's sphere,
    /// a suitcase's torus, a turn's mitre or swept torus, the two passes of mixed rounds;
    /// rounds that no closed form takes set back and filled ([`crate::fill`]). Saved designs
    /// keep their results.
    #[default]
    Auto,
    /// Every corner of two or more rounds set back: each round stops at its setback and one
    /// smooth patch, tangent to every round and face, fills the hole between them (row
    /// `PF5177`; [`crate::fill`]); a sharp edge entering the corner is set back too and ends
    /// in a cusp at the patch. Setbacks not asked take the corner's default distances
    /// ([`setbacks`]). Corners of chords and chamfers alone are built as under `Auto`, and
    /// so are joins where the rounds run on into each other. Other corners of two or more
    /// rounds it does not set back are refused by name before anything is built
    /// ([`crate::FillError::Setback`], `setback_unsupported`; row `PF5890`, Brett D85): rounds
    /// of both convexities, an explicitly asked turn ([`TurnChoice::Mitre`],
    /// [`TurnChoice::Swept`]), rounds ending at the vertex, a bridge, a join whose rounds
    /// share no support and meet on a mitre ([`SetbackStyleWhy`]). Each refusal offers `Auto`
    /// to try instead.
    Setback,
    /// The corner a ball of the rounds' radius leaves where it rolls through it, built where
    /// the corner's own construction is the ball's (rows `PF5508`, Brett D65, D66 12-18):
    /// the sphere of equal rounds (the ridge apex's two spheres and ridge among them), the
    /// suitcase's torus (an equal pair beside a round at least twice their radius, or of the
    /// other convexity), the swept turn's horn torus, and mixed rounds' passes, each as
    /// under `Auto`. Elsewhere it is refused by name before anything is built
    /// ([`crate::FillError::RollingBall`]): a sharp edge of the rounds' convexity entering the
    /// corner (a turn about it, the concave saddle with its convex edges sharp:
    /// `rolling_ball_sharp_edge`), other unequal radii (`rolling_ball_unequal_radii`), and any
    /// other corner (`rolling_ball_shape`). The setback corner takes each of them.
    RollingBall,
}

/// What size a blend of one size refused as too large names (row `PF4351`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum NamedFit {
    /// The fit is built once and named only where it builds, else no size (the pin's
    /// `blend_impl`, #27797): one blend more for a refusal.
    #[default]
    Built,
    /// The kernel's estimate is named as it is, not built (the pin's
    /// `with_estimated_sizes`): for [`crate::fit_search::largest_that_fits`], which reads a
    /// refusal only for where to look next and builds the sizes itself.
    Estimated,
}

/// What a convex round does where the ball runs past the far edge of a face beside its edge (row
/// `PF3892`, the pin's `EdgeOverflow`, #30567; [`crate::blend_with`]'s module `outline`). Whether a round
/// keeps an outer far edge is read as if its edge were picked alone, whatever else is picked and in which
/// order (row `PF7336`, Brett D123; the pin keeps it only in a request of one, docs/12
/// `far-edge-kept-only-when-picked-alone`). It is given up where it is picked itself, where a round that
/// cannot keep it rolls over it, where the round is mitred at a face's concave corner with one that keeps
/// none, and where a corner style, a setback or a swept turn is asked by name at a corner with another
/// pick; along a tangent chain rounds roll past still. A wall's
/// foot (row `PF7858`) in a request of several too, by each blend that shares no corner with
/// another picked edge and by the rounds that meet at a corner of a low top (rows `PF9559`, `PF9560`),
/// and rolled past with a warning by any other that does; by all of the request's
/// where some pick's cut reaches another's that keeps its foot, or that foot.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum EdgeOverflow {
    /// Prefer the outline: where the outline takes the round (one ball touching the far edge
    /// and tangent to the other face, cutting neither, its round an exact cylinder or, about an
    /// axis, a torus whose arc the round uses stays clear of the axis: a ring torus, or a
    /// spindle torus's apple band, row `PF6105`; the pin's `fillet_outline` takes only the
    /// ring), the edge is kept and the round ends on the body's outline. Where it does not,
    /// the round rolls past the edge as under [`EdgeOverflow::RollPast`] and the edge is gone:
    /// a preference, not a promise. The pick is then named by a
    /// [`NotHonoured::EdgeRolledPast`](scx_brep::op::NotHonoured::EdgeRolledPast) warning, whatever route
    /// built the blend (rows `PF5959`, `PF9129`, `PF9256`): read along a straight edge between planes, or
    /// nets, and an arc or circle between a plane square to its axis and a cylinder about it. Between end faces that are hollow (bites cut into the ends of the
    /// narrow face) the edge is kept as between planes, and they cut the round (row `PF9129`). The
    /// spindle boundary (on the bitten disc of `tests/circle_bite.rs`, `r 25.27864045`) is a
    /// change of the torus's form only: the kept round holds on both sides of it (row
    /// `PF6105`, superseding `PF5959`'s switch there).
    ///
    /// A concave round is decided so only where a ball sits in a ring groove, its contact past
    /// the groove's sharp rim (row `PF6362`): the rim is kept and the ball rolls on it, up to the
    /// size that reaches a corner of that rim.
    /// A lone chamfer wider than one of its faces ends at that face's far edge, where it is a foot, and keeps its
    /// distance on the other (row `PF7858`), named by a
    /// [`NotHonoured::DistanceStopsAtEdge`](scx_brep::op::NotHonoured::DistanceStopsAtEdge)
    /// warning; one of a typed angle keeps the angle, rolled past and named so, or is refused.
    /// The far edge is that boundary over the whole length of the picked edge, in one piece or
    /// split into several; a wall's foot along a part of it is none. Where the foot runs the whole
    /// length at a slant, no one section ends on it: the blend rolls past, named
    /// [`NotHonoured::EdgeRolledPast`](scx_brep::op::NotHonoured::EdgeRolledPast).
    /// The round at a boss's foot on a flat face that runs past the block's side (rows
    /// `PF2225`, `PF3042`, `PF4458`) does not read the option: the side cuts it under either.
    #[default]
    KeepEdges,
    /// The round is built on the face continued past its far edge and trimmed at its crease
    /// with the face beyond (the older result, the crease trim of row `BL36c`).
    /// A ball's round in a ring groove keeps its torus, cut at the flat faces past the groove's
    /// rim, up to the size that reaches a corner of that rim (row `PF6362`).
    RollPast,
    /// [`Self::KeepEdges`] as a request of several edges reads it: the rounds that keep an outer far edge
    /// are cut first (row `PF7336`) and any other is rolled past, but the rim of a ring groove a ball
    /// sits in is still kept. The rim's own policy, whatever else the request holds and
    /// however a seam splits its circle (row `PF6362`). The blend sets it; not for callers.
    #[doc(hidden)]
    KeepGrooveRim,
    /// [`Self::KeepGrooveRim`] once the request's walls' feet are decided (row `PF7858`): those kept are
    /// cut first, and a blend run inside the request's own, on some of its picks, keeps no other. The
    /// blend sets it; not for callers.
    #[doc(hidden)]
    FeetDecided,
    /// [`Self::FeetDecided`] for rounds that together take a face whole ([`crate::blend_full`]): that face
    /// owes no far edge on any route, the parts a route makes of the body included, so none is read or
    /// kept (row `PF7336`). The blend sets it; not for callers.
    #[doc(hidden)]
    NoFarEdge,
}

/// What a blend does with an asked edge that a round of the same request wider than its
/// faces, going first, takes away whole (row `PF3045`; the owner's 12-12 ruling on a picked
/// edge another round removes). A pick whose round adds nothing to the result is named by a
/// [`NotHonoured::TakenByRound`](scx_brep::op::NotHonoured::TakenByRound) warning.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum TakenWhole {
    /// Its round alone is carried into the result, the intersection of the single rounds
    /// (row `PF2798`, docs/07 §12; the owner's rule, each edge rounded alone and the results
    /// intersected): the 20 mm cube's R25 with R2 beside it has R2 take the 0.442 mm³ of
    /// its region R25 leaves, a sixth face. Named by a warning only where the round adds
    /// nothing (nothing of its region left, or thinner than the resolution).
    #[default]
    Carry,
    /// It is left out, the rest of the request built as the pin builds it (its `dropped`,
    /// row `PF1271`; docs/12 `overflowed-round-drops-an-asked-edge`): the cube's R25 alone,
    /// every such pick named by a warning. Kept for the owner's comparison, not the default.
    Drop,
}

/// How the order-2 fill of a corner of three or more Gⁿ rounds between planes is built (row
/// `PF2650`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum Order2Fill {
    /// The pin's fill: the least degree of graph fill certified to bend one way at a corner of
    /// one convexity, else the least that builds, owing that certificate
    /// ([`Owed::ConvexFill`]).
    #[default]
    Planar,
    /// The 3D minimum-variation fill (contributed by `@AlexMitchellMus`, scx PR #3): a
    /// vector-valued polynomial map over the regular n-gon, its boundary on each face a
    /// symmetric quintic spring curve, its interior the least third-derivative energy. Beyond
    /// the pin. The degrees 6, 7, 8 and 9 are tried in that order, and the first whose fill
    /// passes every check is taken: those the planar fill is held to (fold, clear of the faces,
    /// nets that do not turn back), and at a corner of one convexity it must also be certified to
    /// bend one way. Where no degree passes, the corner refuses with the check the best of them
    /// came to, such as
    /// [`PlanarFillRefusal::MinimumVariationNotCertified`](crate::PlanarFillRefusal::MinimumVariationNotCertified).
    /// It never falls back to the planar fill.
    MinimumVariation,
}

impl BlendOptions {
    /// What a plan of this blend is read under.
    pub(crate) const fn reads(&self, proofs: Proofs) -> crate::plan::Reads<'_> {
        crate::plan::Reads {
            proofs,
            extension: self.surface_extension,
            listed: self.edge_extensions.as_slice(),
            ends: self.ends,
            opened: self.opened.as_slice(),
            pinched: self.pinched.as_slice(),
            wall_foot: self.wall_foot,
            end_at: self.end_at.as_slice(),
        }
    }

    /// These options with [`BlendOptions::edge_extensions`] resolved on the body as given: empty
    /// where every round of `asks` ends by one choice, which is then the blend's, so such a call is
    /// the same blend however it is written; else an entry for every end of every round. `None`
    /// where nothing is listed.
    ///
    /// # Errors
    ///
    /// [`InsertError::EndPick`](crate::InsertError::EndPick).
    pub(crate) fn ends_resolved(
        &self,
        body: &Brep,
        asks: &[BlendAsk],
    ) -> Result<Option<Self>, crate::InsertError> {
        let listed = &self.edge_extensions;
        if listed.is_empty() {
            return Ok(None);
        }
        let asked: BTreeSet<EdgeId> = asks.iter().flat_map(|a| &a.edges).copied().collect();
        let mut of: BTreeMap<EdgeId, Vec<EdgeExtension>> = BTreeMap::new();
        for x in listed {
            let edge = x.edge;
            let refuse = |why| Err(crate::InsertError::EndPick { edge, why });
            let Some(at) = body.edge(edge) else {
                return refuse(EndPickWhy::NoEdge);
            };
            if !asked.contains(&edge) {
                return refuse(EndPickWhy::NotBlended);
            }
            if x.vertex.is_some_and(|v| !at.ends().contains(&v)) {
                return refuse(EndPickWhy::NotItsEnd);
            }
            // two at most: a third is an end listed twice
            let own = of.entry(edge).or_default();
            if own
                .iter()
                .any(|y| y.vertex.is_none() || x.vertex.is_none() || y.vertex == x.vertex)
            {
                return refuse(EndPickWhy::Twice);
            }
            own.push(*x);
        }
        let mut full: Vec<EdgeExtension> = Vec::new();
        let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
        let rounds = asks.iter().filter(|a| a.section != Section::Chord);
        for &edge in rounds.flat_map(|a| &a.edges) {
            if !seen.insert(edge) {
                continue;
            }
            let own = |v: VertexId| {
                let mut own = of.get(&edge).into_iter().flatten();
                own.find(|x| x.vertex.is_none_or(|w| w == v))
                    .map_or(self.surface_extension, |x| x.extension)
            };
            // an edge not in the body is the plan's to refuse
            let Some(at) = body.edge(edge) else { continue };
            full.extend(both_ends(
                edge,
                [at.start().id(), at.end().id()].map(|v| (v, Some(own(v)))),
            ));
        }
        let mut out = self.clone();
        let one = full.first().map_or(self.surface_extension, |x| x.extension);
        if full.iter().all(|x| x.extension == one) {
            out.surface_extension = one;
            full.clear();
        }
        out.edge_extensions = full;
        Ok(Some(out))
    }

    /// [`BlendOptions::edge_extensions`] on `at`, which a pass made of `body`: for each new edge of
    /// `now`, given with an edge of `body` it is a piece of, that edge's choice; every other entry as
    /// it is. A choice of one end goes to the end of the old edge's pieces that is nearest to it; where
    /// both ends' go to one, they must agree.
    ///
    /// An edge can be a piece of several (a remnant two rounds left between them), or keep its id and
    /// be a piece of another as well. An end of it that is where an old edge ended takes the choice
    /// of that end; any other takes the one all its old edges give. Where they give more than one, or
    /// one of them gives none, the end has no entry, and is refused by name if a round ends by it
    /// ([`PlanError::EndChoice`](crate::PlanError::EndChoice)). The order of `now` decides nothing.
    pub(crate) fn extensions_on(
        &self,
        body: &Brep,
        at: &Brep,
        now: impl IntoIterator<Item = (EdgeId, EdgeId)>,
    ) -> Vec<EdgeExtension> {
        if self.edge_extensions.is_empty() {
            return Vec::new();
        }
        let mut of: BTreeMap<EdgeId, Vec<EdgeExtension>> = BTreeMap::new();
        for x in &self.edge_extensions {
            of.entry(x.edge).or_default().push(*x);
        }
        let choice = |old: EdgeId, v: VertexId| {
            of.get(&old)
                .and_then(|own| extension_at(self.surface_extension, own, old, v))
        };
        let ends = |body: &Brep, e: EdgeId| {
            let ends = body.edge(e).map(|x| [x.start(), x.end()]);
            ends.map(|x| x.map(|v| (v.id(), v.point())))
        };
        // each piece's old edges, and each old edge's pieces
        let mut olds: BTreeMap<EdgeId, BTreeSet<EdgeId>> = BTreeMap::new();
        let mut pieces: BTreeMap<EdgeId, BTreeSet<EdgeId>> = BTreeMap::new();
        for (piece, old) in now {
            // a listed edge that is still there is a piece of itself
            let kept = [piece, old]
                .into_iter()
                .filter(|e| of.contains_key(e) && at.edge(*e).is_some());
            for (piece, old) in kept.map(|e| (e, e)).chain([(piece, old)]) {
                olds.entry(piece).or_default().insert(old);
                pieces.entry(old).or_default().insert(piece);
            }
        }
        let tol = at.resolution().approx().mm();
        // the ends that the choices of an old edge's single ends go to, and the choice of all that go
        // there: none where they differ or one is not told
        let mut nearest: BTreeMap<(EdgeId, EdgeId, VertexId), Option<SurfaceExtension>> =
            BTreeMap::new();
        for (&old, pieces) in &pieces {
            for (v, from) in ends(body, old).into_iter().flatten() {
                let all = pieces.iter().flat_map(|&p| {
                    let ends = ends(at, p).into_iter().flatten();
                    ends.map(move |(w, q)| (p, w, (q - from).length()))
                });
                let all: Vec<(EdgeId, VertexId, f64)> = all.collect();
                let least = all.iter().map(|x| x.2).fold(f64::INFINITY, f64::min);
                let own = choice(old, v);
                // to each of several as near, so that their order decides nothing
                for &(p, w, _) in all.iter().filter(|x| x.2 <= least + tol) {
                    let told = nearest.entry((old, p, w)).or_insert(own);
                    if *told != own {
                        *told = None;
                    }
                }
            }
        }
        let mut out: Vec<EdgeExtension> = (self.edge_extensions.iter())
            .filter(|x| !olds.contains_key(&x.edge))
            .copied()
            .collect();
        for (&piece, olds) in &olds {
            let Some(own) = ends(at, piece) else { continue };
            out.extend(both_ends(
                piece,
                own.map(|(w, q)| {
                    let (mut here, mut all) = (Vec::new(), Vec::new());
                    for &old in olds {
                        let was = ends(body, old);
                        let on = was.into_iter().flatten();
                        let on = on.filter(|x| (x.1 - q).length() <= tol);
                        here.extend(on.map(|x| choice(old, x.0)));
                        all.push(match was.map(|x| x.map(|x| choice(old, x.0))) {
                            Some([a, b]) if a == b => a,
                            _ => nearest.get(&(old, piece, w)).copied().flatten(),
                        });
                    }
                    let told = if here.is_empty() { all } else { here };
                    let one = told.first().copied().flatten();
                    (w, one.filter(|_| told.iter().all(|x| *x == one)))
                }),
            ));
        }
        if out.is_empty() {
            // no end is told: still a list, or each would take the whole call's choice
            out.push(EdgeExtension::new(
                EdgeId::from_raw(u32::MAX),
                self.surface_extension,
            ));
        }
        out
    }

    /// The corner style at `v` (row `PF5508`): the [`BlendOptions::corner_at`] there, else
    /// [`BlendOptions::corner`].
    #[must_use]
    pub fn corner_style(&self, v: VertexId) -> CornerChoice {
        self.corner_at
            .iter()
            .rev()
            .find(|c| c.vertex == v)
            .map_or(self.corner, |c| c.corner)
    }

    /// The turn choice at a turn at `v` whose blended edges are `blended`: the rule of the
    /// edge in the highest group that holds at `v`, ties by [`TurnChoice::rank`], else
    /// [`BlendOptions::turn`] (the pin's `resolve_turn_choice`).
    pub(crate) fn turn_at(&self, blended: &[EdgeId], v: VertexId) -> TurnChoice {
        self.edge_turns
            .iter()
            .filter(|t| blended.contains(&t.edge) && t.vertex.is_none_or(|x| x == v))
            .max_by_key(|t| (t.group, t.turn.rank()))
            .map_or(self.turn, |t| t.turn)
    }

    /// Whether any turn may take [`TurnChoice::MitreFirst`] (the pin's `any_mitre_first`):
    /// the blend's turn where no edge has a rule, else any edge's rule.
    pub(crate) fn any_mitre_first(&self) -> bool {
        if self.edge_turns.is_empty() {
            self.turn == TurnChoice::MitreFirst
        } else {
            self.edge_turns
                .iter()
                .any(|t| t.turn == TurnChoice::MitreFirst)
        }
    }

    /// Whether any turn may be swept (the pin's `any_swept`): the blend's turn where no edge
    /// has a rule, else any edge's rule.
    pub(crate) fn any_swept(&self) -> bool {
        if self.edge_turns.is_empty() {
            self.turn == TurnChoice::Swept
        } else {
            self.edge_turns.iter().any(|t| t.turn == TurnChoice::Swept)
        }
    }

    /// These options with each [`TurnChoice::MitreFirst`] made `to` (the pin's
    /// `mitre_first_as`).
    pub(crate) fn mitre_first_as(&self, to: TurnChoice) -> Self {
        let mut out = self.clone();
        out.turn = out.turn.mitre_first_as(to);
        for t in &mut out.edge_turns {
            t.turn = t.turn.mitre_first_as(to);
        }
        out
    }

    pub(crate) fn asked(&self, edge: EdgeId, v: VertexId) -> Option<Length> {
        self.setbacks
            .iter()
            .find(|s| s.edge == edge && s.vertex.is_none_or(|x| x == v))
            .map(|s| s.distance)
    }
}

/// The turn `corner` is asked (its edges' rules, row `PF1268`, else the blend's) and, unless
/// that is the mitre, whether the swept turn builds it.
///
/// Under [`TurnChoice::Auto`] a turn with a setback asked at its vertex, along a round or its
/// sharp edge, is not swept where the setback can be honoured: the turn goes where the
/// mitre's does with that setback, the setback fill (row `PF3149`, 07 §12 rule 4). Whether it
/// can is decided here, before anything is built, by the fill's own hole
/// ([`crate::setback::closed_hole`]: the tests that refuse the mitre's setback as too short,
/// too long or pinched). Where the hole is not laid out the turn is Auto's as without the
/// setback (swept where that is built) and the setback is named, as at an asked swept turn
/// (`NotHonoured::SetbackAtSweptTurn`, `crate::blend_with`); not a retry, nothing is built
/// twice.
fn asked_turn(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(TurnChoice, Option<Result<(), SweptRefusal>>), Halt> {
    // MitreFirst is the mitre in its first pass (kept as asked, as the pin's `pass_on` reads
    // it) and made Auto for its second (`crate::blend_with`)
    let v = corner.vertex();
    let turn = opts
        .turn_at(corner.blended(), v)
        .mitre_first_as(TurnChoice::Mitre);
    let set_back = || {
        corner
            .blended()
            .iter()
            .chain(corner.others())
            .any(|&e| opts.asked(e, v).is_some())
    };
    // perf: where a setback is asked at an Auto turn, its hole is laid out here and again by
    // the fill that takes it (row `PF3149`)
    // on faces neither closed form takes the hole is solved, which no route is chosen by: the
    // setback is not honoured at an Auto turn there (row `PF6266`)
    let honoured =
        || set_back() && crate::setback::closed_hole(body, plan, asks, corner, opts).is_ok();
    let swept = match turn {
        TurnChoice::Mitre => false,
        TurnChoice::Auto => !honoured(),
        _ => true,
    };
    let swept = swept
        .then(|| swept::classify(body, plan, asks, corner, budget, stop))
        .transpose()?;
    Ok((turn, swept))
}

/// Whether the rounds at `corner` are ball rounds of a constant radius along lines beside
/// planes and NURBS faces, one of them a NURBS face at least: the corner a body of planes has
/// where each such face lies on its plane (row `PF7379`). Read from what the faces and edges
/// are stored as; no face is read as a plane.
fn line_rounds_on_nets(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    let blended = corner.blended();
    blended
        .iter()
        .all(|&e| ball_round(plan, asks, e) && size_of(plan, asks, e).is_some())
        && all_lines(body, blended)
        && on_nets(body, blended)
}

/// Whether every face beside `edges` is a plane or a NURBS surface, one of them the latter.
fn on_nets(body: &Brep, edges: &[EdgeId]) -> bool {
    let mut nets = false;
    edges.iter().all(|&e| {
        body.edge(e).is_some_and(|edge| {
            edge.fins()
                .all(|f| match body.face(f.face).map(scx_brep::Face::surface) {
                    Some(Surface::Plane(_)) => true,
                    Some(Surface::Nurbs(_)) => {
                        nets = true;
                        true
                    }
                    _ => false,
                })
        })
    }) && nets
}

/// Whether `corner`, routed `route`, is one of four or more equal ball rounds of one convexity
/// along lines, every edge there rounded, beside NURBS faces, that no asked setback sends to its
/// fill (row `PF7984`): [`crate::flat::corner_flats`] puts it on its planes where its nets are
/// planes, and it is rounded as they are, by one ball, by two and their ridge's round, or
/// filled ([`Apex`]). Where one is not proved a plane or promotion is off it is left to `route`: the
/// one ball touching the nets ([`quadric_ball`]), or the fill.
pub(crate) fn apex_on_nets(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    route: &CornerRoute,
) -> bool {
    let blended = corner.blended();
    matches!(
        route,
        CornerRoute::Built(CornerEvent::Ball)
            | CornerRoute::ViaSetback {
                event: CornerEvent::Setback,
                why: SetbackWhy::Crowded,
                ..
            }
            | CornerRoute::ViaSetback {
                event: CornerEvent::Ball,
                why: SetbackWhy::NotPlanar,
                ..
            }
    ) && matches!(corner.kind(), CornerKind::Meet { bend: Some(_) })
        && blended.len() >= 4
        && corner.others().is_empty()
        && equal_sizes(plan, asks, blended)
        && line_rounds_on_nets(body, plan, asks, corner)
}

/// Whether `route`, to the setback fill, is only for want of a closed form on the NURBS faces
/// at `corner`, whose planes would round it by a ball or a torus (row `PF7379`):
/// refused by name ([`SetbackWhy::NotPlanar`]), never filled, which is another body. A corner
/// whose setback was asked, by a distance or by the setback style, is filled as beside planes.
pub(crate) fn fill_of_another_corner(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    route: &CornerRoute,
) -> bool {
    matches!(
        route,
        CornerRoute::ViaSetback {
            event: CornerEvent::Ball,
            why: SetbackWhy::NotPlanar,
            ..
        }
    ) && corner.others().is_empty()
        && opts.corner_style(corner.vertex()) != CornerChoice::Setback
        && line_rounds_on_nets(body, plan, asks, corner)
}

/// Whether every edge of `blended` is a line by [`crate::flat::line_of`]: a corner whose
/// nets BL60 puts on their planes where they are planes (`flat::corner_flats`).
pub(crate) fn all_lines(body: &Brep, blended: &[EdgeId]) -> bool {
    let tol = body.resolution().approx().mm();
    blended.iter().all(|&e| {
        body.edge(e).is_some_and(|edge| match edge.shape() {
            EdgeShape::Curve { curve, interval } => {
                crate::flat::line_of(curve, *interval, tol).is_some()
            }
            EdgeShape::Collapsed => false,
        })
    })
}

/// Whether `corner`, routed `route`, is a turn of two net ball rounds along lines (or that
/// turn set back by the corner style): one [`crate::flat::corner_flats`] puts on its planes
/// where both rounds' nets are planes, so it is built in closed form (row `BL60`), and leaves
/// to `route`, on the nets, where one is not proved a plane or promotion is off (rows
/// `PF7009`, `PF7014`).
pub(crate) fn turns_on_nets(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    route: &CornerRoute,
) -> bool {
    matches!(
        route,
        CornerRoute::Built(CornerEvent::Turn(_))
            | CornerRoute::ViaSetback {
                event: CornerEvent::Turn(_),
                why: SetbackWhy::SetbackStyle,
                ..
            }
    ) && corner.kind() == CornerKind::Turn
        && all_lines(body, corner.blended())
        && corner
            .blended()
            .iter()
            .all(|&e| ball_round(plan, asks, e) && crate::turn::is_net(plan, e))
}

/// Routes `corner` of `plan` (planned from `asks` on `body`) to the builder that takes it.
/// Total: every corner gets a route, read from the plan and the body.
///
/// The corner style at its vertex ([`BlendOptions::corner_style`], row `PF5508`) is read
/// here, before anything is built:
/// - [`CornerChoice::Auto`]: the fixed table of the corner kinds (`auto_route`).
/// - [`CornerChoice::RollingBall`]: the table's route where it is the ball's own corner,
///   else a refusal by name ([`CornerRoute::RollingBallRefused`], `rolling_ball_route`),
///   never the setback fill.
/// - [`CornerChoice::Setback`]: a corner of two or more blended edges of one convexity, not
///   all chords or chamfers, where they meet ([`CornerKind::Meet`]) or turn under
///   [`TurnChoice::Auto`] or [`TurnChoice::MitreFirst`] ([`CornerKind::Turn`]), goes to the setback fill
///   ([`SetbackWhy::SetbackStyle`]) whatever closed form the table names; where the table
///   sends it there itself, with its own why. A route the table refuses (the rails crossing,
///   a row's) stays refused. The fill builds it or refuses it by name; nothing else is tried.
///   Any other corner of two or more rounds, not chords alone and not a join, is refused by
///   name ([`CornerRoute::SetbackRefused`], `setback_refused`; row `PF5890`, Brett D85), never
///   built by the table's route in its place, unless the table sets it back itself.
///
/// The blend itself reads it within its own budget (`classify_within`); this reading for a
/// caller has none, so it always ends in an answer.
#[must_use]
pub fn classify(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> CornerRoute {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let read = crate::touching::as_balls(asks, &mut budget, &stop);
    let asks = read.as_deref().unwrap_or(asks);
    classify_within(body, plan, asks, corner, opts, &mut budget, &stop).unwrap_or(
        // not reached: no budget to run out, and nothing stops it
        CornerRoute::Unsupported {
            event: CornerEvent::Turn(TurnKind::Swept),
            row: "PF7014",
        },
    )
}

/// [`classify`] within the operation's budget and stop: a turn's route may prove a net floor
/// flat along the turning ball's contact ([`swept`]).
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn classify_within(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerRoute, Halt> {
    let route = auto_route(body, plan, asks, corner, opts, budget, stop)
        .and_then(|route| styled(body, plan, asks, corner, opts, route, budget, stop));
    match route {
        Ok(route) => Ok(route),
        Err(BodyqError::Exhausted { limit }) => Err(Halt::Exhausted(Exhausted { limit })),
        Err(BodyqError::Cancelled) => Err(Halt::Stopped),
        Err(cause) => Ok(CornerRoute::BallUnread { cause }),
    }
}

/// A route's halt as the corner table's error.
const fn halted(h: Halt) -> BodyqError {
    match h {
        Halt::Exhausted(x) => BodyqError::Exhausted { limit: x.limit },
        Halt::Stopped => BodyqError::Cancelled,
    }
}

/// The fixed table's `route` at `corner` as its corner style takes it ([`classify`]).
#[allow(clippy::too_many_arguments)]
fn styled(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    route: CornerRoute,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerRoute, BodyqError> {
    match opts.corner_style(corner.vertex()) {
        CornerChoice::Auto => return Ok(route),
        CornerChoice::RollingBall => {
            return rolling_ball_route(body, plan, asks, corner, route, budget, stop);
        }
        CornerChoice::Setback => {
            if let Some(why) = setback_refused(plan, asks, corner, opts, &route) {
                return Ok(CornerRoute::SetbackRefused(why));
            }
            if !setback_style_takes(plan, asks, corner, opts) {
                return Ok(route);
            }
        }
    }
    let event = match route {
        CornerRoute::Built(event) => event,
        CornerRoute::ThreeTwo { .. }
        | CornerRoute::ChamferPair { .. }
        | CornerRoute::ConcaveNxN => CornerEvent::Mixed,
        CornerRoute::ConvexNxN => CornerEvent::Ball,
        CornerRoute::ViaSetback { .. }
        | CornerRoute::RailsCross { .. }
        | CornerRoute::TurnRefused(_)
        | CornerRoute::Unsupported { .. }
        | CornerRoute::BallUnread { .. }
        | CornerRoute::RollingBallRefused(_)
        | CornerRoute::SetbackRefused(_) => return Ok(route),
    };
    Ok(CornerRoute::ViaSetback {
        event,
        why: SetbackWhy::SetbackStyle,
        fallback: None,
    })
}

/// The rolling ball's route at `corner` (row `PF5508`, [`CornerChoice::RollingBall`]; Brett
/// D65, D66 12-18; t2 1218zq), decided from the corner as planned on the body given, before any
/// pass of the blend takes it apart ([`crate::blend_with`] reads it there first), and from the
/// fixed table's `route` only for which construction builds it. For two or more rounds (not
/// chords alone), in this order:
/// - a sharp edge of the rounds' convexity entering the corner: a turn the table does not
///   sweep, or rounds of one convexity meeting with a sharp edge among them (the concave
///   saddle with its three convex edges; three of four rounds at an apex): refused,
///   [`RollingBallWhy::SharpEdge`] (D65; the mitre stays under Auto);
/// - rounds of unequal radii, unless they are the suitcase ([`suitcase_rolls`]): refused,
///   [`RollingBallWhy::UnequalRadii`] (D66; a variable ball is row `PF5525`), whatever cause
///   the table would set the corner back for, or none;
/// - the ball's own corners, recognised by the table's route: the sphere of equal rounds (a
///   quadric ball, the ridge apex's two spheres and ridge, a law ball) or the suitcase's
///   torus ([`CornerEvent::Ball`]), the swept turn's horn torus, mixed rounds' passes (the
///   ball rolling round the odd round), the concave and convex `N x N` corners, ends, joins
///   and bridges (no corner of rounds meeting); a refusal the table gives stands;
/// - a mitre the table gives where no turn is (a cliff crossed by its sharp edges): refused
///   [`RollingBallWhy::SharpEdge`];
/// - the ball's corner of rounds along lines beside NURBS faces, set back for want of planes
///   alone: kept as it is, to be read again on the faces' planes or rolled in two passes along
///   the nets. Where it gets as far as the fill with neither done it is refused
///   [`SetbackWhy::NotPlanar`] ([`fill_of_another_corner`]); it may be refused for another
///   cause before that;
/// - so is one of four or more such rounds that no one ball proved on the nets touches
///   ([`apex_on_nets`], row `PF7984`): its planes may have two balls and a ridge;
/// - any other route (the setback fill): no rolling ball builds it, refused
///   [`RollingBallWhy::Shape`].
///
/// [`RollingBallWhy::SharpEdge`]: crate::rolling_corner::RollingBallWhy::SharpEdge
/// [`RollingBallWhy::UnequalRadii`]: crate::rolling_corner::RollingBallWhy::UnequalRadii
/// [`RollingBallWhy::Shape`]: crate::rolling_corner::RollingBallWhy::Shape
fn rolling_ball_route(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    route: CornerRoute,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerRoute, BodyqError> {
    use crate::rolling_corner::RollingBallWhy;
    let blended = corner.blended();
    if blended.len() < 2 || all_chords(plan, asks, blended) {
        return Ok(route);
    }
    let refused = CornerRoute::RollingBallRefused;
    let swept = route == CornerRoute::Built(CornerEvent::Turn(TurnKind::Swept));
    match (corner.kind(), &route) {
        (CornerKind::Turn, CornerRoute::TurnRefused(_) | CornerRoute::Unsupported { .. }) => {
            return Ok(route);
        }
        (CornerKind::Turn, _) if !swept => return Ok(refused(RollingBallWhy::SharpEdge)),
        (CornerKind::Meet { bend: Some(_) }, _) if !corner.others().is_empty() => {
            return Ok(refused(RollingBallWhy::SharpEdge));
        }
        _ => {}
    }
    // beside NURBS faces the ball's corner of straight equal rounds, or their suitcase, waits
    // for the faces' planes or for the larger round to go first (row `PF7650`): the style is read
    // again there, and a corner that gets past both undone is refused for its nets, not for its
    // radii or shape
    if matches!(
        &route,
        CornerRoute::ViaSetback {
            event: CornerEvent::Ball,
            why: SetbackWhy::NotPlanar,
            ..
        }
    ) && line_rounds_on_nets(body, plan, asks, corner)
    {
        return Ok(route);
    }
    if matches!(route, CornerRoute::ViaSetback { .. })
        && apex_on_nets(body, plan, asks, corner, &route)
    {
        return Ok(CornerRoute::ViaSetback {
            event: CornerEvent::Ball,
            why: SetbackWhy::NotPlanar,
            fallback: None,
        });
    }
    // G2 rolling-ball corners (zero-setback 3-patch star for one convexity;
    // 2-pass saddle rolling for mixed convexity). Auto routing is unchanged.
    if g2_mixed_rolls(body, plan, asks, corner) {
        return Ok(CornerRoute::Built(CornerEvent::Mixed));
    }
    if g2_one_convexity_rolls(body, plan, asks, corner) {
        return Ok(CornerRoute::ViaSetback {
            event: CornerEvent::Ball,
            why: SetbackWhy::Section,
            fallback: None,
        });
    }
    // laws ending on one common ball are that ball's sphere (row `PF1244`), whatever their
    // sizes along the edges (t2 1218zz); laws ending on different balls are not
    // (`law_coons` shares the Ball route and stays refused)
    if !equal_sizes(plan, asks, blended)
        && !crate::law_ball::takes(body, plan, asks, corner)
        && !quadric_ball::takes_laws(body, plan, asks, corner, budget, stop)?
        && !suitcase_rolls(body, plan, asks, corner)
    {
        return Ok(refused(RollingBallWhy::UnequalRadii));
    }
    // the convex N x N corner of more than four rounds (row PF5933) is an interpolated
    // n-sided patch over sections of different centres, built in no rolling pass: no ball
    // rolls it (t2 1220zzLK). Its three-edge corner (row PF2442) is kept as it was.
    if route == CornerRoute::ConvexNxN && crate::mixed::convex_nxn::n_sided(corner) {
        return Ok(refused(RollingBallWhy::Shape));
    }
    Ok(match route {
        CornerRoute::Built(
            CornerEvent::Ball
            | CornerEvent::Turn(TurnKind::Swept)
            | CornerEvent::Mixed
            | CornerEvent::End(_)
            | CornerEvent::Join(_)
            | CornerEvent::Bridge,
        )
        | CornerRoute::ThreeTwo { .. }
        | CornerRoute::ChamferPair { .. }
        | CornerRoute::ConcaveNxN
        | CornerRoute::ConvexNxN
        | CornerRoute::RailsCross { .. }
        | CornerRoute::TurnRefused(_)
        | CornerRoute::Unsupported { .. }
        | CornerRoute::BallUnread { .. }
        | CornerRoute::RollingBallRefused(_)
        | CornerRoute::SetbackRefused(_) => route,
        // a mitre where no turn is (a cliff crossed by its two sharp edges, row `BL12`)
        CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre | TurnKind::Apart)) => {
            refused(RollingBallWhy::SharpEdge)
        }
        CornerRoute::Built(CornerEvent::Facet | CornerEvent::Apex | CornerEvent::Setback)
        | CornerRoute::ViaSetback { .. } => refused(RollingBallWhy::Shape),
    })
}

/// Whether the rounds at `corner`, their radii unequal, are the suitcase the rolling ball
/// builds (row `PF5508`, Brett D66; the saddle passes' `rolls`, [`saddle`]): three circle
/// rounds, two of one convexity and one radius (the pair) and the third (the odd round)
/// either of the other convexity, the ball rolling round its cylinder (built in one pass, or
/// in the saddle passes past the fold), or of the pair's convexity, at least twice the pair's
/// radius and square to both: the torus the small ball sweeps about its axis
/// ([`suitcase`]). Three distinct radii have no pair, so no single ball.
fn suitcase_rolls(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    let &[a, b, c] = corner.blended() else {
        return false;
    };
    if ![a, b, c].iter().all(|&e| ball_round(plan, asks, e)) {
        return false;
    }
    let bends = [a, b, c].map(|e| bend_of(plan, e));
    if bends.contains(&None) {
        return false;
    }
    let [ba, bb, bc] = bends;
    if ba == bb && bb == bc {
        return suitcase(body, plan, asks, corner).is_ok();
    }
    // both convexities: the pair is the two of one convexity
    let pair = if ba == bb {
        [a, b]
    } else if ba == bc {
        [a, c]
    } else {
        [b, c]
    };
    equal_sizes(plan, asks, &pair)
}

/// Whether the setback style takes `corner` (row `PF5508`, [`CornerChoice::Setback`]): two
/// or more blended edges, not chords or chamfers alone, of one convexity meeting at the
/// vertex, or turning there under [`TurnChoice::Auto`] or [`TurnChoice::MitreFirst`] (row
/// `PF5594`: both passes of `MitreFirst` take it; an explicitly asked mitre or swept turn is
/// built as asked). Rounds of both convexities keep their corner (the two passes of
/// row `BL11`, tangent torus pieces; the Gⁿ ones' order-2 fill): the setback fill of circle
/// rounds bends one way only (`PlanarFillRefusal::MixedConvexity`), so it is not asked.
fn setback_style_takes(
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> bool {
    let blended = corner.blended();
    let kind = match corner.kind() {
        CornerKind::Meet { bend } => bend.is_some(),
        CornerKind::Turn => matches!(
            opts.turn_at(blended, corner.vertex()),
            TurnChoice::Auto | TurnChoice::MitreFirst
        ),
        CornerKind::Mixed | CornerKind::End(_) | CornerKind::Join(_) | CornerKind::Bridge => false,
    };
    kind && blended.len() >= 2 && !all_chords(plan, asks, blended)
}

/// Why the setback style refuses `corner` (row `PF5890`, Brett D85 12-19), from the corner
/// as planned and `Auto`'s `route` there, or `None` where it builds or does not read it. The
/// style is read at a corner of two or more blended edges, not chords or chamfers alone (as
/// the rolling ball's, `rolling_ball_route`). There, where [`setback_style_takes`] does not
/// set it back, the corner is refused by kind ([`SetbackStyleWhy`]), unless `Auto`'s own
/// route is already the setback fill or a set-back closed form (the setback builds it then).
/// A join (two rounds running on into each other, [`CornerKind::Join`]) is no corner to set
/// back: its rounds continue whatever the style, so it is not refused there, unless `Auto`
/// cuts them on a mitre (the crossed cliff, [`SetbackStyleWhy::CrossedCliff`]).
fn setback_refused(
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    route: &CornerRoute,
) -> Option<SetbackStyleWhy> {
    let blended = corner.blended();
    if blended.len() < 2 || all_chords(plan, asks, blended) {
        return None;
    }
    setback_refused_kind(corner.kind(), opts.turn_at(blended, corner.vertex()), route)
}

/// [`setback_refused`] at a corner of two or more rounds, by its kind, the turn asked there
/// and `Auto`'s `route`.
fn setback_refused_kind(
    kind: CornerKind,
    turn: TurnChoice,
    route: &CornerRoute,
) -> Option<SetbackStyleWhy> {
    let why = match kind {
        CornerKind::Meet { bend: Some(_) } => return None,
        // a join's rounds run on into each other whatever the style; but where both supports
        // bend across the two other edges (the crossed cliff, #19144) `Auto` cuts them on a
        // mitre, which was not asked
        CornerKind::Join(_) => {
            return matches!(route, CornerRoute::Built(CornerEvent::Turn(_)))
                .then_some(SetbackStyleWhy::CrossedCliff);
        }
        CornerKind::Turn => match turn {
            TurnChoice::Auto | TurnChoice::MitreFirst => return None,
            TurnChoice::Mitre | TurnChoice::Swept => SetbackStyleWhy::ExplicitTurn,
        },
        CornerKind::Meet { bend: None } | CornerKind::Mixed => SetbackStyleWhy::Mixed,
        CornerKind::End(_) => SetbackStyleWhy::End,
        CornerKind::Bridge => SetbackStyleWhy::Bridge,
    };
    match route {
        CornerRoute::ViaSetback { .. } | CornerRoute::Built(CornerEvent::Setback) => None,
        _ => Some(why),
    }
}

/// The fixed table of corner routes by kind and input geometry ([`CornerChoice::Auto`], the
/// routes before the corner style existed): [`classify`]'s for every style but the
/// setback's corners.
fn auto_route(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerRoute, BodyqError> {
    let v = corner.vertex();
    let blended = corner.blended();
    let constant_round = |e: EdgeId| {
        ask_of(plan, asks, e).is_some_and(|a| {
            a.size.radius().is_some()
                && matches!(a.section, Section::Circle | Section::Smooth { .. })
        })
    };
    let via = |event, why| CornerRoute::ViaSetback {
        event,
        why,
        fallback: None,
    };
    // equal rounds, or a ball's suitcase (only read where the sizes differ)
    let sizes = |event: CornerEvent| {
        if equal_sizes(plan, asks, blended) {
            Ok(())
        } else if event == CornerEvent::Ball {
            suitcase(body, plan, asks, corner).map(|_| ())
        } else {
            Err(SetbackWhy::UnequalSizes)
        }
    };
    // plane rounds; at a turn, also a cylinder and a torus on one plane support (row `BL54d`)
    // a turn of two net rounds whose side rails leave at one point (row BL61): the pin's
    // two-fillet mitre, the nets' intersection ([`crate::turn::net_mitre`]); BL60 puts those
    // of straight edges on their planes first where they have them (`flat::corner_flats`)
    // a turn of two cylinder rounds whose side rails leave apart (row BL64a): the pin's
    // side-face turn ([`side_turn`])
    // a turn of two analytic rounds on one curved support (row NP1): the pin's two-fillet
    // mitre, marched, its side rails leaving at one point or a cylinder cut by the other's
    // plane side face ([`crate::turn::exact_turn`])
    // a ball of three rounds beside planes, cylinders, cones and spheres (row PF898): the
    // pin's `classify_ball` ([`quadric_ball`])
    let planar = |event: CornerEvent,
                  sharp: usize,
                  budget: &mut Budget|
     -> Result<bool, BodyqError> {
        Ok(blended.iter().all(|&e| plane_round(body, e))
            || (event == CornerEvent::Ball && quadric_ball::takes(body, plan, asks, corner, budget, stop)?)
            || (matches!(event, CornerEvent::Turn(_))
                && sharp == 1
                && (crate::turn::plane_turn(body, plan, corner)
                    || crate::turn::closes(body, plan, corner)
                    || crate::turn::side_face_turn(body, plan, corner)
                    // two nets on one plane support, their side rails leaving apart (row
                    // `PF4342`, the pin's bevel-gap patch)
                    || crate::turn::nets_side_turn(body, plan, corner)
                    || crate::turn::exact_turn(body, plan, corner)
                    || crate::turn::mixed_round_turn(body, plan, corner)
                    // two rounds that share no support, stepped (row `PF2459`, the pin's
                    // `calc_rail_limited_fillet_pair` for rounds as for chamfers)
                    || crate::turn::stepped(body, plan, corner)))
            // two rounds on cone walls mirrored at the turn, one off its face (row `PF9582`):
            // the overflow's own trim caps them on the mitre
            || (event == CornerEvent::Turn(TurnKind::Mitre)
                && sharp == 1
                && crate::cone_wall::turns(body, plan, asks, corner))
            // a turn ending on the face between its two side edges (row `PF1619`)
            || (matches!(event, CornerEvent::Turn(_)) && crate::end_face::takes(body, corner)))
    };
    // the closed forms' conditions, in the order they are refused
    let closed = |event: CornerEvent,
                  sharp: usize,
                  budget: &mut Budget|
     -> Result<CornerRoute, BodyqError> {
        let ask = |e: EdgeId| ask_of(plan, asks, e);
        let chords = blended
            .iter()
            .filter(|&&e| ask(e).is_some_and(|a| a.section == Section::Chord))
            .count();
        Ok(if chords > 0 && chords == blended.len() {
            // chords and chamfers alone: plane faces, a corner of their own
            chord_corner(body, plan, asks, corner, opts, budget, stop).map_err(halted)?
        } else if chords > 0
            && event == CornerEvent::Ball
            && corner.others().is_empty()
            && blended.iter().all(|&e| {
                plane_round(body, e)
                    && (ball_round(plan, asks, e)
                        || ask(e).is_some_and(|a| a.section == Section::Chord))
            })
            && blended.len() == 3
            && !blended.iter().any(|&e| opts.asked(e, v).is_some())
        {
            // chords or chamfers among ball rounds, three of one convexity along lines between
            // planes, every edge there blended: the pin's three-sided patch between the rails'
            // crossings (row `PF2442`), which the blend comes to only where `bevel_rim` finds
            // no order that ends the rounds on the chamfers (row `PF8825`)
            CornerRoute::ConvexNxN
        } else if chords > 0 {
            // a chord meeting rounds: no sphere or bisector plane meets both tangentially
            via(event, SetbackWhy::Section)
        } else if matches!(event, CornerEvent::Turn(_))
            && crate::law_turn::takes(body, plan, asks, corner)
            && !blended
                .iter()
                .chain(corner.others())
                .any(|&e| opts.asked(e, v).is_some())
        {
            // law rounds at a turn (row `PF712`): the pin's two-fillet mitre, as for radii
            CornerRoute::Built(event)
        } else if event == CornerEvent::Ball
            && !blended.iter().any(|&e| opts.asked(e, v).is_some())
            && (crate::law_ball::takes(body, plan, asks, corner)
                || quadric_ball::takes_laws(body, plan, asks, corner, budget, stop)?
                || (!(opts.order2_fill == Order2Fill::MinimumVariation
                    && blended.iter().any(|&e| {
                        ask(e).is_some_and(|a| matches!(a.section, Section::Smooth { .. }))
                    }))
                    && crate::law_coons::takes(body, plan, asks, corner)))
        {
            // three law rounds ending on one ball (row `PF1244`): its sphere; or one round
            // ending on both its crossings and the other two apart on their shared face: the
            // pin's four-sided Coons corner
            CornerRoute::Built(event)
        } else if matches!(event, CornerEvent::Turn(TurnKind::Mitre))
            && blended
                .iter()
                .all(|&e| ask(e).is_some_and(mitred_by_section))
            && !blended.iter().all(|&e| ball_round(plan, asks, e))
            && !blended
                .iter()
                .chain(corner.others())
                .any(|&e| opts.asked(e, v).is_some())
            && corner.others().len() == sharp
            && if blended
                .iter()
                .all(|&e| ask(e).is_some_and(|a| a.section == Section::Circle))
            {
                planar(event, sharp, budget)?
            } else {
                crate::turn::closes(body, plan, corner)
                    || crate::turn::nets_side_turn(body, plan, corner)
            }
        {
            // rounds by a width whose angle changes along the edge, or by two distances, at a
            // turn (row `PF12367`): their sections run on to the mitre as they are, so the two
            // faces meet there as two traced balls' do, whatever sizes their sections
            CornerRoute::Built(event)
        } else if blended
            .iter()
            .any(|&e| ask(e).is_some_and(|a| a.size.radius().is_none()))
        {
            via(event, SetbackWhy::SizeNotRadius)
        } else if matches!(event, CornerEvent::Turn(TurnKind::Mitre))
            && matches!(
                opts.turn_at(blended, v),
                TurnChoice::Mitre | TurnChoice::MitreFirst | TurnChoice::Auto
            )
            && blended.iter().all(|&e| constant_round(e))
            && blended
                .iter()
                .any(|&e| ask(e).is_some_and(|a| matches!(a.section, Section::Smooth { .. })))
            && !blended
                .iter()
                .chain(corner.others())
                .any(|&e| opts.asked(e, v).is_some())
            && corner.others().len() == sharp
            && (crate::turn::closes(body, plan, corner)
                || crate::turn::nets_side_turn(body, plan, corner)
                || crate::turn::mixed_round_turn(body, plan, corner))
        {
            // a mitre asked of smooth-section rounds, or a smooth-section round beside a
            // circular one (equal or unequal radii), whose side rails meet at one point or
            // apart on a plane support (row `PF1971`, from PR #1 by `@AlexMitchellMus`): the
            // two nets' rib ([`crate::turn::net_mitre`]) or side-face turn
            // ([`crate::turn::net_side_turn`]), as asked, not a setback fill. The pin refuses
            // the G2 turn (`NotSolid`); the mitre is the body less both rounds' regions cut on
            // the bisector, at the closed form for a box's turn (`g2_turn_mitre.rs`). Auto takes
            // it too (PF1969): the swept turn takes no smooth section, and the setback fill
            // at a turn is tangent only, so the mitre is the one route that keeps the
            // rounds' order of contact; decided here, before anything is built.
            CornerRoute::Built(event)
        } else if !blended.iter().all(|&e| ball_round(plan, asks, e)) {
            via(event, SetbackWhy::Section)
        } else if blended.iter().any(|&e| opts.asked(e, v).is_some())
            // at a turn, a setback asked on its sharp edge too (row `PF933`): the pin refuses
            // it, and scx keeps the setback and its fill where one is asked
            || (matches!(event, CornerEvent::Turn(_))
                && corner.others().iter().any(|&e| opts.asked(e, v).is_some()))
        {
            via(event, SetbackWhy::AskedSetback)
        } else if let Err(why) = sizes(event)
            // a turn crosses a sharp edge, so not every edge at the vertex is blended: the pin
            // sets none back (`classify_setback`) and mitres it, whatever the radii (row `PF933`)
            && !matches!(event, CornerEvent::Turn(_))
        {
            via(event, why)
        } else if !planar(event, sharp, budget)? {
            via(event, SetbackWhy::NotPlanar)
        } else if corner.others().len() != sharp
            // a turn of two rounds crossed by its two other edges (row PF35)
            && !(sharp == 1 && crate::turn::crossed(body, corner))
            && !crate::end_face::takes(body, corner)
        {
            via(event, SetbackWhy::Crowded)
        } else {
            CornerRoute::Built(event)
        })
    };
    // a setback asked at this very vertex where the round only ends: there is no corner to set
    // back. `crate::blend_with` takes such setbacks out up front from the plan of the asks on
    // the body it is given and names each (row `PF3126`), so this is met only on a body a pass
    // made (its plan differs) or where that plan refused: refused there, as the pin refuses
    // it, never left unread (the pin's `arguments_are_checked_before_the_kernel`, PF1372). A
    // setback with no vertex asks for whichever of its edge's ends are set back, so it is not
    // read here.
    if let CornerKind::End(kind) = corner.kind()
        && blended.iter().any(|&e| {
            opts.setbacks
                .iter()
                .any(|s| s.edge == e && s.vertex == Some(v))
        })
    {
        return Ok(via(CornerEvent::End(kind), SetbackWhy::AtEnd));
    }
    Ok(match corner.kind() {
        CornerKind::End(EndKind::OnEndFace) => {
            let event = CornerEvent::End(EndKind::OnEndFace);
            let supports = |e: &EdgeId| -> Option<[FaceId; 2]> {
                let faces: Vec<FaceId> = body.edge(*e)?.fins().map(|f| f.face).collect();
                faces.try_into().ok()
            };
            // two end faces (row BL14h), or one across its own seam (row PF5293): the round
            // is cut by each, the geometry step's
            let two = match blended {
                [e] => supports(e)
                    .is_some_and(|s| cut_by_two(body, corner.others(), s, *e, v).is_some()),
                _ => false,
            };
            // a crowded end whose sides are lines through the feet: the free cap (row BL14i),
            // whatever the section (row PF5182): the pin's free cap is bounded by the end's
            // rib, a chamfer's chord as a round's arc, so a chamfer ends flush there as a
            // round does
            let mut free = || match blended {
                [e] => crate::free_cap::free_cap(body, plan, (v, *e), budget, stop)
                    .map(|cap| matches!(cap, Ok(Some(_))))
                    .map_err(halted),
                _ => Ok(false),
            };
            // faces between two end faces, the end on one's plane, built or refused by that
            // face in the geometry step (row PF976)
            let plane = || match blended {
                [e] => {
                    corner.others().len() > 3 && crate::free_cap::on_end_plane(body, plan, v, *e)
                }
                _ => false,
            };
            // faces between two end faces, the end on one curved one's surface (row PF6777)
            let held = || matches!(corner.hold(), Some(crate::free_cap::EndHold::Crowded(_)));
            // faces between two plane end faces, one's plane holding the other's side edge, which
            // is too short for a cap on both (row PF7669): the crease trim's, built or refused
            // there
            let short = || match blended {
                [e] => {
                    corner.others().len() > 3
                        && supports(e).is_some_and(|s| {
                            crate::free_cap::plane_over_side(body, corner, s).is_some()
                        })
                }
                _ => false,
            };
            // both side edges lean and one is a curve: nothing closes the end (row PF6777)
            if corner.hold() == Some(crate::free_cap::EndHold::Nothing) {
                via(event, SetbackWhy::NoEndSurface)
            } else if corner.others().len() == 2 || two || plane() || held() || free()? || short() {
                CornerRoute::Built(event)
            } else {
                via(event, SetbackWhy::Crowded)
            }
        }
        CornerKind::End(kind @ EndKind::AtSmooth { .. }) => {
            let event = CornerEvent::End(kind);
            // the edge run on into shares a face with the round's (the plan's, row PF982):
            // the cap at the vertex
            match blended {
                [e] if smooth_cap(body, plan, v, *e).is_some_and(|c| spokes_hold(body, &c))
                    && join_read(body, plan, v, *e) =>
                {
                    CornerRoute::Built(event)
                }
                // a convex ball round wider than its face, or leaving it, that the crease trim
                // takes: cut there by its section through the vertex (the pin's section end in a
                // cliff overflow, `fillet_cliff_overflow::section_end`). So is a chamfer where no
                // wall covers a station of its edge from that end (row `PF8833`): one that leaves
                // some of the face ends there on the same section. A concave blend and a chamfer
                // beside a foot not read stay with their other paths
                // (`crate::rollover::concave`, the refusal)
                [e] if (ball_round(plan, asks, *e)
                    || (chamfered(plan, asks, *e)
                        && (crate::side_trim::clear(body, *e, v)
                            || (plan.stops() && crate::side_trim::falls_away(body, *e, v)))))
                    && bend_of(plan, *e) == Some(Bend::Convex)
                    && crease_takes(body, plan, *e, budget, stop).map_err(halted)? =>
                {
                    CornerRoute::Built(event)
                }
                _ => CornerRoute::Unsupported { event, row: "BL10" },
            }
        }
        // rounds that vanish at a tangent vertex (research 80 `BL52d`, `BL52e`): each closes
        // to one point, a collapsed rib between its rails; where two vanish there, all four
        // rails meet at that one vertex
        // and a sheet's free edge at the vertex (#24959): the round open on its section there,
        // built by the geometry step where the section's ends are on the free edges
        // and the second pass's end of a 3x2 corner split across the mixed passes (row
        // PF2005): the corner's patch re-trims the finished round
        // ([`crate::mixed::three_two::after`])
        CornerKind::End(kind @ (EndKind::Vanishes | EndKind::Open | EndKind::OnRound { .. })) => {
            CornerRoute::Built(CornerEvent::End(kind))
        }
        // a run-out end at one end face (row BL35, crate::runout): that face's cut
        CornerKind::End(kind @ EndKind::RunsOut) => {
            let event = CornerEvent::End(kind);
            match blended {
                [e] if crate::runout::end_face(body, plan, v, *e).is_some() => {
                    CornerRoute::Built(event)
                }
                // no end face cuts it, but a plane cap through the vertex closes it (pin
                // `blend_corner::end`, row PT6): the smooth vertex's cap (row BL10), for a
                // chamfer as for a round, the pin ending both with the same code (#17605,
                // row PF1169)
                [e] if runout_cap(body, plan, v, *e).is_some() => CornerRoute::Built(event),
                _ => CornerRoute::Unsupported { event, row: "BL10" },
            }
        }
        // the plan bridges an arc only where every check of the closed form holds
        CornerKind::Bridge => CornerRoute::Built(CornerEvent::Bridge),
        CornerKind::Join(JoinKind::Plain) => CornerRoute::Built(CornerEvent::Join(JoinKind::Plain)),
        CornerKind::Join(JoinKind::Unequal) => via(
            CornerEvent::Join(JoinKind::Unequal),
            SetbackWhy::UnequalSizes,
        ),
        CornerKind::Join(JoinKind::Cliff) => {
            let event = CornerEvent::Join(JoinKind::Cliff);
            // two equal ball rounds between planes along lines, a tangent cliff or square
            // cliffs (crate::cliff), else the row's (no setback: a cliff is no corner of rounds)
            let rounds = blended
                .iter()
                .all(|&e| ball_round(plan, asks, e) && plane_round(body, e));
            if (rounds && equal_sizes(plan, asks, blended) && plane_cliff(body, plan, corner))
                || crate::cliff::tangent(body, plan, corner)
                || crate::cliff::square(body, plan, corner)
            {
                CornerRoute::Built(event)
            } else if rounds
                && equal_sizes(plan, asks, blended)
                && corner.others().len() == 2
                && crate::turn::crossed(body, corner)
            {
                // a join where both supports bend, each across one of the two other edges
                // (the pin's bevel N x 2 corner, #19144): the two links' rounds share no
                // support, so they meet as a crossed turn's do, on the mitre, each pair of side
                // rails apart cut as the pin's `calc_rail_limited_fillet_pair` cuts it
                // ([`crossed_apart`])
                CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre))
            } else {
                CornerRoute::Unsupported { event, row: "BL12" }
            }
        }
        // two rounds that end apart, each on its own free cap (row BL38b): only where no
        // closed form takes the turn, as a crowded one
        // the swept turn where it is asked and built (row PT8b); refused by why where it is
        // asked alone, else the turn's other routes (the pin's Auto)
        // the turn the edges' rules give (row PF1268), else the blend's
        CornerKind::Turn => {
            match asked_turn(body, plan, asks, corner, opts, budget, stop).map_err(halted)? {
                (_, Some(Ok(()))) => CornerRoute::Built(CornerEvent::Turn(TurnKind::Swept)),
                (TurnChoice::Swept, Some(Err(why))) => CornerRoute::TurnRefused(why),
                _ => match closed(CornerEvent::Turn(TurnKind::Mitre), 1, budget)? {
                    CornerRoute::ViaSetback {
                        why: SetbackWhy::Crowded,
                        ..
                    } if blended.iter().all(|&e| ball_round(plan, asks, e))
                        && crate::free_cap::two_caps(body, plan, v, budget, stop)
                            .map_err(halted)?
                            .is_some() =>
                    {
                        CornerRoute::Built(CornerEvent::Turn(TurnKind::Apart))
                    }
                    route => route,
                },
            }
        }
        // three equal convex rounds beside a straight tangent seam of a plane into a cylinder
        // (row `PF2`, #19092): the pin's support change ([`support_ball`]), a torus about the
        // cylinder's axis and a sphere
        CornerKind::Meet { bend: Some(_) }
            if blended.len() == 3 && support_ball::takes(body, plan, asks, corner) =>
        {
            CornerRoute::Built(CornerEvent::Ball)
        }
        CornerKind::Meet { bend: Some(_) } if blended.len() == 3 => {
            closed(CornerEvent::Ball, 0, budget)?
        }
        CornerKind::Meet { bend: Some(_) } if all_chords(plan, asks, blended) => {
            chord_corner(body, plan, asks, corner, opts, budget, stop).map_err(halted)?
        }
        // four or more equal rounds between spheres whose offsets meet in one point, and no
        // other edge (row `PF5326`): the pin's `classify_ball` ([`quadric_ball`]); or beside
        // nets one ball touches (row `PF7984`)
        CornerKind::Meet { bend: Some(_) }
            if blended.len() >= 4
                && quadric_ball::takes(body, plan, asks, corner, budget, stop)? =>
        {
            closed(CornerEvent::Ball, 0, budget)?
        }
        // four or more equal plane rounds and no other edge (row BL29b): one ball where the
        // planes `r` inside the faces meet in one point; four whose planes meet on one short
        // ridge instead, two balls and a round along it (row BL29c); else the corner splits
        // further and the setback vertex blend fills it (BL29c, ruled 12-06: a fill, not
        // the rolling ball; the pin fills it with its own N-sided patch)
        CornerKind::Meet { bend: Some(_) }
            if blended.len() >= 4
                && closed(CornerEvent::Ball, 0, budget)?
                    == CornerRoute::Built(CornerEvent::Ball)
                && let Some(apex) = apex_of(body, plan, asks, corner) =>
        {
            match apex {
                Apex::One | Apex::Ridge(_) => CornerRoute::Built(CornerEvent::Ball),
                Apex::Split => via(CornerEvent::Setback, SetbackWhy::Crowded),
            }
        }
        CornerKind::Meet { bend: Some(_) } => via(CornerEvent::Setback, SetbackWhy::Crowded),
        // three chamfers of both convexities mitred, alone at the vertex (row BL22b, the
        // pin's #23136 mitre): the pair's planes run on over the odd one's wedge until all
        // three meet in one point ([`mixed_ends`])
        CornerKind::Meet { bend: None }
            if blended.len() == 3
                && corner.others().is_empty()
                && all_chords(plan, asks, blended)
                && opts.chamfer_corner == ChamferCorner::Mitre =>
        {
            chord_corner(body, plan, asks, corner, opts, budget, stop).map_err(halted)?
        }
        // the rest of three or more chamfers of both convexities: a facet the pin refuses,
        // four or more it declines, an unblended edge besides (row BL22b)
        CornerKind::Mixed | CornerKind::Meet { bend: None }
            if blended.len() >= 3 && all_chords(plan, asks, blended) =>
        {
            CornerRoute::Unsupported {
                event: CornerEvent::Mixed,
                row: "BL22b",
            }
        }
        // blends of both convexities that continue each other across a cusp, one running
        // out: their rails cross before the corner (research 80 "`BL35j` as built")
        CornerKind::Mixed | CornerKind::Meet { bend: None }
            if let Some(edges) = crate::runout::rails_cross(body, plan, v, blended) =>
        {
            CornerRoute::RailsCross { edges }
        }
        // two constant-radius rounds (circular or smooth, equal or unequal radii) of
        // opposite convexity and one unblended edge (row PT11e): the pin's 3x2 mixed corner
        // ([`crate::mixed::three_two`])
        CornerKind::Mixed
            if corner.others().len() == 1
                && let [a, b] = *blended
                && constant_round(a)
                && constant_round(b) =>
        {
            CornerRoute::ThreeTwo { edges: [a, b] }
        }
        // curvature-continuous rounds of both convexities along every edge there, lines between
        // planes: set back, in one pass (the pin's `blend_corner::setback::classify_setback`,
        // its `mixed` with the fill of order 2)
        CornerKind::Meet { bend: None } if smooth_mixed(body, plan, asks, corner, opts) => {
            via(CornerEvent::Setback, SetbackWhy::Section)
        }
        // every edge rounded, of both convexities, no face's corner concave, more than four:
        // the pin's convex N x N corner and its n-sided patch, in one pass (row PF5933); on
        // NURBS faces, put on their planes first
        CornerKind::Mixed | CornerKind::Meet { bend: None }
            if let Some(route) = mixed_convex_nxn(body, plan, asks, corner) =>
        {
            route
        }
        // concave rounds first, then the convex ones on that body (row BL11)
        CornerKind::Mixed | CornerKind::Meet { bend: None } => {
            CornerRoute::Built(CornerEvent::Mixed)
        }
    })
}

/// Whether `corner` is of both convexities and every edge there, three or more, carries a
/// round of a Gⁿ section (or a circular round alongside a Gⁿ round under
/// [`Order2Fill::MinimumVariation`]) along a line between planes, each of a constant radius.
pub(crate) fn smooth_mixed(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> bool {
    let allow_circle = opts.order2_fill == Order2Fill::MinimumVariation;
    matches!(
        corner.kind(),
        CornerKind::Mixed | CornerKind::Meet { bend: None }
    ) && smooth_rounds(plan, asks, corner, allow_circle, |e| plane_round(body, e))
}

/// Whether a setback is asked at `corner` along one of its rounds where the rounds are of both
/// convexities, a corner the blend does not set back (row `PF5803`). The pin sets back a
/// corner only where it is its same-convexity N x N corner, all convex or all concave, or a
/// corner whose event is the setback, curvature-continuous rounds of both convexities between
/// planes ([`smooth_mixed`]), and refuses a setback at any other (solidcore-ops `blend.rs`
/// `corners`, `CornerRefused`), before its session takes the rounds in passes; so here,
/// before [`Fallback::ConcaveFirst`]'s passes take the corner apart. A chord or chamfer at
/// the corner is left to its own route (the pin refuses a chamfer's setback before it reads
/// a corner). The crossing of two convex ridges with all eight rounds is set back by its own
/// route, asked or not ([`crate::mixed::convex_nxn::sets_back`], row `PF5994`; the pin builds
/// no such corner), so a setback asked there is taken: read by [`setbacks`], which refuses
/// one under the least or past the edge's room by name.
pub(crate) fn mixed_setback(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> bool {
    let v = corner.vertex();
    let blended = corner.blended();
    matches!(
        corner.kind(),
        CornerKind::Mixed | CornerKind::Meet { bend: None }
    ) && blended.iter().any(|&e| opts.asked(e, v).is_some())
        && !blended
            .iter()
            .any(|&e| ask_of(plan, asks, e).is_none_or(|a| a.section == Section::Chord))
        && !smooth_mixed(body, plan, asks, corner, opts)
        && !crate::mixed::convex_nxn::sets_back(body, plan, asks, corner, opts)
}

/// Whether every edge at `corner`, three or more, carries a round of a Gⁿ section (or a
/// circular round alongside a Gⁿ round under [`Order2Fill::MinimumVariation`]) along a line
/// between planes, each of a constant radius, of one convexity or both: the corners the
/// order-2 fill between planes takes (PF911; the pin's `fill_hole_with` at order 2, no face
/// curved).
pub(crate) fn smooth_planar(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> bool {
    let tol = body.resolution().approx().mm();
    let allow_circle = opts.order2_fill == Order2Fill::MinimumVariation;
    smooth_rounds(plan, asks, corner, allow_circle, |e| {
        straight_plane_round(body, e, tol)
    })
}

/// Whether `corner` is a meeting of three or more rounds and nothing else, each of a Gⁿ
/// section (of any order and fullness: the pin's one kind, `SM_FSG_BLEND_CURVE`, whatever its
/// sections' own; `classify_setback`, PF1005) — or, when `allow_circle` is set, a mix of
/// constant-radius `Section::Circle` and `Section::Smooth` with at least one `Smooth` — and a
/// constant radius, each on an edge that `between_planes`.
fn smooth_rounds(
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    allow_circle: bool,
    between_planes: impl Fn(EdgeId) -> bool,
) -> bool {
    let blended = corner.blended();
    if !matches!(corner.kind(), CornerKind::Mixed | CornerKind::Meet { .. })
        || !corner.others().is_empty()
        || blended.len() < 3
    {
        return false;
    }
    let mut any_smooth = false;
    for &e in blended {
        let Some(a) = ask_of(plan, asks, e) else {
            return false;
        };
        if a.size.radius().is_none() || !between_planes(e) {
            return false;
        }
        match a.section {
            Section::Smooth { .. } => any_smooth = true,
            Section::Circle if allow_circle => {}
            _ => return false,
        }
    }
    any_smooth
}

/// [`plane_round`], the edge straight as [`crate::flat::line_of`] proves it within `tol`: a
/// recorded body's straight edge may be a NURBS curve of degree 1.
pub(crate) fn straight_plane_round(body: &Brep, e: EdgeId, tol: f64) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return false;
    };
    let fins: Vec<_> = edge.fins().collect();
    crate::flat::line_of(curve, *interval, tol).is_some()
        && fins.len() == 2
        && fins.iter().all(|f| {
            body.face(f.face)
                .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
        })
}

/// Whether `corner` is the pin's concave N x N corner (`SmFilletCorner::Create`, its
/// `FilletCornerKind::ConcaveNByN`): three or more edges at the vertex, every one blended,
/// of both convexities, not all chamfers (the pin's chamfer corner is its convex one).
pub(crate) fn concave_nxn(plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    matches!(
        corner.kind(),
        CornerKind::Mixed | CornerKind::Meet { bend: None }
    ) && corner.others().is_empty()
        && corner.blended().len() >= 3
        && !all_chords(plan, asks, corner.blended())
}

/// The route of `corner` where it is the pin's convex N x N corner of both convexities whose
/// patch is its n-sided one (row `PF5933`): every edge at the vertex blended, more than four,
/// by ball rounds along lines between plane faces, rounds of both convexities, and no face's
/// corner at the vertex concave: [`CornerRoute::ConvexNxN`]. Two ridges crossing
/// ([`crate::mixed::convex_nxn::crossing_class`]) take it on NURBS faces too, row `PF6266`. The pin's
/// `SmFilletCorner::Create` makes every corner whose edges are all blended (three or more,
/// not its 4 x 3) the concave N x N corner only where `find_concave_edgeuses` finds a face
/// whose corner between two of them is concave (`check_face_complimentary_corner_concavity`,
/// its angle past a half turn by more than [`CONCAVITY_LIMIT_DEG`]), else the convex N x N
/// corner, whichever the edges' convexities; with more than four edges its default patch is
/// `corner_blend_n`'s n-sided patch ([`crate::mixed::convex_nxn::fill`]). Where a face is a
/// NURBS surface the corner is the same (row `PF6552`): put on its planes before anything is
/// built where geometry promotion is on and every face there is proved one
/// ([`crate::flat::flattens`]; the pin reads a planar net as its plane, `plane_of`), else built
/// on the nets themselves. `None` for any other corner: three or four such edges
/// (the pin's three-sided and Coons patches) keep the routes below. Work: topology, one cross
/// product per face.
pub(crate) fn mixed_convex_nxn(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<CornerRoute> {
    let v = corner.vertex();
    let blended = corner.blended();
    if !matches!(
        corner.kind(),
        CornerKind::Mixed | CornerKind::Meet { bend: None }
    ) || !corner.others().is_empty()
        || blended.len() <= 4
        || !blended.iter().all(|&e| ball_round(plan, asks, e))
        || !blended.iter().all(|&e| line_away(body, e, v).is_some())
    {
        return None;
    }
    let bends: Vec<Option<Bend>> = blended.iter().map(|&e| bend_of(plan, e)).collect();
    if !bends.contains(&Some(Bend::Convex)) || !bends.contains(&Some(Bend::Concave)) {
        return None;
    }
    let mut faces: Vec<FaceId> = Vec::with_capacity(blended.len());
    for &e in blended {
        for fin in body.edge(e)?.fins() {
            if !faces.contains(&fin.face) {
                faces.push(fin.face);
            }
        }
    }
    if faces.len() != blended.len() {
        return None;
    }
    let nets = faces.iter().any(|&f| {
        body.face(f)
            .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_)))
    });
    // a net whose normals at the vertex disagree says nothing of its corner
    let corners: Vec<Option<bool>> = faces
        .iter()
        .map(|&f| concave_face_corner(body, f, v))
        .collect();
    if nets
        && corners.contains(&None)
        && !crate::mixed::convex_nxn::crossing_class(body, plan, corner)
    {
        return Some(CornerRoute::ViaSetback {
            event: CornerEvent::Mixed,
            why: SetbackWhy::NotPlanar,
            fallback: None,
        });
    }
    corners
        .iter()
        .all(|c| *c == Some(false))
        .then_some(CornerRoute::ConvexNxN)
}

/// Whether the corner at `v` of `face`, a plane or a NURBS surface, is concave as the pin's
/// `check_face_complimentary_corner_concavity` reads it: the loop arriving at `v` and leaving
/// it turns right by more than [`CONCAVITY_LIMIT_DEG`] about the face's normal (the angle's
/// sine read in radians, as the pin compares it), as [`reflex_at`] reads the loop. `None` for
/// any other face, one whose loop passes `v` other than once, or a net whose normals there
/// ([`net_normals_at`]) do not all answer alike. It chooses the corner's route only: what the
/// face does beyond the vertex is the solve's to check.
fn concave_face_corner(body: &Brep, face: FaceId, v: VertexId) -> Option<bool> {
    // two edges that leave the vertex within this angle of each other, in space, leave together
    const TOGETHER: f64 = 1e-9;
    let f = body.face(face)?;
    let mut uses = f.uses().filter(|u| u.end().id() == v);
    let (u, None) = (uses.next()?, uses.next()) else {
        return None;
    };
    let net = matches!(f.surface(), Surface::Nurbs(_));
    let normals = match f.surface() {
        Surface::Plane(p) => vec![Vec3::from(p.normal(Point2::new(0.0, 0.0)))],
        s @ Surface::Nurbs(_) => net_normals_at(s, &u)?,
        _ => return None,
    };
    let arrive = -crate::runout::leaving(body, u.edge().id(), v)?;
    let leave = crate::runout::leaving(body, u.next().edge().id(), v)?;
    let turn = arrive.cross(leave);
    // the net's images do not say whether the face is the hair between the two edges or all the
    // rest, nor so which normals it has
    if net && arrive.dot(leave) < 0.0 && turn.length() <= TOGETHER {
        return None;
    }
    let concave = |n: &Vec3| turn.dot(*n) < -CONCAVITY_LIMIT_DEG.to_radians();
    let (first, rest) = normals.split_first()?;
    let found = concave(first);
    rest.iter().all(|n| concave(n) == found).then_some(found)
}

/// The natural unit normals of the net `s` where its face's use `u` ends and the next begins:
/// at the end of each one's image, taken onto the domain (the two may end apart, by the
/// vertex's accuracy or at a seam), and on both sides of every knot between them or within their
/// rounding that they are not proved to start on ([`Away::keeps`]), one from every quarter of the
/// parameters the face's own wedge between the images may enter ([`quarters`]). They differ where
/// the face lies across a crease of the net. `None` where one is not read, as at a pole, or the
/// wedge is not.
fn net_normals_at(s: &Surface, u: &scx_brep::Use<'_>) -> Option<Vec<Vec3>> {
    // the image's end at the vertex and the direction into it from there
    let end = |u: &scx_brep::Use<'_>, at_end: bool| {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return None;
        };
        let last = at_end == (u.sense() == Sense::Forward);
        Some(leaves(curve, *interval, last))
    };
    wedge_normals(s, end(&u.next(), false)?, end(u, true)?)
}

/// An image's end at a vertex, and the way it leaves.
#[derive(Debug, Clone, Copy)]
struct Leaving {
    /// The end as computed.
    at: Point2,
    /// The end, enclosed.
    held: Point2<Ivl>,
    /// How the image leaves it.
    away: Away,
}

/// The end of `curve` over `over`, its `last` or its first, and how it leaves it.
fn leaves(curve: &Curve2, over: Extent1d, last: bool) -> Leaving {
    let t = if last { over.max() } else { over.min() };
    Leaving {
        at: curve.point(t),
        held: curve.point_over(Ivl::from(t)),
        away: Away::of(curve, over, last),
    }
}

/// [`net_normals_at`] of the wedge that turns from the image leaving the vertex, `out`, to the one
/// coming `back`.
fn wedge_normals(s: &Surface, out: Leaving, back: Leaving) -> Option<Vec<Vec3>> {
    let quarters = quarters(&out.away, &back.away)?;
    // `x` on the domain, at its end from inside
    let within = |d: scx_num::domain::ParamDomain, x: f64, side: Approach| match d {
        scx_num::domain::ParamDomain::Bounded(e) if x >= e.max() => (e.max(), Approach::Below),
        scx_num::domain::ParamDomain::Bounded(e) if x <= e.min() => (e.min(), Approach::Above),
        _ => (x, side),
    };
    let d = s.domain();
    // where one parameter is read, from the quarter's side (`None`) or from the side given: the
    // knot both images are computed to end on, where each is proved to keep to its own side of it
    // from its end on and no other knot may lie between it and an end; else the ends of what holds
    // both images' ends, and each knot in it, which the ends may lie on either side of, from both.
    // Ends more than half the
    // domain apart are the two sides of a seam, with nothing between them.
    let read = |axis: ParamAxis, [a, b]: [f64; 2], [p, q]: [Ivl; 2]| {
        let Surface::Nurbs(n) = s else {
            return vec![(a, None), (b, None)];
        };
        let whole = Ivl::new(p.lo.min(q.lo), p.hi.max(q.hi));
        let dom = n.knot_vector(axis).domain();
        let spans = if whole.hi - whole.lo > 0.5 * (dom.max() - dom.min()) {
            vec![p, q]
        } else {
            vec![whole]
        };
        let mut knots: Vec<f64> = n.knots(axis).to_vec();
        knots.retain(|k| spans.iter().any(|x| (x.lo..=x.hi).contains(k)));
        knots.dedup();
        let kept = out.away.keeps(axis) && back.away.keeps(axis);
        if a == b && kept && knots == [a] {
            return vec![(a, None)];
        }
        let sides = [Approach::Below, Approach::Above];
        let ends = spans.iter().flat_map(|x| [(x.lo, None), (x.hi, None)]);
        ends.chain(
            knots
                .iter()
                .flat_map(|&k| sides.map(|side| (k, Some(side)))),
        )
        .collect()
    };
    // the unit normal, each partial taken over its parameter's whole domain first: whether the two
    // are too short to have one does not hang on the parameters' scales either
    let normal = |at: Point2, side: [Approach; 2]| {
        let Surface::Nurbs(n) = s else {
            return s.normal(at, side).map(scx_num::math::UnitVec3::as_vec);
        };
        let over = |axis: ParamAxis| {
            let d = n.knot_vector(axis).domain();
            d.max() - d.min()
        };
        let j = n.jet::<1>(at.to_array(), side).ok()?;
        let su = Vec3::from_array(j.get(1, 0)?) * over(ParamAxis::U);
        let sv = Vec3::from_array(j.get(0, 1)?) * over(ParamAxis::V);
        su.cross(sv)
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec)
    };
    let us = read(
        ParamAxis::U,
        [out.at.x, back.at.x],
        [out.held.x, back.held.x],
    );
    let vs = read(
        ParamAxis::V,
        [out.at.y, back.at.y],
        [out.held.y, back.held.y],
    );
    let mut found = Vec::new();
    for &[su, sv] in &quarters {
        for &(x, given_u) in &us {
            for &(y, given_v) in &vs {
                let (x, su) = within(d.u, x, given_u.unwrap_or(su));
                let (y, sv) = within(d.v, y, given_v.unwrap_or(sv));
                found.push(normal(Point2::new(x, y), [su, sv])?);
            }
        }
    }
    Some(found)
}

/// The natural unit normal of `face`'s net `s` at its vertex `v`, read at the parameter where
/// the face's own trim turns there, over the face's own wedge between the two images there: from
/// every quarter of the parameter's surroundings the wedge enters ([`quarters`]), the quarters
/// parted by the parameter's two lines, along which the net may have a crease or its domain end.
///
/// A knot is at the parameter where both images are computed to end on it and each is proved to
/// keep to its own side of it from there on ([`Away::keeps`]): an end computed on a knot need not
/// be on it, and one short of it crosses it. Where that is not so, or another knot is as near,
/// every knot between the two ends, each with its rounding, is read from both its sides: which
/// span the face starts in is not known there. No reading is moved to a knot, and none of this
/// asks how far the parameters lie from their origin.
///
/// `None` where two of the normals read differ (a crease the face lies across, or may), where the
/// trim passes `v` other than once, its two images end apart (at a seam or a pole), or they may
/// leave along one direction.
pub(crate) fn net_normal_at(face: scx_brep::Face<'_>, s: &Surface, v: VertexId) -> Option<Vec3> {
    let mut uses = face.uses().filter(|u| u.end().id() == v);
    let (u, None) = (uses.next()?, uses.next()) else {
        return None;
    };
    // the image's end at `v`, and how it leaves it
    let end = |u: &scx_brep::Use<'_>, at_end: bool| {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return None;
        };
        let last = at_end == (u.sense() == Sense::Forward);
        let t = if last { interval.max() } else { interval.min() };
        let held = curve.point_over(Ivl::from(t));
        Some((curve.point(t), held, Away::of(curve, *interval, last)))
    };
    let ((p, p_in, back), (q, q_in, out)) = (end(&u, true)?, end(&u.next(), false)?);
    // where the parameter is read along one axis, from the quarter's side (`None`) or from both:
    // the two ends' own point or knot, or each knot that may be it
    let reads = |axis: ParamAxis, [p, q]: [f64; 2], [x, y]: [Ivl; 2]| {
        let Surface::Nurbs(n) = s else {
            return vec![(p, None)];
        };
        let held = x.hull(y);
        let mut knots: Vec<f64> = n.knots(axis).to_vec();
        knots.retain(|k| (held.lo..=held.hi).contains(k));
        knots.dedup();
        match knots[..] {
            [] => vec![(p, None)],
            [k] if p == k && q == k && out.keeps(axis) && back.keeps(axis) => vec![(k, None)],
            _ => knots
                .iter()
                .flat_map(|&k| [Approach::Below, Approach::Above].map(|side| (k, Some(side))))
                .collect(),
        }
    };
    // two ends farther apart than a small part of the face, and than the last places of the
    // parameter, are not one
    let size = face.uv_box()?.size();
    let apart = |x: Ivl, y: Ivl, size: f64| {
        x.lo.max(y.lo) - x.hi.min(y.hi) > 1e-9 * size + 8.0 * f64::EPSILON * x.mag()
    };
    if apart(p_in.x, q_in.x, size.x) || apart(p_in.y, q_in.y, size.y) {
        return None;
    }
    let us = reads(ParamAxis::U, [p.x, q.x], [p_in.x, q_in.x]);
    let vs = reads(ParamAxis::V, [p.y, q.y], [p_in.y, q_in.y]);
    let mut found: Option<Vec3> = None;
    for sides in quarters(&out, &back)? {
        for &(x, su) in &us {
            for &(y, sv) in &vs {
                let from = [su.unwrap_or(sides[0]), sv.unwrap_or(sides[1])];
                let n = s.normal(Point2::new(x, y), from)?.as_vec();
                if found.is_some_and(|m| (m - n).length() > 1e-9) {
                    return None;
                }
                found = Some(n);
            }
        }
    }
    found
}

/// How a trim's image leaves one of its ends: the direction there, enclosed, and for each
/// parameter which side of the end's own line the image runs on next to it: on the line all along
/// (`Equal`), below or above it, or not known (`None`).
#[derive(Debug, Clone, Copy)]
struct Away {
    way: Vec2<Ivl>,
    side: [Option<Ordering>; 2],
    /// For each parameter, on which sides of the end's place as computed the image's own end may
    /// be: the least and the most sign of the one less the other.
    stands: [[i32; 2]; 2],
}

/// The least and the most sign `x` may have.
fn signs(x: Ivl) -> [i32; 2] {
    [x.lo, x.hi].map(|x| i32::from(x > 0.0) - i32::from(x < 0.0))
}

impl Away {
    /// How `curve` leaves the end of `over`, its `last` or its first. A side is known by the sign
    /// of the direction, however small, or where that may vanish by the whole image: its control
    /// points, or its direction all along, never crossing the line. A rational curve's side is
    /// known only where its stored points say the same ([`stored_away`]), and its direction is
    /// enclosed by both. Where the end itself is comes from the numbers the curve is evaluated from.
    fn of(curve: &Curve2, over: Extent1d, last: bool) -> Self {
        let turned = |d: Vec2<Ivl>| if last { Vec2::new(-d.x, -d.y) } else { d };
        let (t, side) = if last {
            (over.max(), Approach::Below)
        } else {
            (over.min(), Approach::Above)
        };
        let [d] = curve.jet_over::<Ivl, 1>(Ivl::from(t), side).d;
        let way = turned(d);
        let whole = match curve {
            Curve2::Nurbs(n) if n.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0)) => {
                let at = curve.point(t);
                let off = |of: fn(&[f64; 2]) -> f64, at: f64| {
                    n.points()
                        .iter()
                        .map(|p| of(p) - at)
                        .fold([0.0_f64; 2], |[lo, hi], x| [lo.min(x), hi.max(x)])
                };
                [off(|p| p[0], at.x), off(|p| p[1], at.y)]
            }
            _ => {
                let [d] = curve.enclose_jet_over(over.min(), over.max()).d;
                let d = turned(d);
                [[d.x.lo, d.x.hi], [d.y.lo, d.y.hi]]
            }
        };
        let side = |d: Ivl, [lo, hi]: [f64; 2]| {
            if d.lo > 0.0 {
                Some(Ordering::Greater)
            } else if d.hi < 0.0 {
                Some(Ordering::Less)
            } else if lo >= 0.0 && hi <= 0.0 {
                Some(Ordering::Equal)
            } else if lo >= 0.0 {
                Some(Ordering::Greater)
            } else if hi <= 0.0 {
                Some(Ordering::Less)
            } else {
                None
            }
        };
        let at = curve.point(t);
        let gap = {
            let end = curve.point_over(Ivl::from(t));
            [end.x - Ivl::from(at.x), end.y - Ivl::from(at.y)]
        };
        let stands = match curve {
            Curve2::Line(l) => {
                let (o, d, t) = (l.origin(), l.direction(), Expansion::of(t));
                [(o.x, d.x, at.x), (o.y, d.y, at.y)].map(|(o, d, at)| {
                    let off = Expansion::difference(o, at).add(&Expansion::of(d).mul(&t));
                    [off.sign(); 2]
                })
            }
            Curve2::Nurbs(n) => end_signs(n.knot_vector(), n.points(), None, (t, last), at, gap),
            _ => gap.map(signs),
        };
        let read = Self {
            way,
            side: [side(way.x, whole[0]), side(way.y, whole[1])],
            stands,
        };
        let Curve2::Nurbs(n) = curve else {
            return read;
        };
        let Some((q, w)) = n.weighted_points().zip(n.weights()) else {
            return read;
        };
        let stored = stored_away(n, q, w, t, last, curve.point(t));
        let (x, y) = (stored.way, read.way);
        let both = |i: usize| match (read.side.get(i), stored.side.get(i)) {
            (Some(a), Some(b)) if a == b => *a,
            _ => None,
        };
        Self {
            way: Vec2::new(x.x.hull(y.x), x.y.hull(y.y)),
            side: [both(0), both(1)],
            stands: stored.stands,
        }
    }

    /// Whether the image, from its own end on, is proved to keep to the side `side` names of its
    /// computed end's line: the end is on the line, or already on that side. An image that starts
    /// on the other side crosses the line, however surely its direction leads away from it.
    fn keeps(&self, axis: ParamAxis) -> bool {
        let (side, [least, most]) = match axis {
            ParamAxis::U => (self.side[0], self.stands[0]),
            ParamAxis::V => (self.side[1], self.stands[1]),
        };
        match side {
            Some(Ordering::Greater) => least >= 0,
            Some(Ordering::Less) => most <= 0,
            Some(Ordering::Equal) | None => least == 0 && most == 0,
        }
    }

    /// Every place round the compass the image may leave towards: 0 along the first parameter, 1
    /// between that and the second, 2 along the second, and so on round to 7.
    fn compass(&self) -> Vec<u8> {
        use Ordering::{Equal, Greater, Less};
        let may = |side: Option<Ordering>| match side {
            Some(s) => vec![s],
            None => vec![Less, Equal, Greater],
        };
        let mut at = Vec::new();
        for x in may(self.side[0]) {
            for y in may(self.side[1]) {
                at.extend(match (x, y) {
                    (Greater, Equal) => Some(0),
                    (Greater, Greater) => Some(1),
                    (Equal, Greater) => Some(2),
                    (Less, Greater) => Some(3),
                    (Less, Equal) => Some(4),
                    (Less, Less) => Some(5),
                    (Equal, Less) => Some(6),
                    (Greater, Less) => Some(7),
                    (Equal, Equal) => None,
                });
            }
        }
        at
    }
}

/// How the rational curve `n` leaves its point at `t`, its `last` or its first, by the stored
/// homogeneous points `q` and weights `w` it is evaluated from. Its points `q / w` do not tell:
/// they are rounded, and a curve whose points are all on a line can leave it. A side is known by
/// the sign of the direction, taken from the stored numbers, or where that may vanish by
/// `sum N_i (q_i - at w_i)`, each term's sign exact: over the piece next to the end, or where all of
/// that is on the line, over the whole curve.
fn stored_away(
    n: &scx_nurbs::NurbsCurve<2>,
    q: &[[f64; 2]],
    w: &[f64],
    t: f64,
    last: bool,
    at: Point2,
) -> Away {
    let side = if last {
        Approach::Below
    } else {
        Approach::Above
    };
    let unknown = Away {
        way: Vec2::new(Ivl::whole(), Ivl::whole()),
        side: [None; 2],
        stands: [[-1, 1]; 2],
    };
    let k = n.knot_vector();
    let Ok(span) = k.span(t, side) else {
        return unknown;
    };
    if !w.iter().all(|&w| w > 0.0) {
        return unknown;
    }
    let homogeneous = q.iter().zip(w).map(|([x, y], &w)| [*x, *y, w]).collect();
    let Ok(h) = scx_nurbs::NurbsCurve::<3>::new(k.clone(), homogeneous, None) else {
        return unknown;
    };
    let ([x, y, over], [[dx, dy, dw]]) = h.jet_over::<Ivl, 1>(Ivl::from(t), side);
    let by = |x: Ivl, dx: Ivl| {
        let d = (dx * over - x * dw) / (over * over);
        if last { -d } else { d }
    };
    let way = Vec2::new(by(x, dx), by(y, dy));
    // the one side all of these are on
    let one = |signs: &[i32]| {
        let (up, down) = (signs.iter().any(|&s| s > 0), signs.iter().any(|&s| s < 0));
        match (up, down) {
            (true, false) => Some(Ordering::Greater),
            (false, true) => Some(Ordering::Less),
            (false, false) => Some(Ordering::Equal),
            (true, true) => None,
        }
    };
    let on = |d: Ivl, at: f64, of: fn(&[f64; 2]) -> f64| {
        if d.lo > 0.0 {
            return Some(Ordering::Greater);
        }
        if d.hi < 0.0 {
            return Some(Ordering::Less);
        }
        let signs: Vec<i32> = q
            .iter()
            .zip(w)
            .map(|(q, &w)| off_line(of(q), w, at))
            .collect();
        match one(signs.get(span - k.degree()..=span)?) {
            Some(Ordering::Equal) => one(&signs),
            side => side,
        }
    };
    Away {
        way,
        side: [on(way.x, at.x, |p| p[0]), on(way.y, at.y, |p| p[1])],
        stands: end_signs(
            k,
            q,
            Some(w),
            (t, last),
            at,
            [x - over * Ivl::from(at.x), y - over * Ivl::from(at.y)],
        ),
    }
}

/// The exact sign of `q - at w`: the side of the line at `at` that the homogeneous point `(q, w)`,
/// `w` above zero, is on.
fn off_line(q: f64, w: f64, at: f64) -> i32 {
    let line = Expansion::of(at).mul(&Expansion::of(w));
    Expansion::of(q).sub(&line).sign()
}

/// On which sides of `at` the point at `t` of the curve on `k` with homogeneous points `q`, `w`
/// (all above zero; 1 where not given) may be, along each parameter: the least and the most sign.
///
/// Where the knots clamp the curve to one of its points at `t`, seen from its piece before it
/// (`last`) or after, that point's own exact sign. Elsewhere the point is a mean of the piece's, so
/// it is on no side none of them is on, nor on one that `gap`, which encloses the difference times
/// a weight above zero, leaves out.
fn end_signs(
    k: &KnotVector,
    q: &[[f64; 2]],
    w: Option<&[f64]>,
    (t, last): (f64, bool),
    at: Point2,
    gap: [Ivl; 2],
) -> [[i32; 2]; 2] {
    let p = k.degree();
    let side = if last {
        Approach::Below
    } else {
        Approach::Above
    };
    let bare = gap.map(signs);
    let Ok(span) = k.span(t, side) else {
        return bare;
    };
    // the curve is at one point where `p` knots of the piece's end are at `t`
    let (one, run) = if last {
        (span, span + 1..=span + p)
    } else {
        (span - p, span + 1 - p..=span)
    };
    let clamped = k
        .knots()
        .get(run)
        .is_some_and(|run| run.iter().all(|&k| k == t));
    let piece = if clamped { one..=one } else { span - p..=span };
    let off = |of: fn(&[f64; 2]) -> f64, at: f64, [lo, hi]: [i32; 2]| {
        let sign = |i: usize| {
            let w = w.map_or(Some(1.0), |w| w.get(i).copied())?;
            Some(off_line(of(q.get(i)?), w, at))
        };
        let Some(found) = piece.clone().map(sign).collect::<Option<Vec<i32>>>() else {
            return [lo, hi];
        };
        let least = found.iter().copied().min().unwrap_or(-1);
        let most = found.iter().copied().max().unwrap_or(1);
        [least.max(lo), most.min(hi)]
    };
    let [x, y] = bare;
    [off(|p| p[0], at.x, x), off(|p| p[1], at.y, y)]
}

/// The quarters of a parameter's surroundings, each by its side of the two lines, that the wedge
/// turning left from the image `out` to the image coming `back` may enter, by signs alone: one it
/// enters by however small an angle is among them. `None` where the two may leave one way, so the
/// wedge may be a hair or all but a hair of the turn.
fn quarters(out: &Away, back: &Away) -> Option<Vec<[Approach; 2]>> {
    use Approach::{Above, Below};
    let mut entered = [false; 4];
    for from in out.compass() {
        for to in back.compass() {
            let round = if from == to {
                // within one quarter: from `out` on to `back`, or round to it
                let turn = out.way.x * back.way.y - out.way.y * back.way.x;
                match (from % 2, turn.lo > 0.0, turn.hi < 0.0) {
                    (1, true, _) => 0,
                    (1, _, true) => 8,
                    // two ways apart are not one way along a line
                    (_, true, _) | (_, _, true) => continue,
                    _ => return None,
                }
            } else {
                (to + 8 - from) % 8
            };
            for at in (from..=from + round).filter(|at| at % 2 == 1) {
                if let Some(e) = entered.get_mut(usize::from(at % 8 / 2)) {
                    *e = true;
                }
            }
        }
    }
    let all = [
        [Above, Above],
        [Below, Above],
        [Below, Below],
        [Above, Below],
    ];
    let found: Vec<_> = all
        .into_iter()
        .zip(entered)
        .filter_map(|(q, e)| e.then_some(q))
        .collect();
    (!found.is_empty()).then_some(found)
}

/// The sine of the pin's fillet tangency, 10 degrees (`edge_refusals::DEFAULT_TANGENCY`),
/// which its Mixed corner ([`mixed_rounds`]) and its End at a smooth vertex (the crease trim's
/// `smooth`) read.
pub(crate) const PIN_TANGENCY_SIN: f64 = 0.173_648_177_666_930_35;
/// The cosine of the pin's tangency angle, 10 degrees (`cos(10 deg)`, of the same angle as
/// [`PIN_TANGENCY_SIN`]).
pub(crate) const PIN_TANGENCY_COS: f64 = 0.984_807_753_012_208;

/// The ring of a corner where a convex and a concave blend meet (the pin's `mixed_ring`).
#[derive(Debug, Clone, Copy)]
pub(crate) struct MixedRing {
    /// `B1`'s edge, between `T` and `f1`.
    pub(crate) convex: EdgeId,
    /// `B2`'s edge, between `T` and `f2`.
    pub(crate) concave: EdgeId,
    /// `T`'s other face at each: `B1`'s and `B2`'s.
    pub(crate) f1: FaceId,
    pub(crate) f2: FaceId,
    /// The unblended edge on `f1`.
    pub(crate) seam: EdgeId,
    /// Of four edges, the unblended edge on `f2`, with one face between it and the seam.
    pub(crate) beyond: Option<EdgeId>,
}

/// The ring at `corner`: two blends of opposite convexity, not both chamfers, with a common
/// plane face `T`, and an unblended seam between their other faces; or, of four edges, the
/// seam on the convex blend's other face and an edge beyond it on the concave blend's, with
/// one face between them. `None` for any other corner. Work: topology.
pub(crate) fn mixed_ring(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<MixedRing> {
    let (CornerKind::Mixed, &[a, b]) = (corner.kind(), corner.blended()) else {
        return None;
    };
    if all_chords(plan, asks, corner.blended()) {
        return None;
    }
    let (convex, concave) = match (bend_of(plan, a), bend_of(plan, b)) {
        (Some(Bend::Convex), Some(Bend::Concave)) => (a, b),
        (Some(Bend::Concave), Some(Bend::Convex)) => (b, a),
        _ => return None,
    };
    let faces = |e: EdgeId| -> Option<[FaceId; 2]> {
        let fins: Vec<_> = body.edge(e)?.fins().collect();
        match fins.as_slice() {
            [f, g] if f.face != g.face => Some([f.face, g.face]),
            _ => None,
        }
    };
    let (fx, fc) = (faces(convex)?, faces(concave)?);
    // T: the blends' common face, a plane
    let t = fx.iter().copied().find(|f| fc.contains(f))?;
    if !matches!(body.face(t)?.surface(), Surface::Plane(_)) {
        return None;
    }
    let other = |fs: [FaceId; 2], not: FaceId| match fs {
        [f, g] if f == not => Some(g),
        [f, g] if g == not => Some(f),
        _ => None,
    };
    let (f1, f2) = (other(fx, t)?, other(fc, t)?);
    if f1 == f2 {
        return None;
    }
    // which unblended edge is the seam
    let (seam, beyond) = match *corner.others() {
        [seam] => {
            let fs = faces(seam)?;
            (fs.contains(&f1) && fs.contains(&f2)).then_some((seam, None))?
        }
        [x, y] => [(x, y), (y, x)].into_iter().find_map(|(seam, beyond)| {
            let (sf, bf) = (faces(seam)?, faces(beyond)?);
            let between = other(sf, f1)?;
            (between != t && other(bf, f2) == Some(between)).then_some((seam, Some(beyond)))
        })?,
        _ => return None,
    };
    Some(MixedRing {
        convex,
        concave,
        f1,
        f2,
        seam,
        beyond,
    })
}

/// The two blended edges of `corner` where it is the pin's Mixed corner of rounds (row
/// `PT15f`; the pin's `blend::blend_corner::mixed::classify_mixed` and its session refusal,
/// #22151): a [`MixedRing`] whose blends are tangent to each other at the vertex, with a
/// straight seam tangent there, and of four edges its line run on past the vertex (the edge
/// beyond, also straight and tangent there). The pin refuses that corner before it
/// builds either round (`MIXED_ROUNDS_NOT_BUILT`). `None` where any test of the shape fails.
///
/// Work: topology, one leaving tangent per edge, the seam's (and the edge beyond's) faces
/// read at the vertex, and a line test of each.
///
/// # Errors
///
/// A spent budget or a stop while the faces are read.
pub(crate) fn mixed_rounds(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<MixedRing>>, crate::InsertError> {
    let v = corner.vertex();
    let Some(ring) = mixed_ring(body, plan, asks, corner) else {
        return Ok(Retried::clean(None));
    };
    // G1 at the vertex: the blended edges leave it along one tangent, in either sense (the
    // pin's `test_g1_continuity`)
    let leave = |e: EdgeId| crate::runout::leaving(body, e, v);
    let parallel = |p: Vec3, q: Vec3| p.cross(q).length() <= PIN_TANGENCY_SIN;
    let (Some(lx), Some(lc)) = (leave(ring.convex), leave(ring.concave)) else {
        return Ok(Retried::clean(None));
    };
    if !parallel(lx, lc) {
        return Ok(Retried::clean(None));
    }
    let mut retried = None;
    for e in core::iter::once(ring.seam).chain(ring.beyond) {
        if !straight(body, e, tol) || !smooth_at(body, e, v, budget, stop)?.owing(&mut retried) {
            return Ok(Retried {
                value: None,
                retried,
            });
        }
    }
    if let Some(beyond) = ring.beyond {
        let (Some(down), Some(up)) = (leave(ring.seam), leave(beyond)) else {
            return Ok(Retried {
                value: None,
                retried,
            });
        };
        if down.dot(up) >= 0.0 || !parallel(down, up) {
            return Ok(Retried {
                value: None,
                retried,
            });
        }
    }
    Ok(Retried {
        value: Some(ring),
        retried,
    })
}

/// Whether edge `e` is a line, or a NURBS curve proved within `tol` of one
/// ([`crate::flat::line_of`]).
pub(crate) fn straight(body: &Brep, e: EdgeId, tol: f64) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    match edge.shape() {
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } => true,
        EdgeShape::Curve {
            curve: c @ Curve::Nurbs(_),
            interval,
        } => crate::flat::line_of(c, *interval, tol).is_some(),
        _ => false,
    }
}

/// [`tangent_at`] for a blend's own refusals.
pub(crate) fn smooth_at(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, crate::InsertError> {
    tangent_at(body, e, v, budget, stop).map_err(|e| match e {
        TraceError::Exhausted(x) => x.into(),
        _ => crate::InsertError::Stopped,
    })
}

/// Whether edge `e`'s two faces meet tangentially at its end `v`, to the pin's tangency. An
/// edge that is gone, has no curve or is not between two faces is decided not tangent (by its
/// topology). Retry, declared (RD18, PF1205): a face whose foot at `v` is refused
/// ([`TraceError::NoFoot`]) is read as not tangent, as the pin's
/// `check_tangential_edgeuse_at_vertex` (`fillet_corner/topology.rs`) reads its failed binormal
/// evaluation as `FALSE` (`or_false`); the answer is then handed up owing [`Owed::PinRetry`].
///
/// # Errors
///
/// [`TraceError::Exhausted`] or [`TraceError::Stopped`] where the read runs out or is
/// stopped.
pub(crate) fn tangent_at(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, TraceError> {
    tangent_within(body, e, v, PIN_TANGENCY_SIN, budget, stop)
}

/// [`tangent_at`] to the angle whose sine is `sin`: the faces' normals at `v` within it.
///
/// # Errors
///
/// As [`tangent_at`].
pub(crate) fn tangent_within(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    sin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, TraceError> {
    let Some(edge) = body.edge(e) else {
        return Ok(Retried::clean(false));
    };
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Ok(Retried::clean(false));
    };
    let t = if edge.start().id() == v {
        interval.min()
    } else {
        interval.max()
    };
    match crate::chain::read(body, e, t, budget, stop) {
        Ok(r) => {
            let [n0, n1] = r.n;
            Ok(Retried::clean(n0.cross(n1).length() <= sin))
        }
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
        Err(TraceError::NoFoot { .. }) => Ok(Retried {
            value: false,
            retried: Some(Owed::PinRetry),
        }),
        Err(_) => Ok(Retried::clean(false)),
    }
}

/// The convex and the concave blended edge of `corner` where it is a convex and a concave
/// blend, not both chamfers, meeting at a vertex of four edges (two blended, two not): the
/// pin's `FilletCorner::create` refuses that corner, other than its Mixed one
/// ([`mixed_rounds`], read first by the caller), with `MIXED_CORNER_OF_FOUR_EDGES` (#10876).
/// `None` for any other corner. Work: topology and the plan's convexities.
pub(crate) fn mixed_of_four_edges(
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<[EdgeId; 2]> {
    let (CornerKind::Mixed, &[a, b]) = (corner.kind(), corner.blended()) else {
        return None;
    };
    if corner.others().len() != 2 || all_chords(plan, asks, corner.blended()) {
        return None;
    }
    match (bend_of(plan, a)?, bend_of(plan, b)?) {
        (Bend::Convex, Bend::Concave) => Some([a, b]),
        (Bend::Concave, Bend::Convex) => Some([b, a]),
        _ => None,
    }
}

/// Whether every edge at the corner is blended by a chord or a chamfer.
fn all_chords(plan: &Plan, asks: &[BlendAsk], blended: &[EdgeId]) -> bool {
    !blended.is_empty()
        && blended
            .iter()
            .all(|&e| ask_of(plan, asks, e).is_some_and(|a| a.section == Section::Chord))
}

/// Routes a corner where chords and chamfers alone meet (rows `BL15`, `BL22`). Each is a
/// plane face between plane supports along a line edge, so the corner is a polyhedron's: two
/// at a turn mitre on the line their planes meet in, where both rails beside the sharp edge
/// reach it ([`chord_turn_reaches`]: at one point, or apart, where the
/// deeper is cut by the shallower one's side face, row `PT8`); three or more at a vertex of as many edges
/// take the facet through their rails' crossings where those lie on one plane
/// ([`ChamferCorner::Facet`]; at a crowded vertex of one sharp edge, its third corner where
/// both rails beside that edge reach it, row `PF1297`), or run on until their planes meet, each ending on its chain
/// of ridges ([`ChamferCorner::Mitre`], [`apex_ends`]; at a crowded vertex of one sharp
/// edge, the ridge between the two chamfers beside it ending where both their rails reach it,
/// row `PF1297`). Two at a vertex of four edges, across from each other, mitre on the ridge
/// their planes meet in where it runs from one sharp edge to the other (row `PF1297`). With a curved support the faces are
/// nets, cones or planes, and two at a turn whose side rails leave at one point
/// ([`crate::turn::chord_turn`]) mitre on the curve they meet in: two nets' (row `BL9n`) or
/// two analytic faces' (row `PF901`). An analytic face and a net that share no support, two of
/// their supports lying on one surface, end on the seam they share and a cut each
/// ([`crate::turn::stepped`], row `PF528`); on one curved support with their side rails
/// apart, the analytic one is cut by the net's side face, a plane (row `PF962`) or curved (row
/// `PF1192`); on one plane support with their side rails apart, the deeper is cut by the
/// other's side face ([`crate::turn::chamfer_net_side_turn`], row `PF6829`). The rest (a turn on
/// curved supports whose rails reach the sharp edge apart, a law's ruled chord, three or more on curved supports, a crowded
/// vertex other than the facet's above, skew crossings under the facet, a mitre whose ridges leave the vertex's cone) are
/// row `BL22b`'s, or the vertex blend's where a setback is asked.
fn chord_corner(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerRoute, Halt> {
    let v = corner.vertex();
    let blended = corner.blended();
    let (event, sharp) = match (corner.kind(), blended.len()) {
        (CornerKind::Turn, _) => (CornerEvent::Turn(TurnKind::Mitre), 1),
        (CornerKind::Meet { .. }, 3..) => match opts.chamfer_corner {
            ChamferCorner::Facet => (CornerEvent::Facet, 0),
            ChamferCorner::Mitre => (CornerEvent::Apex, 0),
        },
        _ => (CornerEvent::Setback, 0),
    };
    let later = CornerRoute::Unsupported {
        event,
        row: "BL22b",
    };
    let law = blended
        .iter()
        .any(|&e| ask_of(plan, asks, e).is_none_or(|a| matches!(a.size, Size::Law(_))));
    // a curved support: a turn of two nets or of two analytic faces ([`crate::turn`])
    let curved = || !blended.iter().all(|&e| plane_round(body, e));
    Ok(if blended.iter().any(|&e| opts.asked(e, v).is_some()) {
        CornerRoute::ViaSetback {
            event,
            why: SetbackWhy::AskedSetback,
            fallback: None,
        }
    } else if corner.kind() == CornerKind::Turn
        && corner.others().len() >= 2
        && !law
        && crate::free_cap::two_caps(body, plan, v, budget, stop)?.is_some()
    {
        // two chords or chamfers that end apart, each on its own free cap (row `BL38b`'s
        // separate ends, for chords: row `PT8`)
        CornerRoute::Built(CornerEvent::Turn(TurnKind::Apart))
    } else if event == CornerEvent::Apex
        && !law
        && crate::saddle_mitre::mitred(body, plan, v, budget, stop)?.is_some()
    {
        // three concave chords or chamfers at a saddle vertex, each ending apart on its free
        // cap, mitred over the corner their caps face (rows PF5183, PF5184, D58)
        CornerRoute::Built(CornerEvent::Turn(TurnKind::Apart))
    } else if corner.kind() == CornerKind::Turn
        && !law
        && curved()
        && crate::turn::stepped(body, plan, corner)
    {
        CornerRoute::Built(event)
    } else if corner.kind() == CornerKind::Turn
        && corner.others().len() == 2
        && !law
        && !curved()
        && apex_route(body, plan, asks, corner).is_some()
    {
        // two chamfers at a vertex of four edges whose ridge runs from one sharp edge to the
        // other, both rails beside each reaching it at one point (row PF1297): they mitre on
        // the line their planes meet in ([`apex_ends`])
        CornerRoute::Built(CornerEvent::Apex)
    } else if event == CornerEvent::Apex
        && !law
        && curved()
        && blended.len() == 3
        && corner.others().is_empty()
    {
        // three chamfers of one convexity at a vertex of three edges, a support curved (the
        // pin's bevel N x N corner, `calc_fillet_int_2_fillets`): they meet on their sections
        // from each support's crossing ([`crate::turn::curved_apex`])
        CornerRoute::Built(event)
    } else if corner.kind() == CornerKind::Turn
        && !law
        && blended.iter().all(|&e| is_arc(body, e))
        && any_crease_takes(body, plan, blended, budget, stop)?
        && crate::crease::crease_shaped(body, plan, body.resolution().approx().mm())
    {
        // a turn one of whose chords or chamfers the crease trim takes (row PF6244: a chamfer
        // wider than its face's bridge to the rim, off that face, its neighbours leaving across
        // the rim): the trim cuts the turned regions where they meet and builds the corner with
        // them, as the pin's cliff overflow trims its sheets at the creases
        // (`trim_at_creases`). No rail of the off chain reaches the vertex, so the turn's own
        // tests below cannot read it. Only a turn of two arcs, whose regions the trim cuts on
        // each other's walls, in a plan whose every edge the trim takes: anywhere else it is
        // the corner that is not built, and the refusal names it (two cylinders' joint, the
        // case lab's `two_cylinders`; the straight rims of its `slit_in_block`)
        CornerRoute::Built(event)
    } else if event == CornerEvent::Setback
        || law
        || (corner.others().len() != sharp
            && !(matches!(event, CornerEvent::Facet | CornerEvent::Apex)
                && corner.others().len() == 1
                && !curved()))
        || (if sharp == 1 {
            !turn_closes(body, plan, asks, corner)
        } else {
            curved()
        })
        // a chamfer as deep as its neighbours together (the facet lies along it, or beyond),
        // or four whose crossings lie on no one plane
        || (event == CornerEvent::Facet && facet_crossings(body, plan, asks, corner).is_none())
        || (event == CornerEvent::Apex && apex_route(body, plan, asks, corner).is_none())
    {
        // a turn of two straight chamfers, one of them off its face past the vertex (row PF12247:
        // the mouth of a slot in a post, its top's chamfer wider there than the top is): it has no
        // trace to mitre. The crease trim takes both regions away, each run on past the vertex to
        // where it leaves the part; nothing else builds it ([`trimmed_turns`])
        // perf: only at a turn refused till now: its two edges' faces read, and the overflows
        if corner.kind() == CornerKind::Turn
            && !law
            && corner.others().len() == 1
            && crate::crease::runs_on_at_turn(body, blended, v, budget)?
            && any_crease_takes(body, plan, blended, budget, stop)?
        {
            CornerRoute::Built(event)
        } else {
            later
        }
    } else {
        CornerRoute::Built(event)
    })
}

/// A size scaled by `k`; `None` for a law, which has no one scale.
pub(crate) fn scaled_size(size: &Size, k: f64) -> Option<Size> {
    sized(size, |l| Length::from_mm(l.mm() * k))
}

/// `size` in its ratios with its largest length ([`Size::scale`]) at `to` itself, not at it
/// divided and multiplied back: `1.0 / 49.0 * 49.0` is not 1. `None` as of [`scaled_size`].
pub(crate) fn size_at(size: &Size, to: f64) -> Option<Size> {
    let scale = size.scale().mm();
    sized(size, |l| {
        Length::from_mm(if l.mm() == scale {
            to
        } else {
            // a rounding does not take a smaller length past the largest
            (l.mm() * (to / scale)).min(to)
        })
    })
}

/// `size` with each of its lengths `by` of it; `None` for a law.
fn sized(size: &Size, by: impl Fn(Length) -> Length) -> Option<Size> {
    match *size {
        Size::Radius(l) => Some(Size::Radius(by(l))),
        Size::ChordWidth(l) => Some(Size::ChordWidth(by(l))),
        Size::Chamfer(Chamfer::Equal(l)) => Some(Size::Chamfer(Chamfer::Equal(by(l)))),
        Size::Chamfer(Chamfer::Distances {
            first,
            second,
            along,
        }) => Some(Size::Chamfer(Chamfer::Distances {
            first: by(first),
            second: by(second),
            along,
        })),
        Size::Chamfer(Chamfer::Offsets {
            first,
            second,
            along,
        }) => Some(Size::Chamfer(Chamfer::Offsets {
            first: by(first),
            second: by(second),
            along,
        })),
        Size::Chamfer(Chamfer::DistanceAngle {
            distance,
            angle,
            along,
        }) => Some(Size::Chamfer(Chamfer::DistanceAngle {
            distance: by(distance),
            angle,
            along,
        })),
        _ => None,
    }
}

/// The chamfer whose size is too large for a facet's or a mitre's corner (row `BL43`: the
/// mitre point of its planes would lie outside the corner), and the largest size it builds
/// at with the others held: the edge and that size's [`Size::scale`]. A refusal that names
/// where the corner closes instead of a corner no builder takes.
///
/// The corner is judged by [`chord_corner`] itself, one chamfer's size scaled at a time:
/// scanned down in sixteenths to the first scale it routes to [`CornerRoute::Built`], then
/// bisected to the build's edge (the closed form's tests are linear in the scale, so the
/// built scales are an interval). Where no scale of any one chamfer builds, the corner is
/// not refused for a size and `None` is answered; the least fit of the chamfers is the
/// one named. Called on a refusal only, never on a corner that builds. A crowded vertex
/// (a sharp edge among the chamfers, row `PF1297`) is not refused for a size: its forms need
/// the rails beside the sharp edge to reach it at one point, one scale and not an interval.
pub(crate) fn too_large(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Option<(EdgeId, Length)> {
    if !corner.others().is_empty() {
        return None;
    }
    let routes = |at: usize, size: Size| {
        let mut moved = asks.to_vec();
        moved.get_mut(at)?.size = size;
        // (nothing is charged: only a turn's reading asks a walk ([`crease_takes`]), and this
        // is a facet's or a mitre's corner of three)
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        Some(matches!(
            chord_corner(body, plan, &moved, corner, opts, &mut budget, &stop),
            Ok(CornerRoute::Built(_))
        ))
    };
    let mut best: Option<(f64, EdgeId, Length)> = None;
    for &e in corner.blended() {
        let at = planned_of(plan, e)?.ask();
        let size = &asks.get(at)?.size;
        let builds = |k: f64| scaled_size(size, k).and_then(|s| routes(at, s));
        let Some(k_ok) = (1..16)
            .map(|i| 1.0 - f64::from(i) / 16.0)
            .find(|&k| builds(k) == Some(true))
        else {
            continue;
        };
        let (mut lo, mut hi) = (k_ok, k_ok + 1.0 / 16.0);
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if builds(mid) == Some(true) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        // the build's edge is where a mitre's ridge has no length: stand off it
        let fit = scaled_size(size, lo)?.scale();
        let fit = Length::from_mm((fit.mm() - 4.0 * body.resolution().approx().mm()).max(0.0));
        if best.is_none_or(|(k, _, _)| lo < k) {
            best = Some((lo, e, fit));
        }
    }
    best.map(|(_, e, fit)| (e, fit))
}

/// Whether the turn `corner` of two chords or chamfers has a closed form: between planes their rails
/// reach the sharp edge ([`chord_turn_reaches`]), beside a curved support one of [`crate::turn`]'s
/// takes it.
fn turn_closes(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    if corner.blended().iter().all(|&e| plane_round(body, e)) {
        return chord_turn_reaches(body, plan, asks, corner);
    }
    crate::turn::chord_turn(body, plan, corner)
        || crate::turn::chamfer_side_turn(body, plan, corner)
        || crate::turn::nets_side_turn(body, plan, corner)
        || crate::turn::chamfer_net_side_turn(body, plan, corner)
        // one of the two off its face: the overflow's own trim caps both on the mitre
        || crate::cone_wall::turns(body, plan, asks, corner)
}

/// `routes` with the turns of two straight chamfers that only the crease trim builds (row `PF12247`,
/// [`crate::crease::runs_on_at_turn`]) refused as before that row: what is left of the build where the
/// trim did not take them, as no closed form does. `None` where there is none.
///
/// # Errors
///
/// A spent budget.
pub(crate) fn trimmed_turns(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &[(VertexId, CornerRoute)],
    budget: &mut Budget,
) -> Result<Option<Vec<(VertexId, CornerRoute)>>, Halt> {
    let event = CornerEvent::Turn(TurnKind::Mitre);
    let mut refused: Option<Vec<(VertexId, CornerRoute)>> = None;
    for (i, (corner, (v, route))) in plan.corners().iter().zip(routes).enumerate() {
        // two corners an asked edge at most, each read by the plan already: a turn is paid for
        if corner.kind() != CornerKind::Turn || *route != CornerRoute::Built(event) {
            continue;
        }
        budget.charge(1).map_err(Halt::Exhausted)?;
        let straight = |&e: &EdgeId| {
            ask_of(plan, asks, e)
                .is_some_and(|a| a.section == Section::Chord && matches!(a.size, Size::Chamfer(_)))
        };
        if corner.others().len() != 1
            || !corner.blended().iter().all(straight)
            || !crate::crease::runs_on_at_turn(body, corner.blended(), *v, budget)?
            || turn_closes(body, plan, asks, corner)
            || crate::turn::stepped(body, plan, corner)
        {
            continue;
        }
        let list = refused.get_or_insert_with(|| routes.to_vec());
        if let Some((_, r)) = list.get_mut(i) {
            *r = CornerRoute::Unsupported {
                event,
                row: "BL22b",
            };
        }
    }
    Ok(refused)
}

/// Whether two chords at a turn mitre: on each face beside the sharp edge, the chord's rail
/// `d` back from its edge, at angle `θ` to the sharp edge, reaches it `d / sin θ` from the
/// vertex. The mitre closes where both reach it at one point; where they reach it apart,
/// the deeper chord is cut by the shallower one's side face ([`chord_side_turn`], row
/// `PT8`). `false` where a rail misses the sharp edge.
fn chord_turn_reaches(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    let v = corner.vertex();
    let ([a, b], [s]) = (corner.blended(), corner.others()) else {
        return false;
    };
    let Ok((us, beside_s)) = away(body, *s, v) else {
        return false;
    };
    let reach = |e: EdgeId| -> Option<f64> {
        let (ue, faces) = away(body, e, v).ok()?;
        let side = faces.into_iter().find(|f| beside_s.contains(f))?;
        let rails = rails_at(body, plan, asks, corner.blended(), e, v).ok()?;
        let [d, _] = rails.on(side)?;
        let sin = ue.cross(us).length();
        (sin > 1e-9).then(|| d / sin)
    };
    reach(*a).is_some() && reach(*b).is_some()
}

/// How the facet of chords or chamfers closes a corner ([`facet_crossings`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FacetForm {
    /// The plane through the rails' crossings ([`facet`]).
    Plane,
    /// Four or more chamfers whose crossings are skew: the bilinear patch through four, or
    /// quadrilaterals round their centre at five or more ([`patch`]), each chamfer ending on its
    /// straight end section between its two crossings (the pin's `classify_chamfer` corner
    /// patch, `chamfer.rs` `corner_patch`, row `PF1298`).
    Patch,
}

/// How the facet closes `corner` from the points where the chords' rails cross, one per
/// support. Where they lie on one plane (to the body's resolution; three always do) and
/// every chord's edge runs through it to the same side, so each chord ends on a proper side
/// of the polygon: [`FacetForm::Plane`]. Where four or more crossings are skew, each strictly on the
/// kept side (the vertex's far side, by more than the resolution) of the two chamfers not
/// through it (the pin's `corner_patch` test: else the chamfers' ends overlap and no patch
/// closes them): [`FacetForm::Patch`]. `None` where the facet lies along a chord or tilts past
/// it (one chamfer as deep as its two neighbours together, on a cube corner), or where the
/// ends overlap.
fn facet_crossings(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<FacetForm> {
    let v = corner.vertex();
    let blended = corner.blended();
    let at = body.vertex(v)?.point();
    let mut cross: Vec<(FaceId, Point3)> = Vec::with_capacity(blended.len());
    let mut dirs = Vec::with_capacity(blended.len());
    let mut strips = Vec::with_capacity(blended.len());
    for &e in blended {
        let (a, faces) = away(body, e, v).ok()?;
        dirs.push(a);
        strips.push((a, faces));
        let mine = rails_at(body, plan, asks, blended, e, v).ok()?;
        for face in faces {
            if cross.iter().any(|(f, _)| *f == face) {
                continue;
            }
            let j = beside(body, face, e, v).ok()?;
            let (b, _) = away(body, j, v).ok()?;
            let [di, _] = mine.on(face)?;
            // a sharp edge beside it (a crowded vertex): the rail meets that edge itself
            let dj = if blended.contains(&j) {
                let theirs = rails_at(body, plan, asks, blended, j, v).ok()?;
                theirs.on(face)?[0]
            } else {
                0.0
            };
            let (cos, sin) = (a.dot(b), a.cross(b).length());
            if !(sin > 1e-9) {
                return None;
            }
            let w = (b - a * cos).normalized()?.as_vec();
            cross.push((face, at + a * ((dj + di * cos) / sin) + w * di));
        }
    }
    let points: Vec<Point3> = cross.iter().map(|(_, p)| *p).collect();
    let (_, n, gap) = plane_through(&points)?;
    let gate = body.resolution().approx().mm();
    if !corner.others().is_empty() {
        // a crowded vertex (row PF1297): one sharp edge, both rails beside it reaching it at
        // one point, the facet's corner there
        let [sharp] = corner.others() else {
            return None;
        };
        let on_sharp: Vec<Point3> = cross
            .iter()
            .filter(|(f, _)| {
                body.face(*f)
                    .is_some_and(|g| g.uses().any(|u| u.edge().id() == *sharp))
            })
            .map(|(_, p)| *p)
            .collect();
        let [p, q] = on_sharp.as_slice() else {
            return None;
        };
        if !((*p - *q).length() <= gate && gap <= gate) {
            return None;
        }
    }
    if !(gap <= gate) {
        return (points.len() >= 4 && ends_apart(at, &strips, &cross, gate))
            .then_some(FacetForm::Patch);
    }
    let ups: Vec<f64> = dirs.iter().map(|d| d.dot(n)).collect();
    let one_side = ups.iter().all(|u| *u > 1e-9) || ups.iter().all(|u| *u < -1e-9);
    one_side.then_some(FacetForm::Plane)
}

/// Whether each crossing in `cross` (by support) lies strictly, by more than `gate`, on the
/// kept side of every chamfer not through it: the side of its plane away from the vertex `at`
/// (the pin's `corner_patch`, which refuses the patch otherwise: the chamfers' ends would
/// overlap). Each chamfer is its edge's direction away from the vertex and its two supports
/// (`strips`); its plane holds its two crossings and runs along its edge.
fn ends_apart(
    at: Point3,
    strips: &[(Vec3, [FaceId; 2])],
    cross: &[(FaceId, Point3)],
    gate: f64,
) -> bool {
    let on = |f: FaceId| cross.iter().find(|(g, _)| *g == f).map(|(_, p)| *p);
    strips.iter().all(|&(a, [f0, f1])| {
        let (Some(x0), Some(x1)) = (on(f0), on(f1)) else {
            return false;
        };
        let Some(n) = a.cross(x1 - x0).normalized() else {
            return false;
        };
        let n = n.as_vec();
        let back = n.dot(at - x0);
        cross
            .iter()
            .filter(|(g, _)| *g != f0 && *g != f1)
            .all(|(_, x)| -back.signum() * n.dot(*x - x0) > gate)
    })
}

/// The plane through `points` (three or more): through the first, its normal from the
/// farthest point and the one farthest off their line; with the largest distance of any
/// point off it. `None` where the points lie on one line.
fn plane_through(points: &[Point3]) -> Option<(Point3, Vec3, f64)> {
    let &x0 = points.first()?;
    let far = |key: &dyn Fn(Point3) -> f64| {
        points
            .iter()
            .copied()
            .max_by(|a, b| key(*a).total_cmp(&key(*b)))
    };
    let x1 = far(&|p| (p - x0).length())?;
    let x2 = far(&|p| (x1 - x0).cross(p - x0).length())?;
    let n = (x1 - x0).cross(x2 - x0).normalized()?.as_vec();
    let gap = points
        .iter()
        .fold(0.0_f64, |m, p| m.max(n.dot(*p - x0).abs()));
    Some((x0, n, gap))
}

/// One chamfer at a mitred corner: its edge's direction away from the vertex, its plane
/// (a point and the normal), and its two rails, each a support and a point on the rail's
/// line, which runs along `dir`.
#[derive(Debug, Clone, Copy)]
struct Strip {
    dir: Vec3,
    plane: (Point3, Vec3),
    rails: [(FaceId, Point3); 2],
}

/// The label of a side of a chamfer's polygon as the other planes clip it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Side {
    Rail(usize),
    Far,
    Back,
    Ridge(usize),
    Cut(FaceId),
}

/// What lies across one side of a chamfer's end at a mitred corner: the chamfer (by index)
/// it shares a ridge with, or the support whose plane cuts it there (a chamfer crossing a
/// sharp edge onto a third support, row `PF1297`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Across {
    Ridge(usize),
    Cut(FaceId),
}

/// The chamfers' ends at a mitred corner ([`apex_ends`]): the ridges' end points, and per
/// chamfer the chain of point indices from its rail 0's end to its rail 1's, with what lies
/// across each side.
#[derive(Debug, Clone, PartialEq)]
struct ApexEnds {
    points: Vec<Point3>,
    chains: Vec<(Vec<usize>, Vec<Across>)>,
}

/// Solves where chamfers of one convexity mitre at a vertex `at` of as many edges (row
/// `BL22`): each chamfer's plane runs on until the others cut it. In its plane, the strip
/// between its rails, long both ways, is clipped by every other chamfer's plane to the side
/// away from the vertex (the side its own chamfer keeps, convex or concave alike); what
/// stays of the strip's far side is the chamfer's end, a chain of ridges, each shared with
/// the chamfer that cut it. The points are merged across chamfers within `reach` (four planes
/// through one point, an octahedron's equal apex), a ridge shorter than that dropped.
///
/// At a vertex with sharp edges (`sharp`, each with its direction and two supports; row
/// `PF1297`) the corner is the half-space polytope: the strip is also clipped by each support
/// at the vertex it does not rest on (`faced`: each support's normal into the cone, which is
/// convex), so a chamfer may cross a sharp edge and cut a third support (an [`Across::Cut`]).
/// A rail on a support of a sharp edge may then end on the chamfer or the cut of that edge's
/// other support: where it reaches the sharp edge (within `reach`), or where a cut of its own
/// support ends. Each support's cuts must run as one chain between its boundary near the
/// vertex: rails' ends on it, or points on its sharp edges.
///
/// `None` (the corner is not this closed form) where a plane passes through the vertex, a
/// chain does not run from rail 0 to rail 1 on ridges and cuts alone, a rail is cut first
/// other than as above, an inner point leaves the cone the vertex's edges span (but onto the
/// support cutting it there), a ridge is not met from both of its chamfers, or a support's
/// cuts are not one such chain.
fn apex_ends(
    at: Point3,
    strips: &[Strip],
    faced: &[(FaceId, Vec3)],
    sharp: &[(Vec3, [FaceId; 2])],
    reach: f64,
) -> Option<ApexEnds> {
    let scale = strips
        .iter()
        .flat_map(|s| s.rails.iter().map(|(_, p)| (*p - at).length()))
        .fold(reach, f64::max);
    let long = 1e3 * scale;
    // each plane's side away from the vertex: `side(j, p) >= 0`
    let mut signs = Vec::with_capacity(strips.len());
    for s in strips {
        let (q, n) = s.plane;
        let h = n.dot(at - q);
        if !(h.abs() > 1e-9 * scale) {
            return None;
        }
        signs.push(-h.signum());
    }
    let side = |j: usize, p: Point3| -> Option<f64> {
        let s = strips.get(j)?;
        Some(signs.get(j)? * s.plane.1.dot(p - s.plane.0))
    };
    // the supports a chamfer may cross onto: only beside a sharp edge, each once
    let mut cutting: Vec<(FaceId, Vec3)> = Vec::new();
    if !sharp.is_empty() {
        for &(f, c) in faced {
            if !cutting.iter().any(|(g, _)| *g == f) {
                cutting.push((f, c));
            }
        }
    }
    let on_sharp = |p: Point3, f: FaceId| {
        sharp
            .iter()
            .any(|(b, g)| g.contains(&f) && (p - at).cross(*b).length() <= reach)
    };
    let mut points: Vec<Point3> = Vec::new();
    let mut index = |p: Point3| -> usize {
        if let Some(k) = points.iter().position(|q| (*q - p).length() <= reach) {
            return k;
        }
        points.push(p);
        points.len() - 1
    };
    let mut chains = Vec::with_capacity(strips.len());
    // per chain, its two ends' points with their rails' supports
    let mut ends: Vec<[(FaceId, Point3); 2]> = Vec::with_capacity(strips.len());
    for (i, s) in strips.iter().enumerate() {
        let foot = |o: Point3| o + s.dir * s.dir.dot(at - o);
        let [(f0, o0), (f1, o1)] = s.rails;
        let (r0, r1) = (foot(o0), foot(o1));
        let mut poly = vec![
            (r0 + s.dir * long, Side::Rail(0)),
            (r0 - s.dir * long, Side::Far),
            (r1 - s.dir * long, Side::Rail(1)),
            (r1 + s.dir * long, Side::Back),
        ];
        let others = (0..strips.len())
            .filter(|&j| j != i)
            .map(|j| (Side::Ridge(j), j, None))
            .chain(
                cutting
                    .iter()
                    .filter(|(g, _)| *g != f0 && *g != f1)
                    .map(|&(g, c)| (Side::Cut(g), usize::MAX, Some(c))),
            );
        for (label, j, normal) in others {
            let cut_side = |p: Point3| match normal {
                Some(c) => Some(c.dot(p - at)),
                None => side(j, p),
            };
            let mut out = Vec::with_capacity(poly.len() + 1);
            for (k, &(a, lab)) in poly.iter().enumerate() {
                let &(b, _) = poly.get((k + 1) % poly.len())?;
                let (sa, sb) = (cut_side(a)?, cut_side(b)?);
                let cut = || a + (b - a) * (sa / (sa - sb));
                match (sa >= 0.0, sb >= 0.0) {
                    (true, true) => out.push((a, lab)),
                    (true, false) => {
                        out.push((a, lab));
                        out.push((cut(), label));
                    }
                    (false, true) => out.push((cut(), lab)),
                    (false, false) => {}
                }
            }
            poly = out;
        }
        // the chain: from the end of rail 0 to the start of rail 1, on ridges and cuts alone
        let m = poly.len();
        let k0 = poly.iter().position(|(_, l)| *l == Side::Rail(0))?;
        let &(p, mut lab) = poly.get((k0 + 1) % m)?;
        let mut chain = vec![index(p)];
        let mut last = p;
        let mut across = Vec::new();
        let mut step = 1;
        loop {
            match lab {
                Side::Rail(1) => break,
                Side::Ridge(_) | Side::Cut(_) if step < m => {}
                _ => return None,
            }
            step += 1;
            let &(q, next) = poly.get((k0 + step) % m)?;
            last = q;
            let id = index(q);
            if chain.last() != Some(&id) {
                chain.push(id);
                match lab {
                    Side::Ridge(j) => across.push(Across::Ridge(j)),
                    Side::Cut(g) => across.push(Across::Cut(g)),
                    _ => return None,
                }
            }
            lab = next;
        }
        if chain.len() < 2 {
            return None;
        }
        chains.push((chain, across));
        ends.push([(f0, p), (f1, last)]);
    }
    // each support's cuts: (support, from, to) by point index
    let mut cuts: Vec<(FaceId, usize, usize)> = Vec::new();
    for (chain, across) in &chains {
        for (w, a) in chain.windows(2).zip(across) {
            if let (&[x, y], Across::Cut(g)) = (w, a) {
                cuts.push((*g, x, y));
            }
        }
    }
    let cut_end = |k: usize, f: FaceId| cuts.iter().any(|&(g, x, y)| g == f && (x == k || y == k));
    // each rail is cut first by the chamfer sharing its support, or beside a sharp edge by
    // what stands on its other support, reaching the sharp edge or a cut of its own support
    let shares = |j: usize, f: FaceId| {
        strips
            .get(j)
            .is_some_and(|t| t.rails.iter().any(|r| r.0 == f))
    };
    let tol = 1e-9 * scale;
    for ((chain, across), rails) in chains.iter().zip(&ends) {
        let firsts = [
            (across.first(), chain.first(), rails[0]),
            (across.last(), chain.last(), rails[1]),
        ];
        for (a, k, (f, p)) in firsts {
            let (Some(&a), Some(&k)) = (a, k) else {
                return None;
            };
            let beside = |g: FaceId| {
                sharp
                    .iter()
                    .any(|(_, h)| h.contains(&f) && h.contains(&g) && f != g)
            };
            let fine = match a {
                Across::Ridge(j) if shares(j, f) => true,
                Across::Ridge(j) => strips.get(j).is_some_and(|t| {
                    t.rails.iter().any(|r| beside(r.0)) && (on_sharp(p, f) || cut_end(k, f))
                }),
                Across::Cut(g) => beside(g) && on_sharp(p, f),
            };
            if !fine {
                return None;
            }
        }
    }
    // inner points inside the cone (but on the support cutting there); each ridge met from
    // both its chamfers
    let mut ridges: Vec<(usize, usize, usize, usize)> = Vec::new();
    for (i, (chain, across)) in chains.iter().enumerate() {
        for &k in chain.iter().skip(1).take(chain.len().saturating_sub(2)) {
            let p = *points.get(k)?;
            if !faced
                .iter()
                .all(|&(f, c)| c.dot(p - at) > tol || (cut_end(k, f) && c.dot(p - at) > -reach))
            {
                return None;
            }
        }
        for (w, a) in chain.windows(2).zip(across) {
            let &[x, y] = w else {
                return None;
            };
            if let Across::Ridge(j) = *a {
                ridges.push((i.min(j), i.max(j), x.min(y), x.max(y)));
            }
        }
    }
    ridges.sort_unstable();
    let paired = ridges.len().is_multiple_of(2)
        && ridges.chunks(2).all(|c| matches!(c, [x, y] if x == y))
        && ridges.windows(3).all(|w| !matches!(w, [x, _, z] if x == z));
    // each support's cuts one chain, each of its ends a rail's end on it or on its sharp edge
    let mut faces: Vec<FaceId> = cuts.iter().map(|c| c.0).collect();
    faces.sort_unstable();
    faces.dedup();
    for g in faces {
        let mine: Vec<(usize, usize)> = cuts
            .iter()
            .filter(|c| c.0 == g)
            .map(|c| (c.1, c.2))
            .collect();
        let mut count: Vec<(usize, usize)> = Vec::new();
        for &(x, y) in &mine {
            for k in [x, y] {
                match count.iter_mut().find(|c| c.0 == k) {
                    Some(c) => c.1 += 1,
                    None => count.push((k, 1)),
                }
            }
        }
        let tips: Vec<usize> = count.iter().filter(|c| c.1 == 1).map(|c| c.0).collect();
        let [a, b] = tips.as_slice() else {
            return None;
        };
        if count.iter().any(|c| c.1 > 2) || count.len() != mine.len() + 1 {
            return None;
        }
        let bounds = |k: usize| {
            points.get(k).is_some_and(|&p| {
                on_sharp(p, g)
                    || ends
                        .iter()
                        .flatten()
                        .any(|&(f, q)| f == g && (q - p).length() <= reach)
            })
        };
        if !(bounds(*a) && bounds(*b)) {
            return None;
        }
    }
    paired.then_some(ApexEnds { points, chains })
}

/// The cone the edges `edges` at `v` span: each support's normal into it, the one side of
/// the support every other edge leaves on, with its support: one per edge and support, in
/// edge order. `None` where an edge does not leave strictly inside a support's side (a cone
/// that is not convex, or a support's edges in line).
fn faced_cone(body: &Brep, v: VertexId, edges: &[EdgeId]) -> Option<Vec<(FaceId, Vec3)>> {
    let mut dirs = Vec::with_capacity(edges.len());
    for &e in edges {
        let (a, faces) = away(body, e, v).ok()?;
        dirs.push((e, a, faces));
    }
    let mut out = Vec::with_capacity(edges.len());
    for &(e, a, faces) in &dirs {
        for f in faces {
            let j = beside(body, f, e, v).ok()?;
            let &(_, b, _) = dirs.iter().find(|d| d.0 == j)?;
            let c = a.cross(b).normalized()?.as_vec();
            let rest: Vec<Vec3> = dirs
                .iter()
                .filter(|d| d.0 != e && d.0 != j)
                .map(|d| d.1)
                .collect();
            let sum = rest.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, d| s + *d);
            let c = if c.dot(sum) < 0.0 { -c } else { c };
            if !rest.iter().all(|d| c.dot(*d) > 1e-9) {
                return None;
            }
            out.push((f, c));
        }
    }
    Some(out)
}

/// The mitre's ends at `corner`, from the body: each chamfer's rails at the wedge
/// ([`rails_at`]) on its supports, its plane through them ([`apex_ends`]).
fn apex_route(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> Option<ApexEnds> {
    let v = corner.vertex();
    let blended = corner.blended();
    let at = body.vertex(v)?.point();
    let mut strips = Vec::with_capacity(blended.len());
    for &e in blended {
        let (a, faces) = away(body, e, v).ok()?;
        let mine = rails_at(body, plan, asks, blended, e, v).ok()?;
        let [first, _] = faces;
        let mut rails = [(first, at); 2];
        for ((slot, face), [d, slope]) in rails.iter_mut().zip(faces).zip(mine.line) {
            if slope != 0.0 {
                return None;
            }
            let w = into_face(body, face, e, v).ok()?;
            *slot = (face, at + w * d);
        }
        let [(_, o0), (_, o1)] = rails;
        let n = a.cross(o1 - o0).normalized()?.as_vec();
        strips.push(Strip {
            dir: a,
            plane: (o0, n),
            rails,
        });
    }
    let res = body.resolution().approx().mm();
    mitre_ends(body, v, at, &strips, blended, res, res)
}

/// Whether plane face `face`'s angle at `v` is reflex (above a half turn): its loop turns
/// right at `v` about the plane's front normal (each loop runs with the face on its left,
/// the outer one counter-clockwise about that normal). `None` where the face is not a
/// plane, its loops pass `v` other than once, an edge there is not a curve, or the loop
/// runs straight on at `v`.
pub(crate) fn reflex_at(body: &Brep, face: FaceId, v: VertexId) -> Option<bool> {
    let f = body.face(face)?;
    let Surface::Plane(p) = f.surface() else {
        return None;
    };
    turns_right(body, f, Vec3::from(p.normal(Point2::new(0.0, 0.0))), v)
}

/// [`reflex_at`] of the flat face `f` whose front normal is `n`, however its surface is stored.
pub(crate) fn turns_right(
    body: &Brep,
    f: scx_brep::Face<'_>,
    n: Vec3,
    v: VertexId,
) -> Option<bool> {
    let mut found = None;
    for u in f.uses().filter(|u| u.end().id() == v) {
        if found.is_some() {
            return None;
        }
        let arrive = -crate::runout::leaving(body, u.edge().id(), v)?;
        let leave = crate::runout::leaving(body, u.next().edge().id(), v)?;
        let turn = arrive.cross(leave).dot(n);
        if !(turn.abs() > 1e-9) {
            return None;
        }
        found = Some(turn < 0.0);
    }
    found
}

/// The pin's `CONCAVITY_ANGLE_LIMIT_DEG` (`blend/fillet_corner/p1.rs`): a face's corner is
/// concave where the sine of its angle is below minus this many degrees, read in radians as
/// the pin compares it.
const CONCAVITY_LIMIT_DEG: f64 = 2.0;

/// Whether the turn at `v` of the faces at `[a, b]` is the pin's concave corner of a bevel
/// (`adjust_topology_nx2`'s test before its `adjust_concave_corner_topology`, the fork's
/// WR-644; row `PF5738`): `v` has three edges, the two rounded ones and one other, and the
/// support the two rounds share has a concave corner at `v` between the two rounded edges
/// (the pin's `check_face_complimentary_corner_concavity`): its angle there is past a half
/// turn by more than [`CONCAVITY_LIMIT_DEG`]. The angle's sine is read off the face's loop at
/// `v` about the support's normal there, as [`reflex_at`] reads a plane's: the loop arriving
/// along one rounded edge and leaving along the other, past a seam of the support between them
/// ([`past_seams`]), turns right by it. `false` where the
/// vertex has other edges, the two share no support, or the loop or the normal cannot be read.
///
/// # Errors
///
/// [`CornerError::Faces`] where a face at `a` or `b` is missing.
fn concave_support_corner(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CornerError> {
    if !plan
        .corner(v)
        .is_some_and(|c| c.blended().len() == 2 && c.others().len() == 1)
    {
        return Ok(false);
    }
    let edges = [
        face_at(all, a)?.at_vertex(body, v),
        face_at(all, b)?.at_vertex(body, v),
    ];
    let on_b: Vec<FaceId> = face_at(all, b)?.rails.iter().map(|r| r.face).collect();
    let Some(shared) = face_at(all, a)?
        .rails
        .iter()
        .map(|r| r.face)
        .find(|f| on_b.contains(f))
    else {
        return Ok(false);
    };
    match concave_turn(body, shared, v, edges, budget, stop) {
        Ok(turn) => Ok(turn.is_some()),
        Err(TraceError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(_) => Err(CornerError::Stopped),
    }
}

/// The pin's concave corner of support `face` at `v` between edges `edges`
/// (`check_face_complimentary_corner_concavity`, `blend/fillet_corner/p1.rs`): the face's
/// normal there and the loop's unit directions arriving along one of the edges and leaving
/// along the other, where the loop turns right between them by more than
/// [`CONCAVITY_LIMIT_DEG`] (its angle's sine read in radians, as the pin compares it).
/// `None` where it does not, or the loop or the normal cannot be read.
///
/// # Errors
///
/// [`TraceError::Exhausted`] and [`TraceError::Stopped`] from the vertex's inversion onto
/// the face; no other.
pub(crate) fn concave_turn(
    body: &Brep,
    face: FaceId,
    v: VertexId,
    edges: [EdgeId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ConcaveTurn>, TraceError> {
    let (Some(f), Some(at)) = (body.face(face), body.vertex(v).map(scx_brep::Vertex::point)) else {
        return Ok(None);
    };
    let uv = match f.surface().invert(at, None, None, budget, stop) {
        Ok(uv) => uv,
        Err(e) => return crate::closed::surface_err(e).map_or(Ok(None), Err),
    };
    let Some(n) = f
        .surface()
        .normal(uv.into_foot().at, [Approach::Above; 2])
        .map(Vec3::from)
    else {
        return Ok(None);
    };
    let mut found = None;
    for u in f.uses().filter(|u| u.end().id() == v) {
        let (x, y) = (u.edge().id(), past_seams(f, u, v).edge().id());
        if !(edges.contains(&x) && edges.contains(&y) && x != y) {
            continue;
        }
        let (Some(arrive), Some(leave)) = (
            crate::runout::leaving(body, x, v).map(|d| -d),
            crate::runout::leaving(body, y, v),
        ) else {
            return Ok(None);
        };
        found = Some(ConcaveTurn {
            normal: n,
            arrive: (x, arrive),
            leave: (y, leave),
        });
    }
    Ok(found.filter(|t| t.arrive.1.cross(t.leave.1).dot(n) < -CONCAVITY_LIMIT_DEG.to_radians()))
}

/// The use of `face`'s loop leaving `v` after `u` arrives there, past any seam of the face that
/// ends at `v`: the loop runs out along such a seam and back in along its other use, so the face
/// goes on across it and its corner is between the edges either side (row `PF6352`, a box's
/// corner on the seam of the sphere it stands on; the pin's #35498 finds that seam read as one
/// more edge of the corner).
fn past_seams<'b>(
    face: scx_brep::Face<'b>,
    u: scx_brep::Use<'b>,
    v: VertexId,
) -> scx_brep::Use<'b> {
    let mut on = u.next();
    // each step passes one seam at `v`, so no more steps than the face has uses
    for _ in face.uses() {
        // the edge's other use, coming back to `v` (`on` leaves it): none where it is no seam
        let back = face
            .uses()
            .find(|w| w.edge().id() == on.edge().id() && w.end().id() == v);
        let Some(back) = back.filter(|_| on.end().id() != v) else {
            break;
        };
        on = back.next();
    }
    on
}

/// A support's concave corner between two blended edges ([`concave_turn`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct ConcaveTurn {
    /// The support's normal at the vertex.
    pub(crate) normal: Vec3,
    /// The edge the face's loop arrives along, and its unit direction into the vertex.
    pub(crate) arrive: (EdgeId, Vec3),
    /// The edge it leaves along, and its unit direction away from the vertex.
    pub(crate) leave: (EdgeId, Vec3),
}

/// The unit direction into `face` from line edge `e`, square to it at its end `v`: towards
/// the face's other edge at `v` where the face's angle there is below a half turn, away from
/// it where the angle is reflex ([`reflex_at`]; the pin's `chamfer_planes_at`, #23136), the
/// face then lying on the far side of the edge's line from the other edge. Where the other
/// edge runs straight on from `e` (a plane face's angle of a half turn at `v`, as a support
/// whose side edge continues the blended edge, row `PF1300`), the direction is the face's
/// normal crossed with the loop's way along the two, the face lying to the loop's left.
pub(crate) fn into_face(
    body: &Brep,
    face: FaceId,
    e: EdgeId,
    v: VertexId,
) -> Result<Vec3, SetbackError> {
    let (a, _) = away(body, e, v)?;
    let (b, _) = away(body, beside(body, face, e, v)?, v)?;
    let Some(w) = (b - a * b.dot(a)).normalized() else {
        return straight_into(body, face, a, v).ok_or(SetbackError::FaceCorner { face });
    };
    let w = w.as_vec();
    Ok(if reflex_at(body, face, v) == Some(true) {
        -w
    } else {
        w
    })
}

/// The unit direction into plane `face` square to `a` (a line's direction away from `v`)
/// where the face's two edges at `v` run straight on through it ([`into_face`]): the face's
/// normal crossed with the way its loop arrives at `v`, the face to the loop's left, as
/// [`reflex_at`] reads the loop. `None` for a face that is no plane, or no one loop arrives at
/// `v` along `a`'s line.
fn straight_into(body: &Brep, face: FaceId, a: Vec3, v: VertexId) -> Option<Vec3> {
    let f = body.face(face)?;
    let Surface::Plane(p) = f.surface() else {
        return None;
    };
    let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
    let mut found = None;
    for u in f.uses().filter(|u| u.end().id() == v) {
        if found.is_some() {
            return None;
        }
        let arrive = -crate::runout::leaving(body, u.edge().id(), v)?;
        // the edge lies along `a`'s line, by the bound [`reflex_at`] reads a straight turn by
        if arrive.cross(a).length() > 1e-9 {
            return None;
        }
        found = n
            .cross(arrive)
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec);
    }
    found
}

/// Solves where three chamfers of both convexities mitre at a vertex `at` of three edges
/// (row `BL22b`, the pin's #23136 mitre): one face's angle at the vertex is reflex (`reflex`,
/// the face between the two chamfers of one convexity, the pair; the third is the odd one).
/// The corner is the odd chamfer's wedge added (or taken off) and the pair's taken off (or
/// added), the pair's planes running on over the odd one's wedge until all three meet in
/// one point `M`; the mitre is the three lines from the rails' crossing on each support to
/// `M`, each chamfer's chain its two crossings and `M`. It exists where (the pin's
/// `MitreForms` of both convexities, each strictly by more than `gate`): `M` is on the
/// odd chamfer's side of each of its supports (between its rails), on the pair's side of
/// the reflex face, and each crossing lies on the vertex's side of the third chamfer's
/// plane (the line of the pair is a crease of the other convexity, so the opposite sign to
/// [`apex_ends`]'s). `M` lies past the pair's rails on the odd chamfer's supports: their
/// planes run on there, which is no test. `None` where it does not exist, the planes do
/// not meet in one point, a rail lies in a support it does not touch, or two of the points
/// lie within `reach`.
fn mixed_ends(
    at: Point3,
    strips: &[Strip],
    supports: &[(FaceId, Vec3)],
    reflex: FaceId,
    gate: f64,
    reach: f64,
) -> Option<ApexEnds> {
    let [s0, s1, s2] = strips else {
        return None;
    };
    let rows = [s0.plane.1, s1.plane.1, s2.plane.1];
    let h = |s: &Strip| s.plane.1.dot(s.plane.0 - at);
    let m = at + solve3_rows(rows, Vec3::new(h(s0), h(s1), h(s2)))?;
    let on = |s: &Strip, f: FaceId| s.rails.iter().find(|r| r.0 == f).map(|r| r.1);
    let other = |i: usize, f: FaceId| {
        (0..3).find(|&j| j != i && strips.get(j).is_some_and(|s| on(s, f).is_some()))
    };
    let normal = |f: FaceId| supports.iter().find(|(g, _)| *g == f).map(|(_, n)| *n);
    // `p` strictly on the side of support `f` (through the vertex) that `by` lies on
    let beside_of = |f: FaceId, p: Point3, by: Point3| -> Option<bool> {
        let n = normal(f)?;
        let lean = n.dot(by - at);
        let scale = (by - at).length();
        (lean.abs() > 1e-9 * scale).then(|| n.dot(p - at) * lean.signum() > gate)
    };
    // the pair: the chamfers with a rail on the reflex face; the odd one has none
    let odd = (0..3).find(|&i| strips.get(i).is_some_and(|s| on(s, reflex).is_none()))?;
    let pair: Vec<usize> = (0..3).filter(|&i| i != odd).collect();
    let [(fa, oa), (fb, ob)] = strips.get(odd)?.rails;
    let mut holds = beside_of(fa, m, ob)? && beside_of(fb, m, oa)?;
    for &i in &pair {
        let s = strips.get(i)?;
        let (_, rest) = *s.rails.iter().find(|r| r.0 != reflex)?;
        holds &= beside_of(reflex, m, rest)?;
    }
    // each support's crossing: the rail of one of its chamfers where the other's plane cuts it
    let mut faces: Vec<FaceId> = Vec::with_capacity(3);
    let mut points: Vec<Point3> = Vec::with_capacity(4);
    for (i, s) in strips.iter().enumerate() {
        for (f, o) in s.rails {
            if faces.contains(&f) {
                continue;
            }
            let j = other(i, f)?;
            let t = strips.get(j)?;
            let along = t.plane.1.dot(s.dir);
            if !(along.abs() > 1e-12) {
                return None;
            }
            let x = o + s.dir * (t.plane.1.dot(t.plane.0 - o) / along);
            // the third chamfer's plane: the crossing on the vertex's side of it
            let k = (0..3).find(|&k| k != i && k != j)?;
            let (q, n) = strips.get(k)?.plane;
            let side = n.dot(at - q);
            if !(side.abs() > 0.0) {
                return None;
            }
            holds &= n.dot(x - q) * side.signum() > gate;
            faces.push(f);
            points.push(x);
        }
    }
    if !holds || faces.len() != 3 {
        return None;
    }
    points.push(m);
    for (k, p) in points.iter().enumerate() {
        if points
            .iter()
            .skip(k + 1)
            .any(|q| (*q - *p).length() <= reach)
        {
            return None;
        }
    }
    let mut chains = Vec::with_capacity(3);
    for (i, s) in strips.iter().enumerate() {
        let [(f0, _), (f1, _)] = s.rails;
        let index = |f: FaceId| faces.iter().position(|g| *g == f);
        chains.push((
            vec![index(f0)?, 3, index(f1)?],
            vec![Across::Ridge(other(i, f0)?), Across::Ridge(other(i, f1)?)],
        ));
    }
    Some(ApexEnds { points, chains })
}

/// The mitre's ends at chamfers `strips` at vertex `v` (at `at`) of the edges `edges`: three
/// of both convexities' ([`mixed_ends`]) where three plane supports meet and exactly one's
/// angle at `v` is reflex, else one convexity's ([`apex_ends`]) where the edges span a
/// convex cone. Three edges span a cone whatever their faces, so the reflex face decides:
/// at a vertex of three edges all of one convexity no face's angle is reflex (the solid
/// near it, or its complement, is three half-spaces' meet), and one with a reflex face and
/// curved or more supports is not solved here.
fn mitre_ends(
    body: &Brep,
    v: VertexId,
    at: Point3,
    strips: &[Strip],
    edges: &[EdgeId],
    gate: f64,
    reach: f64,
) -> Option<ApexEnds> {
    let mut supports: Vec<(FaceId, Vec3)> = Vec::with_capacity(strips.len());
    let mut reflex = Vec::with_capacity(1);
    for s in strips {
        for (f, _) in s.rails {
            if supports.iter().any(|(g, _)| *g == f) {
                continue;
            }
            let normal = match body.face(f)?.surface() {
                Surface::Plane(p) => Vec3::from(p.normal(Point2::new(0.0, 0.0))),
                _ => Vec3::new(0.0, 0.0, 0.0),
            };
            supports.push((f, normal));
            if reflex_at(body, f, v) == Some(true) {
                reflex.push(f);
            }
        }
    }
    // a crowded vertex (row PF1297): one sharp edge, its two supports
    let mut all = Vec::with_capacity(edges.len() + 1);
    for e in body.vertex(v)?.edges() {
        if !all.contains(&e.id()) {
            all.push(e.id());
        }
    }
    let sharp: Vec<(Vec3, [FaceId; 2])> = all
        .iter()
        .filter(|e| !edges.contains(e))
        .map(|&e| away(body, e, v).ok())
        .collect::<Option<_>>()?;
    match (strips.len(), supports.len(), reflex.as_slice(), sharp.len()) {
        (3, 3, &[r], 0) => mixed_ends(at, strips, &supports, r, gate, reach),
        (..=3, _, [_, ..], _) | (_, _, _, 3..) => None,
        _ => apex_ends(at, strips, &faced_cone(body, v, &all)?, &sharp, reach),
    }
}

/// Whether the crease trim takes a blend of `edges` ([`crease_takes`]).
fn any_crease_takes(
    body: &Brep,
    plan: &Plan,
    edges: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    for &e in edges {
        if crease_takes(body, plan, e, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the crease trim takes the round of `e` ([`crate::crease::leaves`]): every
/// overflow of the plan is a rail leaving its face or a round wider than its face, the trim
/// takes one, and one is on `e`'s chain. The trim then builds the round continued and cut at
/// its creases, its ends included, before any corner is built here.
fn crease_takes(
    body: &Brep,
    plan: &Plan,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let Some(mine) = plan
        .chains()
        .iter()
        .position(|c| c.chain().links().iter().any(|l| l.covers(e)))
    else {
        return Ok(false);
    };
    Ok(crate::crease::leaves(body, plan, budget, stop)?.is_some()
        && plan.overflows().iter().any(|o| match o {
            Overflow::Off { chain, .. } | Overflow::Leaves { chain, .. } => *chain == mine,
            Overflow::Unsettled { .. }
            | Overflow::End { .. }
            | Overflow::Crosses { .. }
            | Overflow::UsesUp { .. }
            | Overflow::Touches { .. }
            | Overflow::Cusp { .. } => false,
        }))
}

/// Whether `e` is an arc of a circle.
fn is_arc(body: &Brep, e: EdgeId) -> bool {
    body.edge(e).is_some_and(|e| {
        matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            }
        )
    })
}

/// The planned chain holding `e`.
pub(crate) fn planned_of(plan: &Plan, e: EdgeId) -> Option<&crate::Planned> {
    plan.chain_over(e)
}

/// The faces of `run`'s rails at its end `end`. Row PF2402: where a rail crossed a split of its
/// own surface, the end faces are read round from the face across it, which the rail ends on. Row
/// PF8622: where a side rolled over, from the face it rolled off, which stands for the face beyond
/// at both ends of the edge ([`crate::tangent_roll::at_ends`]).
pub(crate) fn split_faces(plan: &Plan, run: &Run, end: usize) -> [FaceId; 2] {
    let e = run.lead();
    let mut faces = crate::tangent_roll::at_ends(plan.rolled_over(), e, run.faces());
    let planned = planned_of(plan, e);
    for (j, slot) in faces.iter_mut().enumerate() {
        if let Some(c) = planned.and_then(|p| p.split_cross(e, j))
            && c.end == end
        {
            *slot = c.onto;
        }
    }
    faces
}

pub(crate) fn bend_of(plan: &Plan, e: EdgeId) -> Option<Bend> {
    planned_of(plan, e).map(crate::Planned::bend)
}

/// The ask that blends `e`.
pub(crate) fn ask_of<'a>(plan: &Plan, asks: &'a [BlendAsk], e: EdgeId) -> Option<&'a BlendAsk> {
    planned_of(plan, e).and_then(|c| asks.get(c.ask()))
}

/// The ball's radius of the ask that blends `e`; `None` for a size that is not a ball's.
pub(crate) fn size_of(plan: &Plan, asks: &[BlendAsk], e: EdgeId) -> Option<Length> {
    ask_of(plan, asks, e).and_then(|a| a.size.radius())
}

/// Whether `e` is blended by a constant-radius G2 smooth section round.
pub(crate) fn g2_round(plan: &Plan, asks: &[BlendAsk], e: EdgeId) -> bool {
    ask_of(plan, asks, e).is_some_and(|a| {
        a.size.radius().is_some()
            && matches!(
                a.section,
                Section::Smooth {
                    order: scx_surface::blend::SmoothOrder::G2,
                    ..
                }
            )
    })
}

/// Whether `corner` is a one-convexity 3-edge planar corner of equal-radius G2 rounds
/// (built with zero setback by [`crate::g2_rolling`]).
pub(crate) fn g2_one_convexity_rolls(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> bool {
    crate::g2_rolling::takes(body, plan, asks, corner)
}

/// Whether `corner` is a mixed-convexity 3-edge planar corner of G2 rounds whose pair of
/// one convexity share a face, hold the two sides of the odd edge, stand square to the odd
/// edge, and have equal radii (two-pass saddle rolling).
pub(crate) fn g2_mixed_rolls(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    let &[a, b, c] = corner.blended() else {
        return false;
    };
    let tol = body.resolution().approx().mm();
    if !matches!(
        corner.kind(),
        CornerKind::Mixed | CornerKind::Meet { bend: None }
    ) || !corner.others().is_empty()
        || ![a, b, c]
            .iter()
            .all(|&e| g2_round(plan, asks, e) && straight_plane_round(body, e, tol))
    {
        return false;
    }
    let bends = [a, b, c].map(|e| bend_of(plan, e));
    let (odd, pair) = match bends {
        [Some(b0), Some(b1), Some(b2)] if b0 == b1 && b0 != b2 => (c, [a, b]),
        [Some(b0), Some(b1), Some(b2)] if b0 == b2 && b0 != b1 => (b, [a, c]),
        [Some(b0), Some(b1), Some(b2)] if b1 == b2 && b1 != b0 => (a, [b, c]),
        _ => return false,
    };
    if !equal_sizes(plan, asks, &pair) {
        return false;
    }
    let v = corner.vertex();
    let (Ok((d_odd, fo)), Ok((d_a, fa)), Ok((d_b, fb))) = (
        away(body, odd, v),
        away(body, pair[0], v),
        away(body, pair[1], v),
    ) else {
        return false;
    };
    let square = d_odd.dot(d_a).abs() <= saddle::SQUARE && d_odd.dot(d_b).abs() <= saddle::SQUARE;
    if !square {
        return false;
    }
    let floor = fa
        .iter()
        .filter(|f| fb.contains(f) && !fo.contains(f))
        .count()
        == 1;
    if !floor {
        return false;
    }
    let side = |fs: &[FaceId; 2]| {
        fs.iter()
            .copied()
            .filter(|f| fo.contains(f))
            .collect::<Vec<_>>()
    };
    let (sa, sb) = (side(&fa), side(&fb));
    sa.len() == 1 && sb.len() == 1 && sa[0] != sb[0]
}

/// Whether `e` is blended by a ball's circular round, the only one the closed corners take.
pub(crate) fn ball_round(plan: &Plan, asks: &[BlendAsk], e: EdgeId) -> bool {
    planned_of(plan, e)
        .and_then(|c| asks.get(c.ask()))
        .is_some_and(|a| a.section == Section::Circle && a.size.radius().is_some())
}

/// Whether the round `ask` keeps one law of its section along its edge, so that a mitre meets it as
/// it does a ball's: a ball, a width between the feet, or a conic between two distances.
const fn mitred_by_section(ask: &BlendAsk) -> bool {
    matches!(
        (&ask.size, ask.section),
        (Size::Radius(_) | Size::ChordWidth(_), Section::Circle)
            | (Size::Chamfer(_), Section::Conic(_))
    )
}

/// Whether `e` is asked a chamfer.
fn chamfered(plan: &Plan, asks: &[BlendAsk], e: EdgeId) -> bool {
    planned_of(plan, e)
        .and_then(|c| asks.get(c.ask()))
        .is_some_and(|a| matches!(a.size, Size::Chamfer(_)))
}

/// Whether two radii in millimetres are one: to a part in 10^12 of the larger, at least of 1 mm
/// (the pin's `eq_r`). Below 1 mm two radii within 1e-12 mm are one, far under the resolution.
/// The routes of a mixed corner all read equal radii here, so none takes for one ball what
/// another builds as two.
pub(crate) fn same_radius(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12 * a.abs().max(b.abs()).max(1.0)
}

/// Whether every round at the corner has one size ([`same_radius`]).
pub(crate) fn equal_sizes(plan: &Plan, asks: &[BlendAsk], blended: &[EdgeId]) -> bool {
    let sizes: Option<Vec<f64>> = blended
        .iter()
        .map(|&e| size_of(plan, asks, e).map(Length::mm))
        .collect();
    sizes.is_some_and(|s| {
        s.windows(2)
            .all(|w| matches!(w, [a, b] if same_radius(*a, *b)))
    })
}

/// A suitcase corner at `corner` (row `BL13`): three convex plane rounds on line edges, two
/// of one radius `r` and the third, the returned edge, of radius `R >= 2 r` square to both.
/// The torus the small ball sweeps about the large round's axis meets all three: its outer
/// equator is the large round's section, its meridians the small rounds' sections, and its
/// top circle lies on the small rounds' shared face. `R = 2 r` is the horn torus.
///
/// # Errors
///
/// [`SetbackWhy::SpindleTorus`] where `r < R < 2 r`; [`SetbackWhy::UnequalSizes`] for any
/// other unequal corner (no pair of equal radii, the odd one smaller, a round not a plane
/// round along a line, an edge not square to the others, or concave rounds);
/// [`SetbackWhy::NotPlanar`] for a suitcase beside NURBS faces ([`line_rounds_on_nets`]).
fn suitcase(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Result<EdgeId, SetbackWhy> {
    let no = SetbackWhy::UnequalSizes;
    let v = corner.vertex();
    let [a, b, c] = *corner.blended() else {
        return Err(no);
    };
    if corner.kind()
        != (CornerKind::Meet {
            bend: Some(Bend::Convex),
        })
    {
        return Err(no);
    }
    let size = |e| size_of(plan, asks, e).map(Length::mm).ok_or(no);
    let same = |x: f64, y: f64| (x - y).abs() <= 1e-12 * x.abs().max(y.abs());
    let (sa, sb, sc) = (size(a)?, size(b)?, size(c)?);
    let (big, small, big_r, r) = if same(sa, sb) {
        (c, [a, b], sc, sa)
    } else if same(sa, sc) {
        (b, [a, c], sb, sa)
    } else if same(sb, sc) {
        (a, [b, c], sa, sb)
    } else {
        return Err(no);
    };
    // beside NURBS faces the shape is read all the same, and the corner is a suitcase that is
    // not planar there (row PF7379), not one of unlike radii, which is filled
    let planes = [a, b, c].iter().all(|&e| plane_round(body, e));
    let nets = !planes && line_rounds_on_nets(body, plan, asks, corner);
    if !(big_r > r) || !(planes || nets) {
        return Err(no);
    }
    let dir = |e| away(body, e, v).map(|(d, _)| d).map_err(|_| no);
    let ub = dir(big)?;
    for e in small {
        if !(dir(e)?.dot(ub).abs() <= SQUARE) {
            return Err(no);
        }
    }
    if !(big_r >= 2.0 * r) && !same(big_r, 2.0 * r) {
        return Err(SetbackWhy::SpindleTorus);
    }
    if nets {
        return Err(SetbackWhy::NotPlanar);
    }
    Ok(big)
}

/// The shrunk solid's corner at `corner`, a vertex of four or more equal plane rounds of one
/// convexity on line edges and no other edge ([`shrunk_apex`]); `None` where the cone is not
/// convex ([`faced_cone`]).
fn apex_of(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> Option<Apex> {
    let blended = corner.blended();
    let r = size_of(plan, asks, *blended.first()?)?.mm();
    let at = body.vertex(corner.vertex())?.point();
    let floor = RIDGE * body.resolution().approx().mm();
    shrunk_apex(body, corner.vertex(), at, blended, r, floor)
}

/// What the solid shrunk by `r` has where the supports of `edges` meet at `v` (at `at`), a
/// vertex of four or more equal plane rounds (rows `BL29b`, `BL29c`). Rounding every edge is
/// the shrunk solid grown back by `r` (research 80 "`BL29b` as built"), so its corner is a
/// sphere patch about each vertex of the shrunk solid there and a round about each edge:
///
/// - [`Apex::One`]: one point `x` at `r` into the cone from every support, `c · (x - at) =
///   r` for each support's normal `c` into the cone ([`faced_cone`]), solved by least squares
///   and kept where every support's residual is within [`ONE_BALL`] of `r`: one ball;
/// - [`Apex::Ridge`]: four supports whose planes `r` inside meet on one edge longer than
///   `floor`, two balls and a round along that edge ([`ridge`]); one no longer than the
///   approximation tolerance (`floor / RIDGE`) is [`Apex::One`];
/// - [`Apex::Split`]: anything else (more supports whose planes meet on more than one
///   edge, or a ridge between the two lengths).
///
/// `None` where the cone is not convex.
fn shrunk_apex(
    body: &Brep,
    v: VertexId,
    at: Point3,
    edges: &[EdgeId],
    r: f64,
    floor: f64,
) -> Option<Apex> {
    let supports = faced_cone(body, v, edges)?;
    if one_ball(&supports, r).is_some() {
        return Some(Apex::One);
    }
    let mut faces: Vec<(FaceId, Vec3)> = Vec::with_capacity(4);
    for &(f, c) in &supports {
        if !faces.iter().any(|(g, _)| *g == f) {
            faces.push((f, c));
        }
    }
    Some(match ridge(at, &faces, r) {
        Some(ridge) if ridge.span() > floor => Apex::Ridge(ridge),
        // a ridge no longer than the approximation tolerance: one ball at the centres' mean
        // stands within half of it from every inner plane, so the corner is one ball
        Some(ridge) if ridge.span() <= floor / RIDGE => Apex::One,
        _ => Apex::Split,
    })
}

/// From the vertex, the point at `r` into the cone from every one of `supports`, by least squares:
/// `None` where one's residual is over [`ONE_BALL`] of `r`.
fn one_ball(supports: &[(FaceId, Vec3)], r: f64) -> Option<Vec3> {
    // (sum c c^T) y = r sum c, y = x - v; the matrix is symmetric, so its columns are rows
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let (mut c0, mut c1, mut c2, mut rhs) = (zero, zero, zero, zero);
    for (_, c) in supports {
        c0 += *c * c.x;
        c1 += *c * c.y;
        c2 += *c * c.z;
        rhs += *c * r;
    }
    solve3([c0, c1, c2], rhs).filter(|y| {
        supports
            .iter()
            .all(|(_, c)| (c.dot(*y) - r).abs() <= ONE_BALL * r)
    })
}

/// Whether `leave`, of the round of `e`, lies past the section that ends that round at the ball
/// of `corner` (row `PF8644`): [`ball`] trims each of its rounds at the section through the ball's
/// centre square to the edge, so the rail past it is never built. Read where the rounds are
/// ball rounds of one radius along lines between planes, or nets proved planes; `false` elsewhere.
///
/// # Errors
///
/// A spent budget and a stop, from reading a net.
pub(crate) fn past_ball(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    (e, leave): (EdgeId, &crate::Leave),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, crate::InsertError> {
    let (v, blended) = (corner.vertex(), corner.blended());
    let Some(r) = size_of(plan, asks, e).map(Length::mm) else {
        return Ok(false);
    };
    if !corner.others().is_empty()
        || !equal_sizes(plan, asks, blended)
        || !blended.iter().all(|&x| ball_round(plan, asks, x))
    {
        return Ok(false);
    }
    let within = body.resolution().approx();
    let read = || {
        let supports = faced_cone(body, v, blended)?;
        let y = one_ball(&supports, r)?;
        let (along, _) = away(body, e, v).ok()?;
        let centre = body.vertex(v)?.point() + y;
        let past = (leave.point() - centre).dot(along) < -(leave.bound() + within.mm());
        past.then_some(supports)
    };
    let (Some(supports), Some(acc)) = (read(), Accuracy::new(within)) else {
        return Ok(false);
    };
    for (f, _) in supports {
        if crate::flat::proved_plane(body, f, acc, budget, stop)
            .map_err(|h| crate::InsertError::Plan(h.into()))?
            .is_none()
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The ridge the planes `r` inside four supports (each its face and normal into the cone
/// at `at`) meet on, where they meet on one edge (row `BL29c`): the two
/// supports `pair` whose inner planes cross on a line inside the other two, and on it the
/// two points `centres` where each other support's inner plane cuts it, `third` the
/// support each centre also touches. Every other inner plane must stand beyond `r`
/// (by more than [`ONE_BALL`]) from each centre, so exactly one pair qualifies; `None`
/// where none does (or both).
fn ridge(at: Point3, faces: &[(FaceId, Vec3)], r: f64) -> Option<Ridge> {
    let [s0, s1, s2, s3] = *faces else {
        return None;
    };
    let mut found = None;
    for (p, q, s, t) in [(s0, s1, s2, s3), (s0, s2, s1, s3), (s0, s3, s1, s2)] {
        for (p, q, s, t) in [(p, q, s, t), (s, t, p, q)] {
            let corner = |third: Vec3| solve3_rows([p.1, q.1, third], Vec3::new(r, r, r));
            let (Some(a), Some(b)) = (corner(s.1), corner(t.1)) else {
                continue;
            };
            let beyond = |c: Vec3, y: Vec3| c.dot(y) > r * (1.0 + ONE_BALL);
            if beyond(t.1, a) && beyond(s.1, b) {
                if found.is_some() {
                    return None;
                }
                found = Some(Ridge {
                    pair: [p.0, q.0],
                    third: [s.0, t.0],
                    centres: [at + a, at + b],
                });
            }
        }
    }
    found
}

/// The solution of `m y = rhs`, `m` given by its columns (or, symmetric, its rows), by
/// Cramer's rule; `None` where `m` is singular.
fn solve3([c0, c1, c2]: [Vec3; 3], rhs: Vec3) -> Option<Vec3> {
    let d = c0.dot(c1.cross(c2));
    if !(d.abs() > 1e-12) {
        return None;
    }
    Some(Vec3::new(
        rhs.dot(c1.cross(c2)) / d,
        c0.dot(rhs.cross(c2)) / d,
        c0.dot(c1.cross(rhs)) / d,
    ))
}

/// The solution of `n_i · y = rhs_i` for the rows `n`; `None` where they are dependent.
pub(crate) fn solve3_rows([n0, n1, n2]: [Vec3; 3], rhs: Vec3) -> Option<Vec3> {
    let d = n0.dot(n1.cross(n2));
    if !(d.abs() > 1e-12) {
        return None;
    }
    Some((n1.cross(n2) * rhs.x + n2.cross(n0) * rhs.y + n0.cross(n1) * rhs.z) / d)
}

/// The shrunk solid's corner at a vertex of four or more equal plane rounds ([`shrunk_apex`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Apex {
    /// One point: one ball touches every support (row `BL29b`).
    One,
    /// One edge: two balls and a round along it (row `BL29c`).
    Ridge(Ridge),
    /// More than one edge, or an edge too short to build as a round yet longer than the
    /// approximation tolerance: the setback vertex blend fills the corner (row `BL29c`).
    Split,
}

/// The shrunk solid's one edge at a four-support vertex ([`ridge`]): the supports it lies
/// `r` inside of, the support each end's ball also touches, and its ends (the balls'
/// centres).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Ridge {
    pair: [FaceId; 2],
    third: [FaceId; 2],
    centres: [Point3; 2],
}

impl Ridge {
    /// The ridge's length, between its balls' centres.
    fn span(&self) -> f64 {
        let [a, b] = self.centres;
        (a - b).length()
    }
}

/// The shortest ridge built, as a multiple of the resolution's approximation: a shorter one
/// leaves its round a sliver between vertices the insertion may not tell apart.
const RIDGE: f64 = 100.0;

/// How far, as a part of the radius, a support may stand from the one ball of a corner of
/// four or more rounds ([`shrunk_apex`]): rounding, far under any resolution.
const ONE_BALL: f64 = 1e-9;

/// The cosine below which a suitcase's small edges are square to its large one.
const SQUARE: f64 = 1e-9;

/// One side of a cap at a smooth vertex ([`cap_spokes`]): the support `face`, the rail's
/// foot on it at the vertex, its edge `next` at the vertex besides the round's, and how
/// the spoke lies along that edge ([`SpokeKind`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Spoke {
    pub(crate) face: FaceId,
    pub(crate) foot: Point3,
    /// The spine parameter of the foot.
    pub(crate) t: f64,
    pub(crate) next: EdgeId,
    pub(crate) kind: SpokeKind,
}

impl Spoke {
    /// Whether the spoke runs along its next edge (split there, or the whole of it).
    pub(crate) fn along(&self) -> bool {
        matches!(
            self.kind,
            SpokeKind::Split | SpokeKind::Whole | SpokeKind::Chain { .. }
        )
    }
}

/// How a cap's spoke lies against its support's next edge at the vertex.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum SpokeKind {
    /// The edge leans away from the round: the spoke is a new line on the support from the
    /// foot to the vertex (on a cylinder along the round, its arc in the cap's plane). Also
    /// where the edge runs away to the other side of the round's edge, the support running on
    /// past the vertex (row `PF6777`).
    Lean,
    /// The edge is a line from the vertex through the foot and on past it: it is split at
    /// the foot, and its piece to the vertex is the spoke, between the cap and its other
    /// face.
    Split,
    /// The edge is a line from the vertex whose far vertex is the foot (row `BL38c`): the
    /// whole edge is the spoke, between the cap and its other face, and the rail ends on
    /// that vertex. Read only beside a loop's neighbour ([`Next::InLoop`]).
    Whole,
    /// The edge is a line from the vertex toward the foot that ends short of it, `room`
    /// long (row `BL38c`): the size is too large for the support. Read only beside a
    /// loop's neighbour ([`Next::InLoop`]); no cap is built on it.
    Short {
        /// The edge's length, in mm.
        room: f64,
    },
    /// The edge is a line from the vertex toward the foot that ends short of it, at its far
    /// vertex `far`, where the line edge `on` runs on along it through the foot (row
    /// `PF4356`): the short edge and `on`'s piece to the foot are the spoke, the short edge
    /// going and `on` re-ending at the foot. Read only for an end's free cap on a step
    /// ([`Next::Chained`]).
    Chain {
        /// The short edge's far vertex.
        far: VertexId,
        /// The edge on past it through the foot.
        on: EdgeId,
    },
}

/// The least cosine between the edge's direction out through a smooth vertex and a next
/// edge that leans away from the round there (a next edge square to it lies in the cap
/// plane, and is a spoke or crosses the round).
const LEAN: f64 = 1e-9;

/// The largest cosine between a plane cliff's apex line and its shared support's normal
/// (the line lies in the support).
const APEX: f64 = 1e-9;

/// The cap where the round of `e` ends at the smooth vertex `v` (row `BL10`), read off the
/// body before anything is written.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Cap {
    pub(crate) vertex: VertexId,
    /// The round's edge.
    pub(crate) edge: EdgeId,
    pub(crate) point: Point3,
    /// The spokes, in the run's support order.
    pub(crate) spokes: [Spoke; 2],
    /// The plane through the vertex square to the edge, one holding a support's crease there
    /// ([`smooth_cap`]), or that of the end face `on`, its normal out of the solid.
    pub(crate) plane: Surface,
    /// The plane end face the cap is on (row `PF922`); `None` for the plane square to the
    /// edge.
    pub(crate) on: Option<FaceId>,
    /// Whether the plane is a given one that is no face's ([`CapOn::Tangent`]): the rails then
    /// cross it off the vertex's own station.
    pub(crate) tilted: bool,
    /// The net end face that closes the end and whose tangent plane the cap is on, a face of its own
    /// beside it, as `on` is a plane one's (rows `PF6955`, `PF13148`): the round ends there, whichever
    /// faces its rails run on to past the vertex. `None` for every other cap.
    pub(crate) beside: Option<FaceId>,
    /// The face the cap is built into ([`crate::FaceEnd::Capped`]'s `wall`, row
    /// `PF934`): set only by [`crate::free_cap::two_caps`], on each of two rounds that end
    /// apart whose cap has a flush wall (rows `PF993`, `PF1018`). `None` for every other cap.
    pub(crate) wall: Option<FaceId>,
    /// Its sides: support 0's, turned where support 0's front is the solid's.
    pub(crate) sides: [ShellId; 2],
    /// The proofs owed for retries taken on the way to it, each kind once, for the caller
    /// holding `cx` to note on its operation ([`crate::retried`]): [`Owed::ScxRetry`] where
    /// a spoke's foot is the rail's crossing in the run's spans after [`station_on`]'s moves
    /// did not settle ([`cap_by`], RD50), [`Owed::PinRetry`] where a held cap read a refused
    /// foot as no crease ([`held`], RD19). Empty where none was taken.
    pub(crate) retried: Vec<Owed>,
}

/// The cap where the round of `e` ends at the smooth vertex `v` (row `BL10`), its spokes in
/// the run's support order; `None` where no plane cap closes it: a support with
/// no one edge at `v` besides `e` (collapsed edges, a sphere's poles, not counted), or one whose edge leans over the round (the cap would cut
/// it: a held cap, research 80 `BL10` Open), or runs through the foot but is no line or ends
/// short of it.
pub(crate) fn cap(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<Cap> {
    cap_by(body, plan, v, e, Next::One, CapOn::Square)
}

/// The cap of an End at the smooth vertex `v` (row `BL10`, the pin's `make_end_at_smooth_vertex`):
/// [`cap`], on the plane that holds a support's crease leaning over the round where one ends
/// there ([`held`], the pin's `end_cap`).
pub(crate) fn smooth_cap(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<Cap> {
    cap_by(body, plan, v, e, Next::One, CapOn::Held)
}

/// The plane a cap lies on ([`cap_by`]).
#[derive(Debug, Clone, Copy)]
pub(crate) enum CapOn {
    /// Square to the edge.
    Square,
    /// Square to the edge at the tip of a gap, where a support's next edge touches the round's
    /// and runs back beside it ([`crate::free_cap::in_gap`]): the support runs on past the vertex.
    Gap,
    /// Square to the edge, or holding a support's crease at the vertex ([`held`]): a smooth
    /// End's.
    Held,
    /// An end face's plane (row `PF922`).
    End(EndPlane),
    /// The plane through the vertex with this unit normal, on the side the edge runs out: a
    /// curved end face's tangent plane, no face of the body
    /// ([`crate::free_cap::on_tangent_plane`], row `PF6378`), or the plane of the two rails'
    /// supports' side edges (`side_lines` of [`crate::free_cap`], row `PF6385`). A curved
    /// edge's too where a support is split at the vertex (row `PF10878`): its rails may then meet the
    /// plane more than once, which its caller asks of them ([`crate::free_cap::on_tangent_plane`]).
    Tangent(Vec3),
}

/// The largest sine between a cap's normal and a flush face's ([`runout_cap`]), or the axis
/// of a cylinder it cuts square: a
/// comparison to rounding of directions read from exact data, not a tolerance.
pub(crate) const FLUSH: f64 = 1e-9;

/// The cap of a run-out end at `v` that no end face of two other edges cuts
/// ([`crate::runout::plain_end_face`]):
/// [`cap`]'s plane through the vertex, square to `e`, where a planar face at `v` other than
/// the round's supports lies in that plane, so the round ends flush with it (row PT6, pin
/// `blend_corner::end`'s End at a vertex its round runs out at, built at the vertex: a round
/// past the vertex would leave the material through that face). `None` where an end face
/// cuts it, no cap closes it, or no face is flush with the cap: the round runs on past the
/// vertex there until it leaves the material, which no cap builds. A curved end face tangent
/// to that plane along a support's side edge is capped there first, whatever end face cuts it
/// ([`crate::free_cap::on_tangent_plane`], row `PF6133`).
pub(crate) fn runout_cap(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<Cap> {
    // a curved end face tangent to the cap's plane along a support's side edge (row PF6133):
    // the ledge there, its class read from the end's geometry before any end face's cut;
    // one of that class whose cap is not proved has no cap here, and the trace refuses it
    // by its end face (`geom`'s run-out end, `GeomError::EndPlane`)
    match crate::free_cap::on_tangent_plane(plan, v, e) {
        Ok(Some(cap)) => return Some(cap),
        Err(_) => return None,
        Ok(None) => {}
    }
    if crate::runout::plain_end_face(body, plan, v, e).is_some() {
        return None;
    }
    let c = cap(body, plan, v, e)?;
    let Surface::Plane(p) = &c.plane else {
        return None;
    };
    let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
    let supports: Vec<FaceId> = c.spokes.iter().map(|s| s.face).collect();
    let flush = body.vertex(v)?.edges().any(|x| {
        x.fins()
            .any(|f| !supports.contains(&f.face) && flush_with(body, f.face, n))
    });
    flush.then_some(c)
}

/// The samples of a side edge the search for its nearest approach to a rail starts from (the
/// pin's `NEAREST_APPROACH_SAMPLES`, `blend_corner::end`).
pub(crate) const NEAREST_APPROACH_SAMPLES: usize = 64;

/// The golden-section steps that refine a nearest approach between two samples (the pin's
/// `END_FACE_SOLVE_STEPS`).
pub(crate) const NEAREST_APPROACH_STEPS: usize = 60;

/// The cap of a run-out end at `v` on its one end face whose rail misses its side edge with
/// the edge nearest the rail at the vertex itself (row PF4311): [`smooth_cap`], the smooth
/// End's cap through the vertex, both rails ending on its plane and its spokes running to
/// the vertex. The pin's `cap_end_whose_rail_misses_side_edge`'s branch for `Q` at the
/// vertex (`blend_corner::end`, `end_cap_surface` the held plane): a rail on its face `F`
/// that ran out at the vertex, crossing no point of `F`'s side
/// edge on the end face `E` (scx's [`crate::runout::crossing`] reads it as
/// [`Missed::NoCrossing`](crate::runout::Missed::NoCrossing)), where that edge leaves the
/// vertex away from the rail (its point nearest the rail, `Q`, is the vertex to the
/// tolerance) and is of the round's convexity, the round's faces not closing there: the round
/// run on past the vertex would never leave the part through `E`, so it is cut by the plane
/// through the vertex as at a smooth vertex. F21's round of 134 on the hole and F20's chamfer:
/// at each end the chamfer-side rail leaves its chamfer onto the next one at the square
/// plane, and the hole's side edge with that next chamfer turns away from the hole-side rail.
/// The nearest approach is read as the pin reads it, by samples of the side edge and a golden
/// section between the nearest one's neighbours, each sample's distance to the rail by its
/// least over the run's span ends refined by a golden section between that one's neighbours
/// (the pin drops the point on its traced rail curve). `None` where any of these fails, where
/// the rail stops at the vertex only because its spine has no speed there (row PF9134: beside
/// end faces leaning out the cap left a fin of the part standing past it), or
/// the cap does not close ([`smooth_cap`]) or its spokes do not hold ([`spokes_hold`]).
///
/// perf: 65 side-edge samples, each read against every span end of the run, and two golden
/// sections: once per run-out end with an end face whose rail ran out (not measured apart).
///
/// # Errors
///
/// [`Halt`] where `budget` runs out or the call is stopped: each foot on an end face written as
/// a net is a certified inversion, and a rail that stays clear of it is read all along (row
/// `PF7662`).
pub(crate) fn missed_side_cap(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Cap>, Halt> {
    // an end face that touches a support at the vertex cuts neither rail (scx issue 2833)
    if let Some(cap) = crate::free_cap::in_gap(body, plan, (v, e), budget, stop)? {
        return Ok(Some(cap));
    }
    match missed_side(body, plan, v, e, budget, stop) {
        Ok(cap) => Ok(Some(cap)),
        Err(None) => Ok(None),
        Err(Some(halt)) => Err(halt),
    }
}

/// [`missed_side_cap`]'s cap, or `None` as the error where the end takes none.
fn missed_side(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Cap, Option<Halt>> {
    let f = crate::runout::plain_end_face(body, plan, v, e).ok_or(None)?;
    let (run, seam) = planned_of(plan, e)
        .and_then(|x| x.run_ending(e, v))
        .ok_or(None)?;
    if seam.is_some() || !run.covers(e) || run.closes().iter().any(Option::is_some) {
        return Err(None);
    }
    let edge = body.edge(e).ok_or(None)?;
    let end = usize::from(edge.start().id() != v);
    let point = body.vertex(v).ok_or(None)?.point();
    let tol = body.resolution().approx().mm();
    // one rail ran out at this end, the other left its face: where both ran out the pin
    // refuses past the side edges first (`!both_miss`)
    let out = |k: usize| {
        run.ends()
            .get(k)
            .and_then(|x| x.get(end))
            .and_then(|x| match x {
                TraceEnd::RunsOut { t } => Some(*t),
                _ => None,
            })
    };
    if out(0).is_some() == out(1).is_some() {
        return Err(None);
    }
    let t_v = match edge.shape() {
        EdgeShape::Curve { interval, .. } => {
            if end == 0 {
                interval.min()
            } else {
                interval.max()
            }
        }
        EdgeShape::Collapsed => return Err(None),
    };
    // a rail along a spine with no speed at the vertex stops there because the spine is not run
    // on past it (row PF1246), not because it misses its side edge (row PF9134)
    if run.blend().lead_at(t_v).is_some_and(|l| l.t0() == t_v) {
        return Err(None);
    }
    let reach = run.one_point(tol);
    let mut missed = false;
    for (k, s) in run.blend().supports().iter().enumerate() {
        // a rail that ran out at this end: the pin's rail end looked for on its side edge
        let Some(reached) = out(k) else {
            continue;
        };
        // the pin's last resort: the rail crosses neither its side edge nor its line past the
        // far end (scx's end-face crossing finds none), so the other routes of a run-out end
        // have not taken it (`end_refusal_past_side_edge` found nothing)
        let inner = *run
            .rails()
            .get(k)
            .and_then(|x| x.get(1 - end))
            .ok_or(None)?;
        let crossed = crate::runout::crossing(
            body,
            run,
            k,
            f,
            v,
            [t_v, reached, inner],
            reach,
            false,
            budget,
            stop,
        );
        match crossed.value {
            Err(crate::runout::Missed::NoCrossing) if crossed.retried.is_none() => {}
            Err(x) => return Err(missed_halt(x)),
            Ok(_) => return Err(None),
        }
        let face = *run.faces().get(k).ok_or(None)?;
        let side = body
            .vertex(v)
            .ok_or(None)?
            .edges()
            .find(|x| {
                x.id() != e && x.fins().any(|g| g.face == face) && x.fins().any(|g| g.face == f)
            })
            .ok_or(None)?;
        let EdgeShape::Curve { curve, interval } = side.shape() else {
            return Err(None);
        };
        let rail = |t: f64| s.surface().point(s.rail().point(t));
        let [lo, hi] = run.rails().get(k).copied().ok_or(None)?;
        let mut ts: Vec<f64> = run
            .spans()
            .iter()
            .flat_map(scx_surface::blend::RailSpan::t)
            .filter(|t| (lo.min(hi)..=lo.max(hi)).contains(t))
            .collect();
        ts.sort_by(f64::total_cmp);
        ts.dedup();
        if ts.len() < 2 {
            return Err(None);
        }
        // the distance from `p` to the rail: least over the span ends, then a golden section
        // between that end's neighbours
        let gap = |p: Point3| -> f64 {
            let d = |t: f64| (rail(t) - p).length();
            let (i, _) = ts
                .iter()
                .enumerate()
                .map(|(i, &t)| (i, d(t)))
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .unwrap_or((0, f64::INFINITY));
            let a = ts.get(i.saturating_sub(1)).copied().unwrap_or(lo);
            let b = ts.get(i + 1).copied().unwrap_or(hi);
            golden_least(d, [a, b])
        };
        // Q, the side edge's point nearest the rail: the nearest of the samples, then the
        // golden section between its neighbours
        let (t0, t1) = (interval.min(), interval.max());
        let step = (t1 - t0) / NEAREST_APPROACH_SAMPLES as f64;
        let (best, _) = (0..=NEAREST_APPROACH_SAMPLES)
            .map(|i| {
                let t = (t0 + step * i as f64).min(t1);
                (t, gap(curve.point(t)))
            })
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .ok_or(None)?;
        let at = golden_arg(
            |t| gap(curve.point(t)),
            [(best - step).max(t0), (best + step).min(t1)],
        );
        let q = curve.point(at);
        // the side edge touching the rail (the pin snaps the rail's end there) or nearest it
        // away from the vertex is not this end
        if gap(q) <= tol || q.distance(point) > tol {
            return Err(None);
        }
        // the side edge of the round's convexity (the pin's `same_convexity_edges`), read at
        // the rail's distance from the edge
        let size = (rail(if end == 0 { lo.min(hi) } else { lo.max(hi) }) - point).length();
        let size = size.max(tol);
        let ce = crate::plan::character(body, e, size, budget, stop).map_err(plan_halt)?;
        // not an End of mixed convexity (the pin's `make_nx1_corner_topology`, `mixed`):
        // every rail's side edge on the end face bends as the round does, or its faces meet
        // tangentially at the vertex (`tangent_sides_same_convexity`, which counts that as
        // the round's convexity). Where one does not, the pin seeks the other rail's end on
        // the end face continued (`RailXExtendedEdgeuse`), not on its side edge, and never
        // reaches this branch. A tangency read that fell back (RD18) takes no cap
        for g in run.faces() {
            let side = body
                .vertex(v)
                .ok_or(None)?
                .edges()
                .find(|x| {
                    x.id() != e && x.fins().any(|h| h.face == g) && x.fins().any(|h| h.face == f)
                })
                .ok_or(None)?;
            let tangent = tangent_at(body, side.id(), v, budget, stop).map_err(trace_halt)?;
            if tangent.retried.is_some() {
                return Err(None);
            }
            if tangent.value {
                continue;
            }
            let cs =
                crate::plan::character(body, side.id(), size, budget, stop).map_err(plan_halt)?;
            if ce != cs {
                return Err(None);
            }
        }
        // the pin's order: the End refused past its side edge's far end, naming the radius
        // whose rail reaches it, comes first; the cap only where that finds nothing
        // (`end_refusal_past_side_edge`, taken on `Ok(None)` only)
        let accuracy = crate::chain::accuracy(body, edge);
        match crate::runout::past_side_fit(body, run, k, f, v, t_v, accuracy, budget, stop) {
            Ok(None) => {}
            Ok(Some(_)) => return Err(None),
            Err(x) => return Err(missed_halt(x)),
        }
        missed = true;
    }
    if !missed {
        return Err(None);
    }
    smooth_cap(body, plan, v, e)
        .filter(|c| spokes_hold(body, c))
        .ok_or(None)
}

/// The halt a rail's end was not read for, if that was why.
fn missed_halt(x: crate::runout::Missed) -> Option<Halt> {
    match x {
        crate::runout::Missed::Exhausted(x) => Some(Halt::Exhausted(x)),
        crate::runout::Missed::Stopped => Some(Halt::Stopped),
        _ => None,
    }
}

/// The halt an edge's character was not read for, if that was why.
fn plan_halt(x: PlanError) -> Option<Halt> {
    match x {
        PlanError::Exhausted(x) => Some(Halt::Exhausted(x)),
        PlanError::Stopped => Some(Halt::Stopped),
        _ => None,
    }
}

/// The halt a tangency was not read for, if that was why.
fn trace_halt(x: TraceError) -> Option<Halt> {
    match x {
        TraceError::Exhausted(x) => Some(Halt::Exhausted(x)),
        TraceError::Stopped => Some(Halt::Stopped),
        _ => None,
    }
}

/// The golden-section least of `f` over `[a, b]` ([`NEAREST_APPROACH_STEPS`] steps).
fn golden_least(f: impl Fn(f64) -> f64, ab: [f64; 2]) -> f64 {
    f(golden_arg(&f, ab))
}

/// Where the golden section finds `f` least over `[a, b]` ([`NEAREST_APPROACH_STEPS`] steps;
/// the pin's search for a side edge's nearest approach).
fn golden_arg(f: impl Fn(f64) -> f64, [mut lo, mut hi]: [f64; 2]) -> f64 {
    let gold = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut c = hi - gold * (hi - lo);
    let mut d = lo + gold * (hi - lo);
    let (mut fc, mut fd) = (f(c), f(d));
    for _ in 0..NEAREST_APPROACH_STEPS {
        if fc <= fd {
            hi = d;
            d = c;
            fd = fc;
            c = hi - gold * (hi - lo);
            fc = f(c);
        } else {
            lo = c;
            c = d;
            fc = fd;
            d = lo + gold * (hi - lo);
            fd = f(d);
        }
    }
    if fc <= fd { c } else { d }
}

/// Whether `face` is a plane square to the unit direction `n`.
pub(crate) fn flush_with(body: &Brep, face: FaceId, n: Vec3) -> bool {
    body.face(face).is_some_and(|f| match f.surface() {
        Surface::Plane(q) => {
            n.cross(Vec3::from(q.normal(Point2::new(0.0, 0.0))))
                .length()
                <= FLUSH
        }
        _ => false,
    })
}

/// The end face whose plane `cap`, the free cap of the round of `e` at `v`, lies on, where
/// the round ends there though the cut of both end faces would close it too (row `PF923`):
/// the end face the pin puts its own cap on, which the cap is built into (row `PF934`).
/// `None` where the round does not end so.
///
/// The pin (`make_nx1_corner_topology`, `finish_nx1_end`) asks of each support's edge at the
/// vertex whether it bends as the round's edge does, a smooth one counting as if it did
/// (WR-600). Where one does and the other does not (a cliff), the round is closed on the
/// extended surface of the end face at the cliff's edge, whatever lies at the smooth one: a
/// flat top that runs on into a round past the end of the edge is not cut. With two cliffs
/// the pin closes the round on one of the two end faces, which one by the order of the
/// vertex's edges; here that end is the cut of both faces, or the plane of the squarer one
/// where neither side edge leaves the vertex in the other's end face
/// ([`crate::free_cap::end_plane`], row `PF922`).
pub(crate) fn cliff_face(body: &Brep, plan: &Plan, cap: &Cap) -> Option<FaceId> {
    let corner = plan.corner(cap.vertex)?;
    let supports = cap.spokes.map(|s| s.face);
    let (_, ends) = two_end_faces(body, corner.others(), supports)?;
    // the plan's reading of each side ([`crate::Corner::same_side`])
    let [Some(a), Some(b)] = supports.map(|s| corner.same_side(s)) else {
        return None;
    };
    let Surface::Plane(p) = &cap.plane else {
        return None;
    };
    let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
    let [f, g] = ends;
    match [a, b] {
        [true, false] => Some(g).filter(|&g| flush_with(body, g, n)),
        [false, true] => Some(f).filter(|&f| flush_with(body, f, n)),
        _ => None,
    }
}

/// How a cap's spoke finds its support's next edge at the vertex.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Next {
    /// The support's one edge at the vertex besides the round's (row `BL10`); for a smooth
    /// End's cap ([`CapOn::Held`]) where the support passes through the vertex more than
    /// once (not across a seam's vertex, `chain::across_seam_vertex`), the one beside the
    /// round's in its loop, as [`Next::InLoop`] finds it, its spoke kinds still `BL10`'s.
    One,
    /// The edge beside the round's in the support's loop at the vertex: the edge that
    /// bounds the same sector of the support there, where the support passes through the
    /// vertex more than once (row `BL38b`).
    InLoop,
    /// [`Next::One`], a short line edge whose far vertex's line edge runs on through the
    /// foot read as one spoke along both ([`SpokeKind::Chain`], row `PF4356`): an end's free
    /// cap on a step ([`crate::free_cap::free_cap`]).
    Chained,
    /// The free end of a landing rail meeting an upright at its
    /// other end. A straight side may require a new span.
    Landing,
}

/// The edge beside `e` in `face`'s loop at `v`; `None` where `e` is used other than once in
/// the face or its use does not end at `v` on one side only.
fn in_loop(body: &Brep, face: FaceId, v: VertexId, e: EdgeId) -> Option<EdgeId> {
    let f = body.face(face)?;
    let mut found = f
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .filter(|u| u.record().edge == e);
    let u = found.next()?;
    if found.next().is_some() {
        return None;
    }
    let at_end = u.end().id() == v;
    let at_start = u.start().id() == v;
    let beside = match (at_start, at_end) {
        (false, true) => u.next(),
        (true, false) => u.prev(),
        _ => return None,
    };
    let id = beside.record().edge;
    (id != e).then_some(id)
}

/// A plane end face the cap of a round is put on, in place of the plane square to its edge
/// (row `PF922`).
#[derive(Debug, Clone, Copy)]
pub(crate) struct EndPlane {
    pub(crate) face: FaceId,
    /// Its unit normal, on the side the edge runs out through the vertex.
    pub(crate) out: Vec3,
}

/// The normal, along `out` (the edge `e`'s direction out through its end `v`), of the plane
/// a smooth vertex's cap lies on where a support ends at `v` in a crease that leans over the
/// round (the pin's `end_smooth::end_cap`, tangency-labs/solidcraft#15437): the round ends where
/// its first rail reaches the end of its face. An edge at `v` on a support, other than `e`, is
/// such an end where its faces meet at more than the tolerance over the round's radius (the
/// pin's `is_crease_at`; a tangent end is rolled over), it leaves `v` off `e`'s line by more
/// than the pin's tangency, and leans over the round by more than the tolerance at the rail's
/// distance from `e`; the cap holds the point where the rail meets it. One such end: the plane
/// through it otherwise square to `e`; two: the plane through both. `None` where none, the cap
/// square to `e`. A face whose foot at `v` is refused reads as no crease, as the pin reads
/// it (RD19): the answer is then handed up owing [`Owed::PinRetry`].
/// [`held`] for the plan's stall at the vertex `v` of `run`'s edge (row PF4311): the held
/// cap's unit normal out through `v`, `Some(None)` where the cap is square to the edge;
/// `None` where the edge's direction there is not read or a foot was refused (a read the
/// plan does not settle on).
#[allow(clippy::option_option)] // none read / square cap / the cap's normal
pub(crate) fn held_out(body: &Brep, run: &Run, v: VertexId) -> Option<Option<Vec3>> {
    let h = held_at(body, run, v)?;
    h.retried.is_none().then_some(h.value.map(|p| p.normal))
}

struct HeldCap {
    normal: Vec3,
    contact: Option<EdgeId>,
}

fn held_at(body: &Brep, run: &Run, v: VertexId) -> Option<Retried<Option<HeldCap>>> {
    let e = run.along(body).ok()?.at_vertex(body, v)?;
    let out = -crate::runout::leaving(body, e, v)?;
    let tol = body.resolution().approx().mm();
    let h = held(body, run, e, v, out, tol);
    Some(h)
}

/// The cap holds this particular tangent edge. Other crossings
/// and crease caps keep their own end tests.
pub(crate) fn chord_contact(body: &Brep, run: &Run, v: VertexId, edge: EdgeId) -> Option<Vec3> {
    if !matches!(run.blend().section(), Section::Chord) || !body.edge(edge)?.ends().contains(&v) {
        return None;
    }
    let h = held_at(body, run, v)?;
    let cap = h.value?;
    (h.retried.is_none() && cap.contact == Some(edge)).then_some(cap.normal)
}

/// A smooth straight boundary beside the section can leave a strip
/// narrower than the part resolves, or a roll onto the next face that
/// short. Only an interior foot holds the cap. A square cut that stays on
/// the face lies beside the boundary: an edge within the boundary's own
/// `reach` (its recorded accuracy) would overlap it. One that crosses the
/// boundary is a crossing whatever accuracy the boundary records, unless the
/// part doesn't resolve it: within the zone, or `short` (the insert's vertex
/// reach). The rails still have to intersect
/// the new plane and land on the spoke at the original tolerance.
fn holds_foot(
    w: Vec3,
    d: Vec3,
    length: f64,
    onto: Vec3,
    res: Resolution,
    reach: f64,
    short: impl FnOnce(f64) -> bool,
) -> bool {
    let lean = d.dot(onto);
    let side = d.cross(onto);
    let sin = side.length();
    let zone = res.zone().mm();
    // Compare the boundary to the square plane at the foot's
    // transverse reach. The original rail station need not itself
    // be on that plane. Its displacement along the run is immaterial.
    let transverse = w.cross(onto);
    let across = transverse.length();
    transverse.dot(side) > zone * side.dot(side)
        && across + zone * sin < length * sin
        && w.dot(side).abs() <= res.approx().mm() * sin
        && if lean > 0. {
            across * lean <= zone * sin || short(length)
        } else {
            -across * lean <= reach * sin
        }
}

#[test]
fn a_rail_station_shift_along_the_run_does_not_move_the_foot() {
    let res = Resolution::default();
    let zone = res.zone().mm();
    let onto = Vec3::X;
    // beside the boundary its recorded reach holds the foot; across it only a rail too short does
    for (lean, reach, short) in [(-0.8, 2., false), (0.8, 1., true)] {
        let d = Vec3::new(lean, 0.6, 0.);
        for shift in [-8., 0., 8.] {
            for (along, inside) in [(-2., false), (0.5, false), (2., true), (9.5, false)] {
                let w = d * (along * zone) + onto * (shift * zone);
                assert_eq!(
                    holds_foot(w, d, 10. * zone, onto, res, reach * zone, |_| short),
                    inside
                );
            }
        }
    }
    // a recorded reach is no reason to hold a foot across the boundary
    let d = Vec3::new(0.8, 0.6, 0.);
    let w = d * (2. * zone);
    assert!(!holds_foot(w, d, 10. * zone, onto, res, 2. * zone, |_| {
        false
    }));
}

/// At a smooth crossing the two rails continue from the same
/// section. On the inside of a bend one rail can be shorter
/// than the advance of the other. If its ends would become the
/// same vertex, hold the cap on the ruling instead. Read the
/// crossing on the rail itself. The rail is short where its end
/// and its middle station are both within the insert's vertex
/// reach of its start. The stations between them aren't read.
fn short_roll(
    run: &Run,
    k: usize,
    at: Point3,
    onto: Vec3,
    (t, rate): (f64, Vec3),
    (d, length): (Vec3, f64),
    res: Resolution,
) -> Option<bool> {
    let tol = res.approx().mm();
    let supports = run.blend().supports();
    let s = supports.get(k)?;
    let rail = |u| s.surface().point(s.rail().point(u));
    let normal = *(onto - d * d.dot(onto)).normalized()?;
    let seam = station_on(rail, (at, normal), t, rate, tol)?;
    let w = rail(seam) - at;
    if !(res.zone().mm() < w.dot(d)
        && w.dot(d) + res.zone().mm() < length
        && w.cross(d).length() <= tol)
    {
        return None;
    }
    // Use only the common floor. A loose bound elsewhere on
    // the run must not suppress a resolvable continuation.
    let reach = crate::insert::vertex_reach(tol, 0.);
    for s in supports {
        let foot = |u| s.surface().point(s.rail().point(u));
        let start = foot(seam);
        if (start - at).dot(onto).abs() > reach {
            continue;
        }
        let Some(end) = station_on(foot, (at, onto), t, rate, tol) else {
            continue;
        };
        if start.distance(foot(end)) <= reach && start.distance(foot(seam.midpoint(end))) <= reach {
            return Some(true);
        }
    }
    Some(false)
}

fn held(
    body: &Brep,
    run: &Run,
    e: EdgeId,
    v: VertexId,
    out: Vec3,
    tol: f64,
) -> Retried<Option<HeldCap>> {
    let mut retried = None;
    let value = (|| {
        let point = body.vertex(v)?.point();
        // where `v` is on the run's own parameter
        let link = run.along(body).ok()?;
        let [start, _] = link.ends(body).ok()?;
        let (spine, [t0, t1]) = link.curve(body).ok()?;
        let t = if start == v { t0 } else { t1 };
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let [s0, s1] = run.blend().supports();
        let feet = [s0, s1].map(|s| s.surface().point(s.rail().point(t)));
        // the round's radius at the vertex, and the angle past which a face's end is a crease;
        // the pin's tangency where the section has none
        let crease_sin = match run
            .blend()
            .station_from(t, [s0.rail().point(t), s1.rail().point(t)])
        {
            Ok(st) if st.radius() > 0.0 => fmath::sin((tol / st.radius()).min(FRAC_PI_2)),
            _ => PIN_TANGENCY_SIN,
        };
        let cos = (1.0 - PIN_TANGENCY_SIN * PIN_TANGENCY_SIN).sqrt();
        let onto = -out;
        let mut held: Vec<Vec3> = Vec::new();
        let mut tangent_side = None;
        let mut contacts = Vec::new();
        for (k, &face) in run.faces().iter().enumerate() {
            // the rail's distance from the edge at the vertex
            let reach = (*feet.get(k)? - point).length();
            for x in body.vertex(v)?.edges() {
                if x.id() == e || !x.fins().any(|f| f.face == face) {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = x.shape() else {
                    continue;
                };
                let at = if x.start().id() == v {
                    interval.min()
                } else {
                    interval.max()
                };
                let read = match crate::chain::read(body, x.id(), at, budget, stop) {
                    Ok(r) => r,
                    // Retry, declared (RD19, PF1205): a face whose foot is refused is read as no
                    // crease, as the pin's `is_crease_at` reads a failed callee as `FALSE`
                    // (`or_false`); the cap is handed up owing [`Owed::PinRetry`]
                    Err(TraceError::NoFoot { .. }) => {
                        retried = Some(Owed::PinRetry);
                        continue;
                    }
                    // an edge of no two faces, or no curve, has no crease to read (decided by
                    // its topology); the budget is unlimited and the stop never set
                    Err(_) => continue,
                };
                let [n0, n1] = read.n;
                let crease = n0.cross(n1).length() > crease_sin * n0.length() * n1.length();
                if !crease {
                    if matches!(run.blend().section(), Section::Chord)
                        && matches!(curve, Curve::Line(_))
                        && let Some(d) = crate::runout::leaving(body, x.id(), v)
                        && d.dot(onto).abs() < cos
                        && holds_foot(
                            *feet.get(k)? - point,
                            d,
                            x.start().point().distance(x.end().point()),
                            onto,
                            body.resolution(),
                            scx_brep::need::reach(x.accuracy(), body.resolution()),
                            |length| {
                                let side = if start == v {
                                    Approach::Above
                                } else {
                                    Approach::Below
                                };
                                short_roll(
                                    run,
                                    k,
                                    point,
                                    onto,
                                    (t, spine.jet::<1>(t, side).d[0]),
                                    (d, length),
                                    body.resolution(),
                                )
                                .unwrap_or(false)
                            },
                        )
                        && matches!(
                            crate::chain::decide_sides(body, x.id(), &read, 1.),
                            Err(TraceError::Smooth { .. })
                        )
                    {
                        contacts.push((x.id(), d));
                    }
                    continue;
                }
                let Some(d) = crate::runout::leaving(body, x.id(), v) else {
                    continue;
                };
                let lean = d.dot(onto);
                // tangent to the edge's line: the edge the round runs on into, or a face's end
                // closing to a cusp, which no rail reaches
                if lean.abs() >= cos {
                    continue;
                }
                // the square plane's trace stays on the face, or the plane holding the end meets
                // it at the rail's distance within the tolerance of the square one
                let side = (1.0 - lean * lean).sqrt();
                if lean <= 0.0 || reach * lean <= tol * side {
                    continue;
                }
                // where the rail meets the face's end: the end at the rail's distance from the edge
                let near = point + d * (reach / side);
                let met = met_on_end(curve, interval, near)?;
                let dir = (met - point).normalized().map_or(d, |u| *u);
                if !held.iter().any(|h| h.cross(dir).length() <= 1e-12) {
                    // A chord of a conic cuts across the side before the
                    // foot. If it points back into the round, that plane
                    // cannot close the end. A plane through the tangent
                    // holds the conic on one side instead. Require room
                    // for a distinct spoke and keep two-sided caps fixed.
                    if held.is_empty()
                        && matches!(curve, Curve::Circle(_) | Curve::Ellipse(_))
                        && matches!(run.blend().section(), Section::Circle)
                        && matches!(run.blend().size(), scx_surface::blend::Size::Constant(_))
                        && matches!(body.face(face)?.surface(), Surface::Cylinder(_))
                        && let Some(chord) = (out - dir * out.dot(dir)).normalized()
                        && d.dot(*chord) < -LEAN
                        && let Some(n) = (out - d * out.dot(d)).normalized()
                        && (met - point).dot(*n) > body.resolution().zone().mm()
                    {
                        tangent_side = Some(d);
                    }
                    held.push(dir);
                }
            }
        }
        // A crease fixes the plane first. A lone tangent contact
        // holds it only when there is no such crease.
        let contact = match (held.as_slice(), contacts.as_slice()) {
            ([], [(edge, d)]) => {
                held.push(*d);
                Some(*edge)
            }
            _ => None,
        };
        let tangent = out;
        let through = match held.as_slice() {
            [] => return None,
            [d] => {
                let d = tangent_side.unwrap_or(*d);
                tangent - d * tangent.dot(d)
            }
            [d0, d1, ..] => {
                let both = d0.cross(*d1);
                if both.length() <= 1e-12 {
                    tangent - *d0 * tangent.dot(*d0)
                } else {
                    both
                }
            }
        };
        let n = *through.normalized()?;
        Some(HeldCap {
            normal: if n.dot(out) < 0.0 { -n } else { n },
            contact,
        })
    })();
    Retried { value, retried }
}

/// Where a rail meets a face's end `curve` over `interval`, from `near`, the point at the
/// rail's distance along the end's line out of the vertex: the end's own nearest point to
/// `near`, as the pin's `edge_closest_point` minimises over the edge's interval, so a point
/// past the end's far vertex meets it there, not on its curve run on (row `PF1507`). `None`
/// where the inversion is refused.
fn met_on_end(curve: &Curve, interval: &Extent1d, near: Point3) -> Option<Point3> {
    let inv = curve.invert(near, Some(interval)).ok()?;
    Some(curve.foot_within(interval, near, inv).point)
}

/// The spine parameter where `rail` crosses the plane through `at` with normal `m`, from the
/// vertex's `t0`, the spine straight and run at `d` ([`straight_rate`]): the parameter moved by the point's distance
/// from the plane along the spine until it comes no nearer (one move for a rail parallel to
/// the spine). `None` where it does not come within `tol` of the plane.
pub(crate) fn station_on(
    rail: impl Fn(f64) -> Point3,
    (at, m): (Point3, Vec3),
    t0: f64,
    d: Vec3,
    tol: f64,
) -> Option<f64> {
    let rate = d.dot(m);
    let off = |t: f64| (rail(t) - at).dot(m);
    let (mut t, mut left) = (t0, off(t0));
    for _ in 0..STATION_STEPS {
        let next = t - left / rate;
        let now = off(next);
        if !(now.abs() < left.abs()) {
            break;
        }
        (t, left) = (next, now);
    }
    (left.abs() <= tol).then_some(t)
}

/// How far a straight edge runs per unit of its parameter: a line's direction, or the chord
/// of a NURBS curve proved within `tol` of a line ([`crate::flat::line_of`]) over the length
/// of its interval. `None` for any other curve.
pub(crate) fn straight_rate(curve: &Curve, interval: Extent1d, tol: f64) -> Option<Vec3> {
    if let Curve::Line(l) = curve {
        return Some(l.direction());
    }
    crate::flat::line_of(curve, interval, tol)?;
    let chord = curve.point(interval.max()) - curve.point(interval.min());
    Some(chord * (1.0 / interval.length()))
}

/// The most work [`curved_in_plane`] may take to find the foot on the next edge.
const IN_PLANE_WORK: u64 = 100_000;

/// Whether a curved next edge `nc` (over `ni`, at the vertex at `nt`) that leaves the vertex
/// along the cap's plane through `point` square to `m` lies in that plane up to the rail's
/// foot, so that the spoke on its face is a piece of it (the pin's `side_edge_in_cap`, the
/// cap edge `SM_FE_ON_EDGE`): `Some(true)` where the edge runs on past the foot
/// ([`SpokeKind::Split`]), `Some(false)` where the foot is its far end ([`SpokeKind::Whole`]),
/// `None` where the edge misses the foot or is not proved in the plane between
/// ([`proved_in_plane`]).
fn curved_in_plane(
    nc: &Curve,
    ni: Extent1d,
    nt: f64,
    foot: Point3,
    point: Point3,
    m: Vec3,
    tol: f64,
) -> Option<bool> {
    let tf = foot_on_next(nc, ni, foot, tol)?;
    let over = Extent1d::new(nt.min(tf), nt.max(tf))?;
    if !proved_in_plane(nc, over, point, m, tol) {
        return None;
    }
    let far = if (nt - ni.min()).abs() < (nt - ni.max()).abs() {
        ni.max()
    } else {
        ni.min()
    };
    let room = (nc.point(far) - foot).length();
    Some(room > tol)
}

/// The parameter of the point `foot` on the curved next edge `nc` (over `ni`); `None` where the
/// edge misses it by more than `tol`.
pub(crate) fn foot_on_next(nc: &Curve, ni: Extent1d, foot: Point3, tol: f64) -> Option<f64> {
    let (mut budget, stop) = (Budget::new(IN_PLANE_WORK), Stop::new());
    let i = nc.invert_within(foot, Some(&ni), &mut budget, &stop).ok()?;
    // the foot on the edge itself: one past its end (or a turn round) is the nearer end's
    // (row `PF1492`), so an edge that stops short of the foot misses it
    let f = nc.foot_within(&ni, foot, i);
    (f.distance <= tol).then_some(f.at)
}

/// Whether every point of `curve` over `over` is proved within `tol` of the plane through
/// `point` square to `m`. A line by its two ends (the distance is affine along it); a circle
/// or ellipse in a frame of normal `n` by its centre's distance plus its larger semi-axis
/// times `|n x m|`, which bounds how far any point of it leans off the plane past the
/// centre; a NURBS curve with positive weights by its control points over `over`
/// ([`scx_nurbs::NurbsCurve::trimmed`]), whose convex hull holds that piece. Any other kind
/// proves nothing.
fn proved_in_plane(curve: &Curve, over: Extent1d, point: Point3, m: Vec3, tol: f64) -> bool {
    let len = m.length();
    if !(len > 0.0 && len.is_finite()) {
        return false;
    }
    let m = m / len;
    let off = |p: Point3| (p - point).dot(m).abs();
    let conic = |frame: &Frame, semi: f64| {
        let n = Vec3::from(frame.z());
        off(frame.origin()) + semi * n.cross(m).length() <= tol
    };
    match curve {
        Curve::Line(_) => {
            off(curve.point(over.min())) <= tol && off(curve.point(over.max())) <= tol
        }
        Curve::Circle(c) => conic(c.frame(), c.radius().mm()),
        Curve::Ellipse(e) => conic(e.frame(), e.semi_x().mm().max(e.semi_y().mm())),
        Curve::Nurbs(n) => {
            if n.weights()
                .is_some_and(|w| w.iter().any(|w| w.is_nan() || *w <= 0.0))
            {
                return false;
            }
            n.trimmed(over).is_ok_and(|piece| {
                piece
                    .points()
                    .iter()
                    .all(|p| off(Point3::new(p[0], p[1], p[2])) <= tol)
            })
        }
        _ => false,
    }
}

/// Where [`station_on`]'s moves do not settle (row `PF1087`: on a centre-curve spine the rail
/// on a convex round crosses the End's plane well back along the run's extension, some 60
/// degrees round the round from the vertex, and the plane's distance is not monotone on the
/// way): the crossing of the plane through `at` with normal `m` in the run's spans (`spans`, their spine
/// parameters) nearest
/// the vertex's `t0`, bracketed by a span whose ends lie on either side and refined in it by
/// regula falsi (Illinois) until the bracket no longer shrinks: the crossing to rounding,
/// where the rail's end at it must lie on the plane as a face's vertex does (row SD8: the cone
/// wall's caps on the end faces' planes, whose sections run to the rails' ends; row `PF7374`: a
/// cap's spoke, held to `tol` of the foot). The spans are the march's own certified steps, so
/// a crossing shows as a change of side between two span ends. `None` where no span brackets
/// one or the settled end is not within `tol`.
pub(crate) fn crossing_in_spans(
    rail: impl Fn(f64) -> Point3,
    (at, m): (Point3, Vec3),
    t0: f64,
    spans: impl IntoIterator<Item = [f64; 2]>,
    tol: f64,
) -> Option<f64> {
    let off = |t: f64| (rail(t) - at).dot(m);
    let gap = |[a, b]: [f64; 2]| {
        if t0 < a {
            a - t0
        } else if t0 > b {
            t0 - b
        } else {
            0.0
        }
    };
    let [mut a, mut b] = spans
        .into_iter()
        .filter(|&[a, b]| off(a) * off(b) <= 0.0)
        .min_by(|x, y| gap(*x).total_cmp(&gap(*y)))?;
    let (mut fa, mut fb) = (off(a), off(b));
    // a bisection halves the bracket each move: a double's 52 bits and more settle it
    for _ in 0..2 * STATION_STEPS {
        if fb == 0.0 {
            return Some(b);
        }
        let c = if fb == fa {
            0.5 * (a + b)
        } else {
            b - fb * (b - a) / (fb - fa)
        };
        let c = if c > a.min(b) && c < a.max(b) {
            c
        } else {
            0.5 * (a + b)
        };
        // the bracket is two neighbouring doubles: settled
        if c == a || c == b {
            break;
        }
        let fc = off(c);
        if fc * fb < 0.0 {
            (a, fa) = (b, fb);
        } else {
            fa *= 0.5;
        }
        (b, fb) = (c, fc);
    }
    // the Illinois step halves `fa`: the ends' own distances decide
    let (da, db) = (off(a).abs(), off(b).abs());
    let near = if da < db { (a, da) } else { (b, db) };
    (near.1 <= tol).then_some(near.0)
}

/// How an open end whose free edges leave the vertex's section is ended ([`open_end`]).
#[derive(Clone, Copy, Debug)]
pub(crate) enum OpenEnd {
    /// Both free edges on one plane (row `BCE3-1`): the round cut by that plane, and each
    /// rail's spine parameter where it crosses it.
    Cut(Frame, [f64; 2]),
    /// On no one plane (row `BCE5-1`, the pin's `calc_fillet_end_with_lookup`): the pin's uv
    /// conic or Hermite between the rails' crossings of their free edges. Each rail's spine
    /// parameter there, and its free edge's unit tangent there, pointing along the edge
    /// toward the vertex.
    Hermite([f64; 2], [Vec3; 2]),
}

impl OpenEnd {
    /// Each rail's spine parameter where it ends.
    pub(crate) const fn ts(&self) -> [f64; 2] {
        match self {
            Self::Cut(_, ts) | Self::Hermite(ts, _) => *ts,
        }
    }
}

/// The end of an open end whose free edges leave the vertex's section: at the open vertex
/// `v` of `run`'s edge `e` ([`crate::EndKind::Open`]), each support's one free edge there (an
/// edge of one fin, on that support). The route is decided once, from the edges:
///
/// - both edges proved within `tol` of one plane ([`scx_curve::plane_of`]), as the edges a
///   planar cap left when it was taken off (row `BCE3-1`, the pin's `calc_fillet_end` where
///   its end curve is planar): the round cut by that plane is the end. Its ends are the
///   rails' crossings of the plane, which lie on the free edges, and it leaves each there
///   along its free edge, since the round is tangent to its support along the rail
///   ([`OpenEnd::Cut`]). The pin's own end there is its uv curve, off the plane
///   (`docs/12-solidcore-bugs.md`, `open-end-off-its-cap-plane`).
/// - on no one plane (row `BCE5-1`): the pin's end, its uv conic or Hermite between the
///   rails' crossings of their free edges ([`OpenEnd::Hermite`]). Each rail's crossing is the
///   root of its side of the free edge ([`crate::runout::across`]), the pin's fillet vertex
///   on its side edge: sought past the vertex's section out to where the trace stopped,
///   then back toward the spine's middle.
///
/// `None` where a support has no one free edge at `v`, the plane test is not decided, a rail
/// does not cross the plane, or a rail's crossing of its free edge is not found there.
///
/// # Errors
///
/// [`GeomError::Exhausted`](crate::GeomError::Exhausted) and
/// [`GeomError::Stopped`](crate::GeomError::Stopped).
pub(crate) fn open_end(
    body: &Brep,
    run: &Run,
    (e, v, end): (EdgeId, VertexId, usize),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OpenEnd>, crate::GeomError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let (t, side) = if edge.start().id() == v {
        (interval.min(), Approach::Above)
    } else {
        (interval.max(), Approach::Below)
    };
    let mut pieces = Vec::with_capacity(2);
    let mut toward = Vec::with_capacity(2);
    for face in run.faces() {
        let mut free = vertex.edges().filter(|x| {
            x.id() != e && x.fins().nth(1).is_none() && x.fins().any(|f| f.face == face)
        });
        let (Some(x), None) = (free.next(), free.next()) else {
            return Ok(None);
        };
        let Ok((c, [a, b])) = crate::chain::curve_of(body, x.id()) else {
            return Ok(None);
        };
        let Some(over) = Extent1d::new(a, b) else {
            return Ok(None);
        };
        pieces.push((c, over));
        // the edge's parameter runs toward `v` where `v` is its end
        toward.push(if x.end().id() == v { 1.0 } else { -1.0 });
    }
    let Ok(plane) = scx_curve::plane_of::plane_of(&pieces, tol) else {
        return Ok(None);
    };
    let Some(plane) = plane else {
        let mid = 0.5 * (interval.min() + interval.max());
        return hermite_ends(run, (end, t, mid), &pieces, &toward, budget, stop);
    };
    let n = Vec3::from(plane.normal);
    let point = vertex.point();
    let rate = curve.jet::<1>(t, side).d[0];
    let mut ts = [t; 2];
    for (slot, s) in ts.iter_mut().zip(run.blend().supports()) {
        let rail = |t: f64| s.surface().point(s.rail().point(t));
        let Some(at) = station_on(rail, (point, n), t, rate, tol) else {
            return Ok(None);
        };
        *slot = at;
    }
    let hint = if n.cross(Vec3::X).length() > 0.5 {
        Vec3::X
    } else {
        Vec3::Y
    };
    Ok(Frame::new(point, n, hint).map(|f| OpenEnd::Cut(f, ts)))
}

/// [`OpenEnd::Hermite`] at `run`'s end `end`: each rail's crossing of its free edge
/// (`pieces`, in support order, `toward` the sign that turns each edge's own direction toward
/// the vertex) inside the bracket where its trace left its face, and the edge's tangent there.
fn hermite_ends(
    run: &Run,
    (end, tv, mid): (usize, f64, f64),
    pieces: &[(&Curve, Extent1d)],
    toward: &[f64],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OpenEnd>, crate::GeomError> {
    let mut ts = [0.0; 2];
    let mut dirs = [Vec3::ZERO; 2];
    let rails = run
        .blend()
        .supports()
        .iter()
        .zip(run.ends().into_iter().zip(run.rails()))
        .zip(pieces)
        .zip(toward);
    for ((((s, (traced, traced_to)), (c, _)), sign), (t, dir)) in
        rails.zip(ts.iter_mut().zip(&mut dirs))
    {
        // a stated search, not a retry: past the vertex first, out to where the trace
        // stopped; then back toward the spine's middle, for a rail that leaves its face short
        // of the vertex's section. Only `NoCrossing` (the side read with one sign at both
        // ends of a bracket, decided) moves on to the next bracket; `Unread` (undecided) and
        // the variants `across` never gives refuse the end. No pin twin: the pin reads the
        // fillet edge's end vertex its trim already made.
        let reached = match traced.get(end) {
            // no farther than the rail's own curve (row PF9858)
            Some(TraceEnd::Boundary { bracket: [_, out] }) => {
                traced_to.get(end).copied().unwrap_or(*out)
            }
            Some(TraceEnd::RunsOut { t }) => *t,
            _ => return Ok(None),
        };
        let mut found = None;
        for bracket in [[tv, reached], [mid, tv]] {
            match crate::runout::across(s, c, bracket, budget, stop) {
                Ok(t) => {
                    found = Some(t);
                    break;
                }
                // (one rail's crossing is never a second)
                Err(crate::runout::Missed::NoCrossing | crate::runout::Missed::SecondFar) => {}
                Err(crate::runout::Missed::Exhausted(x)) => {
                    return Err(crate::GeomError::Exhausted(x));
                }
                Err(crate::runout::Missed::Stopped) => return Err(crate::GeomError::Stopped),
                Err(
                    crate::runout::Missed::Unread
                    | crate::runout::Missed::PastFar(_)
                    | crate::runout::Missed::Crest(_),
                ) => return Ok(None),
            }
        }
        let Some(found) = found else {
            return Ok(None);
        };
        *t = found;
        let p = s.surface().point(s.rail().point(*t));
        // a failed inversion is the step's refusal, not no foot (row `PF1555`)
        let i = crate::foot::on_curve(c.invert_within(p, None, budget, stop))?;
        let foot = i.foot().at;
        let Some(tau) = c.tangent_dir(foot, Approach::Above) else {
            return Ok(None);
        };
        *dir = Vec3::from(tau) * *sign;
    }
    Ok(Some(OpenEnd::Hermite(ts, dirs)))
}

/// Whether the curve `nc`, leaving its vertex at `nt` (from `side`) along a plane square to
/// unit `m`, bends off it to `m`'s side: its second derivative there leans along `m` by more
/// than [`LEAN`] of its length, the second order of the first-order test `lean > LEAN` on its
/// tangent. Either end's parameter direction gives the same second derivative.
fn bends_off(nc: &Curve, nt: f64, side: Approach, m: Vec3) -> bool {
    let d2 = nc.jet::<2>(nt, side).d[1];
    let len = d2.length();
    len.is_finite() && d2.dot(m) > LEAN * len
}

/// The most moves [`station_on`] makes.
const STATION_STEPS: usize = 32;

/// [`cap`], the spokes' next edges found as `next` says, on the plane square to the edge, or
/// on the plane of the end face `on`: each foot is then where its rail crosses that plane,
/// and a spoke leans away by the plane's normal. On the square plane a foot the plane holds
/// at the vertex's parameter stays there; one off it (row `PF973`) is the crossing too.
pub(crate) fn cap_by(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    e: EdgeId,
    next: Next,
    on: CapOn,
) -> Option<Cap> {
    let tol = body.resolution().approx().mm();
    let next_rule = next;
    let cap_on = on;
    // a piece rolled on over a seam to this end (row PF1002) is capped, not the run, and the
    // seam it crossed bounds the round, not the cap
    let (run, seam) = planned_of(plan, e).and_then(|p| p.run_ending(e, v))?;
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let at_start = edge.start().id() == v;
    let (t, side, sign) = if at_start {
        (interval.min(), Approach::Above, -1.0)
    } else {
        (interval.max(), Approach::Below, 1.0)
    };
    // the edge's direction out through the vertex
    let out = Vec3::from(curve.tangent_dir(t, side)?) * sign;
    let point = body.vertex(v)?.point();
    let rate = curve.jet::<1>(t, side).d[0];
    // the proofs owed for the retries taken on the way (the field's docs)
    let mut retried = Vec::new();
    let along = match &on {
        CapOn::Square | CapOn::Gap => None,
        // a crease of a support at the vertex that leans over the round is held by the cap
        // (the pin's `end_cap`), the rails crossing that plane as on a slanted one (PF973)
        CapOn::Held => {
            let h = held(body, run, e, v, out, tol);
            retried.extend(h.retried);
            h.value.map(|p| (p.normal, rate))
        }
        // (a curved edge's own rate at the vertex: the rails are run to the plane from there)
        CapOn::End(p) => Some((p.out, straight_rate(curve, *interval, tol).unwrap_or(rate))),
        CapOn::Tangent(m) => Some((*m, straight_rate(curve, *interval, tol).unwrap_or(rate))),
    };
    // a collapsed edge at the vertex (a sphere's pole, row PF974) has no direction the cap
    // could cut: no spoke runs along it, and it is passed over as the pin's cap edges, the
    // side faces cut by the cap's plane (`calc_end_cap_edges`), pass over every edge there
    let others: Vec<EdgeId> = body
        .vertex(v)?
        .edges()
        .filter(|x| !matches!(x.shape(), EdgeShape::Collapsed))
        .map(scx_brep::Edge::id)
        .filter(|&x| x != e && Some(x) != seam)
        .collect();
    // a run on a centre spine (rows `PF1087`, `PF1144`): its station at the vertex's parameter
    // is the centre curve's normal plane there, not the plane square to the edge, so a rail
    // ends where it crosses that plane, found even where its foot at the vertex's parameter
    // lies within the tolerance of it, as the pin finds an End's rail ends on its plane once
    // the round is made (`c2_trace_to_edge_ends`, row `PF1568`)
    // (a centre spine whose plane there is the edge's, a roll-on piece's to the End, holds
    // its feet as the edge's own does)
    let spine = run.blend().spine();
    let centre = spine.single() != Some(curve)
        && spine
            .tangent_dir(t, side)
            .is_none_or(|d| Vec3::from(d).cross(out).length() > FLUSH);
    let mut spokes = Vec::with_capacity(2);
    for (k, (s, face)) in run.blend().supports().iter().zip(run.faces()).enumerate() {
        let rail = |t: f64| s.surface().point(s.rail().point(t));
        let spans = || run.spans().iter().map(scx_surface::blend::RailSpan::t);
        // row PF4311: a rail whose trace runs out (a limit point of the sections past the
        // edge's end, [`TraceEnd::RunsOut`]) with its end on the cap's plane ends there: the
        // plane holds the rail's last point, where the rail reaches its face's corner (F21's
        // round of 132 at V88, its rail on F54 at F54's corner with the next chamfer), as the
        // pin's End finds its rail ends on its plane (`create_end_cap_patch`)
        let plane_n = along.map_or(out, |(m, _)| m);
        // the trace's end at this vertex alone: the plane through an arc's end holds its axis, and
        // meets a rail about it again half a turn on, where the other end's trace may stop (row
        // PF4311)
        let traced = *run.ends().get(k)?.get(usize::from(!at_start))?;
        let ran_out = match traced {
            TraceEnd::RunsOut { t: te } => Some(te),
            _ => None,
        }
        .filter(|&te| (rail(te) - point).dot(plane_n).abs() <= tol);
        let t = match along {
            _ if let Some(te) = ran_out => te,
            // on the plane square to the edge, where the round's section at the vertex leans
            // off it (a cylinder that runs on at a slant, row PF973), the rail's crossing of
            // it, the spine run at its rate there; a foot the plane holds stays at the vertex
            None if !centre && (rail(t) - point).dot(out).abs() <= tol => t,
            None => station_on(rail, (point, out), t, rate, tol).or_else(|| {
                // Retry, declared (RD50, PF1205; scx's own, [`Owed::ScxRetry`]): where the
                // moves do not settle, the crossing in the run's spans (row PF1087)
                retried.push(Owed::ScxRetry);
                crossing_in_spans(rail, (point, out), t, spans(), tol)
            })?,
            Some((m, d)) => station_on(rail, (point, m), t, d, tol).or_else(|| {
                // Retry, declared (RD50, PF1205; scx's own, [`Owed::ScxRetry`]), as above
                retried.push(Owed::ScxRetry);
                crossing_in_spans(rail, (point, m), t, spans(), tol)
            })?,
        };
        let foot = rail(t);
        let w = foot - point;
        let d = w.length();
        let on: Vec<EdgeId> = match next {
            Next::One | Next::Chained | Next::Landing => {
                let mut on: Vec<EdgeId> = others
                    .iter()
                    .copied()
                    .filter(|&x| {
                        body.edge(x)
                            .is_some_and(|g| g.fins().any(|f| f.face == face))
                    })
                    .collect();
                // a smooth End's support passing through the vertex more than once: the pin
                // cuts it by the cap's plane whatever its edges (`make_end_at_smooth_vertex`,
                // `calc_end_cap_edges`), so the spoke lies in the sector the rail is on, the one
                // the round's edge bounds, whose other edge is the one beside it in the loop.
                // Not where the edge runs on across a seam's vertex (a support's own seam is
                // its second pass there): the pin builds no cap there (`calc_end_edge_geom`'s
                // `runs_on_across_seam`, #2864), and neither is one built here
                if on.len() > 1
                    && matches!(cap_on, CapOn::Held)
                    // (an edge missing from the body gives no cap, as main's `None`: not a
                    // fallback, the same answer either way)
                    && crate::chain::across_seam_vertex(body, e, v).ok()?.is_none()
                {
                    on.retain(|&x| in_loop(body, face, v, e) == Some(x));
                }
                on
            }
            Next::InLoop => in_loop(body, face, v, e).into_iter().collect(),
        };
        let [next] = on.as_slice() else {
            return None;
        };
        let g = body.edge(*next)?;
        let EdgeShape::Curve {
            curve: nc,
            interval: ni,
        } = g.shape()
        else {
            return None;
        };
        let (nt, nside, nsign) = if g.start().id() == v {
            (ni.min(), Approach::Above, 1.0)
        } else {
            (ni.max(), Approach::Below, -1.0)
        };
        let tau = Vec3::from(nc.tangent_dir(nt, nside)?) * nsign;
        let lean = tau.dot(along.map_or(out, |(m, _)| m));
        // along the spoke: the edge's line holds the foot, and reaches past it (split), ends
        // on it (whole) or short of it (row BL38c: short beside a loop's neighbour only, so
        // BL10's and BL14i's caps keep their rule)
        let line = matches!(nc, Curve::Line(_))
            || (along.is_some() && crate::flat::line_of(nc, *ni, tol).is_some());
        let on_line = line && tau.dot(w) > 0.0 && (tau.cross(w)).length() <= tol;
        let len = (g.start().point() - g.end().point()).length();
        let m = along.map_or(out, |(m, _)| m);
        let kind = if on_line && len > d + tol {
            SpokeKind::Split
        } else if on_line && len >= d - tol {
            // the foot is the edge's far vertex: under either rule, the whole edge (a smooth
            // End's support as high as the round, row `PF1855`, #10843: a plate's corner arc
            // rounded at its thickness, its wall rail on the wall's bottom edge)
            SpokeKind::Whole
        } else if on_line && next_rule == Next::InLoop {
            SpokeKind::Short { room: len }
        } else if on_line && next_rule == Next::Chained {
            chain_on(g, v, tau, foot, tol)?
        } else if !line && lean.abs() <= LEAN {
            // a curved next edge along the cap's plane at the vertex (a round's tangent edge
            // across the End): the spoke is its piece where it lies in the plane up to the foot
            match curved_in_plane(nc, *ni, nt, foot, point, m, tol) {
                Some(true) => SpokeKind::Split,
                Some(false) => SpokeKind::Whole,
                // not in the plane: it bends off it, to the side a leaning edge leaves to
                // ([`bends_off`]), and the spoke is the plane's section as for a lean
                None if bends_off(nc, nt, nside, m) => SpokeKind::Lean,
                // on a ledge's plane, a support that runs on past the vertex, its edge there level
                // with the plane but away from the round (a wall over a hollow floor, row PF9720):
                // whichever way that edge bends, the plane cuts the support in a new line on the
                // round's side. This is the edge's direction at the vertex alone: whether it comes
                // back over the line farther on is for the caller's proof of the cap
                None if matches!(cap_on, CapOn::Tangent(_)) && tau.dot(w) < -LEAN * d => {
                    SpokeKind::Lean
                }
                None => return None,
            }
        // At a step the end wall may run straight away from the foot.
        // Its continuation to the foot is a new spoke, like a lean.
        // On an end face's plane, a support that runs on past the vertex, its edge there away
        // from the round: the plane cuts it in a new line on the round's side (row PF6777).
        // At a gap's tip the edge runs back along the round's own: the plane cuts the support in a
        // new line on the round's side too (scx issue 2833).
        } else if lean > LEAN
            || (matches!(cap_on, CapOn::Gap)
                && lean < 0.0
                && tau.cross(out).length() <= crate::free_cap::TOUCH)
            || (matches!(cap_on, CapOn::End(_))
                && crate::free_cap::into_support(body, face, e, v)
                    .is_some_and(|into| tau.dot(into) < -LEAN))
            || (next_rule == Next::Landing
                && line
                && tau.dot(w) < 0.0
                && tau.cross(w).length() <= tol)
        {
            SpokeKind::Lean
        } else {
            return None;
        };
        spokes.push(Spoke {
            face,
            foot,
            t,
            next: *next,
            kind,
        });
    }
    let spokes: [Spoke; 2] = spokes.try_into().ok()?;
    // the solid lies beyond the cap where the round cuts material away (convex), before it
    // where the round fills (concave)
    let out = along.map_or(out, |(m, _)| m);
    let normal = match bend_of(plan, e) {
        Some(Bend::Concave) => out,
        _ => -out,
    };
    let frame = Frame::new(point, normal, spokes[0].foot - point)?;
    let f0 = body.face(spokes[0].face)?;
    let [front, back] = f0.record().sides;
    let sides = if f0.shell(FaceSide::Front).region().is_solid() {
        [back, front]
    } else {
        [front, back]
    };
    Some(Cap {
        vertex: v,
        edge: e,
        point,
        spokes,
        plane: Surface::Plane(Plane::new(frame)),
        on: match on {
            CapOn::End(p) => Some(p.face),
            CapOn::Square | CapOn::Gap | CapOn::Held | CapOn::Tangent(_) => None,
        },
        tilted: matches!(on, CapOn::Tangent(_)),
        beside: None,
        wall: None,
        sides,
        retried: {
            retried.sort();
            retried.dedup();
            retried
        },
    })
}

/// The curve of a cap's spoke from its rail's end `at` to the vertex `point`, and its
/// interval: a line, or on a cylinder that the cap's `plane` cuts, the arc it cuts square to
/// the axis, the ellipse it cuts at a slant (row `PF973`), and a line along a ruling where it
/// holds the axis's direction; on a sphere, the arc of the circle it cuts (row `PF974`); on
/// any other curved `support` (a cone, a torus), the piece of the plane's section of it
/// ([`section_spoke`]). Where that has no piece through both ends the line is off the
/// support, which [`spokes_hold`] refuses.
pub(crate) fn spoke_curve(
    plane: &Surface,
    point: Point3,
    kind: SpokeKind,
    support: &Surface,
    at: Point3,
    res: Resolution,
) -> Option<SpokePiece> {
    // a round's face is read on its exact net, whose points are its own at the same `uv`
    // (row `PF1250`), so a spoke traced on the net has its pcurve on the round
    let net = crate::geom::exact_net(support).map(|(n, _)| n);
    let support = net.as_ref().unwrap_or(support);
    let closed = |(curve, over): (Curve, Extent1d)| SpokePiece {
        curve,
        over,
        traced: None,
        owed: Vec::new(),
    };
    if let (SpokeKind::Lean, Surface::Cylinder(c), Surface::Plane(p)) = (kind, support, plane) {
        let axis = Vec3::from(c.frame().z());
        let n = Vec3::from(p.frame().z());
        let o = c.frame().origin();
        if axis.cross(n).length() <= FLUSH {
            let centre = o + axis * (point - o).dot(axis);
            return arc(centre, axis, c.radius().mm(), at, point)
                .ok()
                .map(closed);
        }
        // a plane across the axis at a slant cuts the cylinder in an ellipse (row PF973),
        // centred where the plane meets the axis
        let across = axis.dot(n);
        if across.abs() > FLUSH {
            let centre = o + axis * ((point - o).dot(n) / across);
            // the ellipse turned so that its short arc runs from the rail's end to the vertex
            for n in [n, -n] {
                let cut =
                    plane_cut(centre, n, axis, c.radius().mm(), c.frame().x().as_vec()).ok()?;
                let over = cut.arc(at, point).ok()?;
                let start = cut.curve.point(over.min());
                if start.distance(at) < start.distance(point) {
                    return Some(closed((cut.curve, over)));
                }
            }
            return None;
        }
    }
    // a plane cuts a sphere in a circle about the plane's normal, centred at the sphere's
    // centre's foot on the plane (row PF974; the pin's `calc_end_cap_edges` cuts every side
    // face by the cap's plane, here in closed form): the short arc from the rail's end
    if let (SpokeKind::Lean, Surface::Sphere(s), Surface::Plane(p)) = (kind, support, plane) {
        let n = Vec3::from(p.frame().z());
        let o = s.frame().origin();
        let d = (point - o).dot(n);
        let r = s.radius().mm();
        let rho = (r * r - d * d).max(0.0).sqrt();
        return arc(o + n * d, n, rho, at, point).ok().map(closed);
    }
    // another curved support (a cone, a torus): the plane's section of it
    if let (SpokeKind::Lean, Surface::Plane(p)) = (kind, plane)
        && !matches!(
            support,
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_)
        )
        && let Some(found) = section_spoke(p, plane, point, support, at, res)
    {
        return Some(found);
    }
    let line = Line::through(at, point).ok()?;
    Some(closed((Curve::Line(line), Extent1d::new(0.0, 1.0)?)))
}

/// A cap's spoke ([`spoke_curve`]): its curve over `over`, run from the rail's end to the
/// vertex, and, where it is the general intersector's branch ([`section_spoke`]), that
/// branch's pcurve on the support over the same parameter, certified with it to the
/// approximation tolerance on both surfaces (as the rib's cut keeps its own, `geom`'s
/// `cut_pieces`). `traced` is `None` for a closed form, whose pcurves are [`pcurve_of`]'s;
/// the pcurve on the cap's plane is always the plane's closed form.
#[derive(Debug, Clone)]
pub(crate) struct SpokePiece {
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
    /// The traced pcurve on the support (its exact net for a round, the same `uv`).
    pub(crate) traced: Option<Curve2>,
    /// What the edge made from the spoke owes for its tracing, empty where that owes nothing
    /// ([`scx_ssi::general::Traced::debts`]: [`Owed::ScxRetry`] where the branch was written by
    /// the dense cubic after the march's proof of it refused, row PF1216). The caller holding
    /// the operation's `cx` notes each there.
    pub(crate) owed: Vec<Owed>,
}

/// `e` met with `domain`'s bounded directions (a periodic or open one is left as it is);
/// `None` where nothing is left.
fn within_domain(
    e: scx_num::extent2d::Extent2d,
    domain: &scx_num::domain::UvDomain,
) -> Option<scx_num::extent2d::Extent2d> {
    let meet = |lo: f64, hi: f64, d: &scx_num::domain::ParamDomain| match d {
        scx_num::domain::ParamDomain::Bounded(b) => (lo.max(b.min()), hi.min(b.max())),
        _ => (lo, hi),
    };
    let (u0, u1) = meet(e.x_min(), e.x_max(), &domain.u);
    let (v0, v1) = meet(e.y_min(), e.y_max(), &domain.v);
    if !(u0 < u1 && v0 < v1) {
        return None;
    }
    scx_num::extent2d::Extent2d::from_corners(Point2::new(u0, v0), Point2::new(u1, v1))
}

/// The most work the general intersector may take for one spoke ([`section_spoke`]).
const SECTION_WORK: u64 = 4_000_000;

/// The spoke where the cap's plane `ps` (`plane`) cuts a curved `support` that has no closed
/// form of [`spoke_curve`]'s own (a cone off its rulings, a torus): the piece of the plane's
/// section of the support from the rail's end `at` to the vertex `point`, as the pin's
/// `calc_end_cap_edges` cuts every side face by the cap's plane. It is the analytic section's
/// closed form where it has one, else the general intersector's branch, certified to the
/// approximation tolerance on both surfaces as the rib's cut is
/// ([`crate::geom`]'s `cut_pieces`). On a closed curve the span is the short one, under a
/// half turn: the arc that leaves the vertex into the face (the pin's `cap_edge_heading`
/// picks it by the face's normal across the plane's). The span is run from `at` to `point`.
/// `None` where no piece runs through both points within the approximation tolerance, or
/// the piece is a line (the chord, which [`spoke_curve`] builds as before).
fn section_spoke(
    plane: &Plane,
    ps: &Surface,
    point: Point3,
    support: &Surface,
    at: Point3,
    res: Resolution,
) -> Option<SpokePiece> {
    let (mut budget, stop) = (Budget::new(SECTION_WORK), Stop::new());
    let near = res.approx().mm();
    let (se, pe) = section_windows(ps, point, support, at, res, &mut budget, &stop)?;
    let fine = Resolution::new(res.approx()).unwrap_or(res);
    let (curves, owed): (Vec<(Curve, Option<Curve2>)>, Vec<Owed>) =
        match scx_ssi::analytic::section_by_plane(support, &se, plane, &pe, fine) {
            scx_surface::Closed::Solved(scx_ssi::analytic::Intersection::Pieces {
                curves, ..
            }) => (
                curves
                    .into_iter()
                    .filter(|c| c.near == Length::ZERO)
                    .map(|c| (c.curve, None))
                    .collect(),
                Vec::new(),
            ),
            scx_surface::Closed::Solved(_) => return None,
            _ => {
                // every branch past the tolerance is dropped (`spoke_traced`), so the
                // intersector leaves such a branch as traced rather than refit it (row SD293)
                let traced = scx_ssi::general::intersect_within(
                    support,
                    &se,
                    ps,
                    &pe,
                    [Accuracy::ZERO; 2],
                    res,
                    res.approx(),
                    &mut budget,
                    &stop,
                )
                .ok()?;
                let within = res.approx();
                // what the tracing owes (PF1216, PF8202), owed by the spoke's edge
                let owed: Vec<Owed> = traced.debts().collect();
                let curves = traced
                    .branches
                    .into_iter()
                    .filter(|b| spoke_traced(b, within))
                    .map(|b| {
                        let [on_support, _] = b.pcurves;
                        (Curve::Nurbs(b.curve), Some(on_support))
                    })
                    .collect();
                (curves, owed)
            }
        };
    for (curve, traced) in curves {
        if matches!(curve, Curve::Line(_)) {
            return None;
        }
        let ends = [at, point];
        let mut t = [0.0; 2];
        let mut on = true;
        for (slot, p) in t.iter_mut().zip(ends) {
            match curve.invert_within(p, None, &mut budget, &stop) {
                Ok(i) if i.foot().distance <= near => *slot = i.foot().at,
                _ => on = false,
            }
        }
        if !on {
            continue;
        }
        let [ta, mut tp] = t;
        if matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
            tp += TAU * ((ta - tp) / TAU).round();
        }
        let (curve, over, traced) = if tp >= ta {
            (curve, Extent1d::new(ta, tp), traced)
        } else {
            let back = traced.map(|pc| pc.reversed());
            (curve.reversed(), Extent1d::new(-ta, -tp), back)
        };
        if let Some(over) = over.filter(|o| o.length() > 0.0) {
            return Some(SpokePiece {
                curve,
                over,
                traced,
                owed,
            });
        }
    }
    None
}

/// Whether [`section_spoke`] keeps the general intersector's branch `b`: certified to `within`
/// on both surfaces, where they cross and on each. A crossing branch past it is dropped
/// whether or not it was refitted, which is why the spoke asks
/// [`scx_ssi::general::intersect_within`].
fn spoke_traced(b: &scx_ssi::general::Branch, within: Length) -> bool {
    let c = &b.certificate;
    c.curve.to_surfaces() <= within
        && c.on_surface
            .iter()
            .all(|o| !matches!(o, scx_ssi::general::OnSurface::Within(w) if !(*w <= within)))
}

/// The uv windows [`section_spoke`] traces the cap's plane `ps` across `support` in: about the
/// feet of the rail's end `at` and the vertex `point` on each, the support's taken the short
/// way across a seam and kept inside its bounded parameters. `None` where either point is
/// off either surface by more than the approximation tolerance.
fn section_windows(
    ps: &Surface,
    point: Point3,
    support: &Surface,
    at: Point3,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<(scx_num::extent2d::Extent2d, scx_num::extent2d::Extent2d)> {
    let near = res.approx().mm();
    let mut foot = |p: Point3| -> Option<(Point2, Point2)> {
        let s = support
            .invert(p, None, None, budget, stop)
            .ok()?
            .into_foot();
        let q = ps.invert(p, None, None, budget, stop).ok()?.into_foot();
        (s.distance <= near && q.distance <= near).then_some((s.at, q.at))
    };
    let (s0, p0) = foot(at)?;
    let (s1, p1) = foot(point)?;
    let mut uv_s = [s0, s1];
    let uv_p = [p0, p1];
    // the second end's uv brought within half a period of the first's, so that the box
    // between them holds the short way across a seam
    let domain = support.domain();
    for (period, pick) in [(domain.u.period(), 0_usize), (domain.v.period(), 1_usize)] {
        if let Some(period) = period {
            let (a, b) = if pick == 0 {
                (uv_s[0].x, &mut uv_s[1].x)
            } else {
                (uv_s[0].y, &mut uv_s[1].y)
            };
            *b += period * ((a - *b) / period).round();
        }
    }
    let boxed = |[a, b]: [Point2; 2], grow: f64| {
        let (lo, hi) = (
            Point2::new(a.x.min(b.x), a.y.min(b.y)),
            Point2::new(a.x.max(b.x), a.y.max(b.y)),
        );
        // as wide across as along (row PF1160): a section between two points of nearly one
        // parameter line bows off that line, out of a box as thin as the points span there
        let wide = grow * (hi.x - lo.x).max(hi.y - lo.y) + 1e-6;
        let pad = Vec2::new(wide, wide);
        scx_num::extent2d::Extent2d::from_corners(lo - pad, hi + pad)
    };
    // within the support's own bounded parameters (row `PF1250`): the spoke lies on the face,
    // inside them, and a box past a NURBS net's rim has cells the intersector cannot
    // enclose, so it refused the whole pair (the plane square to a round's end at its rim
    // corner, where the section leaves along the rim)
    let se = within_domain(boxed(uv_s, 0.25)?, &domain)?;
    let pe = boxed(uv_p, 1.0)?;
    Some((se, pe))
}

/// The most points [`spoke_holds`] evaluates to prove one spoke on its support: a line or an
/// arc on a plane or a cylinder takes a few.
const SPOKE_WORK: u64 = 4096;

/// Whether each new edge of `cap` is proved on its support ([`spoke_holds`]). A spoke that is
/// a piece of the support's own edge ([`SpokeKind::Split`]) is on it already.
fn spokes_hold(body: &Brep, cap: &Cap) -> bool {
    let res = body.resolution();
    cap.spokes.iter().all(|s| {
        s.along()
            || body.face(s.face).is_some_and(|f| {
                spoke_holds(&cap.plane, cap.point, s.kind, f.surface(), s.foot, res)
            })
    })
}

/// The spoke along the short line edge `g` from `v` (direction `tau`) and on through `foot`
/// along the one line edge at `g`'s far vertex that continues it ([`SpokeKind::Chain`], row
/// `PF4356`): that edge runs on from the far vertex along `tau`, past the foot by more than
/// `tol`. `None` where no one edge so continues it.
fn chain_on(
    g: scx_brep::Edge<'_>,
    v: VertexId,
    tau: Vec3,
    foot: Point3,
    tol: f64,
) -> Option<SpokeKind> {
    let far = if g.start().id() == v {
        g.end()
    } else {
        g.start()
    };
    let at = far.point();
    let mut on = far.edges().filter(|h| h.id() != g.id()).filter(|h| {
        let other = if h.start().id() == far.id() {
            h.end().point()
        } else {
            h.start().point()
        };
        let w = other - at;
        matches!(
            h.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        ) && w.dot(tau) > (foot - at).dot(tau) + tol
            && w.cross(tau).length() <= tol
    });
    let (Some(h), None) = (on.next(), on.next()) else {
        return None;
    };
    // the foot past the far vertex, on the line
    let w = foot - at;
    (w.dot(tau) > tol && w.cross(tau).length() <= tol).then_some(SpokeKind::Chain {
        far: far.id(),
        on: h.id(),
    })
}

/// Whether the spoke from `foot` to `point` ([`spoke_curve`]) is proved on `support` as the
/// edge it becomes: its ends within the approximation tolerance of both, its gap to it
/// certified within the same all along, rounding counted, and its pcurve there of a closed
/// form ([`pcurve_of`]) that lifts onto it within the same. A line on a plane, a ruling, or
/// the arc or ellipse where the plane cuts a cylinder (row `PF973`); a line's miss from its
/// plane's or ruling's pcurve is affine along it, so the lifting check's samples at its ends
/// bound it. A spoke traced by the general intersector ([`SpokePiece::traced`]) is held by its
/// branch's certificate and pcurves, as the rib's cut is, not checked again (row `PF1250`).
fn spoke_holds(
    plane: &Surface,
    point: Point3,
    kind: SpokeKind,
    support: &Surface,
    foot: Point3,
    res: Resolution,
) -> bool {
    let near = res.approx().mm();
    // a check only: the spoke's edge, and what it owes, are made by the insert
    let Some(SpokePiece {
        curve,
        over,
        traced,
        owed: _,
    }) = spoke_curve(plane, point, kind, support, foot, res)
    else {
        return false;
    };
    let ends = curve.point(over.min()).distance(foot) <= near
        && curve.point(over.max()).distance(point) <= near;
    // a traced branch is held by its own certificate, to the same tolerance on both surfaces,
    // with its pcurves (row `PF1250`); a closed form is checked here
    ends && (traced.is_some()
        || curve_surface_gap(
            &curve,
            &over,
            support,
            Aim::Against(near),
            &mut Budget::new(SPOKE_WORK),
            &Stop::new(),
        )
        .is_ok_and(|g| g.upper() <= near)
            && pcurve_of(&curve, support, over, res).is_ok())
}

/// Whether each rail of `e`'s run that leaves its face at the end away from `v`, where the
/// chain runs on into its next link, has its crossing there read. Beside the tangent edge a cap
/// is cut on, a rail has no crossing, and the plan then reads none of the run's crossings of
/// smooth edges: one at the join is missing too, and with it the section the links meet on.
fn join_read(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> bool {
    let Some((edge, chain)) = body.edge(e).zip(planned_of(plan, e)) else {
        return false;
    };
    let (end, at) = if edge.start().id() == v {
        (1, edge.end().id())
    } else {
        (0, edge.start().id())
    };
    if !matches!(plan.corner(at).map(Corner::kind), Some(CornerKind::Join(_))) {
        return true;
    }
    let runs = chain.trace().map_or(&[][..], crate::Trace::runs);
    runs.iter()
        .zip(chain.leaves())
        .filter(|(run, _)| run.covers(e))
        .all(|(run, read)| {
            // row PF4846: the owning link at a Join across a sharp side edge ends on its own
            // section where its rail crosses that edge, read by the trace itself
            // (`Run::joined_feet`, row PF4403), not by the plan's crossings
            run.joined_feet(at).is_some()
                || run.ends().iter().enumerate().all(|(j, rail)| {
                    !matches!(rail.get(end), Some(TraceEnd::Boundary { .. }))
                        || read.iter().any(|l| l.rail() == j && l.end() == end)
                })
        })
}

/// The faces on `e`, sorted, each once.
fn faces_on(body: &Brep, e: EdgeId) -> Option<Vec<FaceId>> {
    let mut f: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    f.sort_unstable();
    f.dedup();
    Some(f)
}

/// Whether a cliff join is the plane cliff this row builds (row `BL12`): two concave rounds
/// sharing one support `S`, each other support `L_i` pinched at the vertex by one plane cliff
/// face `W_i` (the corner's edge between `L_i` and `W_i`), the two cliffs meeting on the
/// corner's third edge, a line in `S`'s plane. Each round runs on onto its cliff and is cut
/// by it; the cuts meet on `S`'s rail where the line, run on, crosses it. The rounds' own
/// conditions (equal ball radii, planes along lines) are checked by [`classify`].
fn plane_cliff(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let ([a, b], others @ [_, _, _]) = (corner.blended(), corner.others()) else {
        return false;
    };
    if a == b
        || [a, b]
            .iter()
            .any(|&&e| bend_of(plan, e) != Some(Bend::Concave))
    {
        return false;
    }
    let (Some(fa), Some(fb)) = (faces_on(body, *a), faces_on(body, *b)) else {
        return false;
    };
    let ([a0, a1], [b0, b1]) = (fa.as_slice(), fb.as_slice()) else {
        return false;
    };
    let shared: Vec<FaceId> = fa.iter().filter(|f| fb.contains(f)).copied().collect();
    let [s] = shared[..] else {
        return false;
    };
    let la = if *a0 == s { *a1 } else { *a0 };
    let lb = if *b0 == s { *b1 } else { *b0 };
    // the one other edge on `l`, and the cliff face across it
    let rim = |l: FaceId| -> Option<(EdgeId, FaceId)> {
        let mut hit = None;
        for &o in others {
            let f = faces_on(body, o)?;
            if let [f0, f1] = f[..]
                && (f0 == l || f1 == l)
            {
                if hit.is_some() {
                    return None;
                }
                hit = Some((o, if f0 == l { f1 } else { f0 }));
            }
        }
        hit
    };
    let (Some((ea, wa)), Some((eb, wb))) = (rim(la), rim(lb)) else {
        return false;
    };
    if ea == eb || wa == wb || [wa, wb].iter().any(|w| [s, la, lb].contains(w)) {
        return false;
    }
    let Some(&apex) = others.iter().find(|&&o| o != ea && o != eb) else {
        return false;
    };
    let mut cliffs = vec![wa, wb];
    cliffs.sort_unstable();
    if faces_on(body, apex) != Some(cliffs) {
        return false;
    }
    let plane = |f: FaceId| {
        body.face(f).and_then(|x| match x.surface() {
            Surface::Plane(p) => Some(Vec3::from(p.normal(Point2::new(0.0, 0.0)))),
            _ => None,
        })
    };
    let (Some(n), Some(_), Some(_)) = (plane(s), plane(wa), plane(wb)) else {
        return false;
    };
    let Some(EdgeShape::Curve {
        curve: Curve::Line(line),
        ..
    }) = body.edge(apex).map(|e| e.shape().clone())
    else {
        return false;
    };
    line.direction()
        .normalized()
        .is_some_and(|d| Vec3::from(d).dot(n).abs() <= APEX)
}

/// At an end vertex whose other edges are `others`, for the round on `supports`: the faces
/// round the vertex from support 0 to support 1, each next to the last along one of `others`
/// and every one of `others` taken once, and the edges between them in turn (the pin's end
/// faces between the corner's two side edges, `make_nx1_corner_topology`). One face for a
/// corner of two other edges, two for three (row `BL14h`), more where a plane cuts the
/// corner between them (row `PF976`). A seam of an end face itself (both fins on it) through
/// the vertex stands between that face's two sectors there, so the face is met once each side
/// of it (row `PF5293`: a closed wall's seam through the end; the pin's corner ring of
/// edge-uses). `None` for any other corner: a face met twice elsewhere, an edge left over, or
/// an end face that is a support.
pub(crate) fn faces_round(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
) -> Option<(Vec<FaceId>, Vec<EdgeId>)> {
    let faces = |e: EdgeId| -> Option<[FaceId; 2]> {
        let fs: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
        fs.try_into().ok()
    };
    // a collapsed edge is a point of its one face, not a side between two
    let curve = |e: &&EdgeId| {
        !body
            .edge(**e)
            .is_some_and(|x| matches!(x.shape(), EdgeShape::Collapsed))
    };
    let pairs = others
        .iter()
        .filter(curve)
        .map(|&e| Some((e, faces(e)?)))
        .collect::<Option<Vec<_>>>()?;
    let [s0, s1] = supports;
    let mut used = vec![false; pairs.len()];
    let mut path: Vec<FaceId> = Vec::with_capacity(pairs.len());
    let mut between = Vec::with_capacity(pairs.len());
    let mut face = s0;
    loop {
        // the one edge not yet taken on `face`; a seam of `face` itself (both fins on it, row
        // PF5293: a closed wall's seam through the vertex) stands between the face's two
        // sectors at the vertex, as the pin's ring of edge-uses counts it, so it is taken
        // before the face's other edge
        let mut found = None;
        let mut seam = None;
        for (i, (_, p)) in pairs.iter().enumerate() {
            if !used.get(i).copied().unwrap_or(true) && p.contains(&face) {
                if p[0] == p[1] {
                    if seam.is_some() {
                        return None;
                    }
                    seam = Some(i);
                } else if found.is_some() {
                    return None;
                } else {
                    found = Some(i);
                }
            }
        }
        let i = seam.or(found)?;
        *used.get_mut(i)? = true;
        let &(edge, [a, b]) = pairs.get(i)?;
        let next = if a == face { b } else { a };
        if next == s1 {
            break;
        }
        if next == s0 || (next != face && path.contains(&next)) {
            return None;
        }
        if !path.is_empty() {
            between.push(edge);
        }
        path.push(next);
        face = next;
    }
    if used.contains(&false) || path.is_empty() {
        return None;
    }
    Some((path, between))
}

/// The two end faces `[F, G]` of a corner of three other edges and the edge they share
/// (row `BL14h`, [`faces_round`]'s two-face case), in the supports' order.
pub(crate) fn two_end_faces(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
) -> Option<(EdgeId, [FaceId; 2])> {
    if others.len() != 3 {
        return None;
    }
    let (faces, edges) = faces_round(body, others, supports)?;
    match (faces.as_slice(), edges.as_slice()) {
        (&[f, g], &[x]) => Some((x, [f, g])),
        _ => None,
    }
}

/// [`two_end_faces`] where the end of the round of `e` at `v` is cut by each of the two. One
/// face across its own seam (row `PF5293`) is taken as two only where the round meets that face
/// across the vertex: at a cusp, where a side edge leaves along `e`, the turn is refused with
/// the seam in place (`bug:turned-over-chamfers-at-a-seam-built-together`: the pin builds a
/// wrong corner there). An edge there with no tangent to read is not known to leave across
/// `e`, so the end is not said to be cut (row `PF6562`).
pub(crate) fn cut_by_two(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
    e: EdgeId,
    v: VertexId,
) -> Option<(EdgeId, [FaceId; 2])> {
    two_end_faces(body, others, supports).filter(|&(x, [f, g])| {
        f != g
            || others
                .iter()
                .filter(|&&o| o != x)
                .all(|&o| matches!(crate::chain::touch_read(body, e, o, v), Ok(Some(false))))
    })
}

/// The end faces `[F, G]` the rails leave onto and the edges between them, where faces stand
/// between `F` and `G` too (row `PF976`; [`faces_round`] with two faces or more).
pub(crate) fn end_faces(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
) -> Option<(Vec<EdgeId>, [FaceId; 2])> {
    let (faces, edges) = faces_round(body, others, supports)?;
    let ends = [*faces.first()?, *faces.last()?];
    (faces.len() >= 2).then_some((edges, ends))
}

/// The end faces a round's cut crosses in turn at an end vertex, from rail 0's end to rail
/// 1's: the faces round the vertex ([`faces_round`]; one, two or more), with the face a rail
/// leaves onto past the first or the last of them added at that side, each with the edge it
/// shares with its neighbour (rows `BL16-cove` and `PF953`: a rail runs past its end face onto
/// the face beyond; the pin's Nx1 end on an end face that holds neither side edge alone,
/// `finish_nx1_end`). `onto` is the faces the rails leave onto, in the supports' order. `None`
/// where a rail leaves onto any other face, or where neither runs past.
pub(crate) fn end_chain(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
    onto: [FaceId; 2],
) -> Option<(Vec<FaceId>, Vec<EdgeId>)> {
    let (round, between) = faces_round(body, others, supports)?;
    let (f, g) = (*round.first()?, *round.last()?);
    let beyond = |h: FaceId| !round.contains(&h) && !supports.contains(&h);
    let [a, b] = onto;
    // a sharp edge's own patch at its cusp: both rails cross onto the round's patches beyond
    // it, and the cut goes over the parts between, clear of the cusp's patch
    if let [cusp] = round[..]
        && beyond(a)
        && beyond(b)
        && let Some((m, [_, ma])) = one_between(body, cusp, a, supports)
        && let Some((n, [_, nb])) = one_between(body, cusp, b, supports)
        && m != n
        && let Some(mn) = shared_edge(body, m, n)
    {
        return Some((vec![a, m, n, b], vec![ma, mn, nb]));
    }
    let (mut faces, mut edges) = (
        Vec::with_capacity(round.len() + 2),
        Vec::with_capacity(round.len() + 1),
    );
    if beyond(a) {
        faces.push(a);
        edges.push(shared_edge(body, a, f)?);
    } else if a != f {
        return None;
    }
    faces.extend_from_slice(&round);
    edges.extend_from_slice(&between);
    if beyond(b) {
        faces.push(b);
        edges.push(shared_edge(body, g, b)?);
    } else if b != g {
        return None;
    }
    (faces.len() > round.len()).then_some((faces, edges))
}

/// A sharp edge's own patch at its end `v`, where a corner's fill comes to a point (row
/// `PF8521`): the one face with a collapsed edge at `v`, which is not one of `supports`, its two
/// other edges there along one line. The fill's sides both leave `v` along the sharp edge. A
/// ball's face on its pole has a collapsed edge there too and no point: its edges meet at the
/// angle of the body's faces, and the pole is the ball's, laid again where the blend leaves it
/// inside the face ([`crate::insert`]'s `pole_seat`, row `PF7287`). Sides with no tangent to read
/// are not known to meet at an angle, and stay a point's.
pub(crate) fn cusp_patch(body: &Brep, v: VertexId, supports: [FaceId; 2]) -> Option<FaceId> {
    let mut at = body
        .vertex(v)?
        .edges()
        .filter(|x| matches!(x.shape(), EdgeShape::Collapsed));
    let (Some(x), None) = (at.next(), at.next()) else {
        return None;
    };
    let mut on = x.fins().map(|f| f.face);
    let f = match (on.next(), on.next()) {
        (Some(f), None) if !supports.contains(&f) => f,
        _ => return None,
    };
    let mut sides = body.vertex(v)?.edges().filter(|x| {
        !matches!(x.shape(), EdgeShape::Collapsed) && x.fins().any(|fin| fin.face == f)
    });
    let (Some(a), Some(b), None) = (sides.next(), sides.next(), sides.next()) else {
        return None;
    };
    let along = crate::chain::touch_read(body, a.id(), b.id(), v).ok()?;
    (along != Some(false)).then_some(f)
}

/// The face other than `supports` that stands between `a` and `b`, all three round one
/// vertex, with the edge it shares with each (row `PF8521`): `None` where `a` and `b` share an
/// edge.
pub(crate) fn one_between(
    body: &Brep,
    a: FaceId,
    b: FaceId,
    supports: [FaceId; 2],
) -> Option<(FaceId, [EdgeId; 2])> {
    if shared_edge(body, a, b).is_some() {
        return None;
    }
    let on = |x: &scx_brep::Edge<'_>, f: FaceId| x.fins().any(|fin| fin.face == f);
    body.face(a)?
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(scx_brep::Use::edge)
        .filter(|x| !matches!(x.shape(), EdgeShape::Collapsed))
        .find_map(|x| {
            let m = x
                .fins()
                .map(|f| f.face)
                .find(|f| *f != a && *f != b && !supports.contains(f))?;
            x.ends().into_iter().find_map(|w| {
                let y = body.vertex(w)?.edges().find(|y| on(y, m) && on(y, b))?;
                Some((m, [x.id(), y.id()]))
            })
        })
}

/// The one edge faces `f` and `g` share, `None` for none or more.
pub(crate) fn shared_edge(body: &Brep, f: FaceId, g: FaceId) -> Option<EdgeId> {
    match body.shared_edges(f, g).as_slice() {
        [one] => Some(*one),
        _ => None,
    }
}

/// Row `PF6113`: the edge faces `f` and `g` share through vertex `v`: their one shared edge,
/// or where they share several (a hole through their seam cuts it in two), the one of those
/// that ends at `v`. `Ok(None)` for no shared edge; `Err` with the first of several where none
/// or more than one of them is at `v` (which is the seam is not known).
pub(crate) fn shared_edge_at(
    body: &Brep,
    f: FaceId,
    g: FaceId,
    v: VertexId,
) -> Result<Option<EdgeId>, EdgeId> {
    // in the order of `f`'s loops, not of their ids ([`Brep::shared_edges`]): a refusal names
    // the first
    let mut shared: Vec<EdgeId> = Vec::new();
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    for lp in face.loops() {
        for u in lp.uses() {
            let edge = u.edge();
            if !shared.contains(&edge.id()) && edge.fins().any(|fin| fin.face == g) {
                shared.push(edge.id());
            }
        }
    }
    let first = match shared[..] {
        [] => return Ok(None),
        [one] => return Ok(Some(one)),
        [first, ..] => first,
    };
    let mut at = shared
        .into_iter()
        .filter(|&e| body.edge(e).is_some_and(|x| x.ends().contains(&v)));
    match (at.next(), at.next()) {
        (Some(one), None) => Ok(Some(one)),
        _ => Err(first),
    }
}

/// Whether `e` is a line between two plane faces (its round a cylinder).
pub(crate) fn plane_round(body: &Brep, e: EdgeId) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    // a straight edge stored as a NURBS curve is the line it is ([`Curve::as_line`]), as its
    // run reads it (row `SD20`: both runs of a turn then closed-form lines)
    let line = matches!(edge.shape(), EdgeShape::Curve { curve, .. } if curve.as_line().is_some());
    let fins: Vec<_> = edge.fins().collect();
    line && fins.len() == 2
        && fins.iter().all(|f| {
            body.face(f.face)
                .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
        })
}

/// One round's setback at a corner ([`setbacks`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeSetback {
    /// The round's edge.
    pub edge: EdgeId,
    /// The least distance along the edge at which its section clears the rails of the
    /// edges beside it.
    pub least: Length,
    /// The default distance.
    pub default: Length,
    /// The distance taken: the asked one ([`BlendOptions::setbacks`]), else the default.
    pub chosen: Length,
    /// The round's two supports, in the edge's fin order.
    pub faces: [FaceId; 2],
    /// The rail ends at the chosen distance, on each support: the hole's corners there. At a
    /// convex N x N corner's hole of more than four rounds (row `PF6121`), the round's
    /// crossings with the rails beside it, which on drafted faces lie at different distances
    /// along the edge.
    pub section: [Point3; 2],
    /// The proof owed for `least` and `section`: `None` from a closed form (between planes,
    /// beside quadrics), [`Owed::CrossingNewton`] where they were solved on the faces
    /// themselves (row `PF6266`, a pending site: Prove and Sample take the same solve and
    /// report it alike), so a caller can tell a sampled setback from a proved one.
    pub owed: Option<Owed>,
}

/// The least setback at a corner ([`least_setback`], [`vertex_least_setback`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LeastSetback {
    /// The largest of the corner's rounds' leasts.
    pub length: Length,
    /// The proof owed for it, as [`EdgeSetback::owed`]: `None` from a closed form,
    /// [`Owed::CrossingNewton`] where the crossings were solved on the faces themselves.
    pub owed: Option<Owed>,
}

/// Why [`setbacks`] gives no distances.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SetbackError {
    /// The edge is not a line in the body, or not between two faces.
    NotLine {
        /// The edge.
        edge: EdgeId,
    },
    /// A face at the corner is not a plane.
    NotPlanar {
        /// The face.
        face: FaceId,
    },
    /// A face's corner at the vertex is not between two edges of the vertex, or its angle
    /// there is not inside `(0, π)`.
    FaceCorner {
        /// The face.
        face: FaceId,
    },
    /// The corner's vertex is not in the body.
    NoVertex {
        /// The vertex.
        vertex: VertexId,
    },
    /// The round's edge has no planned size.
    NoSize {
        /// The edge.
        edge: EdgeId,
    },
    /// The asked setback does not reach past the least, where the rails of the rounds beside
    /// one of the corner's edges cross it: one at the crossing (to a millionth of it,
    /// `past_crossing`) leaves the rails crossing at their ends (the pin's `RailsCross`).
    TooShort {
        /// The edge.
        edge: EdgeId,
        /// The least.
        least: Length,
    },
    /// The asked setback reaches past the edge's room: its length less the far end's claim
    /// (the setback asked there, or where the far corner's rails cut the round) and the fit
    /// margin (the pin's `SetbackTooLong`, #13649). Where one end is asked and the other not,
    /// the largest is always the asked end's.
    TooLong {
        /// The edge.
        edge: EdgeId,
        /// The largest setback that fits.
        largest: Length,
    },
    /// Beside a curved face, the rails of the rounds beside the edge cross past its far end,
    /// at this corner or the far one: no setback along the edge fits.
    NoSetback {
        /// The edge.
        edge: EdgeId,
    },
    /// The round's size gives no rail at the corner's wedge.
    Size {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: SizeError,
    },
    /// The round's law is not linear along the edge, so its rail is no straight line and
    /// the least has no closed form (research 80 `BL17c`, Open).
    LawNotLinear {
        /// The edge.
        edge: EdgeId,
    },
    /// The round's section never clears the rail of the edge beside it: the rails run
    /// apart along the edges.
    NeverClears {
        /// The round's edge.
        edge: EdgeId,
        /// The edge beside it.
        beside: EdgeId,
    },
    /// At a corner solved on its faces (row `PF6266`), its edges and faces are not a ring:
    /// each face beside two of its edges, each edge between two faces, the rounds circles
    /// of a radius and of one convexity.
    NotRing {
        /// The corner's vertex.
        vertex: VertexId,
    },
    /// At a corner solved on its faces (row `PF6266`), the rails beside `face` were not
    /// found crossing on it, or the crossing found failed a check.
    NoCrossing {
        /// The face.
        face: FaceId,
        /// The step that failed.
        why: CrossingMiss,
    },
    /// At a corner solved on its faces (row `PF6266`), the end of the round along `edge` at
    /// its setback (its ball's feet in the plane square to the edge) was not found, or failed
    /// a check: [`CrossingMiss::Oblique`] where the ball's path there is square to the edge.
    NoSection {
        /// The round's edge.
        edge: EdgeId,
        /// The step that failed.
        why: CrossingMiss,
    },
    /// The work budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the operation.
    Stopped,
}

impl From<Halt> for SetbackError {
    fn from(e: Halt) -> Self {
        match e {
            Halt::Exhausted(e) => Self::Exhausted(e),
            Halt::Stopped => Self::Stopped,
        }
    }
}

/// Why the rails beside a face were not found crossing on it ([`SetbackError::NoCrossing`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CrossingMiss {
    /// The vertex has no foot on a surface there.
    NoFoot,
    /// A surface has no normal at a step, or the step's equations are singular.
    Singular,
    /// Newton did not settle within its steps.
    NotFound,
    /// A foot lies outside its surface's domain.
    OffDomain,
    /// A point of a ball's face lies nearer its centre than its radius: the contact found
    /// is not the ball's (a fold, or another sheet of the face).
    NearerFoot,
    /// A ball's centre has no station on its round's edge.
    NoStation,
    /// The ball's path at a round's end is square to its edge: it leads to neither end of it.
    Oblique,
    /// The contact normals at a round's end are the same or opposed, so the ball's path has
    /// no direction there.
    NoPath,
    /// A ball's contact lies on its face's surface but off the face: past an edge, or in a
    /// hole.
    OffFace,
    /// The point where a rail meets an edge left sharp lies on the edge's curve or its faces'
    /// surfaces but not on the edge: past an end of it.
    OffEdge,
    /// The arithmetic cannot decide a check: what a point or a normal read there may be out
    /// by is not under the body's resolution, or the round is no larger than it.
    Unresolved,
}

impl CrossingMiss {
    /// What failed, in words.
    const fn says(self) -> &'static str {
        match self {
            Self::NoFoot => "a point has no foot on a face",
            Self::Singular => "a step is singular",
            Self::NotFound => "Newton did not settle",
            Self::OffDomain => "a foot lies off its surface",
            Self::NearerFoot => "a face comes nearer a ball than its radius",
            Self::NoStation => "a ball has no station on its edge",
            Self::Oblique => "the ball's path is square to the edge",
            Self::NoPath => "the ball's path has no direction",
            Self::OffFace => "a contact lies off its face",
            Self::OffEdge => "a rail passes the end of the sharp edge",
            Self::Unresolved => "the arithmetic cannot decide it",
        }
    }
}

impl SetbackError {
    /// How the failure is classified.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::TooShort { .. }
            | Self::TooLong { .. }
            | Self::NoSetback { .. }
            | Self::NeverClears { .. } => ErrorKind::Refused,
            Self::Size { cause, .. } => cause.kind(),
            Self::Exhausted(e) => e.kind(),
            Self::Stopped => ErrorKind::Cancelled,
            _ => ErrorKind::Unsupported,
        }
    }
}

impl fmt::Display for SetbackError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotLine { .. } => write!(f, "the edge is not a line between two faces"),
            Self::NotPlanar { .. } => write!(f, "the face at the corner is not a plane"),
            Self::FaceCorner { .. } => {
                write!(f, "the face has no convex corner at the vertex")
            }
            Self::NoVertex { .. } => write!(f, "the vertex is not in the body"),
            Self::NoSize { .. } => write!(f, "the edge has no planned size"),
            Self::TooShort { least, .. } => write!(
                f,
                "the setback asked along the edge must be more than {} mm: the rounds' rails \
                 cross there",
                least.mm()
            ),
            Self::TooLong { largest, .. } => write!(
                f,
                "the setback asked along the edge reaches past its room: at most {} mm fits",
                largest.mm()
            ),
            Self::NoSetback { .. } => write!(
                f,
                "no setback along the edge fits: the rounds' rails cross past its far end"
            ),
            Self::Size { cause, .. } => {
                write!(f, "the size along the edge gives no rail: {cause}")
            }
            Self::LawNotLinear { .. } => {
                write!(f, "the law along the edge is not linear")
            }
            Self::NeverClears { .. } => write!(
                f,
                "the round along the edge never clears the rail of the neighbouring edge"
            ),
            Self::NotRing { .. } => write!(
                f,
                "the corner's edges and faces are not a ring of rounds of one convexity"
            ),
            Self::NoCrossing { why, .. } => write!(
                f,
                "the rails beside the face were not found crossing on it: {}",
                why.says()
            ),
            Self::NoSection { why, .. } => write!(
                f,
                "the round's end along the edge was not found on its faces: {}",
                why.says()
            ),
            Self::Exhausted(_) => write!(f, "the work budget ran out"),
            Self::Stopped => write!(f, "the operation was stopped"),
        }
    }
}

impl std::error::Error for SetbackError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Size { cause, .. } => Some(cause),
            _ => None,
        }
    }
}

/// The unit direction of line edge `e` away from its end `v`, and its faces: a line, or a
/// NURBS curve proved to lie on one ([`crate::flat::line_of`], row `PT12`).
fn away(body: &Brep, e: EdgeId, v: VertexId) -> Result<(Vec3, [FaceId; 2]), SetbackError> {
    away_at(body, e, v).map(|(_, dir, faces)| (dir, faces))
}

/// [`away`], with `v`'s foot on the edge's line ([`foot_away`]).
fn away_at(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
) -> Result<(Point3, Vec3, [FaceId; 2]), SetbackError> {
    let bad = SetbackError::NotLine { edge: e };
    let (foot, dir, edge) = foot_away(body, e, v).ok_or(bad)?;
    let fins: Vec<_> = edge.fins().collect();
    let [f0, f1] = fins.as_slice() else {
        return Err(bad);
    };
    Ok((foot, dir, [f0.face, f1.face]))
}

/// The unit direction of line edge `e` away from its end `v`, and the edge: a line, or a
/// NURBS curve proved to lie on one ([`crate::flat::line_of`], row `PT12`). The direction is
/// the line's own, turned toward the edge's other end, as the pin's `sm_SbAwayFrom` takes
/// the curve's end tangent: not the chord between the vertices, which a tolerant vertex
/// (one an intersection placed off the line within its accuracy) tilts off the faces' line
/// (row PF2044).
pub(crate) fn line_away(body: &Brep, e: EdgeId, v: VertexId) -> Option<(Vec3, scx_brep::Edge<'_>)> {
    foot_away(body, e, v).map(|(_, dir, edge)| (dir, edge))
}

/// [`line_away`], with `v`'s foot on the edge's own line: the point `d` along the edge from
/// `v` is `foot + dir * d`. A tolerant vertex lies off the line within its accuracy (a join
/// that merged two crossings missing each other by less than its resolution leaves one
/// vertex up to that far from each edge, row `PF5999`); the round's surface is about the
/// line, so its sections and rail ends stand on the line, not on the vertex. One
/// [`crate::flat::line_of`] read, which for a NURBS edge scans its control points.
pub(crate) fn foot_away(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
) -> Option<(Point3, Vec3, scx_brep::Edge<'_>)> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (o, dir) = crate::flat::line_of(curve, *interval, body.resolution().approx().mm())?;
    let [a, b] = edge.ends();
    let to = if a == v { b } else { a };
    let at = body.vertex(v)?.point();
    let chord = body.vertex(to)?.point() - at;
    let along = dir.dot(chord);
    if !(along.abs() > 0.0) {
        return None;
    }
    let dir = if along > 0.0 { dir } else { dir * -1.0 };
    Some((o + dir * (at - o).dot(dir), dir, edge))
}

/// The edge of `face` other than `e` that ends at `v`.
pub(crate) fn beside(
    body: &Brep,
    face: FaceId,
    e: EdgeId,
    v: VertexId,
) -> Result<EdgeId, SetbackError> {
    let bad = SetbackError::FaceCorner { face };
    let f = body.face(face).ok_or(bad)?;
    let mut found = None;
    for u in f.uses() {
        let x = u.edge().id();
        if x != e && (u.start().id() == v || u.end().id() == v) {
            if found.is_some_and(|y| y != x) {
                return Err(bad);
            }
            found = Some(x);
        }
    }
    found.ok_or(bad)
}

/// The setback of each round at `corner` of `plan` (planned from `asks` on `body`), in
/// closed form for plane rounds on line edges (module doc).
///
/// # Errors
///
/// [`SetbackError::NotLine`], [`SetbackError::NotPlanar`] and [`SetbackError::FaceCorner`]
/// where the closed form does not hold; [`SetbackError::NoSize`] for a round the plan does
/// not hold; [`SetbackError::TooShort`] for an asked setback under the least, and
/// [`SetbackError::TooLong`] for one past the edge's room ([`room`]). On faces neither
/// closed form takes, solved on the faces (row `PF6266`, as [`least_setback`]) on `budget` and
/// polling `stop`: [`SetbackError::NotRing`], [`SetbackError::NoCrossing`],
/// [`SetbackError::NoSection`], [`SetbackError::Exhausted`] and [`SetbackError::Stopped`].
pub fn setbacks(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeSetback>, SetbackError> {
    let asks = &*crate::touching::as_balls(asks, budget, stop)?;
    // on faces neither closed form takes (a NURBS face, a torus, a quadric beside a sharp
    // edge): solved on the faces themselves (row PF6266), chosen from the faces' surfaces as
    // `least_setback` chooses
    if curved::general::takes(body, plan, corner) {
        let ends = curved::general::ends(body, plan, asks, corner, opts, budget, stop)?;
        return Ok(ends.into_iter().map(|e| e.set).collect());
    }
    closed_setbacks(body, plan, asks, corner, opts)
}

/// [`setbacks`] in closed form, between planes or beside quadrics: what a hole reads, whose
/// springs are built on no other face. On the faces [`setbacks`] solves on it refuses
/// ([`SetbackError::NotPlanar`]) and solves nothing.
///
/// # Errors
///
/// As [`setbacks`], less the solve's.
pub(crate) fn closed_setbacks(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<Vec<EdgeSetback>, SetbackError> {
    // beside a curved face (#2343): its own setbacks, where the corner is in its terms
    if let Some(c) = curved::curved_setbacks(body, plan, asks, corner, opts)? {
        return Ok(c.ends.into_iter().map(|e| e.set).collect());
    }
    let v = corner.vertex();
    let blended = corner.blended();
    if body.vertex(v).is_none() {
        return Err(SetbackError::NoVertex { vertex: v });
    }
    let mut out = Vec::with_capacity(blended.len());
    for &e in blended {
        let Clearing {
            foot: base,
            along: a,
            faces,
            rails: mine,
            least,
            into,
            ..
        } = clearing(body, plan, asks, blended, e, v)?;
        let r = mine.radius;
        let default = (1.5 * r).max(least + 0.25 * r);
        let chosen = match opts.asked(e, v) {
            // a setback at the crossing leaves the rails crossing at their ends, with no
            // corner region between them: it must reach past it (the pin's `past_crossing`,
            // #28329), to the rounding of the crossing's closed form, as before
            Some(d) if !(d.mm() >= past_crossing(least) * (1.0 - 1e-12)) => {
                return Err(SetbackError::TooShort {
                    edge: e,
                    least: Length::from_mm(least),
                });
            }
            Some(d) => {
                let largest = room(body, plan, asks, opts, e, v)?;
                if !(d.mm() <= largest) {
                    return Err(SetbackError::TooLong {
                        edge: e,
                        largest: Length::from_mm(largest),
                    });
                }
                d.mm()
            }
            // the rule's default, held to its room less a quarter of the radius, and refused
            // where that is under the least: the rounds beside the edge cross past its room,
            // which also holds the far corner's rail cut (the pin's unasked `fits` false,
            // `build_setback_fill`'s overflow refusal; row `PF1286`)
            None => {
                let largest = room(body, plan, asks, opts, e, v)?;
                let far = body
                    .edge(e)
                    .map(scx_brep::Edge::ends)
                    .map(|[a, b]| if a == v { b } else { a });
                let theirs = far.filter(|&w| w != v).and_then(|w| opts.asked(e, w));
                default_within(e, default, largest, r, least, theirs)?
            }
        };
        // on the edge's line, which the round's surface is about (row PF5999)
        let foot = base + a * chosen;
        let [p0, p1] = [0, 1].map(|k| {
            let [al, be] = mine.line.get(k).copied().unwrap_or([0.0; 2]);
            foot + into.get(k).copied().unwrap_or(a) * (al + be * chosen)
        });
        out.push(EdgeSetback {
            edge: e,
            least: Length::from_mm(least),
            default: Length::from_mm(default),
            chosen: Length::from_mm(chosen),
            faces,
            section: [p0, p1],
            owed: None,
        });
    }
    Ok(out)
}

/// The least setback at `corner` of `plan` (planned from `asks` on `body`): the largest of
/// its rounds' leasts, each where the rails beside the round cross along it, so a setback
/// asked there must reach past it ([`setbacks`] refuses one under it,
/// [`SetbackError::TooShort`]). The same leasts [`setbacks`] gives, by the same route:
/// beside a curved face its own (`curved`, the pin's `curved_least`), else the closed form
/// for plane rounds on line edges ([`clearing`]; the pin's app `setback_minimum`: a rail
/// `r tan(psi / 2)` from its edge, the rails of edges at `alpha` on a face, `d1` and `d2`
/// from them, crossing `(d2 + d1 cos alpha) / sin alpha` along the first). On faces neither
/// closed form takes (a NURBS face, a torus, a quadric beside an edge left sharp), chosen
/// from the faces' surfaces before anything is solved: the rails' crossings solved on the
/// faces themselves (`curved::general`, row `PF6266`; the pin refuses these corners), on
/// `budget` and polling `stop`; that least reports the proof it owes
/// ([`Owed::CrossingNewton`], [`LeastSetback::owed`]) in either proof mode.
///
/// # Errors
///
/// As [`setbacks`], less the refusals of an asked or default setback: the closed form's
/// [`SetbackError::NotLine`], [`SetbackError::NotPlanar`], [`SetbackError::FaceCorner`]
/// and [`SetbackError::NeverClears`], and [`SetbackError::NoSize`]; on the faces,
/// [`SetbackError::NotRing`], [`SetbackError::NoCrossing`], [`SetbackError::Exhausted`]
/// and [`SetbackError::Stopped`].
pub fn least_setback(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<LeastSetback, SetbackError> {
    let asks = &*crate::touching::as_balls(asks, budget, stop)?;
    let largest = |least: Vec<f64>| Length::from_mm(least.into_iter().fold(0.0, f64::max));
    // on faces no closed form takes (a NURBS face, a torus, a quadric beside a sharp edge):
    // solved on the faces themselves (row PF6266), chosen from the faces' surfaces
    if curved::general::takes(body, plan, corner) {
        let least = curved::general::least(body, plan, asks, corner, budget, stop)?;
        return Ok(LeastSetback {
            length: largest(least),
            owed: Some(curved::general::OWED),
        });
    }
    if let Some(least) = curved::curved_least(body, plan, asks, corner)? {
        return Ok(LeastSetback {
            length: largest(least),
            owed: None,
        });
    }
    let v = corner.vertex();
    let blended = corner.blended();
    let mut least = 0.0_f64;
    for &e in blended {
        least = least.max(clearing(body, plan, asks, blended, e, v)?.least);
    }
    Ok(LeastSetback {
        length: Length::from_mm(least),
        owed: None,
    })
}

/// The least setback a corner of rounds of `radius` along every edge at `vertex` takes
/// ([`least_setback`]): what a form shows before a setback fillet runs (the pin's app
/// `fillet_least_setback`). The rounds are planned to the document's approximation.
///
/// # Errors
///
/// [`LeastSetbackError::Plan`] where the rounds are not planned;
/// [`LeastSetbackError::NotMeet`] where `vertex` is not in the body or its rounds do not
/// meet there as three or more (no setback corner); [`LeastSetbackError::Setback`] for
/// [`least_setback`]'s refusals.
pub fn vertex_least_setback(
    body: &Brep,
    vertex: VertexId,
    radius: Length,
    cx: &mut Cx<'_>,
) -> Result<LeastSetback, LeastSetbackError> {
    let not_meet = LeastSetbackError::NotMeet { vertex };
    let edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| e.ends().contains(&vertex))
        .map(scx_brep::Edge::id)
        .collect();
    if edges.len() < 3 {
        return Err(not_meet);
    }
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(radius),
        section: Section::Circle,
    }];
    let tolerance = cx.doc.resolution().approx();
    let mut budget = cx.budget();
    let plan = crate::plan::plan_as(
        body,
        &asks,
        tolerance,
        &mut budget,
        cx.stop,
        cx.settings.proofs.into(),
        cx.promotes(),
    )
    .map_err(LeastSetbackError::Plan)?;
    let corner = plan
        .corners()
        .iter()
        .find(|c| c.vertex() == vertex && matches!(c.kind(), CornerKind::Meet { .. }))
        .ok_or(not_meet)?;
    least_setback(body, &plan, &asks, corner, &mut budget, cx.stop)
        .map_err(LeastSetbackError::Setback)
}

/// Why [`vertex_least_setback`] gives no least.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LeastSetbackError {
    /// The rounds along the vertex's edges are not planned.
    Plan(PlanError),
    /// The vertex is not in the body, or fewer than three rounds meet there.
    NotMeet {
        /// The vertex.
        vertex: VertexId,
    },
    /// The corner's least is refused ([`least_setback`]).
    Setback(SetbackError),
}

impl LeastSetbackError {
    /// How the failure is classified.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Plan(cause) => cause.kind(),
            Self::NotMeet { .. } => ErrorKind::Unsupported,
            Self::Setback(cause) => cause.kind(),
        }
    }
}

impl fmt::Display for LeastSetbackError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Plan(cause) => write!(f, "the rounds at the vertex are not planned: {cause}"),
            Self::NotMeet { .. } => {
                write!(f, "fewer than three rounds meet at the vertex")
            }
            Self::Setback(cause) => write!(f, "{cause}"),
        }
    }
}

impl std::error::Error for LeastSetbackError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Plan(cause) => Some(cause),
            Self::NotMeet { .. } => None,
            Self::Setback(cause) => Some(cause),
        }
    }
}

/// Round `e` at its end `v`, cleared of the edges beside it ([`clearing`]).
struct Clearing {
    /// `v`'s foot on `e`'s line, where its setbacks are measured from ([`foot_away`]).
    foot: Point3,
    /// The unit direction of `e` away from `v`.
    along: Vec3,
    /// Its faces, in fin order.
    faces: [FaceId; 2],
    /// Its rails at `v`.
    rails: Rails,
    /// The least setback along `e` at which its section clears the rails of the edges
    /// beside it on its faces.
    least: f64,
    /// On each face, the unit direction into it square to `e`.
    into: [Vec3; 2],
}

/// The least setback that reaches past rails crossing `least` along an edge from its corner:
/// a millionth of `least` past it (of a unit, below one). A setback at the crossing leaves
/// the rails crossing at their ends, with no corner region between them, and the crossing is
/// known only to the rails' accuracy (the pin's `blend_setback::past_crossing` and its
/// millionth, #28329).
fn past_crossing(least: f64) -> f64 {
    least + 1.0e-6 * least.abs().max(1.0)
}

/// The least setback of round `e` at its end `v`, where `blended` are the rounds there
/// (module doc): on each face, where `e`'s rail meets the rail of the edge beside it, zero
/// for a sharp edge.
fn clearing(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    blended: &[EdgeId],
    e: EdgeId,
    v: VertexId,
) -> Result<Clearing, SetbackError> {
    // each edge's rails at `v`: per face (fin order), the rail's distance from the edge
    // `x` along it as `alpha + beta x`, and the round's radius at `v`; zero for a sharp edge
    let rails = |e: EdgeId| rails_at(body, plan, asks, blended, e, v);
    let (fe, a, faces) = away_at(body, e, v)?;
    let mine = rails(e)?;
    let mut least = 0.0_f64;
    let mut into = [Vec3::new(0.0, 0.0, 0.0); 2];
    for ((slot, face), [ai, bi]) in into.iter_mut().zip(faces).zip(mine.line) {
        if !body
            .face(face)
            .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
        {
            return Err(SetbackError::NotPlanar { face });
        }
        let j = beside(body, face, e, v)?;
        let (fj, b, _) = away_at(body, j, v)?;
        let cos = a.dot(b);
        let sin = a.cross(b).length();
        if !(sin > 1e-9) {
            return Err(SetbackError::FaceCorner { face });
        }
        // the rail of `e` meets the rail of `j` on this face where
        // `x sin - rho_e(x) cos = rho_j(y)`, `y = x cos + rho_e(x) sin` along `j`:
        // linear in `x`, the constant rails' `(rho_j + rho_e cos) / sin`; `x` from `v`'s
        // foot on `e`'s line and `y` from its foot on `j`'s, which a tolerant vertex parts
        // (row PF5999): `e`'s foot off `j`'s by `d` adds `d . b` to `y` and `d . n` to the
        // left side, `n = (a - b cos) / sin` the face's direction square to `j` toward `e`
        let theirs = rails(j)?;
        let [aj, bj] = theirs.on(face).ok_or(SetbackError::FaceCorner { face })?;
        let d = fe - fj;
        let n = (a - b * cos) * (1.0 / sin);
        let slope = sin - bi * cos - bj * cos - bj * bi * sin;
        let reach = aj + ai * cos + bj * ai * sin + bj * d.dot(b) - d.dot(n);
        if !(slope > 1e-12) {
            return Err(SetbackError::NeverClears { edge: e, beside: j });
        }
        least = least.max(reach / slope);
        // the rail lies on the face: past the edge's line from `j` where the angle is reflex
        *slot = into_face(body, face, e, v)?;
    }
    Ok(Clearing {
        foot: fe,
        along: a,
        faces,
        rails: mine,
        least,
        into,
    })
}

/// Round `e`'s rails at its end `v` as lines on its faces (fin order): on each, the rail's
/// distance from the edge's line at `x` along it from `v`'s foot, `alpha + beta x`
/// ([`rails_at`]), with the unit direction into the face square to `e`.
///
/// # Errors
///
/// As [`rails_at`]; [`SetbackError::NotLine`] where `e` is no line at `v`.
pub(crate) fn rail_lines(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    e: EdgeId,
    v: VertexId,
) -> Result<[(FaceId, [f64; 2], Vec3); 2], SetbackError> {
    let rails = rails_at(body, plan, asks, &[e], e, v)?;
    let mut out = [(rails.faces[0], [0.0; 2], Vec3::new(0.0, 0.0, 0.0)); 2];
    for ((slot, face), line) in out.iter_mut().zip(rails.faces).zip(rails.line) {
        *slot = (face, line, into_face(body, face, e, v)?);
    }
    Ok(out)
}

/// The rule's `default` setback along round `e` of radius `r` held to its `room` less a
/// quarter of the radius (the pin's `set_backs` unasked: `fit = room - 0.25 r`, the setback
/// shrunk to it where longer): [`SetbackError::TooLong`] naming the room where that is under
/// the `least`, where the rounds beside the edge cross past its room (the pin's `fits` false,
/// refused by `build_setback_fill` as overflowing). Where the far end's `asked` setback takes
/// the room, the one to shorten is that one, so the largest that end may ask is named: what
/// leaves this end its least and the quarter (row `PF5994`).
pub(crate) fn default_within(
    e: EdgeId,
    default: f64,
    room: f64,
    r: f64,
    least: f64,
    asked: Option<Length>,
) -> Result<f64, SetbackError> {
    let d = default.min(room - 0.25 * r);
    if !(d >= least) {
        // none positive: the edge holds no setback at the far end either
        let theirs = asked
            .map(|a| a.mm() + room - 0.25 * r - least)
            .filter(|x| *x > 0.0);
        return Err(SetbackError::TooLong {
            edge: e,
            largest: Length::from_mm(theirs.unwrap_or(room)),
        });
    }
    Ok(d)
}

/// How many of an edge's tolerances a setback keeps short of its room ([`room`]): the
/// bound is open, as a refusal's fit size is (the pin's fit margin).
const ROOM_MARGIN: f64 = 1000.0;

/// The largest setback that may be asked along line round `e` at its end `v` (the pin's
/// `overlap_largest` and its far cut, #13649): the edge's length less the far end's claim
/// on it and [`ROOM_MARGIN`] of the edge's tolerances. The far end claims the setback asked
/// there; else where the far corner's rails cut `e`'s round, the least setback there
/// ([`clearing`] at the far vertex, zero where its faces open past square or it has no
/// closed form). A closed edge has no far end.
pub(crate) fn room(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    e: EdgeId,
    v: VertexId,
) -> Result<f64, SetbackError> {
    room_and_cut(body, plan, asks, opts, e, v).map(|(room, _)| room)
}

/// [`room`], and how much of the far end's claim in it is where the far corner's rails cut
/// `e`'s round (zero where the claim is a setback asked there, or none): where it is not
/// zero, the room is the round's rail reach (the pin's `gather_ends`, #13647).
pub(crate) fn room_and_cut(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    e: EdgeId,
    v: VertexId,
) -> Result<(f64, f64), SetbackError> {
    let edge = body.edge(e).ok_or(SetbackError::NotLine { edge: e })?;
    let [a, b] = edge.ends();
    let far = if a == v { b } else { a };
    let point = |x: VertexId| {
        body.vertex(x)
            .map(scx_brep::Vertex::point)
            .ok_or(SetbackError::NoVertex { vertex: x })
    };
    let length = (point(far)? - point(v)?).length();
    let (claim, cut) = if far == v {
        (0.0, 0.0)
    } else if let Some(d) = opts.asked(e, far) {
        (d.mm(), 0.0)
    } else {
        let cut = plan
            .corners()
            .iter()
            .find(|c| c.vertex() == far)
            .and_then(|c| clearing(body, plan, asks, c.blended(), e, far).ok())
            .map_or(0.0, |c| c.least);
        (cut, cut)
    };
    Ok((
        length - claim - ROOM_MARGIN * crate::chain::accuracy(body, edge),
        cut,
    ))
}

/// The least of round `e` that `corner` holds where none is asked there (row `PF5994`): its
/// least setback and a quarter of its radius ([`default_within`]).
///
/// # Errors
///
/// As [`least_setback`]'s.
#[allow(clippy::too_many_arguments)]
pub(crate) fn unasked_least(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, SetbackError> {
    if curved::general::takes(body, plan, corner) {
        let radius = ask_of(plan, asks, e)
            .and_then(|a| a.size.radius())
            .ok_or(SetbackError::NoSize { edge: e })?;
        let least = curved::general::least(body, plan, asks, corner, budget, stop)?;
        let k = corner.blended().iter().position(|&x| x == e);
        let least = k
            .and_then(|k| least.get(k).copied())
            .ok_or(SetbackError::NoSize { edge: e })?;
        return Ok(least + 0.25 * radius.mm());
    }
    let c = clearing(body, plan, asks, corner.blended(), e, corner.vertex())?;
    Ok(c.least + 0.25 * c.rails.radius)
}

/// The room line round `e` holds for its setbacks at both its ends together (row `PF5994`):
/// its length less [`ROOM_MARGIN`] of its tolerances, as [`room`] keeps short of the far
/// claim. A closed edge has none.
///
/// # Errors
///
/// [`SetbackError::NotLine`] for an edge not in the body, [`SetbackError::NoVertex`] for its
/// ends.
pub(crate) fn span_room(body: &Brep, e: EdgeId) -> Result<f64, SetbackError> {
    let edge = body.edge(e).ok_or(SetbackError::NotLine { edge: e })?;
    let [a, b] = edge.ends();
    let point = |x: VertexId| {
        body.vertex(x)
            .map(scx_brep::Vertex::point)
            .ok_or(SetbackError::NoVertex { vertex: x })
    };
    if a == b {
        return Err(SetbackError::NotLine { edge: e });
    }
    Ok((point(b)? - point(a)?).length() - ROOM_MARGIN * crate::chain::accuracy(body, edge))
}

/// An edge's rails at a corner: on each face (fin order) the rail's distance from the edge
/// at `x` along it from the vertex, `alpha + beta x`, and the round's radius at the vertex
/// (the default setback's scale).
struct Rails {
    faces: [FaceId; 2],
    line: [[f64; 2]; 2],
    radius: f64,
}

impl Rails {
    /// The rail on `face`.
    fn on(&self, face: FaceId) -> Option<[f64; 2]> {
        self.faces
            .iter()
            .zip(self.line)
            .find_map(|(f, l)| (*f == face).then_some(l))
    }
}

/// The rails of edge `e` at its end `v`, per face (fin order): a round's of `blended`
/// ([`rails_of`], at the wedge its faces' other edges at `v` span), zero for a sharp edge.
fn rails_at(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    blended: &[EdgeId],
    e: EdgeId,
    v: VertexId,
) -> Result<Rails, SetbackError> {
    let (_, faces) = away(body, e, v)?;
    if !blended.contains(&e) {
        return Ok(Rails {
            faces,
            line: [[0.0; 2]; 2],
            radius: 0.0,
        });
    }
    let ask = ask_of(plan, asks, e).ok_or(SetbackError::NoSize { edge: e })?;
    let mut w = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (slot, face) in w.iter_mut().zip(faces) {
        *slot = into_face(body, face, e, v)?;
    }
    let phi = fmath::acos(w[0].dot(w[1]).clamp(-1.0, 1.0));
    rails_of(body, e, v, ask, faces, phi)
}

/// The rails of round `e` (asked by `ask`) at its end `v`, between planes `faces` meeting
/// at the wedge `phi` (module docs): a size's setbacks at the wedge ([`Size::at_wedge`](crate::Size::at_wedge)),
/// constant along the line; a law's run linearly from its value at `v` to its value at the
/// edge's other end, where the law's piece on the edge is linear.
fn rails_of(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    ask: &BlendAsk,
    faces: [FaceId; 2],
    phi: f64,
) -> Result<Rails, SetbackError> {
    let size = |cause| SetbackError::Size { edge: e, cause };
    let Size::Law(law) = &ask.size else {
        let at = ask
            .size
            .at_wedge(e, faces, phi, ask.section)
            .map_err(size)?;
        let [d0, d1] = at.setbacks;
        return Ok(Rails {
            faces,
            line: [[d0, 0.0], [d1, 0.0]],
            radius: at.offsets[0].max(at.offsets[1]),
        });
    };
    let edge = body.edge(e).ok_or(SetbackError::NotLine { edge: e })?;
    let ends = edge.ends();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(SetbackError::NotLine { edge: e });
    };
    let [ta, tb] = [interval.min(), interval.max()];
    // the piece of the law on this edge, over its parameter
    let law = law.on(e, curve, [ta, tb], ends).map_err(size)?;
    // a polynomial in Bernstein form is linear where its values step evenly
    let vals = law.values();
    let (Some(&first), Some(&last)) = (vals.first(), vals.last()) else {
        return Err(SetbackError::LawNotLinear { edge: e });
    };
    let n = vals.len().saturating_sub(1).max(1) as f64;
    let tol = 1e-12 * vals.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let linear = vals
        .iter()
        .enumerate()
        .all(|(i, x)| (x - (first + (last - first) * i as f64 / n)).abs() <= tol);
    if !linear {
        return Err(SetbackError::LawNotLinear { edge: e });
    }
    let [p0, p1] = ends.map(|x| body.vertex(x).map(scx_brep::Vertex::point));
    let (Some(p0), Some(p1)) = (p0, p1) else {
        return Err(SetbackError::NotLine { edge: e });
    };
    let length = (p1 - p0).length();
    let (here, there) = if ends[0] == v {
        (law.at(ta), law.at(tb))
    } else {
        (law.at(tb), law.at(ta))
    };
    if !(here.is_finite() && here > 0.0 && length > 0.0) {
        return Err(size(SizeError::LawNotPositive { edge: e, low: here }));
    }
    // the rail and the radius are each a fixed multiple of the law's value at the wedge
    // (crate::size): a radius `r` lies `r cot(phi/2)` back; a chord width `w`, `w / 2 sin(phi/2)`
    if !(phi.is_finite() && phi > 0.0 && phi <= core::f64::consts::PI) {
        return Err(size(SizeError::NoWedge {
            edge: e,
            wedge: phi,
        }));
    }
    let half_tan = fmath::tan(0.5 * phi);
    let (k, kr) = match law.measure() {
        Measure::Radius => (1.0 / half_tan, 1.0),
        Measure::ChordWidth => {
            let k = 1.0 / (2.0 * fmath::sin(0.5 * phi));
            (k, k * half_tan)
        }
    };
    let slope = (there - here) / length * k;
    Ok(Rails {
        faces,
        line: [[here * k, slope]; 2],
        radius: here * kr,
    })
}

/// Why a built corner's closed form does not close.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CornerError {
    /// A face at the corner is not a cylinder on line rails, or ends there otherwise.
    NotCylinder {
        /// The round's edge.
        edge: EdgeId,
    },
    /// A face at a chamfer's corner is not a plane.
    NotPlane {
        /// The chamfer's edge.
        edge: EdgeId,
    },
    /// The faces at the corner are not the ones its route names.
    Faces,
    /// No ball of the rounds' radius touches the corner's three faces: their offsets do not
    /// meet by the vertex, or where they do is not proved (row `PF898`).
    NoBall,
    /// Whether one ball touches the corner's faces was not read: the query's own cause (row
    /// `PF9898`).
    BallUnread(BodyqError),
    /// The rounds' axes do not meet within the reach: their gap.
    AxesApart {
        /// The gap, in mm.
        gap: f64,
    },
    /// A rail does not cross the corner's plane, or crosses it outside its run.
    Trim {
        /// The round's edge.
        edge: EdgeId,
    },
    /// Two rounds turn so near straight that where their axes meet is not certified within
    /// the reach (row `BL39`): the sine of their turn and the bound on the meet's drift along
    /// them, in mm.
    NearStraight {
        /// The sine of the angle between the axes.
        sine: f64,
        /// The bound on the meet's drift along the axes, in mm.
        drift: f64,
    },
    /// Two rails that should end at one point do not: their gap.
    Apart {
        /// The gap, in mm.
        gap: f64,
    },
    /// On a support two faces share, a rail meets the other face at two distinct places as
    /// near the corner as each other (row `PF5981`): no clear winner at the vertex. The margin
    /// by which the nearer is nearer, at most the zone.
    Contenders {
        /// The margin, in mm (0 to the zone).
        margin: f64,
    },
    /// On a support two faces share, the rails' crossing refined from the meeting chosen
    /// nearest the corner favours another meeting (row `PF5981`): the signed margin
    /// `min |c - rival| - |c - chosen|`, at most the zone (negative where it is nearer a rival).
    Strayed {
        /// The signed margin, in mm.
        margin: f64,
    },
    /// The mitre found on the blend of `edge` ends where its rails end, but a turn of its closed
    /// rim away on the blend's surface (row `PF1992`).
    OffItsTurn {
        /// The blend's edge.
        edge: EdgeId,
    },
    /// The curve a law's corner ends the round of `edge` on runs past the round's other end, on
    /// an end face `past` closer to the corner than the balls there lean (row `PF8951`): what is
    /// left of the round between the two is not built.
    LawCornerPastEnd {
        /// The round's edge.
        edge: EdgeId,
        /// How far past the end face the curve runs, in mm.
        past: f64,
    },
    /// Between `from` and `to`, two places on the round's edge, the round of `edge` has nothing
    /// left at its middle: the curves it ends on there, at least one of them at a corner of the
    /// radius law, meet or cross (row `PF13656`). The two pieces beside it meet each
    /// other over the middle, a corner that is not built.
    LawCornersCross {
        /// The round's edge.
        edge: EdgeId,
        /// The law's corner, a place on the edge.
        from: Point3,
        /// The place on the edge where the piece ends the other way.
        to: Point3,
    },
    /// The ball's feet are not inside one open hemisphere.
    Wide,
    /// A rib or ball has no closed-form curve or surface.
    Shape,
    /// A rib has no closed-form pcurve.
    Pcurve(PcurveError),
    /// A rail on a ball's face runs through that face's pole, where it has no one pcurve (row
    /// `PF7287`).
    OverPole {
        /// The ball's centre.
        centre: Point3,
        /// The pole.
        pole: Point3,
        /// The rail's parameter there.
        at: f64,
    },
    /// A face at a turn of curved supports is not its blend's net (row `BL9n`).
    NotNet {
        /// The round's edge.
        edge: EdgeId,
    },
    /// The curve two chamfer faces meet in leaves one of them, a flat ring between two
    /// circles, before it is across (row `PF901`).
    Leaves {
        /// The chamfer's edge.
        edge: EdgeId,
    },
    /// The rib of a net round at a convex N x N corner on NURBS faces (row `PF6552`) is not
    /// proved to be one its round's own face meets tangent: within the approximation tolerance
    /// of the round's net (it is the round's own only at its ends, and leaves the net between
    /// them as the faces bend; a rib on the net all along is row `PF7054`), its normal within half of
    /// [`scx_make::G1_ANGLE`] of the field the corner's patch is made tangent to, the whole rib
    /// on the round and on one side of it.
    RibOffRound {
        /// The round's edge.
        edge: EdgeId,
    },
    /// A chamfer of a corner of both convexities runs beside a NURBS face not proved flat (row
    /// `PF7426`): it is cut to another size there than beside the face the net stands for (row
    /// `PF6008`), so the corner is not built until that is right.
    ChamferOnNet {
        /// The chamfer's edge.
        edge: EdgeId,
        /// The NURBS face.
        face: FaceId,
    },
    /// The general intersector refuses the two nets, or no branch joins the mitre's ends
    /// certified to the resolution's approximation tolerance (row `BL9n`).
    Trace(SsiError),
    /// Where a rail meets a face at the corner is not decided: the curve-surface intersector
    /// certifies no answer near the rail's parameter `t`
    /// ([`SurfaceError::Undecided`](scx_surface::SurfaceError::Undecided), row `PF6368`).
    MeetingUndecided {
        /// The rail's parameter there.
        t: f64,
    },
    /// The curve-surface intersector refuses a rail and a face at the corner for another
    /// cause: its name ([`SurfaceError::name`](scx_surface::SurfaceError::name), row `PF6368`;
    /// the name, not the error, which would put this enum past the size an error may have).
    MeetingRefused {
        /// The intersector's cause.
        cause: &'static str,
    },
    /// The mitre of a cylinder and a torus round on one plane support (row `BL54d`) is not
    /// fitted within half the resolutions approximation tolerance: the fits certified
    /// bound, in mm (infinite where the fit refused).
    Fit {
        /// The bound, in mm.
        bound: f64,
    },
    /// Two plane rounds in the tangent tee (row `PF1004`, [`analytic::tangent_tee`]) whose
    /// closed-form section is not answered within a sixteenth of the tolerance: the rounding
    /// of its control points is not bounded so, or its crossings with the faces' boxes are
    /// not isolated. The pin's march finds no curve there (`SurfIntFailure`).
    ///
    /// [`analytic::tangent_tee`]: scx_ssi::analytic::tangent_tee
    TeeUnanswered,
    /// Two plane rounds in the tangent tee (row `PF1004`) whose section holds not exactly one
    /// run from the side point to the shared rails' crossing between both rounds' rails: how
    /// many it holds.
    TeeRuns {
        /// The runs that qualify.
        runs: usize,
    },
    /// A Mixed corner (row `BL65`, [`CornerRoute::RailsCross`]) has no closed-form edges.
    Mixed(MixedError),
    /// Two circle-section rounds on one plane support whose section mitre is not proved (the
    /// pin's `section_mitre_curve` refusal, #23151): why.
    SectionMitre {
        /// Why the section mitre does not give the rib.
        reason: crate::turn::SectionMiss,
    },
    /// A Mixed corner's Coons patch, or a pcurve fitted on it, is not made within the
    /// resolution (row `BL65`).
    Patch,
    /// A stepped turn's analytic chamfer is cut by the net's curved side face, whose own
    /// surface must hold the cut's two ends, and an end lies off that face (the pin's
    /// `SplitEndSupportNotPlanar`, `curved_split_end_support`): decided before the cut.
    SplitEndOffSupport {
        /// The side face.
        face: FaceId,
    },
    /// The ball turning about a side edge is not proved to touch the shared face, a net, along
    /// the arc the turn is built with (row `PF7014`): the net leaves the arc, or its normal
    /// there leaves the side edge.
    ArcOffFloor {
        /// The shared face.
        face: FaceId,
    },
    /// A turn ending on the face between its side edges (row `PF1619`) is not that mitre:
    /// the pin's step.
    EndFace(crate::end_face::EndFaceStep),
    /// A side-face turn's small side rail (row `PF1631`) meets the large round past its run,
    /// on its side face's surface continued, and that surface is a net or procedural one
    /// whose continuation over the face's box grown by ten times the side-end gap (the pin's
    /// `extended_sides`, row `PF1726`) is refused ([`scx_surface::extend`]: a continued
    /// weight not positive, or a sweep with no exact continuation).
    SideCutOffFace {
        /// The side face.
        face: FaceId,
    },
    /// The rail of the blend on `edge`, on the face it shares with the other blend at the
    /// corner, ends before it reaches the other's (row `PF9477`): the corner has no crossing
    /// to be closed from.
    RailShort {
        /// The edge whose blend's rail it is.
        edge: EdgeId,
        /// Where that rail ends.
        end: Point3,
        /// The straight-line distance from there to the estimated crossing, in mm: no length
        /// along the rail, and the estimate may lie between two distinct feet.
        short: f64,
    },
    /// Two chamfers turned into each other at both ends, whose turns' crossings on a closed
    /// face lie past each other round it, or within the room their rails are read to (row `PF1992`,
    /// `turns_passed`): the strip they cut from it laps itself.
    TurnsPassed {
        /// The closed face.
        face: FaceId,
    },
    /// As [`Self::TurnsPassed`], but whether the turns pass each other is not settled: a turn on, the
    /// strip's rails stand so near that room that neither is shown (row `PF1992`).
    TurnsNotToldApart {
        /// The closed face.
        face: FaceId,
    },
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was set.
    Stopped,
    /// A foot the step needs was not read: its inversion failed for a cause other than the
    /// budget or a stop, which is not "no foot" (row `PF1555`).
    Foot(crate::Unread),
}

impl From<BodyqError> for CornerError {
    /// A corner's query: a spent budget and a stop as such, any other cause as the ball unread.
    fn from(e: BodyqError) -> Self {
        match e {
            BodyqError::Exhausted { limit } => Self::Exhausted(Exhausted { limit }),
            BodyqError::Cancelled => Self::Stopped,
            cause => Self::BallUnread(cause),
        }
    }
}

impl CornerError {
    /// The same refusal with the asked edge it names as `to` gives it: the edge of a body made for
    /// the blend as the picked edge it is a piece of.
    #[must_use]
    pub(crate) fn on(mut self, to: &dyn Fn(EdgeId) -> EdgeId) -> Self {
        if let Self::NotCylinder { edge, .. }
        | Self::NotPlane { edge, .. }
        | Self::Trim { edge, .. }
        | Self::OffItsTurn { edge, .. }
        | Self::LawCornerPastEnd { edge, .. }
        | Self::LawCornersCross { edge, .. }
        | Self::NotNet { edge, .. }
        | Self::Leaves { edge, .. }
        | Self::RibOffRound { edge, .. }
        | Self::ChamferOnNet { edge, .. }
        | Self::RailShort { edge, .. }
        | Self::Mixed(
            MixedError::NotClosedForm { edge }
            | MixedError::SeamNotNormal { edge }
            | MixedError::RailNotFlat { edge },
        ) = &mut self
        {
            *edge = to(*edge);
        }
        self
    }
}

impl fmt::Display for CornerError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotCylinder { .. } => write!(f, "the round of the edge is not a cylinder"),
            Self::NotPlane { .. } => write!(f, "the chamfer of the edge is not a plane"),
            Self::Faces => write!(f, "the faces at the corner are not its route's"),
            Self::NoBall => f.write_str("no ball touches the corner's three faces"),
            Self::BallUnread(cause) => write!(
                f,
                "whether one ball touches the corner's faces could not be read: {cause}"
            ),
            Self::AxesApart { gap } => write!(f, "the rounds' axes pass {gap} mm apart"),
            Self::Trim { .. } => write!(f, "a rail of the edge does not cross the corner"),
            Self::NearStraight { sine, drift } => write!(
                f,
                "the rounds turn by a sine of {sine:e}: their meet may drift {drift:e} mm along them"
            ),
            Self::Apart { gap } => write!(f, "two rail ends are {gap} mm apart"),
            Self::Contenders { margin } => write!(
                f,
                "no clear winner at the vertex: a rail meets the face at two places whose distances \
                 from the corner differ by {margin} mm"
            ),
            Self::Strayed { margin } => write!(
                f,
                "the refined crossing favours another meeting: its signed margin for the one \
                 chosen is {margin} mm"
            ),
            Self::LawCornerPastEnd { past, .. } => write!(
                f,
                "the radius law has a corner so near the round's end that the ball there reaches \
                 {past} mm past the end face"
            ),
            Self::LawCornersCross { from, to, .. } => write!(
                f,
                "the radius changes its slope at ({}, {}, {}) so near ({}, {}, {}) that the \
                 round between the two ends on curves that cross",
                from.x, from.y, from.z, to.x, to.y, to.z
            ),
            Self::Wide => write!(f, "the ball's feet span a hemisphere"),
            Self::Shape => write!(f, "a rib or ball has no closed form"),
            Self::Pcurve(c) => write!(f, "a rib has no closed-form pcurve: {c}"),
            Self::OverPole { .. } => write!(f, "a rail runs through a pole of a ball's face"),
            Self::NotNet { .. } => write!(f, "the face of the edge is not a net"),
            Self::OffItsTurn { .. } => f.write_str(
                "the mitre was found on another turn of the closed rim than the rails (row PF1992)",
            ),
            Self::Leaves { .. } => write!(
                f,
                "the mitre of two chamfers leaves the face of the edge between its ends"
            ),
            Self::RibOffRound { .. } => write!(
                f,
                "the corner's rib is not proved to follow its round's own face"
            ),
            Self::ChamferOnNet { .. } => write!(
                f,
                "a chamfer beside a curved NURBS face meets one of the other convexity: \
                 its size there is not held yet"
            ),
            Self::Trace(c) => write!(f, "the mitre of two nets is not traced: {c}"),
            Self::MeetingUndecided { t } => write!(
                f,
                "where a rail meets the face at the corner is not decided near its parameter {t}"
            ),
            Self::MeetingRefused { cause } => {
                write!(f, "a rail is not met with the face at the corner: {cause}")
            }
            Self::Fit { bound } => write!(
                f,
                "the mitre of two rounds is fitted only within {bound:e} mm"
            ),
            Self::TeeUnanswered => {
                f.write_str("the section of the two rounds is not answered in closed form")
            }
            Self::SectionMitre { reason } => {
                write!(
                    f,
                    "the section mitre of the two rounds is not proved: {}",
                    match reason {
                        crate::turn::SectionMiss::NoEnds => "its stations miss the ends",
                        crate::turn::SectionMiss::NoStation => "a station does not settle",
                        crate::turn::SectionMiss::Grazes => {
                            "the rails' crossing does not settle: they graze, and the Join over \
                             the gap (row PF1613) is not built"
                        }
                        crate::turn::SectionMiss::NotProved => "its rib is not proved on both nets",
                    }
                )
            }
            Self::TeeRuns { runs } => write!(
                f,
                "the section of the two rounds holds {runs} runs between their ends, not one"
            ),
            Self::Mixed(c) => write!(f, "the Mixed corner has no closed-form edges: {c}"),
            Self::Patch => write!(f, "the Mixed corner's patch or a pcurve on it is not made"),
            Self::ArcOffFloor { .. } => {
                f.write_str("the turning ball is not proved to touch the shared face along its arc")
            }
            Self::SplitEndOffSupport { .. } => {
                f.write_str("an end of the chamfer's cut lies off its curved side face")
            }
            Self::EndFace(step) => write!(f, "the turn ending on its end face: {step}"),
            Self::SideCutOffFace { .. } => {
                f.write_str("the side-face turn's cut starts off the side face (row PF1631)")
            }
            Self::RailShort { end, short, .. } => write!(
                f,
                "the blend's rail on the face the two share ends at ({}, {}, {}), before it crosses \
                 the other blend's: {short} mm in a straight line from the estimated crossing \
                 (row PF9477)",
                end.x, end.y, end.z
            ),
            Self::TurnsPassed { .. } => f.write_str(
                "the turns at the two ends of the chamfers pass each other round their closed \
                 face (row PF1992)",
            ),
            Self::TurnsNotToldApart { .. } => f.write_str(
                "whether the turns at the two ends of the chamfers pass each other round their \
                 closed face is open: they come too near to tell (row PF1992)",
            ),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "stopped"),
            Self::Foot(cause) => write!(f, "{cause} (row PF1555)"),
        }
    }
}

impl std::error::Error for CornerError {}

/// A face the corner adds: its surface and its loop of the corner's ribs, by slot, each with
/// its pcurve on the face.
pub(crate) struct CornerFace {
    pub(crate) vertex: VertexId,
    pub(crate) surface: Surface,
    pub(crate) ribs: Vec<(usize, Curve2)>,
    /// The blend face (chain, run, end) it sits beside.
    pub(crate) like: (usize, usize, usize),
    /// Where it reads its sides from.
    pub(crate) sides: SidesFrom,
    /// New edges it meets a support face on (a suitcase's top circle, a split apex's ridge
    /// lines), in the loop's gap there between two rails' ends.
    pub(crate) contacts: Vec<Contact>,
    /// Ribs it shares with another face of the same corner (a split apex's sphere ends of
    /// its ridge round, row `BL29c`), by slot: made by the first face that names them.
    pub(crate) seams: Vec<Seam>,
    /// Whether the loop passes its surface's pole where two of its ribs meet (a swept turn's
    /// horn torus, row `PT8b`): a collapsed edge there, its use the pole's line in uv.
    pub(crate) pole: bool,
}

/// Where a corner face reads its sides from: where its normal agrees with a neighbour's, or as
/// its maker states.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SidesFrom {
    /// The blend face `like` across its rib there.
    Rib,
    /// The support face of its first contact, across that contact.
    Contact,
    /// That support face, with whether the two surfaces' normals leave the solid alike there:
    /// for two planes that may meet at any angle, where agreeing normals say nothing.
    Stated {
        /// Whether they do.
        alike: bool,
    },
    /// The blend face `like`, which it need not meet along an edge, with whether the two
    /// surfaces' normals leave the solid alike (row `PF11513`: at a point both pass through).
    Like {
        /// Whether they do.
        alike: bool,
    },
}

/// A rib between two faces of one corner, at `slot` past its rounds' slots: its curve over
/// `over`.
pub(crate) struct Seam {
    pub(crate) slot: usize,
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
}

/// A corner face's new edge on a support face: its curve over `over`, and its pcurves on
/// the corner face and on the support.
pub(crate) struct Contact {
    pub(crate) face: FaceId,
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
    pub(crate) on_corner: Curve2,
    pub(crate) on_face: Curve2,
    /// How far `on_face`'s image stands from the curve, proved over all of it; `None` where
    /// its maker states nothing (a closed form of the curve itself).
    pub(crate) on_face_stands: Option<Length>,
}

/// A face end at the corner: chain, run, end.
pub(crate) type At = (usize, usize, usize);

/// The face ends at vertex `v`, in chain and run order.
pub(crate) fn ends_at(all: &[Vec<BlendFace>], v: VertexId) -> Vec<At> {
    let mut out = Vec::new();
    for (c, faces) in all.iter().enumerate() {
        for (r, f) in faces.iter().enumerate() {
            for (k, end) in f.ends.iter().enumerate() {
                if matches!(end, FaceEnd::Corner { vertex } if *vertex == v) {
                    out.push((c, r, k));
                }
            }
        }
    }
    out
}

pub(crate) fn face_at(all: &mut [Vec<BlendFace>], at: At) -> Result<&mut BlendFace, CornerError> {
    all.get_mut(at.0)
        .and_then(|f| f.get_mut(at.1))
        .ok_or(CornerError::Faces)
}

/// The cylinder of a face, and its axis direction toward its end `k`.
pub(crate) fn axis(f: &BlendFace, k: usize) -> Result<(scx_surface::Cylinder, Vec3), CornerError> {
    let bad = CornerError::NotCylinder { edge: f.lead() };
    let Some(ExactRound::Cylinder(c)) = f.exact else {
        return Err(bad);
    };
    let rail = &f.rails[0];
    let Curve::Line(l) = &rail.curve else {
        return Err(bad);
    };
    let (lo, hi) = (rail.over.min(), rail.over.max());
    let toward = if k == 0 {
        l.point(lo) - l.point(hi)
    } else {
        l.point(hi) - l.point(lo)
    };
    let z = c.frame().z().as_vec();
    Ok((c, if toward.dot(z) >= 0.0 { z } else { -z }))
}

/// The point nearest the lines `(o_i, z_i)` (unit `z_i`) in least squares, and its largest
/// distance from one of them.
fn meet(lines: &[(Point3, Vec3)]) -> Option<(Point3, f64)> {
    // sum (I - z z^T) c = sum (I - z z^T) o, M symmetric: its columns are its rows
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let (mut c0, mut c1, mut c2, mut rhs) = (zero, zero, zero, zero);
    for (o, z) in lines {
        let o = *o - Point3::ORIGIN;
        c0 = c0 + Vec3::new(1.0, 0.0, 0.0) - *z * z.x;
        c1 = c1 + Vec3::new(0.0, 1.0, 0.0) - *z * z.y;
        c2 = c2 + Vec3::new(0.0, 0.0, 1.0) - *z * z.z;
        rhs = rhs + o - *z * z.dot(o);
    }
    // Cramer's rule by triple products
    let d = c0.dot(c1.cross(c2));
    if !(d.abs() > 1e-12) {
        return None;
    }
    let p = Point3::new(
        rhs.dot(c1.cross(c2)) / d,
        c0.dot(rhs.cross(c2)) / d,
        c0.dot(c1.cross(rhs)) / d,
    );
    let gap = lines
        .iter()
        .map(|(o, z)| {
            let w = p - *o;
            (w - *z * w.dot(*z)).length()
        })
        .fold(0.0, f64::max);
    Some((p, gap))
}

/// Where two lines meet near a corner ([`meet_two`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Meet {
    /// The midpoint of the lines' closest points.
    pub(crate) point: Point3,
    /// The distance between those points.
    pub(crate) gap: f64,
    /// The sine of the angle between the lines.
    pub(crate) sine: f64,
    /// A bound on how far along the lines `point` may stand from the exact meet: the gap and
    /// the rounding of the inputs' scale, over the sine.
    pub(crate) drift: f64,
    /// The rounding's part of `drift`: how far the lines' closest points themselves may stand
    /// from the exact ones.
    pub(crate) unplaced: f64,
}

/// The meet of two lines `(o_i, z_i)` (unit `z_i`) near point `near` (row BL39). Each line's
/// origin is first moved to its foot of `near`, so the solve works on the short vector
/// between the feet; the closest points then follow in closed form with one division by the
/// squared sine, an error of order the rounding over the sine. (The normal equations of
/// [`meet`] square that: their determinant is `2 sin² θ`, which at a near-straight turn loses
/// the meet's place along the axes by millimetres.)
pub(crate) fn meet_two(near: Point3, [(oa, za), (ob, zb)]: [(Point3, Vec3); 2]) -> Option<Meet> {
    let pa = oa + za * za.dot(near - oa);
    let pb = ob + zb * zb.dot(near - ob);
    let c = za.cross(zb);
    let s2 = c.dot(c);
    if !(s2 > 0.0) {
        return None;
    }
    let w = pb - pa;
    let ta = w.cross(zb).dot(c) / s2;
    let tb = w.cross(za).dot(c) / s2;
    let (qa, qb) = (pa + za * ta, pb + zb * tb);
    let gap = (qb - qa).length();
    let point = qa + (qb - qa) * 0.5;
    let sine = s2.sqrt();
    let scale = (near - Point3::ORIGIN).length() + w.length() + ta.abs().max(tb.abs());
    let rounding = 8.0 * f64::EPSILON * scale;
    Some(Meet {
        point,
        gap,
        sine,
        drift: (gap + rounding) / sine,
        unplaced: rounding / sine,
    })
}

/// Moves rail end `k` of `rail` (a line, by the spine parameter) to where it crosses the
/// plane through `q` normal to `n`, and rebuilds its pcurves there. A Gⁿ round's rail on a
/// straight spine (its net's row, a closed-form NURBS curve by the spine parameter, row
/// `PF2327`) crosses it where [`station_on`] finds, on the rail itself run at its proved
/// straight rate ([`straight_rate`]), within the body's zone.
#[allow(clippy::too_many_arguments)]
pub(crate) fn trim_rail(
    body: &Brep,
    surface: &Surface,
    rail: &mut FaceRail,
    k: usize,
    q: Point3,
    n: Vec3,
    res: Resolution,
    edge: EdgeId,
) -> Result<Point3, CornerError> {
    let t = rail_station(rail, k, (q, n), res, edge)?;
    trim_rail_at(body, surface, rail, k, t, res, edge)
}

/// The spine parameter where [`trim_rail`] ends `rail`, which stays as it is.
fn rail_station(
    rail: &FaceRail,
    k: usize,
    (q, n): (Point3, Vec3),
    res: Resolution,
    edge: EdgeId,
) -> Result<f64, CornerError> {
    let bad = CornerError::Trim { edge };
    if !rail.closed_form {
        return Err(bad);
    }
    match &rail.curve {
        Curve::Line(l) => {
            let along = n.dot(l.direction());
            if !(along.abs() > 1e-12) {
                return Err(bad);
            }
            Ok(n.dot(q - l.origin()) / along)
        }
        Curve::Nurbs(_) => {
            let tol = res.zone().mm();
            let rate = straight_rate(&rail.curve, rail.over, tol).ok_or(bad)?;
            if !(n.dot(rate).abs() > 1e-12) {
                return Err(bad);
            }
            let t0 = if k == 0 {
                rail.over.min()
            } else {
                rail.over.max()
            };
            station_on(|t| rail.curve.point(t), (q, n), t0, rate, tol).ok_or(bad)
        }
        _ => Err(bad),
    }
}

/// Moves rail end `k` of line, circle or NURBS rail `rail` to spine parameter `t` (a
/// circle past its run as well, in the period of its run), and rebuilds its
/// pcurves there ([`retrim`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn trim_rail_at(
    body: &Brep,
    surface: &Surface,
    rail: &mut FaceRail,
    k: usize,
    t: f64,
    res: Resolution,
    edge: EdgeId,
) -> Result<Point3, CornerError> {
    let bad = CornerError::Trim { edge };
    if !rail.closed_form
        || !matches!(
            rail.curve,
            Curve::Line(_) | Curve::Circle(_) | Curve::Nurbs(_)
        )
    {
        return Err(bad);
    }
    retrim(body, surface, rail, k, t, res, edge)?;
    Ok(rail.curve.point(t))
}

/// Moves end `k` of `rail` to spine parameter `t` and rebuilds its closed-form pcurves on
/// the blend's `surface` (on the rail's own turn, [`crate::turn::on_own_turn`]) and its support
/// there; a pcurve that is not a closed form (on a net, or a traced rail on the support) is
/// kept, by the same parameter, and the run of a NURBS rail may then only shorten (row `PF1717`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn retrim(
    body: &Brep,
    surface: &Surface,
    rail: &mut FaceRail,
    k: usize,
    t: f64,
    res: Resolution,
    edge: EdgeId,
) -> Result<(), CornerError> {
    let bad = CornerError::Trim { edge };
    let over = if k == 0 {
        Extent1d::new(t, rail.over.max())
    } else {
        Extent1d::new(rail.over.min(), t)
    }
    .filter(|x| x.length() > 0.0)
    .ok_or(bad)?;
    let support = body.face(rail.face).ok_or(bad)?.surface();
    // a NURBS rail (a net round's) keeps the pcurves that are not closed forms, which are by
    // the same parameter (the line `v = const` on a net, the traced rail on the support):
    // the trim only shortens its run
    let nurbs = matches!(rail.curve, Curve::Nurbs(_));
    let net = matches!(surface, Surface::Procedural(_) | Surface::Nurbs(_));
    if nurbs && !over.is_contained_by(&rail.over, 0.0) {
        return Err(bad);
    }
    if !(nurbs && net) {
        // on the turn the face's other rail is on (row PF12246): with the top of a slot rounded too,
        // its upright's rail came back a turn away, and the mitre at the upright's foot was looked
        // for in a box round the other way
        rail.on_blend = crate::turn::on_own_turn(rail, surface, over, res)?;
    }
    if !nurbs || rail.closed_form {
        rail.on_support = pcurve_of(&rail.curve, support, over, res)
            .map_err(|e| over_pole(support, &rail.curve, res, e))?;
    }
    rail.over = over;
    Ok(())
}

/// The rib of `curve` over `over` on blend face `f`.
pub(crate) fn rib_on(
    f: &BlendFace,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
) -> Result<Rib, CornerError> {
    Ok(Rib {
        grown: None,
        curve: curve.clone(),
        over,
        on_blend: pcurve_of(curve, &f.surface, over, res).map_err(CornerError::Pcurve)?,
        on_face: None,
        sampled: None,
        stands: None,
        standoff: None,
        corner: None,
    })
}

/// The arc `[s, s + d]` of a closed curve from parameter `a` to `b` the short way, `d < π`.
pub(crate) fn short_arc(a: f64, b: f64) -> Option<Extent1d> {
    let d = (b - a).rem_euclid(TAU);
    let (s, d) = if d <= core::f64::consts::PI {
        (a, d)
    } else {
        (b, TAU - d)
    };
    Extent1d::new(s, s + d).filter(|x| x.length() > 0.0)
}

/// Whether faces `[a, b]` share a support that is not a plane (row `NP1`).
fn curved_shared(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    [a, b]: [At; 2],
) -> Result<bool, CornerError> {
    let on_b: Vec<FaceId> = face_at(all, b)?.rails.iter().map(|r| r.face).collect();
    Ok(face_at(all, a)?
        .rails
        .iter()
        .find(|r| on_b.contains(&r.face))
        .and_then(|r| body.face(r.face))
        .is_some_and(|f| !matches!(f.surface(), Surface::Plane(_))))
}

/// Whether faces `[a, b]` have a rail on one support face, and it is a plane.
fn plane_shared(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    [a, b]: [At; 2],
) -> Result<bool, CornerError> {
    let on_b: Vec<FaceId> = face_at(all, b)?.rails.iter().map(|r| r.face).collect();
    Ok(face_at(all, a)?
        .rails
        .iter()
        .find(|r| on_b.contains(&r.face))
        .and_then(|r| body.face(r.face))
        .is_some_and(|f| matches!(f.surface(), Surface::Plane(_))))
}

/// Whether faces `[a, b]` have a rail on one support face.
fn shares_support(all: &mut [Vec<BlendFace>], [a, b]: [At; 2]) -> Result<bool, CornerError> {
    let on_a: Vec<FaceId> = face_at(all, a)?.rails.iter().map(|r| r.face).collect();
    Ok(face_at(all, b)?
        .rails
        .iter()
        .any(|r| on_a.contains(&r.face)))
}

/// Solves a mitre at `v`: trims both rounds' rails at their bisector plane and ends both on
/// the one ellipse they meet in there; two plane rounds of unequal radii on one support,
/// whose axes pass apart, on their intersection ([`crate::turn::exact_mitre`], row `PF933`).
/// Answers the proofs owed where two nets' mitre is the march's after the intersector declined
/// ([`crate::turn::net_mitre`], [`Owed::ScxRetry`], RD48) or the intersector's own answer owes
/// them ([`scx_ssi::general::Traced::debts`]), for the caller to note on its operation; none
/// otherwise.
#[allow(clippy::too_many_arguments)]
pub(crate) fn mitre(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    proofs: Proofs,
) -> Result<Vec<Owed>, CornerError> {
    // row PF5210: the smooth splits of the support the two rounds share, read as one support
    let seams = plan.corner(v).map_or(&[][..], Corner::turn_seams);
    let slight = plan.corner(v).is_some_and(Corner::slight);
    let at = ends_at(all, v);
    let [a, b] = at.as_slice() else {
        return Err(CornerError::Faces);
    };
    let (a, b) = (*a, *b);
    // a turn ending on the face between its two side edges (row `PF1619`)
    let edges = [
        face_at(all, a)?.at_vertex(body, v),
        face_at(all, b)?.at_vertex(body, v),
    ];
    if let Some(ring) = crate::end_face::ring(body, v, edges) {
        return crate::end_face::mitre(body, all, v, [a, b], &ring, reach, res, budget, stop)
            .map(|()| Vec::new());
    }
    if let (Some(pa), Some(pb)) = (plane_of(face_at(all, a)?), plane_of(face_at(all, b)?)) {
        return chord_mitre(body, all, v, [a, b], [pa, pb], reach, res).map(|()| Vec::new());
    }
    // two nets (chamfers or chords on curved supports, row `BL9n`); two that share no
    // support, stepped (row `PF1192` a, the pin's `calc_rail_limited_fillet_pair`)
    if face_at(all, a)?.exact.is_none() && face_at(all, b)?.exact.is_none() {
        // on one plane support, the side rails of two rounds close within the pin's corner
        // tolerance: its concave corner keeps them on one vertex (row `PF4528`; chords and
        // chamfers keep the bevel-gap patch, `turn::Sides::merged`)
        let plane = plane_shared(body, all, [a, b])?;
        let rounds = crate::turn::circle_section(face_at(all, a)?)
            && crate::turn::circle_section(face_at(all, b)?);
        let within = if plane && rounds {
            reach.max(crate::turn::corner_tol(body, edges))
        } else {
            reach
        };
        // apart where their side rails cross the side edge apart (the pin's
        // `adjust_topology_nx2`, [`crate::turn::side_ends_on_edge`])
        let ([xa, xb], _) =
            crate::turn::side_ends_on_edge(body, v, seams, all, [a, b], reach, budget, stop)?;
        let apart = !((xa - xb).length() <= within);
        // on one plane support, their side rails leaving apart: the pin's concave corner
        // with its bevel-gap patch (row `PF4342`, #31415), as a round and a net's (row
        // `PF1144`); on a curved support the same where the vertex has the two rounded edges
        // and one sharp edge and the support's corner between the two is concave, the pin's
        // own test for that route (`adjust_topology_nx2`, `blend/fillet_corner/p3.rs`, the
        // fork's WR-644; row `PF5738`)
        if apart && (plane || concave_support_corner(body, plan, all, v, [a, b], budget, stop)?) {
            return crate::turn::net_side_turn(
                body,
                all,
                v,
                seams,
                [a, b],
                reach,
                res,
                budget,
                stop,
                proofs,
            );
        }
        if (crate::turn::share_no_support(all, [a, b])?
            && !crate::turn::split_shared(body, seams, all, [a, b])?)
            || apart
        {
            return crate::turn::stepped_mitre(
                body,
                plan,
                all,
                v,
                [a, b],
                reach,
                res,
                budget,
                stop,
                proofs,
            )
            .map(|()| Vec::new());
        }
        return crate::turn::net_mitre(
            body,
            all,
            v,
            seams,
            [a, b],
            (reach, within),
            slight,
            res,
            budget,
            stop,
            proofs,
        );
    }
    // a cylinder round and a spindle band on one plane support, their side rails leaving at
    // one point (row `PF3164`, the pin's #17511): the band's face is its net (row
    // `PF1080b`) but its round is the spindle torus's apple, so the turn is `BL54d`'s
    if crate::turn::cylinder_and_spindle(all, [a, b])?
        && plane_shared(body, all, [a, b])?
        && let Ok([xa, xb]) = crate::turn::side_ends(body, v, seams, all, [a, b])
        && (xa - xb).length() <= reach
    {
        return crate::turn::plane_mitre(body, all, v, [a, b], reach, res, budget, stop)
            .map(|()| Vec::new());
    }
    // an analytic chamfer and a net: met on the analytic one's surface where their side
    // rails leave at one point (SolidCraft #19691), else stepped where they share no
    // support or their rails reach the sharp edge apart (rows `PF528`, `PF962`)
    if face_at(all, a)?.exact.is_none() != face_at(all, b)?.exact.is_none() {
        if let Ok([xa, xb]) = crate::turn::side_ends(body, v, seams, all, [a, b])
            && (xa - xb).length() <= reach
        {
            return crate::turn::net_mitre(
                body,
                all,
                v,
                seams,
                [a, b],
                (reach, reach),
                slight,
                res,
                budget,
                stop,
                proofs,
            );
        }
        // a cylinder or torus round and a net round on one support, their side rails leaving
        // apart: the pin's side-face turn (rows `PF1144`, `PF1631`); so too an analytic
        // chamfer and a held chamfer's net on one plane support (row `PF5596`), and on a curved
        // one at its concave corner, as two nets there (rows `PF5738`, `PF10810`: a window's
        // rims on a tapered bore)
        if (crate::turn::round_and_net(all, [a, b])? && shares_support(all, [a, b])?)
            || (crate::turn::chamfer_and_net(all, [a, b])?
                && (plane_shared(body, all, [a, b])?
                    || concave_support_corner(body, plan, all, v, [a, b], budget, stop)?))
        {
            return crate::turn::net_side_turn(
                body,
                all,
                v,
                seams,
                [a, b],
                reach,
                res,
                budget,
                stop,
                proofs,
            );
        }
        return crate::turn::stepped_mitre(
            body,
            plan,
            all,
            v,
            [a, b],
            reach,
            res,
            budget,
            stop,
            proofs,
        )
        .map(|()| Vec::new());
    }
    // two analytic chamfers, or two analytic rounds on one curved support (rows `PF901`,
    // `NP1`), or two tori on one plane support (row `PF1595`, [`crate::turn::exact_turn`])
    if let (Some(ea), Some(eb)) = (
        face_at(all, a)?.exact.clone(),
        face_at(all, b)?.exact.clone(),
    ) && (crate::turn::chamfered([&ea, &eb])
        || curved_shared(body, all, [a, b])?
        || (matches!((&ea, &eb), (ExactRound::Torus(_), ExactRound::Torus(_)))
            && plane_shared(body, all, [a, b])?))
    {
        return crate::turn::exact_mitre(body, all, v, [a, b], reach, res, budget, stop)
            .map(|owed| owed.into_iter().collect());
    }
    // a cylinder and a torus on one plane support (row `BL54d`); where their side rails
    // leave apart, the torus cut by the cylinder's side face ([`crate::turn::exact_turn`])
    if matches!(
        (
            face_at(all, a)?.exact.clone(),
            face_at(all, b)?.exact.clone()
        ),
        (Some(ExactRound::Cylinder(_)), Some(ExactRound::Torus(_)))
            | (Some(ExactRound::Torus(_)), Some(ExactRound::Cylinder(_)))
    ) {
        if let Ok([xa, xb]) = crate::turn::side_ends(body, v, seams, all, [a, b])
            && !((xa - xb).length() <= reach)
        {
            return crate::turn::exact_mitre(body, all, v, [a, b], reach, res, budget, stop)
                .map(|owed| owed.into_iter().collect());
        }
        return crate::turn::plane_mitre(body, all, v, [a, b], reach, res, budget, stop)
            .map(|()| Vec::new());
    }
    let (ca, ua) = axis(face_at(all, a)?, a.2)?;
    let (cb, ub) = axis(face_at(all, b)?, b.2)?;
    let r = ca.radius().mm();
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let two = meet_two(
        vertex,
        [(ca.frame().origin(), ua), (cb.frame().origin(), ub)],
    )
    .ok_or(CornerError::AxesApart { gap: f64::INFINITY })?;
    let (m, gap) = (two.point, two.gap);
    // the axes pass apart, by unlike walls either side of a crossed turn, far enough to move
    // the seam off the mitre plane: the rounds meet in their own section. Axes no further apart
    // than twice the tolerance are refused below: the intersector cuts the section at a
    // parameter line of each cylinder, those two lie the axes' gap apart along it, and a piece
    // that short may be left with a bend the body check finds (PF10238)
    if !(two.drift <= reach)
        && gap > 2.0 * res.approx().mm()
        && two.unplaced <= reach
        && ca.radius() == cb.radius()
        && !shares_support(all, [a, b])?
        && crossed_skew(
            body,
            all,
            v,
            [a, b],
            [(ca, ua), (cb, ub)],
            reach,
            res,
            budget,
            stop,
        )?
    {
        return Ok(Vec::new());
    }
    // The reach identifies a shared corner. The ellipse also has to
    // fit both cylinders to the pcurve tolerance. Its axes meet at m,
    // halfway between the closest points, and it uses the first radius.
    // On the second cylinder the radial error can therefore be as
    // large as half the axis separation plus the radius difference.
    let ellipse_error = 0.5 * gap + (r - cb.radius().mm()).abs();
    if !(gap <= reach) || (ellipse_error > res.approx().mm() && plane_shared(body, all, [a, b])?) {
        // two rounds of unequal radii on one plane support (row `PF933`): their axes pass
        // apart and they meet in a quartic, not an ellipse; the pin's mitre, the two
        // surfaces' intersection
        if shares_support(all, [a, b])? {
            return crate::turn::exact_mitre(body, all, v, [a, b], reach, res, budget, stop)
                .map(|owed| owed.into_iter().collect());
        }
        return Err(CornerError::AxesApart { gap });
    }
    // a turn so near straight that the meet's place along the axes is not certified within
    // the reach (row BL39): refused by name, never built with its ends apart
    if !(two.drift <= reach) {
        return Err(CornerError::NearStraight {
            sine: two.sine,
            drift: two.drift,
        });
    }
    let n = (ua - ub).normalized().ok_or(CornerError::Shape)?.as_vec();
    // where the four rails meet the mitre plane; the two on the shared support must meet, and
    // the other two (or, where they end apart beside a sharp edge, the side face's turn, row `BL64a`)
    let (on_a, on_b) = (
        stations(all, a, (m, n), res)?,
        stations(all, b, (m, n), res)?,
    );
    // the ellipse: centre m, semi-axis r / |u.n| along u's part in the plane, r across
    let ellipse = || plane_cut(m, n, ua, r, ca.frame().x().as_vec());
    let Some((shared, side)) = by_support(on_a, on_b) else {
        // no shared support: a crossed turn (row `PF35`), each rail meeting the other
        // round's across one of the corner's two other edges; where a pair reaches its sharp
        // edge apart, the pin's split end (`calc_rail_limited_fillet_pair`, [`crossed_apart`])
        let ([a0, a1], [b0, b1]) = (on_a, on_b);
        let apart = |p: Station, q: Station| (p.at - q.at).length();
        let pairs = if apart(a0, b0) + apart(a1, b1) <= apart(a0, b1) + apart(a1, b0) {
            [[a0, b0], [a1, b1]]
        } else {
            [[a0, b1], [a1, b0]]
        };
        return crossed_apart(
            body,
            all,
            v,
            [a, b],
            pairs,
            [(ca, ua), (cb, ub)],
            &ellipse()?,
            reach,
            res,
            budget,
            stop,
        )
        .map(|()| Vec::new());
    };
    let ([c, cb_at], [sa, sb]) = (shared, side);
    let gap = (c.at - cb_at.at).length();
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    end_rail(body, all, a, c, res)?;
    end_rail(body, all, b, cb_at, res)?;
    let ellipse = ellipse()?;
    let side_gap = (sa.at - sb.at).length();
    if !(side_gap <= reach) {
        return side_turn(
            body,
            all,
            v,
            [a, b],
            side,
            [(ca, ua), (cb, ub)],
            &ellipse,
            c.at,
            side_gap,
            reach,
            res,
            budget,
            stop,
        )
        .map(|()| Vec::new());
    }
    end_rail(body, all, a, sa, res)?;
    end_rail(body, all, b, sb, res)?;
    ends_rounded(all, v, [a, b], &ellipse, c.at, sa.at, res).map(|()| Vec::new())
}

/// A crossed turn of two equal plane rounds (row `PF35`), each rail of `a` meeting a rail of
/// `b` across one of the corner's two other edges, by `pairs` (rail of `a`, rail of `b`), where
/// they meet the mitre plane. Where both pairs
/// meet, the rounds end on the mitre ellipse between them. Where a pair reaches its sharp edge
/// apart (both supports bend there, the pin's #19144), its split end is the pin's
/// `calc_rail_limited_fillet_pair` (`fillet_geom/p5.rs`): the rail nearer the other pair
/// along the mitre (the shallower round's) ends where it meets the other round, on the
/// ellipse, and the deeper round runs on to the shallower one's side face and is cut by it
/// ([`deep_cut`], as [`side_turn`] cuts one side). The mitre runs between the two ends. A
/// round deeper beside both edges ends on its two cuts and the mitre between
/// ([`FaceEnd::SideCuts`]); deeper beside one, on the mitre and that cut
/// ([`FaceEnd::SideCut`]); else on the mitre alone. The pin marches the two rounds' seam
/// (`srf_srf_intersection`); here it is the ellipse they meet in, exact.
///
/// # Errors
///
/// Those of [`deep_cut`] and [`rib_on`]; [`CornerError::Faces`] where a rail is missing;
/// [`CornerError::Shape`] where the mitre's arc between its ends is not found.
#[allow(clippy::too_many_arguments)]
fn crossed_apart(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    pairs: [[Station; 2]; 2],
    axes: [(scx_surface::Cylinder, Vec3); 2],
    ellipse: &PlaneCut,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let [[p0, q0], [p1, q1]] = pairs.map(|pair| pair.map(|s| s.at));
    let apart = |p: Point3, q: Point3| !((p - q).length() <= reach);
    let gaps = [apart(p0, q0), apart(p1, q1)];
    // each pair's inner end, the one nearer the other pair along the mitre: of the four
    // pairings of a pair's points, the shortest arc (a met pair's two points are one)
    let span = |x: Point3, y: Point3| ellipse.arc(x, y).map_or(f64::INFINITY, |o| o.length());
    let mut best: Option<(f64, [usize; 2])> = None;
    for k0 in 0..2 {
        for k1 in 0..2 {
            let x = if k0 == 0 { p0 } else { q0 };
            let y = if k1 == 0 { p1 } else { q1 };
            let l = span(x, y);
            if best.is_none_or(|(b, _)| l < b) {
                best = Some((l, [k0, k1]));
            }
        }
    }
    let Some((_, inner)) = best else {
        return Err(CornerError::Shape);
    };
    let at = |k: usize, which: usize| match (k, which) {
        (0, 0) => p0,
        (0, _) => q0,
        (_, 0) => p1,
        _ => q1,
    };
    let (x0, x1) = (at(0, inner[0]), at(1, inner[1]));
    let mut cut: [Option<SideRib>; 2] = [None, None];
    for (k, (slot, [i, j])) in cut.iter_mut().zip(pairs).enumerate() {
        if !gaps.get(k).copied().unwrap_or(false) {
            end_rail(body, all, a, i, res)?;
            end_rail(body, all, b, j, res)?;
            continue;
        }
        let ik = inner.get(k).copied().ok_or(CornerError::Faces)?;
        // the inner point is the shallower round's; the other round is the deeper
        let (deep, shallow, far, near, d) = if ik == 0 {
            (b, a, j, i, 1)
        } else {
            (a, b, i, j, 0)
        };
        end_rail(body, all, shallow, near, res)?;
        let axis = axes.get(d).copied().ok_or(CornerError::Faces)?;
        let adjust = at(k, ik);
        let gap = (at(k, 0) - at(k, 1)).length();
        let (face_s, rib) = deep_cut(
            body,
            all,
            deep,
            (far.rail, far.t),
            near.support,
            axis,
            adjust,
            gap,
            reach,
            res,
            budget,
            stop,
        )?;
        *slot = Some((d, far.rail, face_s, rib));
    }
    let over = ellipse.arc(x0, x1)?;
    let curve = &ellipse.curve;
    let shared = [
        rib_on(face_at(all, a)?, curve, over, res)?,
        rib_on(face_at(all, b)?, curve, over, res)?,
    ];
    crossed_ends(all, v, [a, b], shared, &cut)
}

/// A crossed turn's cut beside one of its sharp edges: the deeper face (0 for the turn's first,
/// 1 for its second), its rail there, and the shallower one's side face with the cut.
type SideRib = (usize, usize, FaceId, Rib);

/// Ends the two rounds of a crossed turn at `v`: each on its rib `shared` along the seam, and
/// the deeper beside a sharp edge on its `cut` there too.
fn crossed_ends(
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    ends: [At; 2],
    shared: [Rib; 2],
    cut: &[Option<SideRib>; 2],
) -> Result<(), CornerError> {
    for (d, (x, shared)) in ends.into_iter().zip(shared).enumerate() {
        let f = face_at(all, x)?;
        let mut own: Vec<(usize, FaceId, Rib)> = cut
            .iter()
            .flatten()
            .filter(|c| c.0 == d)
            .map(|c| (c.1, c.2, c.3.clone()))
            .collect();
        own.sort_by_key(|c| c.0);
        let end = match own.as_mut_slice() {
            [] => FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib: shared,
            },
            [(i, face, rib)] => FaceEnd::SideCut {
                vertex: v,
                slot: 0,
                face: *face,
                ribs: Box::new([shared, rib.clone()]),
                // the chain runs from rail 0's end: the cut first where rail 0 is the side rail
                cut_first: *i == 0,
                off: [None; 2],
                gap: None,
            },
            [(_, f0, r0), (_, f1, r1)] => FaceEnd::SideCuts {
                vertex: v,
                slot: 0,
                faces: [*f0, *f1],
                ribs: Box::new([r0.clone(), shared, r1.clone()]),
            },
            _ => return Err(CornerError::Faces),
        };
        if let Some(e) = f.ends.get_mut(x.2) {
            *e = end;
        }
    }
    Ok(())
}

/// A crossed turn of two rounds of one radius whose `axes` pass apart, so their mitre plane
/// does not hold the seam: the walls beside the two edges lean by unlike angles, the axes pass
/// `g` apart and the seam stands `g tan(phi) / sine` off the plane,
/// `phi` the angle on the round from the plane of the turn. The seam is the two cylinders' own
/// section, by the general intersector ([`crate::turn::traced_rounds`]).
///
/// Beside each of the corner's two other edges a rail of either round reaches the other's wall.
/// Where the two reach it at one point the seam ends there. Else the one nearer the vertex, the
/// shallower round's, ends where it meets the deeper round, and the deeper one runs on to the
/// shallower one's wall and is cut by it ([`deep_cut`]), as in [`crossed_apart`].
///
/// Answers whether it built: `false`, nothing changed, where the walls do not pair one to one
/// across the edges at `v` ([`across::pairs`]), or the intersector finds no seam between those
/// ends.
///
/// # Errors
///
/// Those of [`deep_cut`] and [`trim_rail_at`]; [`CornerError::Faces`] where a rail is missing;
/// [`CornerError::Apart`] where a rail misses the wall or the
/// round it is to end on.
#[allow(clippy::too_many_arguments)]
fn crossed_skew(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    ends: [At; 2],
    axes: [(scx_surface::Cylinder, Vec3); 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CornerError> {
    /// Beside one sharp edge: the seam's end, each round's rail there with the parameter it
    /// ends at, and the deeper round (its place in the turn) with how much further it reaches.
    struct Beside {
        seam: Point3,
        rails: [(usize, f64); 2],
        walls: [FaceId; 2],
        deep: Option<(usize, f64)>,
    }
    let [a, b] = ends;
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let (fa, fb) = (face_at(all, a)?.clone(), face_at(all, b)?.clone());
    let wall = |r: &FaceRail| {
        body.face(r.face)
            .map(scx_brep::Face::surface)
            .ok_or(CornerError::Faces)
    };
    let walls = [&fa, &fb].map(|f| f.rails.each_ref().map(|r| r.face));
    let Some(pairs) = across::pairs(body, v, walls) else {
        return Ok(false);
    };
    let mut sides = Vec::with_capacity(2);
    for (i, j) in pairs {
        let (Some(ra), Some(rb)) = (fa.rails.get(i), fb.rails.get(j)) else {
            return Err(CornerError::Faces);
        };
        let missed = CornerError::Apart { gap: f64::INFINITY };
        let walls = [ra.face, rb.face];
        let ta = rail_meets(ra, a.2, wall(rb)?).ok_or(missed)?;
        let tb = rail_meets(rb, b.2, wall(ra)?).ok_or(missed)?;
        let (pa, pb) = (ra.curve.point(ta), rb.curve.point(tb));
        let gap = (pa - pb).length();
        sides.push(if gap <= reach {
            Beside {
                seam: pa + (pb - pa) * 0.5,
                rails: [(i, ta), (j, tb)],
                walls,
                deep: None,
            }
        } else {
            let first_deep = (pa - vertex).length() > (pb - vertex).length();
            let on = |r: &FaceRail, k: usize, other: usize| {
                let round = Surface::Cylinder(axes.get(other)?.0);
                rail_meets(r, k, &round)
            };
            if first_deep {
                let t = on(rb, b.2, 0).ok_or(missed)?;
                Beside {
                    seam: rb.curve.point(t),
                    rails: [(i, ta), (j, t)],
                    walls,
                    deep: Some((0, gap)),
                }
            } else {
                let t = on(ra, a.2, 1).ok_or(missed)?;
                Beside {
                    seam: ra.curve.point(t),
                    rails: [(i, t), (j, tb)],
                    walls,
                    deep: Some((1, gap)),
                }
            }
        });
    }
    let [s0, s1] = sides.as_slice() else {
        return Err(CornerError::Faces);
    };
    let between = [s0.seam, s1.seam];
    // on samples it owes no tangent end: the rounds share no support
    let Some((curve, over, on, record, stands)) = crate::turn::traced_rounds(
        [&fa, &fb],
        between,
        Owed::RibTrace,
        reach,
        res,
        budget,
        stop,
    )?
    else {
        return Ok(false);
    };
    let shared = on.map(|on_blend| Rib {
        grown: None,
        curve: curve.clone(),
        over,
        on_blend,
        on_face: None,
        sampled: Some(record.clone()),
        stands,
        standoff: None,
        corner: None,
    });
    let mut cut: [Option<SideRib>; 2] = [None, None];
    for (side, slot) in sides.iter().zip(&mut cut) {
        for (d, (x, (i, t))) in ends.into_iter().zip(side.rails).enumerate() {
            if side.deep.is_some_and(|(deep, _)| deep == d) {
                continue;
            }
            let f = face_at(all, x)?;
            let (surface, edge) = (f.surface.clone(), f.lead());
            let rail = f.rails.get_mut(i).ok_or(CornerError::Faces)?;
            trim_rail_at(body, &surface, rail, x.2, t, res, edge)?;
        }
        let Some((d, gap)) = side.deep else {
            continue;
        };
        let ([first, second], [axis_a, axis_b], [wa, wb]) = (side.rails, axes, side.walls);
        let (x, rail, wall, axis) = if d == 0 {
            (a, first, wb, axis_a)
        } else {
            (b, second, wa, axis_b)
        };
        let (face, rib) = deep_cut(
            body, all, x, rail, wall, axis, side.seam, gap, reach, res, budget, stop,
        )?;
        *slot = Some((d, rail.0, face, rib));
    }
    crossed_ends(all, v, ends, shared, &cut)?;
    Ok(true)
}

/// Ends both rounds of a mitre at `v` on the one arc of `ellipse` from `p` to `q`, the
/// short way.
fn ends_rounded(
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    ends: [At; 2],
    ellipse: &PlaneCut,
    p: Point3,
    q: Point3,
    res: Resolution,
) -> Result<(), CornerError> {
    let over = ellipse.arc(p, q)?;
    let curve = ellipse.curve.clone();
    for x in ends {
        let f = face_at(all, x)?;
        let rib = rib_on(f, &curve, over, res)?;
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib,
            };
        }
    }
    Ok(())
}

/// The section of a cylinder of radius `r` and axis direction `u` (unit) by the plane
/// through `m` (on the axis) normal to `n`: the ellipse centred at `m`, semi-axis
/// `r / |u.n|` along `u`'s part in the plane and `r` across; the circle of radius `r`
/// centred at `m` where the plane is square to the axis.
pub(crate) struct PlaneCut {
    pub(crate) curve: Curve,
    centre: Point3,
    j: Vec3,
    y: Vec3,
    semi: f64,
    r: f64,
}

/// `x` is the circle's frame x (the cylinder's), where the plane is square to the axis:
/// there `u` has no part in the plane to turn the frame by (a part too short to normalise,
/// with the cosine within `1e-12` of one). A longer part, however short, keeps the ellipse
/// along it.
pub(crate) fn plane_cut(
    m: Point3,
    n: Vec3,
    u: Vec3,
    r: f64,
    x: Vec3,
) -> Result<PlaneCut, CornerError> {
    let along = (u - n * u.dot(n)).normalized();
    if along.is_none() && (u.dot(n).abs() - 1.0).abs() <= 1e-12 {
        return square_cut(m, n, r, x).ok_or(CornerError::Shape);
    }
    let j = along.ok_or(CornerError::Shape)?.as_vec();
    let semi = r / u.dot(n).abs();
    let frame = Frame::new(m, n, j).ok_or(CornerError::Shape)?;
    let curve = Ellipse::new(
        frame,
        Length::from_mm(semi),
        Length::from_mm(r),
        Sense::Forward,
    )
    .map_err(|_| CornerError::Shape)?;
    Ok(PlaneCut {
        curve: Curve::Ellipse(curve),
        centre: m,
        j,
        y: frame.y().as_vec(),
        semi,
        r,
    })
}

/// The circle of radius `r` centred at `m` in the plane normal to `n`, its frame x along `x`.
fn square_cut(m: Point3, n: Vec3, r: f64, x: Vec3) -> Option<PlaneCut> {
    let frame = Frame::new(m, n, x)?;
    let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).ok()?;
    Some(PlaneCut {
        curve: Curve::Circle(circle),
        centre: m,
        j: frame.x().as_vec(),
        y: frame.y().as_vec(),
        semi: r,
        r,
    })
}

impl PlaneCut {
    /// The angle of `p` on the ellipse.
    pub(crate) fn param(&self, p: Point3) -> f64 {
        let w = p - self.centre;
        fmath::atan2(w.dot(self.y) / self.r, w.dot(self.j) / self.semi)
    }

    /// The short arc from `p` to `q`.
    pub(crate) fn arc(&self, p: Point3, q: Point3) -> Result<Extent1d, CornerError> {
        short_arc(self.param(p), self.param(q)).ok_or(CornerError::Shape)
    }
}

/// A turn of two plane rounds (cylinders) whose side rails reach the sharp edge between
/// their side faces apart (row `BL64a`; the pin's `FilletXSideFace` corner edge,
/// `blend/fillet_corner/p2.rs` and `topology/end_smooth.rs`, its cut
/// `fillet_geom::calc_fillet_int_side_face`). The rounds meet in the mitre ellipse from
/// their shared support's crossing to the first side rail's end along it, the shallower
/// round's; the deeper round runs on past that point and is cut by the shallower one's side
/// face, from it to where the deeper round's own side rail meets that face. The shallower
/// round ends on the mitre alone; the deeper one on the mitre and the cut
/// ([`FaceEnd::SideCut`]), and the shallower one's side face takes the cut in the gap
/// between its rail's end and the sharp edge's new end.
///
/// A plane side face cuts the cylinder in an exact ellipse, certified as the mitre is (a
/// circle where the face is square to the cylinder's axis, as the #2364 plate's top is to
/// the upright tip round's: row `PF1141`); a
/// cylinder side face's cut is the pin's march of the two surfaces
/// ([`crate::rib_march`]), sampled and owed its certificate ([`Owed::SideFaceTurn`]).
///
/// # Errors
///
/// [`CornerError::Apart`] (`gap`, the side rails' ends at the mitre plane) where the side
/// face is neither a plane nor a cylinder, the deeper rail misses it, the cut's ends miss
/// the cut or the march finds no cut; [`CornerError::Shape`], [`CornerError::Trim`],
/// [`CornerError::Pcurve`], [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
fn side_turn(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    [sa, sb]: [Station; 2],
    axes: [(scx_surface::Cylinder, Vec3); 2],
    ellipse: &PlaneCut,
    crossing: Point3,
    gap: f64,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    // the shallower round: its side end comes first along the mitre from the crossing
    let c0 = ellipse.param(crossing);
    let along = |p: Point3| short_arc(c0, ellipse.param(p)).map_or(f64::INFINITY, |x| x.length());
    let [ax, bx] = axes;
    let (deep, shallow, far, near, axis) = if along(sb.at) <= along(sa.at) {
        (a, b, sa, sb, ax)
    } else {
        (b, a, sb, sa, bx)
    };
    let (i_deep, adjust) = (far.rail, near.at);
    end_rail(body, all, shallow, near, res)?;
    let (face_s, cut) = deep_cut(
        body,
        all,
        deep,
        (far.rail, far.t),
        near.support,
        axis,
        adjust,
        gap,
        reach,
        res,
        budget,
        stop,
    )?;
    let mitre_over = ellipse.arc(crossing, adjust)?;
    let mitre = ellipse.curve.clone();
    let f = face_at(all, shallow)?;
    let rib = rib_on(f, &mitre, mitre_over, res)?;
    if let Some(end) = f.ends.get_mut(shallow.2) {
        *end = FaceEnd::Rounded {
            vertex: v,
            slot: 0,
            rib,
        };
    }
    let f = face_at(all, deep)?;
    let shared = rib_on(f, &mitre, mitre_over, res)?;
    // the chain runs from rail 0's end: the cut first where rail 0 is the side rail
    let cut_first = i_deep == 0;
    if let Some(end) = f.ends.get_mut(deep.2) {
        *end = FaceEnd::SideCut {
            vertex: v,
            slot: 0,
            face: face_s,
            ribs: Box::new([shared, cut]),
            cut_first,
            off: [None; 2],
            gap: None,
        };
    }
    Ok(())
}

/// The deeper round's cut by the shallower one's side face beside one sharp edge (row
/// `BL64a`, the pin's `calc_fillet_int_side_face`; both sides of a crossed turn, the pin's
/// `calc_rail_limited_fillet_pair`): the deeper round's side rail `i_deep` run on to the
/// shallower round's side face `face_s`, where it meets it nearest the parameter `from`, and the
/// cut from `adjust` (the shallower side rail's end on the mitre) to that rail's new end.
/// Answers the side face and the cut.
///
/// # Errors
///
/// As [`side_turn`]'s, `gap` the [`CornerError::Apart`] named where the side face is neither
/// a plane nor a cylinder or the deeper rail misses it.
#[allow(clippy::too_many_arguments)]
fn deep_cut(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    deep: At,
    (i_deep, from): (usize, f64),
    face_s: FaceId,
    (cyl, u): (scx_surface::Cylinder, Vec3),
    adjust: Point3,
    gap: f64,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(FaceId, Rib), CornerError> {
    let apart = CornerError::Apart { gap };
    let side = body
        .face(face_s)
        .ok_or(CornerError::Faces)?
        .surface()
        .clone();
    // the deeper round's side rail runs on to the shallower one's side face
    let f = face_at(all, deep)?;
    let (surface, edge) = (f.surface.clone(), f.lead());
    let rail = f.rails.get_mut(i_deep).ok_or(CornerError::Faces)?;
    let t = rail_meets_near(rail, from, &side).ok_or(apart)?;
    let low = trim_rail_at(body, &surface, rail, deep.2, t, res, edge)?;
    let (cut_curve, cut_over, on_blend, on_face, sampled) = match &side {
        Surface::Plane(p) => {
            let (q, ns) = (p.frame().origin(), p.frame().z().as_vec());
            let along_axis = u.dot(ns);
            if !(along_axis.abs() > 1e-12) {
                return Err(apart);
            }
            let o = cyl.frame().origin();
            let centre = o + u * (ns.dot(q - o) / along_axis);
            let cut = plane_cut(centre, ns, u, cyl.radius().mm(), cyl.frame().x().as_vec())?;
            for p in [adjust, low] {
                let on = (cut.curve.point(cut.param(p)) - p).length();
                if !(on <= reach) {
                    return Err(CornerError::Apart { gap: on });
                }
            }
            let over = cut.arc(adjust, low)?;
            let curve = cut.curve;
            let on_blend = pcurve_of(&curve, &surface, over, res).map_err(CornerError::Pcurve)?;
            let on_face = pcurve_of(&curve, &side, over, res).map_err(CornerError::Pcurve)?;
            (curve, over, on_blend, on_face, None)
        }
        Surface::Cylinder(_) => {
            let m = side_march(&surface, &side, [adjust, low], reach, res, budget, stop)?
                .ok_or(apart)?;
            let acc = Accuracy::new(Length::from_mm(m.gap)).ok_or(CornerError::Shape)?;
            let [on_blend, on_face] = m.on;
            let rec = Recorded {
                acc,
                basis: Basis::Sampled {
                    owed: m.owed.unwrap_or(Owed::SideFaceTurn),
                },
            };
            (m.curve, m.over, on_blend, on_face, Some(Arc::new(rec)))
        }
        _ => return Err(apart),
    };
    Ok((
        face_s,
        Rib {
            grown: None,
            curve: cut_curve,
            over: cut_over,
            on_blend,
            on_face: Some(on_face),
            sampled,
            stands: None,
            standoff: None,
            corner: None,
        },
    ))
}

/// The spine parameter where line rail `rail` meets `side` (a plane or a cylinder), nearest
/// its end `k`.
pub(crate) fn rail_meets(rail: &FaceRail, k: usize, side: &Surface) -> Option<f64> {
    let end = if k == 0 {
        rail.over.min()
    } else {
        rail.over.max()
    };
    rail_meets_near(rail, end, side)
}

/// [`rail_meets`], nearest the spine parameter `end`.
fn rail_meets_near(rail: &FaceRail, end: f64, side: &Surface) -> Option<f64> {
    let Curve::Line(l) = &rail.curve else {
        return None;
    };
    let (lo, d) = (l.origin(), l.direction());
    match side {
        Surface::Plane(p) => {
            let n = p.frame().z().as_vec();
            let along = n.dot(d);
            (along.abs() > 1e-12).then(|| n.dot(p.frame().origin() - lo) / along)
        }
        Surface::Cylinder(c) => {
            let z = c.frame().z().as_vec();
            let w = lo - c.frame().origin();
            let (w, d) = (w - z * z.dot(w), d - z * z.dot(d));
            let r = c.radius().mm();
            let (qa, qb, qc) = (d.dot(d), 2.0 * w.dot(d), w.dot(w) - r * r);
            let disc = qb * qb - 4.0 * qa * qc;
            if !(qa > 1e-24) || !(disc >= 0.0) {
                return None;
            }
            let root = disc.sqrt();
            let [t0, t1] = [(-qb - root) / (2.0 * qa), (-qb + root) / (2.0 * qa)];
            Some(if (t0 - end).abs() <= (t1 - end).abs() {
                t0
            } else {
                t1
            })
        }
        _ => None,
    }
}

/// The pin's march of the deeper round `blend` and the side face `side` from `ends[0]` to
/// `ends[1]` ([`crate::rib_march::between`]); `None` where it finds no cut.
pub(crate) fn side_march(
    blend: &Surface,
    side: &Surface,
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<crate::rib_march::Marched>, CornerError> {
    let origin = Point2::new(0.0, 0.0);
    let mut at = ends.map(|p| (p, [origin; 2]));
    for (q, uv) in &mut at {
        for (slot, s) in uv.iter_mut().zip([blend, side]) {
            // an undecided foot is none, any other failure the step's refusal (row `PF1555`)
            let Some(i) = crate::foot::on_surface(s.invert(*q, None, None, budget, stop))? else {
                return Ok(None);
            };
            *slot = i.into_foot().at;
        }
    }
    let tol = res.approx().mm();
    match crate::rib_march::between(
        blend,
        side,
        [None, None],
        at,
        tol,
        reach,
        None,
        budget,
        stop,
    ) {
        Ok(m) => Ok(Some(m)),
        Err(Miss::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(Miss::Stopped) => Err(CornerError::Stopped),
        Err(Miss::Declined) => Ok(None),
    }
}

/// The cut of cylinder `cyl` by plane `plane` (row `NP1`): a circle where the plane is
/// square to the axis (within `1e-12` in the cosine), else [`plane_cut`]'s ellipse; `None`
/// where the plane runs along the axis.
pub(crate) fn cylinder_cut(cyl: &scx_surface::Cylinder, plane: &Plane) -> Option<Curve> {
    let (q, n) = (plane.frame().origin(), plane.frame().z().as_vec());
    let (o, u) = (cyl.frame().origin(), cyl.frame().z().as_vec());
    let along = u.dot(n);
    if !(along.abs() > 1e-12) {
        return None;
    }
    let centre = o + u * (n.dot(q - o) / along);
    let (r, x) = (cyl.radius().mm(), cyl.frame().x().as_vec());
    if (along.abs() - 1.0).abs() <= 1e-12 {
        return square_cut(centre, n, r, x).map(|c| c.curve);
    }
    plane_cut(centre, n, u, r, x).ok().map(|c| c.curve)
}

/// The plane of a chord's or a chamfer's face, as a point on it and its unit normal.
/// Whether every face that ends at corner `v` is a plane chamfer ([`apex`]'s faces; else
/// [`crate::turn::curved_apex`]'s).
pub(crate) fn plane_chamfers(all: &[Vec<BlendFace>], v: VertexId) -> bool {
    are_plane(all, &ends_at(all, v))
}

/// [`plane_chamfers`] of the ends `at`, found already.
pub(crate) fn are_plane(all: &[Vec<BlendFace>], at: &[At]) -> bool {
    at.iter().all(|x| {
        all.get(x.0)
            .and_then(|f| f.get(x.1))
            .is_some_and(|f| plane_of(f).is_some())
    })
}

fn plane_of(f: &BlendFace) -> Option<(Point3, Vec3)> {
    match f.exact {
        Some(ExactRound::Plane(p)) => Some((p.frame().origin(), p.frame().z().as_vec())),
        _ => None,
    }
}

/// Trims both rails of face end `x` at the plane through `q` normal to `n`, and gives their
/// new ends, by support.
fn trim_both(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    x: At,
    q: Point3,
    n: Vec3,
    res: Resolution,
) -> Result<[(FaceId, Point3); 2], CornerError> {
    let f = face_at(all, x)?;
    let (surface, edge) = (f.surface.clone(), f.lead());
    let [r0, r1] = &mut f.rails;
    let p0 = trim_rail(body, &surface, r0, x.2, q, n, res, edge)?;
    let p1 = trim_rail(body, &surface, r1, x.2, q, n, res, edge)?;
    Ok([(r0.face, p0), (r1.face, p1)])
}

/// The straight rib from `p` to `q`.
fn segment(p: Point3, q: Point3) -> Result<(Curve, Extent1d), CornerError> {
    let line = Line::through(p, q).map_err(|_| CornerError::Shape)?;
    let over = Extent1d::new(0.0, 1.0).ok_or(CornerError::Shape)?;
    Ok((Curve::Line(line), over))
}

/// Where a rail ends at a corner: the rail's place in its face, the support it is on, its
/// spine parameter there and the point.
#[derive(Clone, Copy)]
struct Station {
    rail: usize,
    support: FaceId,
    t: f64,
    at: Point3,
}

/// Where both rails of face end `x` meet the plane `(q, n)`. The rails stay as they are: the
/// deeper of two blends ends on the other's side face instead, and its far end may be cut back
/// past this plane already (row `PF13990`).
fn stations(
    all: &mut [Vec<BlendFace>],
    x: At,
    plane: (Point3, Vec3),
    res: Resolution,
) -> Result<[Station; 2], CornerError> {
    let f = face_at(all, x)?;
    let edge = f.lead();
    let [r0, r1] = &f.rails;
    let on = |k: usize, r: &FaceRail| -> Result<Station, CornerError> {
        let t = rail_station(r, x.2, plane, res, edge)?;
        Ok(Station {
            rail: k,
            support: r.face,
            t,
            at: r.curve.point(t),
        })
    };
    Ok([on(0, r0)?, on(1, r1)?])
}

/// Ends the rail of face end `x` at `s`.
fn end_rail(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    x: At,
    s: Station,
    res: Resolution,
) -> Result<(), CornerError> {
    let f = face_at(all, x)?;
    let (surface, edge) = (f.surface.clone(), f.lead());
    let rail = f.rails.get_mut(s.rail).ok_or(CornerError::Faces)?;
    trim_rail_at(body, &surface, rail, x.2, s.t, res, edge).map(|_| ())
}

/// The two ends' stations on the support they share, and each one's other, by end; `None`
/// where they share none.
fn by_support(a: [Station; 2], b: [Station; 2]) -> Option<([Station; 2], [Station; 2])> {
    let ([a0, a1], [b0, b1]) = (a, b);
    for (sa, ra) in [(a0, a1), (a1, a0)] {
        for (sb, rb) in [(b0, b1), (b1, b0)] {
            if sa.support == sb.support {
                return Some(([sa, sb], [ra, rb]));
            }
        }
    }
    None
}

/// Solves the mitre of two chords or chamfers at `v` (row `BL15`): each face's rails end at
/// the other's plane, and both faces end on the line the planes meet in, from their
/// rails' crossing on the shared support to the sharp edge, where [`classify`] found both
/// side rails arrive at one point.
fn chord_mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    [pa, pb]: [(Point3, Vec3); 2],
    reach: f64,
    res: Resolution,
) -> Result<(), CornerError> {
    let (on_a, on_b) = (stations(all, a, pb, res)?, stations(all, b, pa, res)?);
    // one support shared, and the two beside the sharp edge
    let Some((shared, side)) = by_support(on_a, on_b) else {
        return Err(CornerError::Faces);
    };
    let ([c, cb], [sa, sb]) = (shared, side);
    let gap = (c.at - cb.at).length();
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    end_rail(body, all, a, c, res)?;
    end_rail(body, all, b, cb, res)?;
    // side rails that reach the sharp edge apart: the side-face turn (row PT8)
    let side_gap = (sa.at - sb.at).length();
    if !(side_gap <= reach) {
        return chord_side_turn(body, all, v, [a, b], side, c.at, side_gap, reach, res);
    }
    end_rail(body, all, a, sa, res)?;
    end_rail(body, all, b, sb, res)?;
    let (curve, over) = segment(c.at, sa.at)?;
    for x in [a, b] {
        let f = face_at(all, x)?;
        let rib = rib_on(f, &curve, over, res)?;
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib,
            };
        }
    }
    Ok(())
}

/// Solves the side-face turn of two chords or chamfers at `v` whose side rails reach the
/// sharp edge apart (row `PT8`; the pin's `FilletXSideFace` edge, the plane case of
/// [`side_turn`]). `side` is where each face's side rail meets the other's plane, so both
/// lie on the mitre line from the shared support's crossing `crossing`; the shallower
/// face's comes first along it, and only its rail ends there. The
/// shallower face ends on the mitre from the crossing to its side end; the deeper face's
/// side rail runs on to the shallower one's side face, a plane or a cylinder (row `PF8166`: a
/// slot's mouth in a post, the top edge's chamfer run on past the upright's to the post's
/// wall), and the deeper face ends on the mitre and then the line or the ellipse's arc its
/// plane cuts that side face in, from the shallower side end to its own rail's new end
/// ([`FaceEnd::SideCut`]). Every rib is a closed form, so exact.
///
/// # Errors
///
/// [`CornerError::Apart`] (`gap`, the side ends' distance) where the side face is neither, or
/// the deeper rail misses it or its plane runs along the cylinder; [`CornerError::Shape`], [`CornerError::Trim`] and
/// [`CornerError::Pcurve`].
#[allow(clippy::too_many_arguments)]
fn chord_side_turn(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    [sa, sb]: [Station; 2],
    crossing: Point3,
    gap: f64,
    reach: f64,
    res: Resolution,
) -> Result<(), CornerError> {
    let apart = CornerError::Apart { gap };
    let (deep, shallow, far, near) = if (sb.at - crossing).length() <= (sa.at - crossing).length() {
        (a, b, sa, sb)
    } else {
        (b, a, sb, sa)
    };
    end_rail(body, all, shallow, near, res)?;
    let (i_deep, face_s, adjust) = (far.rail, near.support, near.at);
    let side = body
        .face(face_s)
        .ok_or(CornerError::Faces)?
        .surface()
        .clone();
    // the deeper face's side rail runs on to the shallower one's side face
    let f = face_at(all, deep)?;
    let (qd, nd) = plane_of(f).ok_or_else(|| CornerError::NotPlane { edge: f.lead() })?;
    let (surface, edge) = (f.surface.clone(), f.lead());
    let rail = f.rails.get_mut(i_deep).ok_or(CornerError::Faces)?;
    let t = rail_meets_near(rail, far.t, &side).ok_or(apart)?;
    let low = trim_rail_at(body, &surface, rail, deep.2, t, res, edge)?;
    // the cut: the deeper plane on the side face, from the shallower side end to `low`, its
    // ends on both surfaces: the shallower side end on the deeper plane, and the deeper rail's
    // new end on the side face
    let off_deep = nd.dot(adjust - qd).abs();
    let (cut_curve, cut_over) = match (&side, &surface) {
        (Surface::Plane(p), _) => {
            let (qs, ns) = (p.frame().origin(), p.frame().z().as_vec());
            let gap = [low, adjust]
                .map(|p| ns.dot(p - qs).abs())
                .into_iter()
                .fold(off_deep, f64::max);
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
            segment(adjust, low)?
        }
        // a post's wall (row `PF8166`): the short arc of the ellipse the plane cuts it in
        (Surface::Cylinder(c), Surface::Plane(p)) => {
            let cut = cylinder_cut(c, p).ok_or(apart)?;
            let foot = |q: Point3| {
                let f = *cut.invert(q, None).map_err(|_| CornerError::Shape)?.foot();
                Ok::<_, CornerError>((f.at, f.distance))
            };
            let ((u0, d0), (u1, d1)) = (foot(adjust)?, foot(low)?);
            let gap = off_deep.max(d0).max(d1);
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
            let over = short_arc(u0, u1).ok_or(CornerError::Shape)?;
            (cut, over)
        }
        _ => return Err(apart),
    };
    let on_blend = pcurve_of(&cut_curve, &surface, cut_over, res).map_err(CornerError::Pcurve)?;
    let on_face = pcurve_of(&cut_curve, &side, cut_over, res).map_err(CornerError::Pcurve)?;
    let (mitre, mitre_over) = segment(crossing, adjust)?;
    let f = face_at(all, shallow)?;
    let rib = rib_on(f, &mitre, mitre_over, res)?;
    if let Some(end) = f.ends.get_mut(shallow.2) {
        *end = FaceEnd::Rounded {
            vertex: v,
            slot: 0,
            rib,
        };
    }
    let f = face_at(all, deep)?;
    let shared = rib_on(f, &mitre, mitre_over, res)?;
    let cut = Rib {
        grown: None,
        curve: cut_curve,
        over: cut_over,
        on_blend,
        on_face: Some(on_face),
        sampled: None,
        stands: None,
        standoff: None,
        corner: None,
    };
    // the chain runs from rail 0's end: the cut first where rail 0 is the side rail
    let cut_first = i_deep == 0;
    if let Some(end) = f.ends.get_mut(deep.2) {
        *end = FaceEnd::SideCut {
            vertex: v,
            slot: 0,
            face: face_s,
            ribs: Box::new([shared, cut]),
            cut_first,
            off: [None; 2],
            gap: None,
        };
    }
    Ok(())
}

/// Solves the facet of three or more chords or chamfers at `v` (rows `BL15`, `BL22`,
/// [`ChamferCorner::Facet`]): on each support two chamfers' rails cross (at a crowded vertex,
/// row `PF1297`, the two supports of its one sharp edge each have one rail, which meets that
/// edge at the one point both reach); the facet is the plane through the crossings (on one plane within the reach, as [`classify`] found), and
/// each chamfer, trimmed there, ends on the straight rib between its two crossings, one side
/// of the facet's polygon. Four or more chamfers whose crossings are skew (off one plane by
/// more than the reach, [`FacetForm::Patch`]) end there on the corner patch instead
/// ([`patch`]).
pub(crate) fn facet(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
) -> Result<Vec<CornerFace>, CornerError> {
    let at = ends_at(all, v);
    if at.len() < 3 {
        return Err(CornerError::Faces);
    }
    let mut planes = Vec::with_capacity(at.len());
    for &x in &at {
        let f = face_at(all, x)?;
        planes.push(plane_of(f).ok_or_else(|| CornerError::NotPlane { edge: f.lead() })?);
    }
    // each support's crossing, where one chamfer's rail on it meets the other's plane; the
    // other's rail meets the first's plane there too, within the reach
    let mut rails: Vec<(FaceId, usize, Point3, Vec3)> = Vec::with_capacity(2 * at.len());
    for (k, &x) in at.iter().enumerate() {
        let f = face_at(all, x)?;
        for rail in &f.rails {
            let Curve::Line(l) = &rail.curve else {
                return Err(CornerError::Trim { edge: f.lead() });
            };
            rails.push((rail.face, k, l.origin(), l.direction()));
        }
    }
    let hit = |o: Point3, d: Vec3, (q, n): (Point3, Vec3)| {
        let along = n.dot(d);
        (along.abs() > 1e-12).then(|| o + d * (n.dot(q - o) / along))
    };
    let mut cross: Vec<(FaceId, Point3)> = Vec::with_capacity(at.len() + 1);
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    for (k, &(s, i, o, d)) in rails.iter().enumerate() {
        if rails.iter().filter(|r| r.0 == s).count() == 1 {
            // a crowded vertex's sharp edge on this support (row PF1297): the rail meets it
            let f = face_at(all, at.get(i).copied().ok_or(CornerError::Faces)?)?;
            let e = f.at_vertex(body, v);
            let j = beside(body, s, e, v).map_err(|_| CornerError::Faces)?;
            let (b, _) = away(body, j, v).map_err(|_| CornerError::Faces)?;
            let m = d.cross(b);
            let mm = m.dot(m);
            if !(mm > 1e-18) {
                return Err(CornerError::Shape);
            }
            cross.push((s, o + d * ((vertex - o).cross(b).dot(m) / mm)));
            continue;
        }
        let Some(&(_, j, oj, dj)) = rails.iter().skip(k + 1).find(|r| r.0 == s) else {
            continue;
        };
        let (Some(&pi), Some(&pj)) = (planes.get(i), planes.get(j)) else {
            return Err(CornerError::Faces);
        };
        let (Some(x), Some(y)) = (hit(o, d, pj), hit(oj, dj, pi)) else {
            return Err(CornerError::Shape);
        };
        let gap = (x - y).length();
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
        cross.push((s, x));
    }
    let sharp = cross.len() != at.len();
    if sharp && cross.len() != at.len() + 1 {
        return Err(CornerError::Faces);
    }
    let points: Vec<Point3> = cross.iter().map(|(_, p)| *p).collect();
    let (x0, n, gap) = plane_through(&points).ok_or(CornerError::Shape)?;
    if !(gap <= reach) {
        if at.len() >= 4 && !sharp {
            return patch(body, all, v, &at, &cross, &planes, reach, res);
        }
        return Err(CornerError::Apart { gap });
    }
    let x1 = points
        .iter()
        .copied()
        .find(|p| (*p - x0).length() > reach)
        .ok_or(CornerError::Shape)?;
    let frame = Frame::new(x0, n, x1 - x0).ok_or(CornerError::Shape)?;
    let plane = Surface::Plane(Plane::new(frame));
    let at_support = |f: FaceId| {
        cross
            .iter()
            .find(|(g, _)| *g == f)
            .map(|(_, p)| *p)
            .ok_or(CornerError::Faces)
    };
    let mut ribs = Vec::with_capacity(at.len());
    for (slot, &x) in at.iter().enumerate() {
        let ends = trim_both(body, all, x, x0, n, res)?;
        let mut feet = [x0; 2];
        for (foot, (f, p)) in feet.iter_mut().zip(ends) {
            *foot = at_support(f)?;
            let gap = (p - *foot).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        let [f0, f1] = feet;
        let (curve, over) = segment(f0, f1)?;
        end_on(all, x, v, slot, &curve, over, &plane, res, &mut ribs)?;
    }
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    Ok(vec![CornerFace {
        vertex: v,
        surface: plane,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: Vec::new(),
        seams: Vec::new(),
        pole: false,
    }])
}

/// Solves the corner patch of four or more chamfers at `v` whose rails' crossings `cross`
/// (one per support) are skew (the pin's `classify_chamfer` corner patch, `chamfer.rs`
/// `corner_patch`, `patch_faces` and #2345 section 6, row `PF1298`): each chamfer stops at its
/// two crossings, trimmed by the plane through them square to its own (`planes`, by end), and
/// ends on the straight section between them.
///
/// At four the sections bound the bilinear map of the crossings, the patch of least degree
/// whose sides are those sections (the hyperbolic paraboloid through them), one face G0 to
/// each chamfer. At five or more no one patch carries the straight sections, so the corner is
/// `n` bilinear quadrilaterals round the crossings' centroid `C`: quadrilateral `i` between
/// `C`, the middle `M_(i-1)` of the section before crossing `X_i`, `X_i` and the middle `M_i`
/// of the section after it, each chamfer ending on its section's two halves
/// ([`FaceEnd::Mitred`]), the quadrilaterals G0 to each other along the spokes `C M_i`
/// ([`Seam`]s). Each patch's uv is the unit square, its corners at the square's corners, so
/// every side is a straight side of the square and its pcurve exact.
#[allow(clippy::too_many_arguments)]
fn patch(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    at: &[At],
    cross: &[(FaceId, Point3)],
    planes: &[(Point3, Vec3)],
    reach: f64,
    res: Resolution,
) -> Result<Vec<CornerFace>, CornerError> {
    // each end's two supports, in its rails' order
    let mut supports = Vec::with_capacity(at.len());
    for &x in at {
        let f = face_at(all, x)?;
        let [r0, r1] = &f.rails;
        supports.push([r0.face, r1.face]);
    }
    // the crossings in turn round the polygon: from end 0's first support, each next end the
    // one sharing the last support
    let n = at.len();
    let mut order: Vec<FaceId> = Vec::with_capacity(n);
    let mut used = vec![false; n];
    let &[first, mut last] = supports.first().ok_or(CornerError::Faces)?;
    order.extend([first, last]);
    if let Some(u) = used.first_mut() {
        *u = true;
    }
    while order.len() < n {
        let k = (0..n)
            .find(|&k| {
                !used.get(k).copied().unwrap_or(true)
                    && supports.get(k).is_some_and(|s| s.contains(&last))
            })
            .ok_or(CornerError::Faces)?;
        if let Some(u) = used.get_mut(k) {
            *u = true;
        }
        let s = supports.get(k).ok_or(CornerError::Faces)?;
        last = if s[0] == last { s[1] } else { s[0] };
        order.push(last);
    }
    let point_on = |f: FaceId| {
        cross
            .iter()
            .find(|(g, _)| *g == f)
            .map(|(_, p)| *p)
            .ok_or(CornerError::Faces)
    };
    let index_of = |f: FaceId| order.iter().position(|g| *g == f).ok_or(CornerError::Faces);
    let corners: Vec<Point3> = order
        .iter()
        .map(|&f| point_on(f))
        .collect::<Result<_, _>>()?;
    for (i, a) in corners.iter().enumerate() {
        for b in corners.iter().skip(i + 1) {
            if !((*b - *a).length() > reach) {
                return Err(CornerError::Shape);
            }
        }
    }
    // each chamfer trimmed at its crossings: the plane through both square to the chamfer's
    // cuts its plane on the line between them, so both rails end there
    for ((&x, &[s0, s1]), &(_, m)) in at.iter().zip(&supports).zip(planes) {
        let (f0, f1) = (point_on(s0)?, point_on(s1)?);
        let cut = (f1 - f0)
            .cross(m)
            .normalized()
            .ok_or(CornerError::Shape)?
            .as_vec();
        let ends = trim_both(body, all, x, f0, cut, res)?;
        for ((_, p), foot) in ends.iter().zip([f0, f1]) {
            let gap = (*p - foot).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
    }
    let square = [
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 0.0),
        Point2::new(1.0, 1.0),
        Point2::new(0.0, 1.0),
    ];
    // crossing `i` (mod n) and the square's corner `i`
    let x_at = |i: usize| corners.get(i % n).copied().ok_or(CornerError::Faces);
    let corner_of = |i: usize| square.get(i).copied().ok_or(CornerError::Faces);
    if n == 4 {
        let surface = bilinear([x_at(0)?, x_at(1)?, x_at(2)?, x_at(3)?])?;
        let mut ribs = Vec::with_capacity(n);
        for (slot, (&x, &[s0, s1])) in at.iter().zip(&supports).enumerate() {
            let (curve, over) = segment(point_on(s0)?, point_on(s1)?)?;
            let (i0, i1) = (index_of(s0)?, index_of(s1)?);
            let side =
                Line2::through(corner_of(i0)?, corner_of(i1)?).map_err(|_| CornerError::Shape)?;
            end_on_with(
                all,
                x,
                v,
                slot,
                &curve,
                over,
                Curve2::Line(side),
                res,
                &mut ribs,
            )?;
        }
        let like = at.first().copied().ok_or(CornerError::Faces)?;
        return Ok(vec![CornerFace {
            vertex: v,
            surface,
            ribs,
            like,
            sides: SidesFrom::Rib,
            contacts: Vec::new(),
            seams: Vec::new(),
            pole: false,
        }]);
    }
    // five or more: side i runs from X_i to X_(i+1), its halves slots 2i (from X_i) and 2i + 1
    // (to X_(i+1)); the spoke from M_i to C is slot 2n + i
    let k = 1.0 / n as f64;
    let (sx, sy, sz) = corners
        .iter()
        .fold((0.0, 0.0, 0.0), |(x, y, z), p| (x + p.x, y + p.y, z + p.z));
    let centre = Point3::new(sx * k, sy * k, sz * k);
    let middle = |i: usize| Ok::<_, CornerError>(x_at(i)?.midpoint(x_at(i + 1)?));
    // each chamfer's side and its end on the two halves, from its rail 0's end
    let mut side_of = vec![0usize; n];
    for (k, (&x, &[s0, s1])) in at.iter().zip(&supports).enumerate() {
        let (i0, i1) = (index_of(s0)?, index_of(s1)?);
        let i = if (i0 + 1) % n == i1 {
            i0
        } else if (i1 + 1) % n == i0 {
            i1
        } else {
            return Err(CornerError::Faces);
        };
        if let Some(slot) = side_of.get_mut(i) {
            *slot = k;
        }
        let m = middle(i)?;
        let (a, b) = (segment(x_at(i)?, m)?, segment(m, x_at(i + 1)?)?);
        let f = face_at(all, x)?;
        let (ra, rb) = (rib_on(f, &a.0, a.1, res)?, rib_on(f, &b.0, b.1, res)?);
        let ribs = if i0 == i {
            vec![(2 * i, ra), (2 * i + 1, rb)]
        } else {
            vec![(2 * i + 1, rb), (2 * i, ra)]
        };
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Mitred {
                vertex: v,
                ribs,
                cuts: Vec::new(),
            };
        }
    }
    let line = |a: Point2, b: Point2| {
        Line2::through(a, b)
            .map(Curve2::Line)
            .map_err(|_| CornerError::Shape)
    };
    let [s00, s10, s11, s01] = square;
    let mut faces = Vec::with_capacity(n);
    for i in 0..n {
        let before = (i + n - 1) % n;
        // P00 = X_i, P10 = M_i, P11 = C, P01 = M_(i-1)
        let surface = bilinear([x_at(i)?, middle(i)?, centre, middle(before)?])?;
        let ribs = vec![
            // X_i to M_i, the first half of side i
            (2 * i, line(s00, s10)?),
            // M_(i-1) to X_i, the second half of side i - 1
            (2 * before + 1, line(s01, s00)?),
            // the spokes, each from its middle to C
            (2 * n + i, line(s10, s11)?),
            (2 * n + before, line(s01, s11)?),
        ];
        let (curve, over) = segment(middle(i)?, centre)?;
        let like = *side_of
            .get(i)
            .and_then(|&k| at.get(k))
            .ok_or(CornerError::Faces)?;
        faces.push(CornerFace {
            vertex: v,
            surface,
            ribs,
            like,
            sides: SidesFrom::Rib,
            contacts: Vec::new(),
            seams: vec![Seam {
                slot: 2 * n + i,
                curve,
                over,
            }],
            pole: false,
        });
    }
    Ok(faces)
}

/// The bilinear NURBS patch over the unit square with corners `p` in turn: `p[0]` at
/// `(0, 0)`, `p[1]` at `(1, 0)`, `p[2]` at `(1, 1)` and `p[3]` at `(0, 1)`, linear along each
/// side of the square.
fn bilinear(p: [Point3; 4]) -> Result<Surface, CornerError> {
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(|_| CornerError::Shape);
    let xyz = |q: Point3| [q.x, q.y, q.z];
    let net = Net::new(2, 2, vec![xyz(p[0]), xyz(p[3]), xyz(p[1]), xyz(p[2])])
        .map_err(|_| CornerError::Shape)?;
    Ok(Surface::Nurbs(Arc::new(
        NurbsSurface::new(knots()?, knots()?, net, None).map_err(|_| CornerError::Shape)?,
    )))
}

/// Solves the mitre of three or more chamfers at `v` (row `BL22`, [`ChamferCorner::Mitre`]):
/// [`apex_ends`] from the faces' own planes and rails gives each its chain of ridges; each
/// rail is trimmed at the plane of the chamfer across its first ridge (the one sharing its
/// support), and each face ends on its chain ([`FaceEnd::Mitred`]), each ridge one straight
/// rib shared by its two faces, by slot. The faces' planes are the chamfers' own: no face is
/// added.
pub(crate) fn apex(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
) -> Result<(), CornerError> {
    let at = ends_at(all, v);
    apex_of_ends(body, all, v, &at, reach, res)
}

/// [`apex`] of the ends `at` at `v`, found already.
pub(crate) fn apex_of_ends(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    at: &[At],
    reach: f64,
    res: Resolution,
) -> Result<(), CornerError> {
    let n = at.len();
    if n < 2 {
        return Err(CornerError::Faces);
    }
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let mut strips = Vec::with_capacity(n);
    let mut edges = Vec::with_capacity(n);
    for &x in at {
        let f = face_at(all, x)?;
        let plane = plane_of(f).ok_or_else(|| CornerError::NotPlane { edge: f.lead() })?;
        let (dir, _) = away(body, f.at_vertex(body, v), v)
            .map_err(|_| CornerError::Trim { edge: f.lead() })?;
        let line = |r: &FaceRail| match &r.curve {
            Curve::Line(l) => Ok((r.face, l.origin())),
            _ => Err(CornerError::Trim { edge: f.lead() }),
        };
        let [ra, rb] = &f.rails;
        let rails = [line(ra)?, line(rb)?];
        edges.push(f.at_vertex(body, v));
        strips.push(Strip { dir, plane, rails });
    }
    let ends =
        mitre_ends(body, v, vertex, &strips, &edges, 0.0, reach).ok_or(CornerError::Shape)?;
    // a support's plane: through the vertex, as each support at it is
    let support = |g: FaceId| -> Result<(Point3, Vec3, Surface), CornerError> {
        let surface = body.face(g).ok_or(CornerError::Faces)?.surface().clone();
        let Surface::Plane(p) = &surface else {
            return Err(CornerError::Shape);
        };
        Ok((vertex, Vec3::from(p.normal(Point2::new(0.0, 0.0))), surface))
    };
    let mut cut_slot = n + n * n;
    for (i, (&x, (chain, across))) in at.iter().zip(&ends.chains).enumerate() {
        // each rail ends on the plane across its end: the chamfer's across its end's ridge,
        // or the support cutting it there (row PF1297)
        let (Some(&a0), Some(&a1), Some(&p0), Some(&p1)) =
            (across.first(), across.last(), chain.first(), chain.last())
        else {
            return Err(CornerError::Faces);
        };
        let plane = |a: Across| -> Result<(Point3, Vec3), CornerError> {
            match a {
                Across::Ridge(j) => strips.get(j).map(|c| c.plane).ok_or(CornerError::Faces),
                Across::Cut(g) => support(g).map(|(q, m, _)| (q, m)),
            }
        };
        let (c0, c1) = (plane(a0)?, plane(a1)?);
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.lead());
        let [r0, r1] = &mut f.rails;
        let e0 = trim_rail(body, &surface, r0, x.2, c0.0, c0.1, res, edge)?;
        let e1 = trim_rail(body, &surface, r1, x.2, c1.0, c1.1, res, edge)?;
        for (e, k) in [(e0, p0), (e1, p1)] {
            let q = ends.points.get(k).copied().ok_or(CornerError::Faces)?;
            let gap = (e - q).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        // each ridge one curve for both its faces: from its lower point to its higher; each
        // cut its own, with its curve on the support too
        let mut ribs = Vec::with_capacity(across.len());
        let mut cuts = Vec::new();
        for (w, &a) in chain.windows(2).zip(across) {
            let &[p, q] = w else {
                return Err(CornerError::Faces);
            };
            let (lo, hi) = (p.min(q), p.max(q));
            let (Some(&p), Some(&q)) = (ends.points.get(lo), ends.points.get(hi)) else {
                return Err(CornerError::Faces);
            };
            let (curve, over) = segment(p, q)?;
            let mut rib = rib_on(f, &curve, over, res)?;
            let slot = match a {
                Across::Ridge(j) => n + n * i.min(j) + i.max(j),
                Across::Cut(g) => {
                    let (_, _, on) = support(g)?;
                    rib.on_face =
                        Some(pcurve_of(&curve, &on, over, res).map_err(CornerError::Pcurve)?);
                    cut_slot += 1;
                    cuts.push((cut_slot, g));
                    cut_slot
                }
            };
            ribs.push((slot, rib));
        }
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Mitred {
                vertex: v,
                ribs,
                cuts,
            };
        }
    }
    Ok(())
}

/// Solves a ball at `v`: trims each of the three or more equal rounds at its section through
/// the point their axes meet, ends each on that section's arc, and gives the sphere they
/// meet on (four or more where [`classify`] found one ball touching every support, row
/// `BL29b`). Where three radii differ (a suitcase corner [`classify`] routed here, row
/// `BL13`), the torus instead ([`suitcase_ball`]); where four supports' inner planes meet
/// on one ridge, two spheres and the round along it ([`ridge_ball`], row `BL29c`): one
/// builder for all, read from the radii and the supports. Three rounds beside curved faces are
/// [`quadric_ball`]'s, and three beside a plane's tangent seam into a cylinder
/// [`support_ball`]'s.
#[allow(clippy::too_many_arguments)]
pub(crate) fn ball(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(CornerShape, Vec<CornerFace>), CornerError> {
    let ball = |faces| Ok((CornerShape::RollingBall, faces));
    // three law rounds ending on one ball (row `PF1244`)
    if let Some(face) = crate::law_ball::solve(body, plan, asks, all, v, reach, res)? {
        return ball(vec![face]);
    }
    // three law rounds whose end balls differ, one ending on both its crossings (row `PF1244`)
    if let Some(face) = crate::law_coons::solve(body, plan, asks, all, v, reach, res)? {
        return Ok((CornerShape::UnequalPatch, vec![face]));
    }
    if let Some(faces) = support_ball::solve(body, plan, asks, all, v, reach, res, budget, stop)? {
        return ball(faces);
    }
    if let Some(face) = quadric_ball::solve(body, plan, asks, all, v, reach, res, budget, stop)? {
        return ball(vec![face]);
    }
    let at = ends_at(all, v);
    let n = at.len();
    if n < 3 {
        return Err(CornerError::Faces);
    }
    let mut axes = Vec::with_capacity(n);
    for &x in &at {
        let (c, u) = axis(face_at(all, x)?, x.2)?;
        axes.push((c, u));
    }
    let r = axes.first().map_or(0.0, |(c, _)| c.radius().mm());
    let equal = axes
        .iter()
        .all(|(c, _)| (c.radius().mm() - r).abs() <= 1e-12 * r.abs().max(c.radius().mm()));
    if !equal {
        if n != 3 {
            return Err(CornerError::Faces);
        }
        // two equal rounds and a larger one: the suitcase corner classify routed here
        return ball(vec![suitcase_ball(body, all, v, &at, &axes, reach, res)?]);
    }
    if n >= 4 {
        let point = body.vertex(v).ok_or(CornerError::Faces)?.point();
        let edges: Vec<EdgeId> = at
            .iter()
            .map(|&x| face_at(all, x).map(|f| f.at_vertex(body, v)))
            .collect::<Result<_, _>>()?;
        let floor = RIDGE * res.approx().mm();
        match shrunk_apex(body, v, point, &edges, r, floor) {
            Some(Apex::One) => {}
            Some(Apex::Ridge(ridge)) => {
                return ball(ridge_ball(body, all, v, &at, &axes, &ridge, reach, res)?);
            }
            Some(Apex::Split) | None => return Err(CornerError::Faces),
        }
    }
    let lines: Vec<(Point3, Vec3)> = axes.iter().map(|(c, u)| (c.frame().origin(), *u)).collect();
    let (centre, gap) = meet(&lines).ok_or(CornerError::AxesApart { gap: f64::INFINITY })?;
    if !(gap <= reach) {
        return Err(CornerError::AxesApart { gap });
    }
    // trim each round's rails at its section through the centre
    let mut feet: Vec<[(FaceId, Point3); 2]> = Vec::with_capacity(n);
    for (&x, (_, u)) in at.iter().zip(&axes) {
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.lead());
        let [r0, r1] = &mut f.rails;
        let p0 = trim_rail(body, &surface, r0, x.2, centre, *u, res, edge)?;
        let p1 = trim_rail(body, &surface, r1, x.2, centre, *u, res, edge)?;
        feet.push([(r0.face, p0), (r1.face, p1)]);
    }
    // each support's two rail ends are one foot
    let mut points: Vec<(FaceId, Point3)> = Vec::with_capacity(n);
    for &(face, p) in feet.iter().flatten() {
        match points.iter().find(|(g, _)| *g == face) {
            Some((_, q)) => {
                let gap = (p - *q).length();
                if !(gap <= reach) {
                    return Err(CornerError::Apart { gap });
                }
            }
            None => points.push((face, p)),
        }
    }
    if points.len() != n {
        return Err(CornerError::Faces);
    }
    let dirs: Vec<Vec3> = points.iter().map(|(_, p)| *p - centre).collect();
    let sphere = sphere_on(centre, r, &dirs)?;
    let mut ribs = Vec::with_capacity(n);
    for (slot, ((&x, (_, u)), pair)) in at.iter().zip(&axes).zip(&feet).enumerate() {
        let [(_, p), (_, q)] = *pair;
        let (curve, over) = arc(centre, *u, r, p, q)?;
        end_on(all, x, v, slot, &curve, over, &sphere, res, &mut ribs)?;
    }
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    ball(vec![CornerFace {
        vertex: v,
        surface: sphere,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: Vec::new(),
        seams: Vec::new(),
        pole: false,
    }])
}

/// Solves a corner of four equal rounds whose supports' inner planes meet on one ridge
/// (row `BL29c`; [`shrunk_apex`] found it): the shrunk solid's corner is that edge, so the rounded
/// corner is the sphere about each of its ends and the round about it, `r` from both
/// supports of `ridge.pair` (research 80 "`BL29c` as built").
///
/// Each ball's two rounds (those on its third support) are trimmed at their sections
/// through the point their axes meet, checked within `reach` of the ridge's end and to
/// leave one foot on the third support; each round ends on its section's arc on that
/// sphere. The ridge round's ends are its sections through the two centres, arcs between
/// the feet on the pair's supports, each shared by a sphere and the round; it meets each
/// support of the pair on the line between that support's two feet, each foot checked
/// within `reach` of its end's section of the round. Three faces: two spheres and a
/// cylinder.
#[allow(clippy::too_many_arguments)]
fn ridge_ball(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    at: &[At],
    axes: &[(scx_surface::Cylinder, Vec3)],
    ridge: &Ridge,
    reach: f64,
    res: Resolution,
) -> Result<Vec<CornerFace>, CornerError> {
    let n = at.len();
    let r = axes.first().map_or(0.0, |(c, _)| c.radius().mm());
    // the ball each round ends on: the one whose third support it rests on
    let mut side = Vec::with_capacity(n);
    for &x in at {
        let f = face_at(all, x)?;
        let faces = [f.rails[0].face, f.rails[1].face];
        let (k, third) = ridge
            .third
            .iter()
            .enumerate()
            .find(|(_, t)| faces.contains(t))
            .ok_or(CornerError::Faces)?;
        let other = faces.iter().find(|g| *g != third);
        if !other.is_some_and(|g| ridge.pair.contains(g)) {
            return Err(CornerError::Faces);
        }
        side.push(k);
    }
    // each ball's centre: where its two rounds' axes meet, by the ridge's end
    let mut centres = ridge.centres;
    for (k, centre) in centres.iter_mut().enumerate() {
        let lines: Vec<(Point3, Vec3)> = axes
            .iter()
            .zip(&side)
            .filter(|(_, s)| **s == k)
            .map(|((c, u), _)| (c.frame().origin(), *u))
            .collect();
        if lines.len() != 2 {
            return Err(CornerError::Faces);
        }
        let (c, gap) = meet(&lines).ok_or(CornerError::AxesApart { gap: f64::INFINITY })?;
        let gap = gap.max((c - *centre).length());
        if !(gap <= reach) {
            return Err(CornerError::AxesApart { gap });
        }
        *centre = c;
    }
    let [c0, c1] = centres;
    let u = (c1 - c0).normalized().ok_or(CornerError::Shape)?.as_vec();
    // trim each round at its section through its ball's centre
    let mut feet: Vec<[(FaceId, Point3); 2]> = Vec::with_capacity(n);
    for ((&x, (_, w)), &k) in at.iter().zip(axes).zip(&side) {
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.lead());
        let [r0, r1] = &mut f.rails;
        let c = centres.get(k).copied().ok_or(CornerError::Faces)?;
        let p0 = trim_rail(body, &surface, r0, x.2, c, *w, res, edge)?;
        let p1 = trim_rail(body, &surface, r1, x.2, c, *w, res, edge)?;
        feet.push([(r0.face, p0), (r1.face, p1)]);
    }
    // each ball's foot on a support, one for both its rounds there
    let foot = |k: usize, g: FaceId| -> Result<Point3, CornerError> {
        let mut found: Option<Point3> = None;
        for (pair, _) in feet.iter().zip(&side).filter(|(_, s)| **s == k) {
            for &(h, p) in pair {
                if h != g {
                    continue;
                }
                if let Some(q) = found {
                    let gap = (p - q).length();
                    if !(gap <= reach) {
                        return Err(CornerError::Apart { gap });
                    }
                } else {
                    found = Some(p);
                }
            }
        }
        found.ok_or(CornerError::Faces)
    };
    let [fp, fq] = ridge.pair;
    let mut on_pair = Vec::with_capacity(2);
    let mut faces = Vec::with_capacity(3);
    let mut seams = Vec::with_capacity(2);
    for (k, (&centre, &third)) in centres.iter().zip(&ridge.third).enumerate() {
        let (p, q, t) = (foot(k, fp)?, foot(k, fq)?, foot(k, third)?);
        // the ridge round's end: both feet in its section through the centre, `r` from it
        for w in [p, q] {
            let d = w - centre;
            let gap = d.dot(u).abs().max((d.length() - r).abs());
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        on_pair.push([p, q]);
        let sphere = sphere_on(centre, r, &[p - centre, q - centre, t - centre])?;
        let mut ribs = Vec::with_capacity(3);
        for (slot, ((&x, (_, w)), pair)) in at.iter().zip(axes).zip(&feet).enumerate() {
            if side.get(slot) != Some(&k) {
                continue;
            }
            let [(_, a), (_, b)] = *pair;
            let (curve, over) = arc(centre, *w, r, a, b)?;
            end_on(all, x, v, slot, &curve, over, &sphere, res, &mut ribs)?;
        }
        let (curve, over) = arc(centre, u, r, p, q)?;
        ribs.push((
            n + k,
            pcurve_of(&curve, &sphere, over, res).map_err(CornerError::Pcurve)?,
        ));
        seams.push(Seam {
            slot: n + k,
            curve,
            over,
        });
        let like = at
            .iter()
            .zip(&side)
            .find(|(_, s)| **s == k)
            .map(|(x, _)| *x)
            .ok_or(CornerError::Faces)?;
        faces.push(CornerFace {
            vertex: v,
            surface: sphere,
            ribs,
            like,
            sides: SidesFrom::Rib,
            contacts: Vec::new(),
            seams: Vec::new(),
            pole: false,
        });
    }
    // the ridge round: about the line through the centres, its seam opposite the patch
    let [[p0, q0], [p1, q1]] = *on_pair.as_slice() else {
        return Err(CornerError::Faces);
    };
    let mid = (p0 - c0) + (q0 - c0);
    let frame = Frame::new(c0, u, -mid).ok_or(CornerError::Shape)?;
    let round = Surface::Cylinder(
        scx_surface::Cylinder::new(frame, Length::from_mm(r), Sense::Forward)
            .map_err(|_| CornerError::Shape)?,
    );
    let mut ribs = Vec::with_capacity(2);
    for s in &seams {
        ribs.push((
            s.slot,
            pcurve_of(&s.curve, &round, s.over, res).map_err(CornerError::Pcurve)?,
        ));
    }
    let mut contacts = Vec::with_capacity(2);
    for (g, a, b) in [(fp, p0, p1), (fq, q0, q1)] {
        let (curve, over) = segment(a, b)?;
        let support = body.face(g).ok_or(CornerError::Faces)?.surface();
        contacts.push(Contact {
            on_face_stands: None,
            face: g,
            on_corner: pcurve_of(&curve, &round, over, res).map_err(CornerError::Pcurve)?,
            on_face: pcurve_of(&curve, support, over, res).map_err(CornerError::Pcurve)?,
            curve,
            over,
        });
    }
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    faces.push(CornerFace {
        vertex: v,
        surface: round,
        ribs,
        like,
        sides: SidesFrom::Contact,
        contacts,
        seams,
        pole: false,
    });
    Ok(faces)
}

/// The sphere of radius `r` about `centre` for a patch whose corners lie along `dirs` from it,
/// its poles and seam clear of the patch (`sphere_on`); `None` where the corners span a
/// hemisphere.
#[must_use]
pub fn patch_sphere(centre: Point3, r: f64, dirs: &[Vec3]) -> Option<Surface> {
    sphere_on(centre, r, dirs).ok()
}

/// The sphere of radius `r` about `centre` whose patch's feet lie along `dirs` from it: the
/// seam opposite the feet, the poles a quarter turn from their middle, the direction as far
/// from every foot (the least-squares solution of `w · d = r²`, exact for three feet). The
/// patch is the feet's spherical polygon (a convex vertex's normals), inside the hemisphere
/// about that middle wherever the feet are. `Wide` where they span a hemisphere.
pub(crate) fn sphere_on(centre: Point3, r: f64, dirs: &[Vec3]) -> Result<Surface, CornerError> {
    // (sum w w^T) d = r² sum w, symmetric: its columns are its rows. Solved for the feet
    // over r (u = w / r: (sum u u^T) d = r sum u, the same direction), so the system is of
    // unit size whatever the radius: a round of 0.001 mm made it of size 1e-6 and its
    // determinant 1e-18, under `solve3`'s floor, read as feet spanning a hemisphere
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let (mut c0, mut c1, mut c2, mut rhs) = (zero, zero, zero, zero);
    for w in dirs {
        let u = *w / r;
        c0 += u * u.x;
        c1 += u * u.y;
        c2 += u * u.z;
        rhs += u;
    }
    let d = solve3([c0, c1, c2], rhs)
        .and_then(Vec3::normalized)
        .ok_or(CornerError::Wide)?
        .as_vec();
    if !dirs.iter().all(|w| w.dot(d) > 1e-9 * r) {
        return Err(CornerError::Wide);
    }
    let first = dirs.first().copied().ok_or(CornerError::Faces)?;
    let frame = Frame::new(centre, d.cross(first), -d).ok_or(CornerError::Shape)?;
    Ok(Surface::Sphere(
        Sphere::new(frame, Length::from_mm(r), Sense::Forward).map_err(|_| CornerError::Shape)?,
    ))
}

/// The circle about `axis` through `centre` from `p` to `q` (both at `radius`), the short way
/// round (under a half turn), and its arc.
pub(crate) fn arc(
    centre: Point3,
    axis: Vec3,
    radius: f64,
    p: Point3,
    q: Point3,
) -> Result<(Curve, Extent1d), CornerError> {
    let (wp, wq) = (p - centre, q - centre);
    let z = if axis.dot(wp.cross(wq)) >= 0.0 {
        axis
    } else {
        -axis
    };
    let frame = Frame::new(centre, z, wp).ok_or(CornerError::Shape)?;
    let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)
        .map_err(|_| CornerError::Shape)?;
    let y = frame.y().as_vec();
    let x_axis = frame.x().as_vec();
    let angle = fmath::atan2(wq.dot(y), wq.dot(x_axis));
    let over = Extent1d::new(0.0, angle)
        .filter(|o| o.length() > 0.0 && angle < core::f64::consts::PI)
        .ok_or(CornerError::Shape)?;
    Ok((Curve::Circle(circle), over))
}

/// Ends face end `x` on rib `curve` over `over` at `slot`, and adds the rib's pcurve on the
/// corner's `surface` to `ribs`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn end_on(
    all: &mut [Vec<BlendFace>],
    x: At,
    v: VertexId,
    slot: usize,
    curve: &Curve,
    over: Extent1d,
    surface: &Surface,
    res: Resolution,
    ribs: &mut Vec<(usize, Curve2)>,
) -> Result<(), CornerError> {
    let on_corner = pcurve_of(curve, surface, over, res).map_err(CornerError::Pcurve)?;
    end_on_with(all, x, v, slot, curve, over, on_corner, res, ribs)
}

/// [`end_on`] with the rib's pcurve on the corner's surface given (`on_corner`, exact by
/// construction: a side of a patch's domain).
#[allow(clippy::too_many_arguments)]
fn end_on_with(
    all: &mut [Vec<BlendFace>],
    x: At,
    v: VertexId,
    slot: usize,
    curve: &Curve,
    over: Extent1d,
    on_corner: Curve2,
    res: Resolution,
    ribs: &mut Vec<(usize, Curve2)>,
) -> Result<(), CornerError> {
    ribs.push((slot, on_corner));
    let f = face_at(all, x)?;
    let rib = rib_on(f, curve, over, res)?;
    if let Some(end) = f.ends.get_mut(x.2) {
        *end = FaceEnd::Rounded {
            vertex: v,
            slot,
            rib,
        };
    }
    Ok(())
}

/// Solves a suitcase corner at `v` (row `BL13`; [`suitcase`] routed it): the large round `R`
/// is trimmed at its section through the torus's centre, where its axis meets the plane of
/// the small axes, and each small round `r` at its section through its axis's foot from the
/// large axis, `R - r` from the centre. The torus (major `R - r`, minor `r`, a horn torus at
/// `R = 2 r`) meets the large round on its outer equator, each small round on a meridian,
/// and the small rounds' shared face on its top circle, a new edge there.
fn suitcase_ball(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    at: &[At],
    axes: &[(scx_surface::Cylinder, Vec3)],
    reach: f64,
    res: Resolution,
) -> Result<CornerFace, CornerError> {
    let radius = |k: usize| axes.get(k).map_or(0.0, |(c, _)| c.radius().mm());
    let same = |x: f64, y: f64| (x - y).abs() <= 1e-12 * x.abs().max(y.abs());
    let (big, small) = if same(radius(0), radius(1)) {
        (2, [0, 1])
    } else if same(radius(0), radius(2)) {
        (1, [0, 2])
    } else {
        (0, [1, 2])
    };
    let (big_r, r) = (radius(big), radius(small[0]));
    let m = big_r - r;
    let (cb, ub) = axes.get(big).ok_or(CornerError::Faces)?;
    let ob = cb.frame().origin();
    // the centre: the large axis meets the plane of the small axes (square to it)
    let (c0, _) = axes.get(small[0]).ok_or(CornerError::Faces)?;
    let centre = ob + *ub * ub.dot(c0.frame().origin() - ob);
    // each small axis's foot from the large axis, R - r out in that plane
    let mut feet_axis = [centre; 2];
    for (foot, &k) in feet_axis.iter_mut().zip(&small) {
        let (c, u) = axes.get(k).ok_or(CornerError::Faces)?;
        let o = c.frame().origin();
        let f = o + *u * u.dot(centre - o);
        let w = f - centre;
        let gap = w.dot(*ub).abs().max((w.length() - m).abs());
        if !(gap <= reach) {
            return Err(CornerError::AxesApart { gap });
        }
        *foot = f;
    }
    // trim: the large round at the centre's section, each small one at its foot's
    let mut ends: Vec<[(FaceId, Point3); 2]> = Vec::with_capacity(3);
    for (k, (&x, (_, u))) in at.iter().zip(axes).enumerate() {
        let q = match small.iter().position(|&s| s == k) {
            Some(i) => feet_axis.get(i).copied().ok_or(CornerError::Faces)?,
            None => centre,
        };
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.lead());
        let [r0, r1] = &mut f.rails;
        let p0 = trim_rail(body, &surface, r0, x.2, q, *u, res, edge)?;
        let p1 = trim_rail(body, &surface, r1, x.2, q, *u, res, edge)?;
        ends.push([(r0.face, p0), (r1.face, p1)]);
    }
    let get = |k: usize| ends.get(k).copied().ok_or(CornerError::Faces);
    let (eb, e0, e1) = (get(big)?, get(small[0])?, get(small[1])?);
    // the shared face of the small rounds, and each one's foot there
    let top = e0
        .iter()
        .map(|(g, _)| *g)
        .find(|g| e1.iter().any(|(h, _)| h == g))
        .ok_or(CornerError::Faces)?;
    let on = |e: [(FaceId, Point3); 2], g: FaceId| {
        e.iter()
            .find(|(h, _)| *h == g)
            .map(|(_, p)| *p)
            .ok_or(CornerError::Faces)
    };
    let off = |e: [(FaceId, Point3); 2]| {
        e.iter()
            .find(|(h, _)| *h != top)
            .copied()
            .ok_or(CornerError::Faces)
    };
    let (t0, t1) = (on(e0, top)?, on(e1, top)?);
    // each small round's other foot is the large round's on that face
    for e in [e0, e1] {
        let (g, p) = off(e)?;
        let gap = (p - on(eb, g)?).length();
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
    }
    // the torus: z along the large axis toward the corner, the seam opposite the patch
    let mid = (feet_axis[0] - centre) + (feet_axis[1] - centre);
    let frame = Frame::new(centre, *ub, -mid).ok_or(CornerError::Shape)?;
    let torus = if same(m, r) {
        scx_surface::Torus::horn(frame, Length::from_mm(r), Sense::Forward)
    } else {
        scx_surface::Torus::new(
            frame,
            Length::from_mm(m),
            Length::from_mm(r),
            Sense::Forward,
        )
    }
    .map_err(|_| CornerError::Shape)?;
    let surface = Surface::Torus(torus);
    let mut ribs = Vec::with_capacity(3);
    for (k, &x) in at.iter().enumerate() {
        let (_, u) = axes.get(k).ok_or(CornerError::Faces)?;
        let [(_, p), (_, q)] = get(k)?;
        let (curve, over) = match small.iter().position(|&s| s == k) {
            Some(i) => arc(
                feet_axis.get(i).copied().ok_or(CornerError::Faces)?,
                *u,
                r,
                p,
                q,
            )?,
            None => arc(centre, *u, big_r, p, q)?,
        };
        end_on(all, x, v, k, &curve, over, &surface, res, &mut ribs)?;
    }
    // the top circle, R - r about the large axis on the shared face
    let support = body.face(top).ok_or(CornerError::Faces)?.surface();
    let lift = t0 - feet_axis[0];
    let (curve, over) = arc(centre + lift, *ub, m, t0, t1)?;
    let contact = Contact {
        on_face_stands: None,
        face: top,
        on_corner: pcurve_of(&curve, &surface, over, res).map_err(CornerError::Pcurve)?,
        on_face: pcurve_of(&curve, support, over, res).map_err(CornerError::Pcurve)?,
        curve,
        over,
    };
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    Ok(CornerFace {
        vertex: v,
        surface,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: vec![contact],
        seams: Vec::new(),
        pole: false,
    })
}

/// Solves a setback corner at `v` (row `BL14d`) on its `hole`: each round's rails trimmed at
/// its section's plane (through the ball's centre, square to the edge; for a convex N x N
/// corner's rib, [`crate::SectionForm::Rib`], each rail at the plane square to the edge
/// through its own end), each rail end checked
/// against the section's end on its face within `reach`, and the face's end at `v` the
/// section arc as rib `slot` `i` (section `i`'s round). Gives each section's face end, in
/// the hole's loop order.
pub(crate) fn setback(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    hole: &crate::SetbackHole,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<At>, CornerError> {
    let at = ends_at(all, v);
    if at.len() != hole.sections.len() {
        return Err(CornerError::Faces);
    }
    let mut out = Vec::with_capacity(at.len());
    for (slot, section) in hole.sections.iter().enumerate() {
        let x = *at
            .iter()
            .find(|x| {
                all.get(x.0)
                    .and_then(|f| f.get(x.1))
                    .is_some_and(|f| f.covers(section.edge))
            })
            .ok_or(CornerError::Faces)?;
        let rib = matches!(section.form, crate::SectionForm::Rib { .. });
        let (q, n) = section.plane();
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.lead());
        let net = f.exact.is_none();
        for r in &mut f.rails {
            let want = section
                .faces
                .iter()
                .zip(section.ends)
                .find_map(|(g, e)| (*g == r.face).then_some(e))
                .ok_or(CornerError::Faces)?;
            // a net round's rail (a Gⁿ section's, row PT12) at its foot of the section's end
            let p = if net {
                crate::turn::trim_net_to(body, r, x.2, want, reach, res, edge, budget, stop)?
            } else if matches!(r.curve, Curve::Line(_)) {
                // a convex N x N corner's rib (row `PF6121`): each rail at its own end, the
                // plane square to the edge through it (on drafted faces the ends lie at
                // different distances along the edge)
                let (q, n) = if rib { (want, section.along) } else { (q, n) };
                trim_rail(body, &surface, r, x.2, q, n, res, edge)?
            } else {
                // an analytic round on a curved edge (a circle rail, row `PF1128`): its rail at
                // its own foot of the sections end, in the runs period (row `PF898`)
                crate::turn::trim_exact_to(
                    body, &surface, r, x.2, want, reach, res, edge, budget, stop,
                )?;
                r.curve
                    .point(if x.2 == 0 { r.over.min() } else { r.over.max() })
            };
            let gap = (p - want).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        let rib = if net {
            let ball = matches!(section.form, crate::SectionForm::Ball { .. });
            let rib = crate::turn::rib_on_net(f, &section.curve, section.over, res, budget, stop)
                .map_err(|e| match e {
                // the round's own curve only at its ends: between them, on faces that bend
                // enough, it stands off the net by more than the approximation tolerance
                CornerError::Pcurve(_) if ball => CornerError::RibOffRound { edge },
                e => e,
            })?;
            // the patch is tangent to the rib's own field: the round's face is within the rest
            if let crate::SectionForm::Ball { centre, .. } = &section.form {
                let (on, _) = crate::turn::net_of(f)?;
                crate::mixed::rib_normal::prove(
                    edge,
                    &on,
                    &rib.on_blend,
                    &section.curve,
                    centre,
                    budget,
                    stop,
                )?;
            }
            rib
        } else {
            rib_on(f, &section.curve, section.over, res)?
        };
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib,
            };
        }
        out.push(x);
    }
    Ok(out)
}

impl scx_brep::Located for CornerError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotCylinder { edge }
            | Self::NotPlane { edge }
            | Self::Trim { edge }
            | Self::NotNet { edge }
            | Self::OffItsTurn { edge }
            | Self::Leaves { edge }
            | Self::RibOffRound { edge }
            | Self::ChamferOnNet { edge, .. } => edge.loci(),
            Self::RailShort { edge, end, .. } => [edge.loci(), end.loci()].concat(),
            Self::Trace(c0) => c0.at().loci(),
            Self::Mixed(c0) => c0.loci(),
            Self::BallUnread(c0) => c0.loci(),
            Self::SplitEndOffSupport { face }
            | Self::SideCutOffFace { face }
            | Self::TurnsPassed { face }
            | Self::TurnsNotToldApart { face }
            | Self::ArcOffFloor { face } => face.loci(),
            Self::LawCornersCross { from, to, .. } => [from.loci(), to.loci()].concat(),
            Self::Faces
            | Self::NoBall
            | Self::AxesApart { .. }
            | Self::NearStraight { .. }
            | Self::Apart { .. }
            | Self::Contenders { .. }
            | Self::Strayed { .. }
            | Self::LawCornerPastEnd { .. }
            | Self::Wide
            | Self::Shape
            | Self::Pcurve(..)
            | Self::OverPole { .. }
            | Self::MeetingUndecided { .. }
            | Self::MeetingRefused { .. }
            | Self::Fit { .. }
            | Self::TeeUnanswered
            | Self::TeeRuns { .. }
            | Self::SectionMitre { .. }
            | Self::Patch
            | Self::EndFace(..)
            | Self::Exhausted(..)
            | Self::Stopped
            | Self::Foot(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for CornerEvent {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::End(c0) => c0.loci(),
            Self::Join(..)
            | Self::Turn(..)
            | Self::Ball
            | Self::Mixed
            | Self::Facet
            | Self::Apex
            | Self::Setback
            | Self::Bridge => Vec::new(),
        }
    }
}

impl scx_brep::Located for LeastSetbackError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Plan(c0) => c0.loci(),
            Self::NotMeet { vertex } => vertex.loci(),
            Self::Setback(c0) => c0.loci(),
        }
    }
}

impl scx_brep::Located for SetbackError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotLine { edge }
            | Self::NoSize { edge }
            | Self::TooShort { edge, .. }
            | Self::TooLong { edge, .. }
            | Self::NoSetback { edge }
            | Self::NoSection { edge, .. }
            | Self::LawNotLinear { edge } => edge.loci(),
            Self::NotPlanar { face }
            | Self::FaceCorner { face }
            | Self::NoCrossing { face, .. } => face.loci(),
            Self::NoVertex { vertex } | Self::NotRing { vertex } => vertex.loci(),
            Self::Size { edge, cause } => [edge.loci(), cause.loci()].concat(),
            Self::NeverClears { edge, beside } => [edge.loci(), beside.loci()].concat(),
            Self::Exhausted(_) | Self::Stopped => Vec::new(),
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod spokes {
    use scx_num::units::Length;
    use scx_surface::Cylinder;

    use super::*;

    const R: f64 = 10.0;

    /// The frame at `o` whose normal leans off z by `tilt` towards x.
    fn frame(o: Point3, tilt: f64) -> Frame {
        let z = Vec3::new(fmath::sin(tilt), 0.0, fmath::cos(tilt));
        Frame::new(o, z, Vec3::new(0.0, 1.0, 0.0)).unwrap()
    }

    fn cylinder(tilt: f64) -> Surface {
        let c = Cylinder::new(
            frame(Point3::ORIGIN, tilt),
            Length::from_mm(R),
            Sense::Forward,
        );
        Surface::Cylinder(c.unwrap())
    }

    fn res() -> Resolution {
        Resolution::DEFAULT
    }

    fn holds(plane: &Surface, support: &Surface, point: Point3, foot: Point3) -> bool {
        spoke_holds(plane, point, SpokeKind::Lean, support, foot, res())
    }

    /// A line on a plane: its far end stands `h` off it, within the approximation tolerance and
    /// past it by a part in a thousand.
    #[test]
    fn a_line_is_held_to_a_plane_within_the_approximation_tolerance() {
        let support = Surface::Plane(Plane::new(frame(Point3::ORIGIN, 0.0)));
        let cut = Surface::Plane(Plane::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap(),
        ));
        for (h, on) in [(0.0, true), (0.999, true), (1.001, false)] {
            let foot = Point3::new(0.0, 3.0, h * res().approx().mm());
            assert_eq!(holds(&cut, &support, Point3::ORIGIN, foot), on, "{h}");
        }
    }

    /// A ruling is held, and a line that drifts off it by up to the approximation tolerance at
    /// its far end, short or long. Past that it is refused, though a short one is near the
    /// cylinder: no edge on the cylinder has such a line.
    #[test]
    fn a_line_on_a_cylinder_is_held_along_a_ruling_only() {
        let support = cylinder(0.0);
        // a plane through the axis
        let axial = Surface::Plane(Plane::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        let at = |angle: f64, z: f64| Point3::new(R * fmath::cos(angle), R * fmath::sin(angle), z);
        let drift = res().approx().mm() / R;
        for z in [1.0, 40.0] {
            assert!(holds(&axial, &support, at(0.0, 0.0), at(0.0, z)));
            assert!(holds(&axial, &support, at(0.0, 0.0), at(0.9 * drift, z)));
            assert!(!holds(&axial, &support, at(0.0, 0.0), at(1.1 * drift, z)));
        }
        assert!(!holds(&axial, &support, at(0.0, 0.0), at(0.5, 0.0)));
    }

    /// The arc where a plane cuts a cylinder square is held, and the ellipse where it cuts it
    /// at a slant (row `PF973`), from rounding off square to well off it. A foot off that
    /// ellipse by twice the approximation tolerance is not.
    #[test]
    fn a_square_or_slanted_cut_is_held_and_a_foot_off_it_is_not() {
        let cut = Surface::Plane(Plane::new(frame(Point3::ORIGIN, 0.0)));
        let off = 2.0 * res().approx().mm();
        for tilt in [0.0, 0.9 * FLUSH, 1.1 * FLUSH, 1e-3, 0.3, -0.3] {
            // the plane z = 0 cuts the cylinder where x cos(tilt) and y lie on the circle of R
            let on = |angle: f64, out: f64| {
                Point3::new(
                    (R + out) * fmath::cos(angle) / fmath::cos(tilt),
                    (R + out) * fmath::sin(angle),
                    0.0,
                )
            };
            let support = cylinder(tilt);
            assert!(holds(&cut, &support, on(0.0, 0.0), on(0.5, 0.0)), "{tilt}");
            assert!(holds(&cut, &support, on(0.5, 0.0), on(-1.0, 0.0)), "{tilt}");
            assert!(!holds(&cut, &support, on(0.0, 0.0), on(0.5, off)), "{tilt}");
        }
    }

    /// A plane cuts a sphere in a circle (row `PF974`): the arc of a great circle and of a
    /// small one is held, a foot off the small one by twice the approximation tolerance is
    /// not.
    #[test]
    fn a_planes_cut_of_a_sphere_is_held_and_a_foot_off_it_is_not() {
        let s = Surface::Sphere(
            Sphere::new(
                frame(Point3::ORIGIN, 0.0),
                Length::from_mm(R),
                Sense::Forward,
            )
            .unwrap(),
        );
        let off = 2.0 * res().approx().mm();
        for h in [0.0, 0.6 * R, -0.3 * R] {
            let cut = Surface::Plane(Plane::new(frame(Point3::new(0.0, 0.0, h), 0.0)));
            let rho = (R * R - h * h).sqrt();
            let on = |angle: f64, out: f64| {
                Point3::new(
                    (rho + out) * fmath::cos(angle),
                    (rho + out) * fmath::sin(angle),
                    h,
                )
            };
            assert!(holds(&cut, &s, on(0.0, 0.0), on(0.3, 0.0)), "{h}");
            assert!(holds(&cut, &s, on(1.0, 0.0), on(-0.5, 0.0)), "{h}");
            assert!(!holds(&cut, &s, on(0.0, 0.0), on(0.3, off)), "{h}");
        }
    }

    fn cut(o: Point3, n: Vec3) -> Surface {
        let x = if n.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        Surface::Plane(Plane::new(Frame::new(o, n, x).unwrap()))
    }

    fn torus() -> Surface {
        let t = scx_surface::Torus::new(
            Frame::WORLD,
            Length::from_mm(10.0),
            Length::from_mm(3.0),
            Sense::Forward,
        );
        Surface::Torus(t.unwrap())
    }

    /// The spoke on a torus from `foot` to `point` by the plane `plane`, held on it, with its
    /// ends where they belong and every point of it on the plane.
    fn spoke_on(plane: &Surface, support: &Surface, point: Point3, foot: Point3) -> Curve {
        assert!(holds(plane, support, point, foot));
        let SpokePiece { curve, over, .. } =
            spoke_curve(plane, point, SpokeKind::Lean, support, foot, res()).unwrap();
        let near = res().approx().mm();
        assert!(curve.point(over.min()).distance(foot) <= near);
        assert!(curve.point(over.max()).distance(point) <= near);
        let Surface::Plane(p) = plane else { panic!() };
        let n = Vec3::from(p.frame().z());
        for i in 0..=16 {
            let q = curve.point(over.min() + over.length() * f64::from(i) / 16.0);
            assert!((q - p.frame().origin()).dot(n).abs() <= near, "{i}");
        }
        curve
    }

    /// A plane through a torus's axis cuts it in a meridian: the spoke is the short arc of the
    /// tube's circle from the foot to the vertex (the pin's `calc_end_cap_edges` cuts every side
    /// face by the cap's plane), where the chord was refused.
    #[test]
    fn a_plane_through_a_torus_s_axis_gives_the_tube_s_arc() {
        let support = torus();
        let plane = cut(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0));
        let point = Point3::new(10.0, 0.0, 3.0);
        let a = 0.7_f64;
        let foot = Point3::new(10.0 + 3.0 * fmath::sin(a), 0.0, 3.0 * fmath::cos(a));
        let curve = spoke_on(&plane, &support, point, foot);
        assert!(matches!(curve, Curve::Circle(_)), "{curve:?}");
        let chord = Line::through(foot, point).unwrap();
        let gap = curve_surface_gap(
            &Curve::Line(chord),
            &Extent1d::new(0.0, 1.0).unwrap(),
            &support,
            Aim::Against(res().approx().mm()),
            &mut Budget::new(SPOKE_WORK),
            &Stop::new(),
        );
        assert!(gap.is_ok_and(|g| !(g.upper() <= res().approx().mm())));
    }

    /// A plane along the axis but off it (`x = 8`, between the tube's inner and outer
    /// equators) cuts a torus in a spiric section, which has no closed form: the spoke is the
    /// general intersector's branch, certified on both surfaces, from the foot to the vertex.
    #[test]
    fn a_plane_off_a_torus_s_axis_gives_the_traced_spiric_piece() {
        let support = torus();
        let plane = cut(Point3::new(8.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let point = Point3::new(8.0, 6.0, 3.0);
        let rho = (64.0_f64 + 49.0).sqrt();
        let foot = Point3::new(8.0, 7.0, (9.0 - (rho - 10.0) * (rho - 10.0)).sqrt());
        let curve = spoke_on(&plane, &support, point, foot);
        assert!(matches!(curve, Curve::Nurbs(_)), "{curve:?}");
    }

    /// Row SD293: the spoke's tracing asks `intersect_within`, which leaves a crossing branch
    /// past the tolerance as traced instead of refitting it; the spoke drops every such branch
    /// either way (`spoke_traced`), so the branches it keeps are those of `intersect`, to the
    /// bit, and the traced spiric spoke is one of them.
    #[test]
    fn the_spoke_keeps_the_same_branches_whether_or_not_loose_ones_are_refitted() {
        let support = torus();
        let plane = cut(Point3::new(8.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let point = Point3::new(8.0, 6.0, 3.0);
        let rho = (64.0_f64 + 49.0).sqrt();
        let foot = Point3::new(8.0, 7.0, (9.0 - (rho - 10.0) * (rho - 10.0)).sqrt());
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (se, pe) =
            section_windows(&plane, point, &support, foot, res(), &mut budget, &stop).unwrap();
        let within = res().approx();
        let kept = |within_only: bool| {
            let ask = if within_only {
                scx_ssi::general::intersect_within
            } else {
                scx_ssi::general::intersect
            };
            let traced = ask(
                &support,
                &se,
                &plane,
                &pe,
                [Accuracy::ZERO; 2],
                res(),
                within,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let owed: Vec<Owed> = traced.debts().collect();
            let kept: Vec<_> = traced
                .branches
                .into_iter()
                .filter(|b| spoke_traced(b, within))
                .collect();
            (kept, owed)
        };
        let (refitted, owed) = kept(false);
        assert!(!refitted.is_empty());
        assert_eq!(kept(true), (refitted.clone(), owed.clone()));
        let Surface::Plane(p) = &plane else { panic!() };
        let piece = section_spoke(p, &plane, point, &support, foot, res()).unwrap();
        assert!(
            refitted.iter().any(|b| {
                let c = Curve::Nurbs(b.curve.clone());
                c == piece.curve || c.reversed() == piece.curve
            }),
            "{:?}",
            piece.curve
        );
    }

    /// A circle lies in the cap's plane by its frame (`proved_in_plane`): its own plane, or
    /// one leaning off it by less than the tolerance over its radius; tilted farther, or
    /// off the plane, it is not, and the next edge is no spoke's.
    #[test]
    fn a_circle_is_proved_in_the_cap_plane_by_its_frame() {
        let circle = |n: Vec3| {
            let f = Frame::new(Point3::new(0.0, 0.0, 7.0), n, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(10.0), Sense::Forward).unwrap())
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let (tol, z) = (1e-5, Vec3::new(0.0, 0.0, 1.0));
        let on = |c: &Curve, at: f64| proved_in_plane(c, over, Point3::new(5.0, 3.0, at), z, tol);
        assert!(on(&circle(z), 7.0));
        assert!(on(&circle(Vec3::new(0.0, 0.5e-6, 1.0)), 7.0));
        assert!(!on(&circle(Vec3::new(0.0, 2e-6, 1.0)), 7.0));
        assert!(!on(&circle(z), 7.0 + 2e-5));
    }

    /// A slanted plane cuts a cone in an ellipse: the spoke is its short arc.
    #[test]
    fn a_slanted_plane_gives_the_cone_s_ellipse_arc() {
        let half = 0.5_f64;
        let t = fmath::tan(half);
        let cone = scx_surface::Cone::new(Frame::WORLD, Length::from_mm(5.0), half, Sense::Forward);
        let support = Surface::Cone(cone.unwrap());
        let n = Vec3::new(-0.2, 0.0, 1.0);
        let plane = cut(Point3::new(0.0, 0.0, 1.0), n);
        // the point of the cut at azimuth `a`: radius `5 + z t` with `z = 0.2 x + 1`
        let on = |a: f64| {
            let (c, s) = (fmath::cos(a), fmath::sin(a));
            let rho = (5.0 + t) / (1.0 - 0.2 * t * c);
            Point3::new(rho * c, rho * s, 0.2 * rho * c + 1.0)
        };
        let curve = spoke_on(&plane, &support, on(0.3), on(1.1));
        assert!(matches!(curve, Curve::Ellipse(_)), "{curve:?}");
    }

    /// Row `PF1492`: a curved next edge in the cap's plane is split only where the rail's
    /// foot is on the edge itself. An arc that stops a quarter turn short of a foot on its
    /// circle misses it (the circle's own foot there, past the arc's end, is not on it).
    #[test]
    fn curved_in_plane_reads_the_foot_on_the_edge() {
        let arc =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(R), Sense::Forward).unwrap());
        let ni = Extent1d::new(0.0, scx_num::math::HALF_PI).unwrap();
        let point = Point3::new(R, 0.0, 0.0);
        let at = |a: f64| Point3::new(R * fmath::cos(a), R * fmath::sin(a), 0.0);
        let tol = res().approx().mm();
        let split = |foot: Point3| curved_in_plane(&arc, ni, 0.0, foot, point, Vec3::Z, tol);
        assert_eq!(split(at(0.25 * scx_num::math::PI)), Some(true));
        assert_eq!(split(at(scx_num::math::HALF_PI)), Some(false));
        // half a turn on: on the circle, a quarter turn past the arc's end
        assert_eq!(split(at(scx_num::math::PI)), None);
    }

    /// Row `PF1507`: a rail meets a curved face end on the end itself. A point half a turn
    /// round the end's circle from a quarter arc meets it at the arc's nearer end, not at
    /// the circle's own foot past it; a point beside the arc meets it at its foot.
    #[test]
    fn a_rail_meets_a_curved_end_on_the_end_itself() {
        let arc =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(R), Sense::Forward).unwrap());
        let ni = Extent1d::new(0.0, scx_num::math::HALF_PI).unwrap();
        let at = |a: f64, r: f64| Point3::new(r * fmath::cos(a), r * fmath::sin(a), 0.0);
        let past = met_on_end(&arc, &ni, at(0.9 * scx_num::math::PI, 1.5 * R)).unwrap();
        assert!(
            (past - at(scx_num::math::HALF_PI, R)).length() < 1e-12,
            "{past:?}"
        );
        let beside = met_on_end(&arc, &ni, at(0.25 * scx_num::math::PI, 1.5 * R)).unwrap();
        assert!(
            (beside - at(0.25 * scx_num::math::PI, R)).length() < 1e-12,
            "{beside:?}"
        );
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tangency {
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};

    use super::*;

    /// A prism 4 high over the profile through `points`.
    fn prism(points: &[[f64; 2]]) -> Brep {
        let doc = Document::default();
        let n = points.len();
        let segs = (0..n)
            .map(|i| {
                let (a, b) = (points[i], points[(i + 1) % n]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    /// The upright edge over `(x, y)`.
    fn upright(body: &Brep, x: f64, y: f64) -> EdgeId {
        body.edges()
            .find(|e| {
                [e.start().point(), e.end().point()]
                    .iter()
                    .all(|p| (p.x - x).abs() < 1e-9 && (p.y - y).abs() < 1e-9)
            })
            .unwrap()
            .id()
    }

    /// RD18: a decided answer owes nothing. The upright edge in the middle of a straight side
    /// split in two lies between two faces on one plane, so it is tangent; a corner's is not.
    /// Neither read refuses a foot, so neither is handed up owing [`Owed::PinRetry`] (the
    /// refused foot itself is not built here: coord test-gaps).
    #[test]
    fn a_decided_tangency_owes_no_retry() {
        let b = prism(&[[0.0, 0.0], [5.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0]]);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for ((x, y), want) in [
            ((5.0, 0.0), true),
            ((10.0, 0.0), false),
            ((0.0, 6.0), false),
        ] {
            let e = upright(&b, x, y);
            let v = b.edge(e).unwrap().start().id();
            let got = tangent_at(&b, e, v, &mut budget, &stop).unwrap();
            assert_eq!(got, Retried::clean(want), "({x}, {y})");
        }
    }
}

#[cfg(test)]
mod crossing {
    use super::*;

    /// A rail bent along x (`t^3 + t`), crossing the plane `x = 0.3` once in `[0, 1]`.
    fn rail(t: f64) -> Point3 {
        Point3::new(t * t * t + t, t * t, 0.0)
    }

    /// Rows SD8, PF7374: the crossing lies on the plane to rounding, not merely within `tol`;
    /// none is found where no span brackets the plane.
    #[test]
    fn a_crossing_lies_on_the_plane_to_rounding() {
        let plane = (Point3::new(0.3, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let tol = 1e-3;
        let t = crossing_in_spans(rail, plane, 0.0, [[0.0, 1.0]], tol).unwrap();
        let off = rail(t).x - 0.3;
        assert!(off.abs() <= 4.0 * f64::EPSILON, "{off}");
        assert_eq!(crossing_in_spans(rail, plane, 0.0, [[0.5, 1.0]], tol), None);
    }
}

#[cfg(test)]
mod setback_style {
    use super::*;

    /// The setback style's refusals by corner kind (row `PF5890`, Brett D85), read at a corner
    /// of two or more rounds, with `Auto`'s route a closed form: every kind it does not set
    /// back is refused by name, the end's among them (two rounds vanishing at one vertex,
    /// which no plain solid reaches), unless `Auto`'s route is already the setback fill; a
    /// join only where `Auto` cuts it on a mitre (the crossed cliff).
    #[test]
    fn the_setback_style_refuses_each_kind_it_does_not_set_back() {
        let built = |e| CornerRoute::Built(e);
        let ball = built(CornerEvent::Ball);
        let auto = TurnChoice::Auto;
        let read = |kind, turn, route: &CornerRoute| setback_refused_kind(kind, turn, route);
        let cases = [
            (
                CornerKind::Meet {
                    bend: Some(Bend::Convex),
                },
                auto,
                None,
            ),
            (CornerKind::Turn, auto, None),
            (CornerKind::Turn, TurnChoice::MitreFirst, None),
            (
                CornerKind::Turn,
                TurnChoice::Mitre,
                Some(SetbackStyleWhy::ExplicitTurn),
            ),
            (
                CornerKind::Turn,
                TurnChoice::Swept,
                Some(SetbackStyleWhy::ExplicitTurn),
            ),
            (CornerKind::Mixed, auto, Some(SetbackStyleWhy::Mixed)),
            (
                CornerKind::Meet { bend: None },
                auto,
                Some(SetbackStyleWhy::Mixed),
            ),
            (
                CornerKind::End(EndKind::Vanishes),
                auto,
                Some(SetbackStyleWhy::End),
            ),
            (CornerKind::Bridge, auto, Some(SetbackStyleWhy::Bridge)),
        ];
        for (kind, turn, why) in cases {
            assert_eq!(read(kind, turn, &ball), why, "{kind:?} {turn:?}");
        }
        // joins by `Auto`'s own route there: a continuation (plain, a cliff, the step) is not
        // refused, nor the unequal join `Auto` sets back; the crossed cliff `Auto` cuts on a
        // mitre (#19144) is
        let mitre = built(CornerEvent::Turn(TurnKind::Mitre));
        let unequal = CornerRoute::ViaSetback {
            event: CornerEvent::Join(JoinKind::Unequal),
            why: SetbackWhy::UnequalSizes,
            fallback: None,
        };
        let joins = [
            (
                JoinKind::Plain,
                built(CornerEvent::Join(JoinKind::Plain)),
                None,
            ),
            (
                JoinKind::Cliff,
                built(CornerEvent::Join(JoinKind::Cliff)),
                None,
            ),
            (JoinKind::Unequal, unequal, None),
            (JoinKind::Cliff, mitre, Some(SetbackStyleWhy::CrossedCliff)),
        ];
        for (join, route, why) in joins {
            assert_eq!(
                read(CornerKind::Join(join), auto, &route),
                why,
                "{join:?} {route:?}"
            );
        }
        // `Auto` sets it back itself: the setback builds it
        let filled = CornerRoute::ViaSetback {
            event: CornerEvent::Mixed,
            why: SetbackWhy::MixedConvexity,
            fallback: None,
        };
        assert_eq!(read(CornerKind::Mixed, auto, &filled), None);
        assert_eq!(
            read(
                CornerKind::End(EndKind::Vanishes),
                auto,
                &built(CornerEvent::Setback)
            ),
            None
        );
        for why in [
            SetbackStyleWhy::Mixed,
            SetbackStyleWhy::ExplicitTurn,
            SetbackStyleWhy::End,
            SetbackStyleWhy::Bridge,
            SetbackStyleWhy::CrossedCliff,
        ] {
            assert!(why.to_string().ends_with("try Auto"), "{why:?}");
            assert_eq!(why.kind(), ErrorKind::Unsupported);
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod leaving {
    use super::*;

    /// Row `PF6955`: the side of its end's own line a trim leaves on is known by the sign of its
    /// direction however small, and where it leaves along the line only by all of it: one that
    /// bends to one side is on that side, and one that crosses the line may be on either, so the
    /// quarters on both sides are entered.
    #[test]
    fn a_trim_along_a_line_is_on_the_side_it_bends_to_or_may_be_on_both() {
        use Approach::{Above, Below};
        let nurbs = |points: &[[f64; 2]]| {
            let ends = points.len();
            let knots = [vec![0.0; ends], vec![1.0; ends]].concat();
            let k = KnotVector::new(ends - 1, knots).unwrap();
            Curve2::Nurbs(Arc::new(
                scx_nurbs::NurbsCurve::new(k, points.to_vec(), None).unwrap(),
            ))
        };
        let line = |to: [f64; 2]| {
            Curve2::Line(Line2::through(Point2::new(0.0, 0.0), Point2::new(to[0], to[1])).unwrap())
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let from = |c: &Curve2| Away::of(c, over, false);
        let first = from(&line([1.0, 0.0]));
        assert_eq!(first.compass(), [0]);
        let (one, two) = ([Above, Above], [Below, Above]);
        for (what, curve, compass, entered) in [
            ("a line on it", line([0.0, 3.0]), vec![2], vec![one]),
            (
                "a line off it",
                line([-1e-300, 3.0]),
                vec![3],
                vec![one, two],
            ),
            ("within", line([1e-300, 3.0]), vec![1], vec![one]),
            (
                "a net's straight one",
                nurbs(&[[0.0, 0.0], [0.0, 1.0], [0.0, 3.0]]),
                vec![2],
                vec![one],
            ),
            (
                "bending past it",
                nurbs(&[[0.0, 0.0], [0.0, 1.0], [-1e-9, 3.0]]),
                vec![3],
                vec![one, two],
            ),
            (
                "bending back",
                nurbs(&[[0.0, 0.0], [0.0, 1.0], [1e-9, 3.0]]),
                vec![1],
                vec![one],
            ),
            (
                "crossing it",
                nurbs(&[[0.0, 0.0], [0.0, 1.0], [-1.0, 2.0], [1.0, 3.0]]),
                vec![3, 2, 1],
                vec![one, two],
            ),
        ] {
            let away = from(&curve);
            assert_eq!(away.compass(), compass, "{what}");
            assert_eq!(quarters(&first, &away).unwrap(), entered, "{what}");
        }
        // read from its other end, it leaves the other way
        assert_eq!(Away::of(&line([0.0, 3.0]), over, true).compass(), [6]);
        // the wedge is a hair, or all but a hair, of the turn: not told apart
        assert_eq!(quarters(&first, &first), None);
        // within one quarter, the small way round and the large
        let (low, high) = (from(&line([2.0, 1.0])), from(&line([1.0, 2.0])));
        assert_eq!(quarters(&low, &high).unwrap(), [one]);
        assert_eq!(quarters(&high, &low).unwrap().len(), 4);
    }

    /// Row `PF6955` (t2 1227E): a rational trim is where its stored homogeneous points put it. Its
    /// points `(k, 1)`, `(k, 0.2)`, `(k, 0)` are on the line `k`; with weights 4, 2.5 and 1 and `k`
    /// the double 0.1 the middle one is stored `2^-56` short of `2.5 k`, so the trim runs beside
    /// the line, and both quarters are entered. With 0.125 every product is exact. The other sets
    /// have the end itself stored off the line, and points past the line or short of it.
    #[test]
    fn a_rational_trim_is_on_the_side_its_stored_points_are() {
        use Approach::{Above, Below};
        let (one, two) = ([Above, Above], [Below, Above]);
        let over = |from: f64| Extent1d::new(from, 1.0).unwrap();
        let trim = |us: [f64; 3], w: [f64; 3]| {
            let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = us.iter().zip([1.0, 0.2, 0.0]).map(|(&u, v)| [u, v]);
            let points = points.collect();
            Curve2::Nurbs(Arc::new(
                scx_nurbs::NurbsCurve::new(k, points, Some(w.to_vec())).unwrap(),
            ))
        };
        let along = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let along = Away::of(&along, over(0.0), false);
        let w = [4.0, 2.5, 1.0];
        assert_eq!(2.5 * 0.1, 0.25);
        let short = trim([0.1; 3], w);
        assert!(short.point(0.75).x < 0.1);
        let next = 0.1_f64.next_up();
        assert!(2.5 * next > 0.25);
        for (what, curve, entered) in [
            ("stored short", short, vec![one, two]),
            ("exact", trim([0.125; 3], w), vec![one]),
            // `5 * 0.6` is stored 3, so the end is past 0.6 and the rest on it
            (
                "its end off",
                trim([0.6; 3], [1.0, 1.0, 5.0]),
                vec![one, two],
            ),
            ("a step past", trim([0.1, next, 0.1], w), vec![one]),
            ("well past", trim([0.3, 0.2, 0.1], w), vec![one]),
            ("well short", trim([0.0, 0.05, 0.1], w), vec![one, two]),
        ] {
            // all of the trim, and its last three quarters
            for from in [0.0, 0.25] {
                let back = Away::of(&curve, over(from), true);
                assert_eq!(quarters(&along, &back).unwrap(), entered, "{what}, {from}");
            }
        }
        // cut in its middle: along the line, or straight across it, towards either end
        let first = Extent1d::new(0.0, 0.5).unwrap();
        let side =
            |us: [f64; 3], over: Extent1d, last: bool| Away::of(&trim(us, w), over, last).side[0];
        assert_eq!(side([0.125; 3], first, true), Some(Ordering::Equal));
        assert_eq!(side([0.3, 0.2, 0.1], first, true), Some(Ordering::Greater));
        assert_eq!(
            side([0.3, 0.2, 0.1], over(0.5), false),
            Some(Ordering::Less)
        );
    }

    /// Row `PF6955` (t2 1228H): a side is kept from the end on only where the end itself is proved on
    /// its line or on that side of it. Each trim here is computed to start on the line `k` and
    /// leaves it upward; its own start is on the line, past it or short of it.
    #[test]
    fn a_trim_keeps_its_side_only_where_its_own_end_does() {
        let rational = |points: [[f64; 2]; 2], w: [f64; 2]| {
            let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            Curve2::Nurbs(Arc::new(
                scx_nurbs::NurbsCurve::new(k, points.to_vec(), Some(w.to_vec())).unwrap(),
            ))
        };
        let segment = |a: [f64; 2], b: [f64; 2]| {
            let [a, b] = [a, b].map(|[x, y]| Point2::new(x, y));
            Curve2::Line(Line2::through(a, b).unwrap())
        };
        let over = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        let whole = over(0.0, 1.0);
        let up = Some(Ordering::Greater);
        for (what, curve, over, last, k, stands, keeps) in [
            // `2.5 * 0.1` is stored `2^-56` short, `3.5 * 0.1` past, `2.5 * 0.125` exactly
            (
                "short",
                rational([[0.1, 0.0], [0.6, 0.0]], [2.5, 1.0]),
                whole,
                false,
                0.1,
                [-1, -1],
                false,
            ),
            (
                "short, arriving",
                rational([[0.2, 1.0], [0.1, 0.0]], [1.0, 2.5]),
                whole,
                true,
                0.1,
                [-1, -1],
                false,
            ),
            (
                "past",
                rational([[0.1, 0.0], [0.6, 0.0]], [3.5, 1.0]),
                whole,
                false,
                0.1,
                [1, 1],
                true,
            ),
            (
                "exact",
                rational([[0.125, 0.0], [0.6, 0.0]], [2.5, 1.0]),
                whole,
                false,
                0.125,
                [0, 0],
                true,
            ),
            (
                "a segment coming down to it",
                segment([0.2, 0.0], [0.1, 1.0]),
                whole,
                true,
                0.1,
                [0, 0],
                true,
            ),
        ] {
            let end = if last { over.max() } else { over.min() };
            assert_eq!(curve.point(end).x, k, "{what}");
            let away = Away::of(&curve, over, last);
            assert_eq!(away.side[0], up, "{what}");
            assert_eq!(away.stands[0], stands, "{what}");
            assert_eq!(away.keeps(ParamAxis::U), keeps, "{what}");
        }
        // segments that come up to 0.1 from below: the exact end past it is on the far side
        for (from, stands, keeps) in [(0.01, [1, 1], false), (0.02, [-1, -1], true)] {
            let away = Away::of(&segment([from, 0.0], [0.1, 1.0]), whole, true);
            assert_eq!(away.side[0], Some(Ordering::Less), "{from}");
            assert_eq!(away.stands[0], stands, "{from}");
            assert_eq!(away.keeps(ParamAxis::U), keeps, "{from}");
        }
        // cut in its middle an end is enclosed only: not proved on the line it is computed on,
        // unless all of its piece is
        let cut = over(0.5, 1.0);
        let across = rational([[0.0, 0.0], [0.25, 1.0]], [2.5, 2.5]);
        assert_eq!(across.point(0.5).x, 0.125);
        let away = Away::of(&across, cut, false);
        assert_eq!((away.side[0], away.keeps(ParamAxis::U)), (up, false));
        let along = Away::of(
            &rational([[0.125, 0.0], [0.125, 1.0]], [2.5, 1.0]),
            cut,
            false,
        );
        assert_eq!(along.side[0], Some(Ordering::Equal));
        assert!(along.keeps(ParamAxis::U));
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]
mod creased {
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_testkit::bodies::made::{self, Region, Segment, Span};

    use super::*;

    /// The net `z = |u - at|` (`across`) or `z = |v - at|` over the square 10 about `at`: two
    /// planes meeting at a right angle in the line at `at`.
    fn roof(at: Point2, across: bool) -> Surface {
        let mut pts = Vec::new();
        for i in [-1.0, 0.0, 1.0_f64] {
            for j in [-1.0, 0.0, 1.0_f64] {
                let z = 10.0 * if across { i.abs() } else { j.abs() };
                pts.push([at.x + 10.0 * i, at.y + 10.0 * j, z]);
            }
        }
        let knots =
            |c: f64| KnotVector::new(1, vec![c - 10.0, c - 10.0, c, c + 10.0, c + 10.0]).unwrap();
        let net = Net::new(3, 3, pts).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(at.x), knots(at.y), net, None).unwrap(),
        ))
    }

    /// Row `PF6552`: a wedge from `(1, 1)` to `(-2^-34, 1)` passes the crease along the second axis
    /// by 5.8e-11 radians, and both normals are read. With the net's first parameter 2^34 times
    /// finer on the left the same wedge ends at `(-1, 1)`: its answer is the same. So is it with
    /// either parameter scaled throughout, and for the wedge that stops at the crease or this
    /// side of it. The one from there round the other way reads both as well.
    #[test]
    fn a_wedge_reads_the_same_normals_however_its_net_is_parameterized() {
        let hair = 5.820_766_091_346_741e-11; // 2^-34
        let origin = Point2::new(0.0, 0.0);
        let over = Extent1d::new(0.0, 1.0).unwrap();
        // `z = |x|`, the first parameter `x / left` below the crease and `x / right` above
        let net = |[left, right]: [f64; 2], up: f64| {
            let mut pts = Vec::new();
            for x in [-10.0, 0.0, 10.0_f64] {
                for y in [-10.0, 10.0] {
                    pts.push([x, y, x.abs()]);
                }
            }
            let (l, r, v) = (-10.0 / left, 10.0 / right, 10.0 / up);
            let us = KnotVector::new(1, vec![l, l, 0.0, r, r]).unwrap();
            let vs = KnotVector::new(1, vec![-v, -v, v, v]).unwrap();
            let net = Net::new(3, 2, pts).unwrap();
            Surface::Nurbs(Arc::new(NurbsSurface::new(us, vs, net, None).unwrap()))
        };
        // (out, back) in space, and how many of the two normals the wedge has
        let wedges = [
            ([1.0, 1.0], [-hair, 1.0], 2),
            ([1.0, 1.0], [hair, 1.0], 1),
            // along the crease: the wedge lies all on one side
            ([1.0, 1.0], [0.0, 1.0], 1),
            ([-hair, 1.0], [1.0, 1.0], 2),
            ([hair, 1.0], [1.0, 1.0], 2),
            ([1.0, 1.0], [1.0, 2.0], 1),
            ([1.0, 2.0], [1.0, 1.0], 2),
            // half a turn, along the crease on either side and across it
            ([0.0, -1.0], [0.0, 1.0], 1),
            ([0.0, 1.0], [0.0, -1.0], 1),
            ([1.0, -1.0], [-1.0, 1.0], 2),
        ];
        for (out, back, want) in wedges {
            for scale in [
                [1.0, 1.0],
                [hair, 1.0],
                [1.0, hair],
                [hair, hair],
                [1.0 / hair, 1.0],
            ] {
                for up in [1.0, hair, 1.0 / hair] {
                    let image = |[x, y]: [f64; 2]| {
                        let to = x / if x < 0.0 { scale[0] } else { scale[1] };
                        let line = Line2::new(origin, Vec2::new(to, y / up)).unwrap();
                        leaves(&Curve2::Line(line), over, false)
                    };
                    let s = net(scale, up);
                    let n = wedge_normals(&s, image(out), image(back)).unwrap();
                    let two = n.iter().any(|m| (*m - n[0]).length() > 1e-9);
                    assert_eq!(
                        1 + usize::from(two),
                        want,
                        "{out:?} {back:?} {scale:?} {up}"
                    );
                }
            }
        }
        // both images end a rounding short of the crease the wedge crosses, on either side
        for short in [-f64::EPSILON, f64::EPSILON] {
            let image = |[x, y]: [f64; 2]| {
                let from = Point2::new(short, 0.0);
                let line = Line2::new(from, Vec2::new(x, y)).unwrap();
                let mut end = leaves(&Curve2::Line(line), over, false);
                end.held.x = Ivl::new(short - f64::EPSILON, short + f64::EPSILON);
                end
            };
            let s = net([1.0, 1.0], 1.0);
            let n = wedge_normals(&s, image([1.0, 1.0]), image([-1.0, 1.0])).unwrap();
            assert!(n.iter().any(|m| (*m - n[0]).length() > 1e-9), "{short}");
        }
    }

    /// Row `PF6552` (t2 1228H): a wedge whose two images are computed to start on the crease `k` and
    /// both leave it upward, as rational trims with weight 2.5 at the corner. With `k` the double 0.1
    /// they are stored `2^-56` short of it and cross it: both normals are read. With 0.125 they
    /// start on it, and one is.
    #[test]
    fn a_wedge_computed_on_a_crease_its_images_start_short_of_reads_both_normals() {
        let over = Extent1d::new(0.0, 1.0).unwrap();
        for (k, two) in [(0.1, true), (0.125, false)] {
            let image = |to: [f64; 2]| {
                let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let c = scx_nurbs::NurbsCurve::new(knots, vec![[k, 0.0], to], Some(vec![2.5, 1.0]));
                leaves(&Curve2::Nurbs(Arc::new(c.unwrap())), over, false)
            };
            let (out, back) = (image([0.6, 0.0]), image([0.2, 1.0]));
            assert_eq!([out.at.x, back.at.x], [k; 2]);
            for across in [true, false] {
                let s = roof(Point2::new(k, 0.0), across);
                let n = wedge_normals(&s, out, back).unwrap();
                let found = n.iter().any(|m| (*m - n[0]).length() > 1e-9);
                assert_eq!(found, two && across, "{k}, {across}");
            }
        }
    }

    /// Row `PF6552` (t2 1233I): two images computed to start on the knot 0, both really `2^-34` past
    /// it and leaving upward, so both keep to its upper side; but the crease is the next knot,
    /// `2^-35`, and they start past that too. Its slope is read, whether or not the net has the
    /// knot 0, which bends nothing.
    #[test]
    fn a_wedge_past_a_knot_beside_the_one_it_is_computed_on_reads_that_ones_side() {
        let a = 1.0 / 34_359_738_368.0; // 2^-35
        let (step, up) = (0.1 * 1_048_576.0, 4_194_304.0);
        let over = Extent1d::new(10.0, 10.0 + 1.0 / up).unwrap();
        let image = |from: f64, by: f64| {
            let origin = Point2::new(-1_048_576.0, from);
            let line = Line2::new(origin, Vec2::new(step, by)).unwrap();
            leaves(&Curve2::Line(line), over, false)
        };
        let (out, back) = (image(-10.0 * up, up), image(0.0, 0.0));
        for end in [&out, &back] {
            assert_eq!(end.at, Point2::new(0.0, 0.0));
            assert_eq!(end.away.stands[0], [1, 1]);
            assert!(end.away.keeps(ParamAxis::U));
            assert!((end.held.x.lo..=end.held.x.hi).contains(&a));
        }
        let slope = Vec3::new(-32.0, 0.0, 1.0).normalized().unwrap().as_vec();
        for inner in [&[0.0, a][..], &[a]] {
            let us: Vec<f64> = [&[-1.0][..], inner, &[1.0]].concat();
            let at = |&u: &f64| [-2.0, 2.0].map(|v| [u, v, 32.0 * (u - a).max(0.0)]);
            let net = Net::new(us.len(), 2, us.iter().flat_map(at).collect()).unwrap();
            let u = KnotVector::new(1, [&[-1.0][..], &us, &[1.0]].concat()).unwrap();
            let v = KnotVector::new(1, vec![-2.0, -2.0, 2.0, 2.0]).unwrap();
            let s = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
            let n = wedge_normals(&s, out, back).unwrap();
            assert!(n.iter().any(|m| (*m - slope).length() < 1e-9), "{inner:?}");
        }
    }

    /// Row `PF6552`: a triangle leaves its corner at 34 and 104 degrees. A crease along the
    /// second axis runs through it, though its middle, at 69, lies on one side: both normals
    /// are read. One along the first axis passes it by, and one normal is.
    #[test]
    fn a_corner_across_a_crease_reads_both_its_normals() {
        let doc = Document::default();
        let pts = [[0.0, 0.0], [3.0, 2.0], [-0.5, 2.0]].map(|[x, y]| Point2::new(x, y));
        let [a, b, c] = pts;
        let segs = vec![
            Segment::line(a, b),
            Segment::line(b, c),
            Segment::line(c, a),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
        let body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let mut seen = 0;
        for f in twin.faces() {
            for u in f.uses().filter(|_| f.uses().count() == 3) {
                let at = u.end().point();
                if fmath::hypot(at.x, at.y) > 1e-9 {
                    continue;
                }
                let UseGeom::Pcurve { curve, interval } = u.geom() else {
                    panic!("a use of the twin has no pcurve");
                };
                let t = match u.sense() {
                    Sense::Forward => interval.max(),
                    Sense::Reversed => interval.min(),
                };
                let p = curve.point(t);
                let kinds = [true, false].map(|across| {
                    let n = net_normals_at(&roof(p, across), &u).unwrap();
                    n.iter().any(|m| (*m - n[0]).length() > 1e-9)
                });
                assert_eq!(kinds.iter().filter(|&&two| two).count(), 1, "{kinds:?}");
                seen += 1;
            }
        }
        assert_eq!(seen, 2);
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
pub(crate) mod missed_side_halts {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_surface::blend::Section;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};

    use super::*;
    use crate::{BlendAsk, Size};

    /// A plate under `z = 0` whose side is an arc of radius 25, its top edge rounded by 2, with
    /// a plate 10 high standing on the flat that is left; `nets`, every face a net.
    pub(crate) fn stood_on_a_round(doc: Document, nets: bool) -> Brep {
        let p = Point2::new;
        let plate = |r: f64, z0: f64, z1: f64| {
            let k = p(38.0, (r * r - 225.0).sqrt());
            let segs = vec![
                Segment::line(p(0.0, 0.0), p(38.0, 0.0)),
                Segment::line(p(38.0, 0.0), k),
                Segment::arc(p(23.0, 0.0), k, p(23.0, r), Sense::Forward),
                Segment::line(p(23.0, r), p(0.0, r)),
                Segment::line(p(0.0, r), p(0.0, 0.0)),
            ];
            let region = Region::new(segs, vec![], doc.resolution()).unwrap();
            let span = Span::new(Length::from_mm(z0), Length::from_mm(z1));
            made::extrude(&region, &Frame::WORLD, span, &doc)
                .unwrap()
                .body
        };
        let lower = plate(25.0, -10.0, 0.0);
        let half = 0.5 * fmath::asin(0.6);
        let tops = [
            Point3::new(23.0 + 25.0 * fmath::sin(half), 25.0 * fmath::cos(half), 0.0),
            Point3::new(11.5, 25.0, 0.0),
        ];
        let ask = BlendAsk {
            edges: tops.map(|q| nearest(&lower, q)).to_vec(),
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        };
        let mut own = PlainCx::new();
        let cx = &mut own.cx(&doc);
        let lower = crate::blend(&lower, &[ask], cx).unwrap().done.body;
        let whole = boolean(&lower, &plate(23.0, 0.0, 10.0), BooleanOp::Union, cx)
            .unwrap()
            .body;
        if nets {
            scx_bodyq::nurbs_twin(&whole, &[]).unwrap().body
        } else {
            whole
        }
    }

    /// The edge whose middle is nearest `q`.
    pub(crate) fn nearest(b: &Brep, q: Point3) -> EdgeId {
        let off = |g: &scx_brep::Edge<'_>| match g.shape() {
            EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - q).length(),
            EdgeShape::Collapsed => f64::INFINITY,
        };
        b.edges()
            .min_by(|a, b| off(a).total_cmp(&off(b)))
            .unwrap()
            .id()
    }

    /// Row PF7662: the search for a side edge's nearest approach to a rail that missed it, here
    /// on the net of the lower plate's round, spends the caller's budget and hears its stop, and
    /// hands both up: neither reads as an end that takes no cap.
    #[test]
    fn the_search_beside_a_missed_side_edge_ends_with_the_budget_and_the_stop() {
        let doc = Document::default();
        let b = stood_on_a_round(doc, true);
        let e = nearest(&b, Point3::new(38.0, 304.0_f64.sqrt(), 5.0));
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Radius(Length::from_mm(0.5)),
            section: Section::Circle,
        };
        let tol = b.resolution().approx();
        let go = Stop::new();
        let plan = crate::plan::plan(&b, &[ask], tol, &mut Budget::unlimited(), &go).unwrap();
        let edge = b.edge(e).unwrap();
        let v = [edge.start(), edge.end()]
            .into_iter()
            .find(|v| v.point().z.abs() < 1e-6)
            .unwrap()
            .id();
        for limit in [0, 10, 1000] {
            let got = missed_side_cap(&b, &plan, v, e, &mut Budget::new(limit), &go);
            assert!(matches!(got, Err(Halt::Exhausted(_))), "{limit}: {got:?}");
        }
        let stop = Stop::new();
        stop.set();
        let got = missed_side_cap(&b, &plan, v, e, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(Halt::Stopped)), "{got:?}");
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod renamed_ends {
    use SurfaceExtension::{Follow, Tangent};
    use scx_brep::Document;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};

    use super::*;

    /// A box 10 by 6 by 4, from `x`.
    fn boxed(x: f64) -> Brep {
        let doc = Document::default();
        let at =
            [[x, 0.0], [x + 10.0, 0.0], [x + 10.0, 6.0], [x, 6.0]].map(|q| Point2::new(q[0], q[1]));
        let segs = (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
        let made = made::extrude(&region, &Frame::WORLD, span, &doc);
        made.unwrap().body
    }

    fn edge(body: &Brep, a: [f64; 3], b: [f64; 3]) -> EdgeId {
        let is = |p: Point3, q: [f64; 3]| (p - Point3::new(q[0], q[1], q[2])).length() < 1e-9;
        body.edges()
            .find(|e| {
                let [s, t] = [e.start().point(), e.end().point()];
                (is(s, a) && is(t, b)) || (is(s, b) && is(t, a))
            })
            .unwrap()
            .id()
    }

    fn upright(body: &Brep, x: f64, y: f64) -> EdgeId {
        edge(body, [x, y, 0.0], [x, y, 4.0])
    }

    /// What the list gives the two ends of `piece` of `at`, by height, then by `x`, under the choices
    /// `listed` of edges of `body`; the same for either order of `now`.
    fn given(
        (body, at): (&Brep, &Brep),
        listed: &[(EdgeId, SurfaceExtension)],
        now: &[(EdgeId, EdgeId)],
        piece: EdgeId,
    ) -> [Option<SurfaceExtension>; 2] {
        let opts = BlendOptions {
            surface_extension: SurfaceExtension::FollowUnlessLevel,
            edge_extensions: (listed.iter())
                .map(|&(e, x)| EdgeExtension::new(e, x))
                .collect(),
            ..BlendOptions::default()
        };
        let one = opts.extensions_on(body, at, now.iter().copied());
        let other = opts.extensions_on(body, at, now.iter().rev().copied());
        assert_eq!(one, other);
        assert!(!one.is_empty());
        let e = at.edge(piece).unwrap();
        let mut ends = [e.start(), e.end()].map(|v| (v.point().z, v.point().x, v.id()));
        ends.sort_by(|a, b| a.partial_cmp(b).unwrap());
        ends.map(|x| extension_at(opts.surface_extension, &one, piece, x.2))
    }

    /// A piece of two edges of different choices, neither ending where it does, has no choice of its own;
    /// of two that agree it has theirs.
    #[test]
    fn a_piece_of_two_edges_takes_no_choice_they_differ_on() {
        let b = boxed(0.0);
        let [p, q, piece] = [(0.0, 0.0), (10.0, 0.0), (10.0, 6.0)].map(|(x, y)| upright(&b, x, y));
        let now = [(piece, p), (piece, q)];
        let both = |x, y| given((&b, &b), &[(p, x), (q, y)], &now, piece);
        assert_eq!(both(Tangent, Follow), [None, None]);
        assert_eq!(both(Follow, Tangent), [None, None]);
        assert_eq!(both(Follow, Follow), [Some(Follow), Some(Follow)]);
    }

    /// An end of the piece where one of them ended is that end, whatever the other chose.
    #[test]
    fn a_piece_takes_the_choice_of_the_edge_that_ended_there() {
        let b = boxed(0.0);
        let [p, q] = [0.0, 10.0].map(|x| upright(&b, x, 0.0));
        let piece = edge(&b, [0.0; 3], [10.0, 0.0, 0.0]);
        let listed = [(p, Tangent), (q, Follow)];
        let got = given((&b, &b), &listed, &[(piece, p), (piece, q)], piece);
        assert_eq!(got, [Some(Tangent), Some(Follow)]);
    }

    /// An edge that keeps its id, and is a piece of another too, keeps its own choice.
    #[test]
    fn an_edge_still_there_keeps_its_choice() {
        let b = boxed(0.0);
        let [p, q] = [0.0, 10.0].map(|x| upright(&b, x, 0.0));
        let got = given((&b, &b), &[(p, Tangent), (q, Follow)], &[(p, q)], p);
        assert_eq!(got, [Some(Tangent), Some(Tangent)]);
    }

    /// No end told: the list still is one, so none takes the whole call's choice.
    #[test]
    fn a_list_that_tells_no_end_is_not_empty() {
        let (b, at) = (boxed(0.0), boxed(1.0));
        let [p, q] = [0.0, 10.0].map(|x| upright(&b, x, 0.0));
        let listed = [(p, Tangent), (q, Follow)];
        let got = given((&b, &at), &listed, &[(p, q), (q, p)], p);
        assert_eq!(got, [None, None]);
    }

    /// A sector of radius 10 and height 4, its arc from `from` to `to` degrees.
    fn sector(from: f64, to: f64) -> Brep {
        let doc = Document::default();
        let at = |deg: f64| {
            let (sin, cos) = fmath::sincosd(deg);
            Point2::new(10.0 * cos, 10.0 * sin)
        };
        let o = Point2::new(0.0, 0.0);
        let segs = vec![
            Segment::line(o, at(from)),
            Segment::arc(o, at(from), at(to), Sense::Forward),
            Segment::line(at(to), o),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
        let made = made::extrude(&region, &Frame::WORLD, span, &doc);
        made.unwrap().body
    }

    /// The bottom arc of a [`sector`], and its ends by their angle from 0 degrees, the least first.
    fn arc(body: &Brep) -> (EdgeId, [VertexId; 2]) {
        let e = body
            .edges()
            .find(|e| {
                let round = matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                );
                round
                    && [e.start(), e.end()]
                        .iter()
                        .all(|v| v.point().z.abs() < 1e-9)
            })
            .unwrap();
        let mut ends = [e.start(), e.end()];
        // a sector starts or ends beside 0 degrees and keeps to one side of it there
        if ends[1].point().x > ends[0].point().x {
            ends.reverse();
        }
        (e.id(), ends.map(scx_brep::Vertex::id))
    }

    /// Both ends of an arc can be nearest to one end of the piece left of it: that end has no choice
    /// where theirs differ or one is not known, whichever is stored first.
    #[test]
    fn one_end_nearest_to_both_of_an_arc_takes_no_choice_they_differ_on() {
        let mut first = Vec::new();
        for side in [1.0, -1.0] {
            let turned = |a: f64, b: f64| {
                if side > 0.0 {
                    sector(a, b)
                } else {
                    sector(-b, -a)
                }
            };
            let body = turned(0.0, 300.0);
            let (old, [near, far]) = arc(&body);
            first.push(body.edge(old).unwrap().start().id() == near);
            let given = |at: &Brep, listed: &[(VertexId, SurfaceExtension)]| {
                let opts = BlendOptions {
                    edge_extensions: (listed.iter())
                        .map(|&(v, extension)| EdgeExtension {
                            edge: old,
                            extension,
                            vertex: Some(v),
                        })
                        .collect(),
                    ..BlendOptions::default()
                };
                let (piece, ends) = arc(at);
                let list = opts.extensions_on(&body, at, [(piece, old)]);
                assert!(!list.is_empty());
                ends.map(|v| extension_at(opts.surface_extension, &list, piece, v))
            };
            let short = turned(5.0, 20.0);
            for (x, y) in [(Tangent, Follow), (Follow, Tangent)] {
                assert_eq!(given(&short, &[(near, x), (far, y)]), [None, None]);
                assert_eq!(given(&short, &[(near, x)]), [None, None]);
                assert_eq!(given(&short, &[(far, x)]), [None, None]);
                assert_eq!(given(&short, &[(near, x), (far, x)]), [Some(x), Some(x)]);
                // a piece that keeps both ends apart, and one that starts where the arc did
                let long = turned(5.0, 295.0);
                assert_eq!(given(&long, &[(near, x), (far, y)]), [Some(x), Some(y)]);
                let kept = turned(0.0, 20.0);
                assert_eq!(given(&kept, &[(near, x), (far, y)]), [Some(x), None]);
            }
        }
        assert_ne!(first[0], first[1], "both storage orders");
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod shared_twice {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;

    use super::*;

    /// A block 3 by 2 by 2 with a notch cut into the edge of its front and its top, which
    /// leaves the two sharing an edge on either side of it. At an end of either the shared edge
    /// is that one. Away from both it is not known, and the refusal names the first in the
    /// order of the face asked of, which is not the lower id from both faces.
    #[test]
    fn the_first_of_two_shared_edges_is_the_first_round_the_face() {
        let points = [
            [0.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
            [3.0, 2.0, 0.0],
            [0.0, 2.0, 0.0],
            [0.0, 0.0, 2.0],
            [3.0, 0.0, 2.0],
            [3.0, 2.0, 2.0],
            [0.0, 2.0, 2.0],
            [1.0, 0.0, 1.0],
            [2.0, 0.0, 1.0],
            [2.0, 1.0, 1.0],
            [1.0, 1.0, 1.0],
            [1.0, 0.0, 2.0],
            [2.0, 0.0, 2.0],
            [2.0, 1.0, 2.0],
            [1.0, 1.0, 2.0],
        ]
        .map(|[x, y, z]| Point3::new(x, y, z));
        let rings: [&[usize]; 10] = [
            &[0, 1, 5, 13, 9, 8, 12, 4],
            &[4, 12, 15, 14, 13, 5, 6, 7],
            &[0, 3, 2, 1],
            &[2, 3, 7, 6],
            &[0, 4, 7, 3],
            &[1, 2, 6, 5],
            &[8, 9, 10, 11],
            &[8, 11, 15, 12],
            &[9, 13, 14, 10],
            &[11, 10, 14, 15],
        ];
        let doc = Document::default();
        let body = scx_make::polyhedron(&points, &rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let vertex = |q: Point3| {
            let mut all = body.vertices();
            all.find(|v| (v.point() - q).length() < 1e-9).unwrap().id()
        };
        let facing = |n: Vec3, at: Point3| {
            let mut all = body.faces();
            all.find(|f| match f.surface() {
                Surface::Plane(p) => {
                    Vec3::from(p.frame().z()).cross(n).length() < 1e-9
                        && (p.frame().origin() - at).dot(n).abs() < 1e-9
                }
                _ => false,
            })
            .unwrap()
            .id()
        };
        let front = facing(Vec3::Y, Point3::ORIGIN);
        let top = facing(Vec3::Z, Point3::new(0.0, 0.0, 2.0));
        let shared = body.shared_edges(front, top);
        assert_eq!(shared.len(), 2);
        let mut lower = Vec::new();
        for (f, g) in [(front, top), (top, front)] {
            assert_eq!(shared_edge(&body, f, g), None);
            for (end, other) in [(4, 12), (5, 13)] {
                let [end, other] = [end, other].map(|i: usize| vertex(points[i]));
                let at = shared_edge_at(&body, f, g, end).unwrap().unwrap();
                assert!(shared.contains(&at));
                assert_eq!(shared_edge_at(&body, f, g, other), Ok(Some(at)));
            }
            let mut round = body.face(f).unwrap().uses().map(|u| u.edge().id());
            let first = round.find(|e| shared.contains(e)).unwrap();
            assert_eq!(shared_edge_at(&body, f, g, vertex(points[0])), Err(first));
            lower.push(shared.first() == Some(&first));
        }
        lower.sort_unstable();
        assert_eq!(lower, [false, true]);
    }
}
