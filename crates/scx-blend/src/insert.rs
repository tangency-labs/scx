// Written for solidcorex. Apache-2.0.
//! The blend operation (row `BL8c`; research 80 §4.5): [`blend`] plans the asked edges, reads
//! each chain's faces ([`crate::faces`]) and inserts them in one [`Draft`], returning the
//! body with a record of each face it made ([`MadeFace`]).
//!
//! | pin (`ops/blend.rs`) | here |
//! |---|---|
//! | `blend_impl` swaps the kernel's `blend_face_log` around `blend_on_body` and reads the face indices it collected | [`Blended::made`]: each new face with the edge it rounds, the ask and the blend definition, returned as data |
//! | `blend_on_body` trims the supports and stitches the fillet sheet into the body | one draft: the rails replace the edge in its two faces, the ends' other edges are trimmed back to the rails, each end face takes its rib, and the face is added |
//!
//! **What is built.** A constant-size circular round on analytic supports whose ends are
//! [`CornerKind::Join`] ([`JoinKind::Plain`]: the chain runs on, or the edge closes on itself)
//! or [`CornerKind::End`] ([`EndKind::OnEndFace`] at a vertex of three edges: the round is cut
//! by the end face; [`JoinKind::Cliff`] where two concave rounds run on onto plane cliffs
//! meeting on a line in their shared support, row `BL12`: each round is cut by its cliff),
//! and the closed-form plane corners of row `BL9` ([`crate::classify`]): a
//! turn of two equal line rounds between planes meets in a mitre on their bisector plane, and
//! three equal line rounds between planes meet on a ball. A corner of both convexities
//! (`BL11`) is two such blends, the concave rounds first ([`blend_with`]). Three or more
//! rounds meeting, or two turning, where no closed form takes them are set back and the hole
//! filled (row `BL14d`, [`crate::setback_fill`]), and so is a join of two unequal ball
//! rounds between planes along one line (row `BL14e`), its spring crossing any seam of a
//! split side at its middle, and a turn of two ball rounds with one sharp edge, the spring
//! creased across it (row `BL14f`), and a meeting where chamfers (or rounds of a chord width)
//! meet rounds, each chamfer's side of the hole its chord (row `BL14g`): the fill's faces are `Unproven`, with only their sides'
//! G0 bounds proved ([`MadeFill`]). Everything else is refused by name before the draft is
//! written, with the row that builds it ([`InsertError::row`]): a hole the fill does not
//! take yet, or an end of unequal rounds (`BL14g`), an end that runs out or a smooth end with no
//! plane cap (`BL10`), any other cliff (`BL12`), an overflow (`BL16`), a corner of another section or size (`BL17`), a procedural
//! support (`BL8n`, from [`crate::faces`]).
//!
//! **Insertion.** Every chain's faces are read first; each built corner is then solved
//! against all of them (its rails trimmed to the mitre plane or the ball's sections, and its
//! ribs and ball face found), and everything goes into one draft:
//!
//! - each rail becomes an edge on its curve over its run of spine parameters; its ends are
//!   new vertices, shared where two rails (or a rail and a rib) end at one point of one old
//!   vertex's corner, so a join's rails and a closed edge's rails close up;
//! - in each support the edge's use becomes the rail's, in the same sense, with the rail's
//!   pcurve on the support;
//! - each other edge at a blended vertex is re-ended once, at the new vertex of a rail on one
//!   of its faces, nearest its curve, its interval trimmed there (its pcurves keep their
//!   curve: they share the edge's parameter);
//! - a [`FaceEnd::Join`]'s rib is one edge, shared by the faces on both sides of the join (a
//!   closed edge's face uses it twice, as its seam); a [`FaceEnd::Rounded`] rib is one edge
//!   shared by the faces (and the ball) naming its slot; a [`FaceEnd::Cut`]'s rib is an edge
//!   in the end face's loop, where the two trimmed edges leave a gap (at a plane cliff the
//!   rib's ends lie on the cliff too, so the cliffs' shared apex edge re-ends, run on, at the
//!   cuts' common end on the shared support's rail);
//! - the face's loop is rail 0, the end rib, rail 1 back and the start rib back, turned to
//!   run counter-clockwise in its uv; its sides are support 0's, swapped where its normal
//!   is against support 0's at the rail;
//! - a ball's loop is its ribs end to start, its sides those of a round it meets;
//! - a setback corner's rounds end at their sections, each a rib as a ball's; the fill's
//!   sheet is copied in, its vertices at the rails' ends where they meet them, each section's
//!   two sheet edges taking the place of the round's rib and each spring's two the gap its
//!   face's trimmed edges leave; each fill face takes the sides of the face across its outer
//!   side, swapped where their normals disagree;
//! - a pcurve that starts a period away from the end of the use before it on a closed
//!   surface is moved by that period;
//! - the old edges and vertices are removed.
//!
//! **Definition.** A face on the certified net carries its blend in its surface
//! ([`scx_surface::Definition::Blend`]); an analytic round is a plain cylinder or torus, and
//! its definition (size and section) is in its [`MadeFace`].

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::TAU;
use core::fmt;
use std::borrow::Cow;
use std::collections::BTreeSet;
use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::need::Unsettled;
use scx_brep::op::{
    Cx, Done, NotHonoured, Outcome, Report, Warning, WarningKind, record_owed, sampled_warnings,
};
use scx_brep::{
    Between, Brep, Changes, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId,
    FaceRecord, FinishCause, LineageError, LoopRecord, Origin, Refusal, TableFull, UseGeom,
    VertexId, VertexRecord, between_samples, between_sections, undecided, within_reach,
};
use scx_curve::{Curve, Curve2, CurveError, Inversion, Line, Line2};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::SsiError;
use scx_surface::blend::Blend;
use scx_surface::certificate::SpanBound;
use scx_surface::{
    Aim, GapError, PcurveAim, PcurveError, PcurveFit, PcurveFitError, Short, Surface,
    curve_curve_gap, is_projection, pcurve_of, spline_pcurve, vertex_curve_gap,
};

use crate::corner::{self, At, Cap, CornerFace, SidesFrom, Spoke, SpokeKind, TakenWhole};
use crate::crease::CreaseError;
use crate::fill::{CornerFill, FillError, corner_fill};
use crate::geom::chain_faces;
use crate::keep_features::KeepError;
use crate::overflow::{Cleared, OpenCut, OverflowPlan, RollWhy, plan_overflow};
use crate::rollover::cusp::Rolled;
use crate::touch::TouchError;
use crate::turned_back::TurnedBack;
use crate::{
    Bend, BlendAsk, BlendFace, BlendOptions, CornerError, CornerEvent, CornerKind, CornerRoute,
    EdgeTurn, EndKind, FaceEnd, FaceRail, GeomError, JoinKind, Overflow, Plan, PlanError, Rib,
    SetbackWhy, TurnChoice, TurnKind, classify,
};

/// The most work [`Insert::piece_of_next`] may take to find a spoke's ends on a curved edge.
const PIECE_WORK: u64 = 100_000;

/// The pin's `TOL_FACTOR` (`fillet_executive/p2.rs:525`): its solvers approximate a blend this
/// many times as finely as the blend's edge is known, and its band test (`band_rails`) takes
/// the largest such tolerance as its own. Used only by the band test (`bands_clear`).
const TOL_FACTOR: f64 = 4.0;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// The blend operation has no items to skip: it finishes whole or fails.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoItems {}

/// The blended body and the faces the blend made.
#[derive(Debug, Clone)]
pub struct Blended {
    /// The body, what changed and the work done.
    pub done: Done<NoItems>,
    /// The faces made, in plan order: chain by chain, run by run.
    pub made: Vec<MadeFace>,
    /// The setback corners filled (row `BL14d`), in plan order.
    pub fills: Vec<MadeFill>,
}

impl Blended {
    /// The blend that made `done`: the faces `made` and the setback corners `fills`, in plan
    /// order.
    #[must_use]
    pub(crate) const fn new(
        done: Done<NoItems>,
        made: Vec<MadeFace>,
        fills: Vec<MadeFill>,
    ) -> Self {
        Self { done, made, fills }
    }
}

impl Outcome for Blended {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// A setback corner the blend filled (row `BL14d`): the faces of its N-sided fill and the
/// proved bound of each side's distance from the hole's curve it stands for. The fill has no
/// exact surface to be measured against, so its accuracy is `Unproven` and no bound is
/// claimed for it but its sides' (research 80 R16).
#[derive(Debug, Clone, PartialEq)]
pub struct MadeFill {
    vertex: VertexId,
    faces: Vec<FaceId>,
    sides: Vec<SpanBound>,
}

impl MadeFill {
    /// The corner's vertex in the body the pass read (gone from the blended body).
    #[must_use]
    pub const fn vertex(&self) -> VertexId {
        self.vertex
    }

    /// The fill's faces, in the blended body: face `i` from side `i`'s middle to side
    /// `i + 1`'s; of the graph fill or an order-2 fill, the patch at each section, then the
    /// part at each face.
    #[must_use]
    pub fn faces(&self) -> &[FaceId] {
        &self.faces
    }

    /// For each side of the hole (side `2i` section `i`, side `2i + 1` spring `i`), the
    /// proved bound of the distance between its curve and the fill's two edges along it. None
    /// for the graph fill or an order-2 fill: its sections are the rounds' own and its
    /// springs are its own curves on the faces.
    #[must_use]
    pub fn sides(&self) -> &[SpanBound] {
        &self.sides
    }

    /// The fill carried across an edit `c` that made `out`: each face gone, the pieces cut
    /// from it.
    pub(crate) fn carried(&mut self, c: &Changes, out: &Brep) {
        let mut faces = Vec::with_capacity(self.faces.len());
        for &f in &self.faces {
            if out.face(f).is_some() {
                faces.push(f);
            }
            faces.extend(
                c.faces
                    .created
                    .iter()
                    .filter(|(_, os)| os.contains(Origin::Face(f)))
                    .map(|(p, _)| *p),
            );
        }
        self.faces = faces;
    }
}

/// One face the blend made: the record that names it, in place of a face log.
#[derive(Debug, Clone, PartialEq)]
pub struct MadeFace {
    pub(crate) face: FaceId,
    pub(crate) edge: EdgeId,
    pub(crate) chain: usize,
    pub(crate) ask: usize,
    pub(crate) blend: MadeBlend,
}

/// What a made face's ball rolls on (row `PF2305`, ruled 12-08): its definition as the ball
/// really touches the body. Most rounds roll between two supports ([`MadeBlend::Rolled`]); the
/// edge roll's ball rolls on one support and a sharp convex edge ([`MadeBlend::OnEdge`]), which
/// is no face-face roll and is not recorded as one.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MadeBlend {
    /// The ball between two supports: the blend definition.
    Rolled(Blend),
    /// The ball on one support and an edge (the edge roll, [`crate::on_edge`]).
    OnEdge(EdgeRoll),
}

impl MadeBlend {
    /// The two-support definition, where the ball rolls between two supports.
    #[must_use]
    pub const fn rolled(&self) -> Option<&Blend> {
        match self {
            Self::Rolled(b) => Some(b),
            Self::OnEdge(_) => None,
        }
    }

    /// The round's exact surface, where it has one: a rolled definition's closed form, or the
    /// edge roll's torus or cylinder.
    #[must_use]
    pub fn exact(&self) -> Option<scx_surface::blend::ExactRound> {
        match self {
            Self::Rolled(b) => b.exact(),
            Self::OnEdge(e) => Some(e.round.clone()),
        }
    }

    /// The section.
    #[must_use]
    pub const fn section(&self) -> scx_surface::blend::Section {
        match self {
            Self::Rolled(b) => b.section(),
            Self::OnEdge(e) => e.section,
        }
    }

    /// The size.
    #[must_use]
    pub const fn size(&self) -> scx_surface::blend::Size {
        match self {
            Self::Rolled(b) => b.size(),
            Self::OnEdge(e) => e.size,
        }
    }
}

/// The edge roll's definition (the pin's ball on a face and a sharp edge, `tangent_rollover`'s
/// `sharp`): the ball of `size` rests on `support` (its foot on the kept face, the rail there)
/// and touches the input body's edge `rim` along its curve; its stations lie square to `spine`
/// (the edge rounded). The round is the exact surface its arc from the foot to the rim sweeps.
#[derive(Debug, Clone, PartialEq)]
pub struct EdgeRoll {
    pub(crate) support: scx_surface::blend::Support,
    pub(crate) rim: EdgeId,
    pub(crate) rim_curve: Curve,
    pub(crate) spine: Curve,
    pub(crate) size: scx_surface::blend::Size,
    pub(crate) section: scx_surface::blend::Section,
    pub(crate) round: scx_surface::blend::ExactRound,
}

impl EdgeRoll {
    /// The one support the ball rests on.
    #[must_use]
    pub const fn support(&self) -> &scx_surface::blend::Support {
        &self.support
    }

    /// The input body's edge the ball touches (gone or kept in the blended body).
    #[must_use]
    pub const fn rim(&self) -> EdgeId {
        self.rim
    }

    /// The rim edge's curve: the ball touches it at every station.
    #[must_use]
    pub const fn rim_curve(&self) -> &Curve {
        &self.rim_curve
    }

    /// The spine: the edge rounded, its stations square to it.
    #[must_use]
    pub const fn spine(&self) -> &Curve {
        &self.spine
    }

    /// The ball's size.
    #[must_use]
    pub const fn size(&self) -> scx_surface::blend::Size {
        self.size
    }

    /// The section (the ball's circle).
    #[must_use]
    pub const fn section(&self) -> scx_surface::blend::Section {
        self.section
    }

    /// The round's exact surface: the torus (circle edge) or cylinder (line edge) the ball's
    /// arc sweeps.
    #[must_use]
    pub fn round(&self) -> scx_surface::blend::ExactRound {
        self.round.clone()
    }
}

impl MadeFace {
    /// The face, in the blended body.
    #[must_use]
    pub const fn face(&self) -> FaceId {
        self.face
    }

    /// The edge of the input body it rounds (gone from the blended body); for a convex round
    /// wrapped around a concave one at a mixed corner (row `BL32`), the concave round's
    /// tangent arc it rounds, which the input body does not have.
    #[must_use]
    pub const fn edge(&self) -> EdgeId {
        self.edge
    }

    /// The plan's chain it is a face of.
    #[must_use]
    pub const fn chain(&self) -> usize {
        self.chain
    }

    /// The ask it answers (an index into the asks given).
    #[must_use]
    pub const fn ask(&self) -> usize {
        self.ask
    }

    /// Its definition: the two supports' blend, or the edge roll's support and rim edge
    /// ([`MadeBlend`]).
    #[must_use]
    pub const fn blend(&self) -> &MadeBlend {
        &self.blend
    }
}

/// Where a fit's bound is ([`InsertError::TooLarge`]): the face it is on and, where named,
/// the point of it the blend reaches at the size that fits (the pin's `FaceFit` and
/// `BandFit`, #24997): on the edge's middle alone, a closed edge's limit can be on the far
/// side of the part.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitSite {
    /// The face: the one whose boundary a rail reaches, or the one two bands meet on.
    pub face: FaceId,
    /// The point: of that face's boundary the rail reaches, or where the bands touch; `None`
    /// where the fit is a search of radii that names no point (bands rolled by a ball).
    pub at: Option<Point3>,
}

/// Why [`blend`] gives no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum InsertError {
    /// The body was finished under another resolution than the context's document.
    OtherDocument,
    /// The plan is refused.
    Plan(PlanError),
    /// A rail leaves its face before its corner, and the faces' step cannot settle where:
    /// row `BL16`.
    Overflow(Box<Overflow>),
    /// An overflow not built across yet ([`plan_overflow`]): row `BL16`.
    Unrolled {
        /// The overflow.
        overflow: Box<Overflow>,
        /// Why the roll is refused.
        why: RollWhy,
    },
    /// A crease trim ([`crate::crease`], row `BL36c`) the checks took did not finish: a
    /// round's region was not made or a Boolean did not.
    Crease {
        /// The chain whose round it was.
        chain: usize,
        /// Why.
        cause: CreaseError,
    },
    /// Keeping a feature that stands in a round's band (row `PT202`, the pin's
    /// `keep_features_in_bands`) did not finish: its faces were not deleted, its column was not
    /// made, a Boolean did not finish, or its column reaches another round.
    Kept {
        /// The face the feature stands on.
        face: FaceId,
        /// Why.
        cause: KeepError,
    },
    /// A split of one surface taken out for the blend (rows `PF2374`, `PF2375`,
    /// [`crate::split_back`]) was not put back after it.
    SplitBack {
        /// The merged face, in the body the blend was built on.
        face: FaceId,
        /// Why.
        cause: crate::split_back::BackError,
    },
    /// Putting the NURBS faces proved planes at a corner (row `BL60`) or at an edge's end (row
    /// `PF835`) on their planes was stopped or failed. A replacement the local operation
    /// refuses or does not support is not this: the blend's own refusal stands.
    Flatten {
        /// The corner's vertex (the first such corner, in plan order) or the edge's end.
        vertex: VertexId,
        /// Why.
        cause: scx_local::LocalError,
    },
    /// An asked edge's end vertex where the body touches itself was not split by its fans
    /// before the blend, or not joined again after it (row `PF1564`, the pin's
    /// `SplitBlendedVertexFans` / `JoinBlendedVertexFans`).
    Fans {
        /// The vertex.
        vertex: VertexId,
        /// Why.
        cause: scx_local::LocalError,
    },
    /// An asked closed edge meeting itself at an angle was not split in two before the blend
    /// (row `PF1930`, the pin's closed Turn and its `need_split`).
    ClosedTurn {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: scx_local::LocalError,
    },
    /// A cylinder's or cone's seam the blend's band ran across was not cut across the hole the band
    /// left (row `PF2138`, [`scx_brep::seam::cut_across_holes`]: the pin's `seams_back`).
    SeamAcross {
        /// The face.
        face: FaceId,
        /// Why.
        cause: scx_brep::seam::SeamError,
    },
    /// The round between two plane faces that only touch at a vertex of the chain was not cut
    /// ahead of the chain's rounds (row `PF2082`, the pin's `touching_faces_first` and its
    /// `CornerUnsupported` there): the cut would take other material, or did not finish.
    /// The corner is not rounded another way: rounded together, the four rounds meet there in
    /// a corner no rolling ball makes.
    Touching {
        /// The vertex the faces touch at.
        vertex: VertexId,
        /// Its point.
        at: Point3,
        /// Why.
        cause: crate::touching_faces::TouchingError,
    },
    /// An equal chamfer of a rim a modelled thread's groove crosses, built as the cut by the
    /// chamfer's cone (row `PF2588`, [`crate::rim_cone`]), was not cut.
    RimCone {
        /// The crest's arc the plan was found on.
        edge: EdgeId,
        /// Why.
        cause: crate::RimConeError,
    },
    /// A corner no builder here takes: a join onto a cliff other than a plane cliff
    /// (`BL12`), an end that runs out or
    /// a smooth end with no plane cap (`BL10`), or an end the geometry left to the corner step at a
    /// corner [`classify`] did not route to it (`BL9`).
    Corner {
        /// The vertex.
        vertex: VertexId,
        /// What the plan named it.
        kind: CornerKind,
    },
    /// A face beside an asked edge closes to a point at `vertex`, where a corner is refused:
    /// the edge and another edge of that face leave it along one tangent, the other not
    /// blended and of the other convexity, or blended and of the same, so no blend of any size
    /// fits there (row `NG8`, the pin's `FaceClosesToPoint`, [`crate::narrowing`]).
    FaceClosesToPoint {
        /// The vertex.
        vertex: VertexId,
    },
    /// A closed concave round at a tangent cliff `cliff` (row `FC12-1`,
    /// [`crate::crease::tangent_ring`]) one of whose rails lies within rounding of the
    /// tolerance from the cliff's plane: neither proved clear of it (the round's region cut
    /// by the plane) nor proved to reach it (the cut route), so no route is taken.
    CliffTouch {
        /// The vertex.
        vertex: VertexId,
        /// The cliff.
        cliff: FaceId,
    },
    /// Two blends of opposite convexity leave `vertex` along one tangent, their common face
    /// closing to a cusp, so their rails cross before the corner
    /// ([`CornerRoute::RailsCross`], research 80 "`BL35j` as built"): no corner is built there.
    /// Chamfers asked alone are built in turns (rows `PF36`, `PF889`).
    RailsCross {
        /// The vertex.
        vertex: VertexId,
        /// The two blended edges.
        edges: [EdgeId; 2],
        /// Why the corner Roll-over tried first (row `PF22`) built neither round; `None`
        /// where none was tried.
        rolled: Option<Box<Self>>,
    },
    /// The blends of two edges overlap on a face they share: their rails cross there, so each
    /// takes a part of the face the other keeps (row `PF711`, the pin's
    /// `NoRoomReason::BandsOverlap`). Blends whose rails only touch are built. Where the sizes
    /// scale and smaller ones build, the answer is [`InsertError::TooLarge`] instead.
    BandsCross {
        /// The two blended edges.
        edges: [EdgeId; 2],
        /// The face they share.
        face: FaceId,
        /// A point the rails cross at.
        at: Point3,
        /// Where every crossing found lies past free ends of both blends' edges (edges that
        /// meet no other blended edge there; the pin's `bands_crossing_past_ends`, #22798),
        /// each such pair of edges, in the order judged; empty otherwise. Such rounds are
        /// built in turns ([`crossing_in_turns`]), so this refusal is seen only where a turn
        /// is refused too.
        past_ends: Vec<[EdgeId; 2]>,
        /// Where the crossing judged lies near free ends of both edges without lying past
        /// both ([`near_free_end`], the pin's `near_free_end`, #19967), that pair; empty
        /// otherwise. With `past_ends`, the pin's `bands_meeting_at_free_ends`: equal
        /// chamfers meeting there are built in turns ([`crossing_in_turns`]); rounds are not
        /// (the pin refuses them there).
        near_ends: Vec<[EdgeId; 2]>,
    },
    /// The pin's Mixed corner of rounds at `vertex` (row `PT15f`, pin #22151): a convex and
    /// a concave blend leave the vertex along one tangent on a common plane face that
    /// narrows to zero width there, with a straight tangent seam between their other faces.
    /// The corner they need is not built, so neither round is made; it is refused before
    /// either pass traces.
    MixedRounds {
        /// The vertex.
        vertex: VertexId,
        /// The two blended edges.
        edges: [EdgeId; 2],
        /// Why the corner Roll-over tried first (row `PF22`) built neither round; `None`
        /// where none was tried.
        rolled: Option<Box<Self>>,
    },
    /// A convex and a concave round meet at `vertex`, a vertex of four edges, and are not
    /// the pin's Mixed corner ([`Self::MixedRounds`]'s): on their common face one lies in the
    /// material and the other outside it, so they have no crossing to mitre on, at any size.
    /// Neither round is made (the pin's `MIXED_CORNER_OF_FOUR_EDGES`, #10876).
    MixedOfFourEdges {
        /// The vertex.
        vertex: VertexId,
        /// The convex round's edge, then the concave one's.
        edges: [EdgeId; 2],
        /// Why the corner Roll-over tried first (row `PF901`, the ledge) built neither round;
        /// `None` where none was tried.
        rolled: Option<Box<Self>>,
    },
    /// A swept turn was asked ([`TurnChoice::Swept`](crate::TurnChoice::Swept)) at the turn
    /// at `vertex`, where it is not built: row `PT8b`, or refused where the side edge leaves
    /// the ball no room ([`SweptRefusal::NoRoom`](crate::SweptRefusal::NoRoom)).
    TurnRefused {
        /// The vertex.
        vertex: VertexId,
        /// Why.
        why: crate::SweptRefusal,
    },
    /// The chain ends on a face at a vertex of more than three edges: row `BL14g`.
    Crowded {
        /// The vertex.
        vertex: VertexId,
    },
    /// A corner routed to the vertex blend ([`CornerRoute::ViaSetback`]) whose hole the
    /// Setback's fill does not take yet: an end of unequal rounds, a join off a seam, a sharp
    /// edge at the vertex but a turn's one, a round that is not a ball's circular round, or
    /// setbacks with no closed form ([`crate::HoleError::row`]): row `BL14g`.
    ViaSetback {
        /// The vertex.
        vertex: VertexId,
        /// The event.
        event: CornerEvent,
        /// Why no closed form takes it.
        why: SetbackWhy,
    },
    /// A wrap (row `BL32`) whose link vertex's seam leaves the convex chain's section plane
    /// there (row `PT67f`): the concave round's other boundary at the vertex, which the wrap's
    /// rib is cut against, curves out of the plane the rib lies in, so the rib's ends meet no
    /// rail's end. Where every Mixed corner is the pin's concave N x N corner the blend is
    /// one pass instead ([`CornerRoute::ConcaveNxN`]); this is the rest.
    WrapSeam {
        /// The link vertex.
        vertex: VertexId,
    },
    /// A round ending on two end faces (row `BL14h`) is cut there, and the pass does not
    /// finish: `cause` is the pass's own refusal (an overflow, a crossing, a corner), kept
    /// so the refusal names what stopped it.
    EndFaces {
        /// The two-end-face corner's vertex.
        vertex: VertexId,
        /// The pass's refusal.
        cause: Box<InsertError>,
    },
    /// An asked edge that an earlier pass of the same blend took away whole (a round wider
    /// than its faces going first, or a saddle corner's odd rounds) whose own round is not
    /// carried into the result (row `PF2798`, docs/07 §12: a pick the blend itself swallows
    /// is honoured, never dropped).
    Swallowed {
        /// The asked edge, in the body asked.
        edge: EdgeId,
        /// Why its round is not carried.
        cause: Box<SwallowedWhy>,
    },
    /// A setback corner's hole or fill is refused ([`crate::setback_fill`]) other than as a
    /// [`InsertError::ViaSetback`]: a setback asked under the least, a spring with no room,
    /// or a patch not made.
    Fill {
        /// The vertex.
        vertex: VertexId,
        /// The cause.
        cause: FillError,
    },
    /// A corner routed to a closed form ([`CornerRoute::Built`]) whose geometry does not
    /// close.
    CornerSolve {
        /// The vertex.
        vertex: VertexId,
        /// The cause.
        cause: CornerError,
    },
    /// The mitre of two chamfers or chords on curved supports is not traced: the general
    /// intersector refuses their two nets, or no branch joins the turn's ends certified to
    /// the resolution's approximation tolerance (row `BL9n`).
    Mitre {
        /// The vertex.
        vertex: VertexId,
        /// The intersector's cause.
        cause: SsiError,
    },
    /// A chain's faces are refused.
    Geom {
        /// The chain.
        chain: usize,
        /// The cause.
        cause: GeomError,
    },
    /// A rail's pcurve on its support has no certified bound.
    Unbounded {
        /// The edge.
        edge: EdgeId,
        /// The support.
        face: FaceId,
    },
    /// A closed edge's rail on face `face` meets the face's own seam edge `seam` (both its
    /// fins on the face) where no crossing of it is found: a rail that runs on across a
    /// NURBS support's seam is not built (research 80, `BL45c`).
    AtSeam {
        /// The seam edge.
        seam: EdgeId,
        /// The rail's face.
        face: FaceId,
    },
    /// An edge at the chain's corner does not reach a rail's end, or cannot be trimmed
    /// there.
    Trim {
        /// The edge.
        edge: EdgeId,
        /// The corner's vertex.
        vertex: VertexId,
    },
    /// An edge of an end face whose rib was cut past the face, on the face's continued
    /// surface (row `PT10c`), that does not reach the rib and is not a corner's side edge
    /// run on along that surface to the rail's end (`extend_past`).
    PastFace {
        /// The edge.
        edge: EdgeId,
        /// The end face.
        face: FaceId,
    },
    /// A convex round whose rail leaves its face partway across an edge concave there (a
    /// wall standing on the face, a boss's foot): past it the rail runs on inside the body's
    /// material, which no round of the asked section rolls on (the pin's `RoundIntoMaterial`,
    /// `RailsFit::into_material`, PF1375). Answered where no fit names the size that keeps
    /// the rails on their faces ([`InsertError::TooLarge`]).
    IntoMaterial {
        /// The asked edge.
        edge: EdgeId,
        /// The edge of the rail's face the rail leaves across.
        across: EdgeId,
        /// The face the rail leaves.
        face: FaceId,
    },
    /// The convexity of the edge a convex round's rail leaves its face across (the
    /// [`InsertError::IntoMaterial`] test) could not be read: the query's own answer, as the
    /// pin propagates `is_concave_edge_at`'s error (PF1375).
    Joint {
        /// The asked edge.
        edge: EdgeId,
        /// The edge the rail leaves across.
        across: EdgeId,
        /// The query's cause.
        cause: scx_bodyq::BodyqError,
    },
    /// A point of the band checks (a rail's sample inside another blend's band, or where two
    /// chamfers' bands meet) could not be placed on or off its face: the query's own answer,
    /// as the pin propagates `sample_off_face`'s error ([`crate::planar_bands::face_holds`]).
    BandSample {
        /// The face the point is judged on.
        face: FaceId,
        /// The query's cause.
        cause: scx_bodyq::BodyqError,
    },
    /// Where a rail meets another blend's band rail on their support (the band test's cuts,
    /// row `PF2278`) could not be searched: the curves' meeting search refused for a cause
    /// other than the budget or a stop, as the pin propagates `curve_crossings`' error.
    BandCrossings {
        /// The support.
        face: FaceId,
        /// The search's cause.
        cause: CurveError,
    },
    /// A support the blend consumes (its rails meet the edge across, row `BL33`) whose
    /// strip between two coincident edges has more loops in it, or a face with a loop in the
    /// strip a blend takes off it (a hole's mouth, row `PF677`): the rounds would swallow what
    /// those loops bound. Also a support whose collapse leaves it one edge closed on one
    /// vertex and no longer than the reach (row `PF3177`): its short side, still another
    /// face's edge, which would take the support's place.
    Consumed {
        /// The support.
        face: FaceId,
        /// Its loops.
        loops: usize,
    },
    /// A support left as a ring of no width (row `BL57`): a whole-circle rail lands on the
    /// support's other closed edge, but the two edges' vertices are farther apart than the
    /// reach, so they are not merged into one edge. Never a body with a zero-width face.
    Ring {
        /// The support.
        face: FaceId,
    },
    /// A support two of whose edges still lie on each other where two rails run together
    /// (row `PF833`), where it is not parted on them (row `PF972`): two neighbours that turn
    /// back with no edge collapsed at their end, the two in different loops, or a parting
    /// that leaves holes the two pieces would share.
    Strip {
        /// The support.
        face: FaceId,
    },
    /// Whether two edges of a support lie on one curve (the strip or ring between them of
    /// no width) is not decided: their certified distance straddles the reach (research 80,
    /// `EC2b`). Sampled feet would guess.
    OneCurve {
        /// The support.
        face: FaceId,
    },
    /// A rib's end is at no rail's end.
    Rib {
        /// The corner's vertex.
        vertex: VertexId,
    },
    /// A face's loop does not close: an end face has no gap for its rib, or a pcurve needs a
    /// period's shift its kind cannot take.
    Loop {
        /// The face.
        face: FaceId,
    },
    /// A new face's loop whose turn in uv the certified signed area does not show (a
    /// sliver within its enclosures' width), so whether to run it the other way is not
    /// decided; a sampled polygon's area would guess (research 80, EC2). The face named is
    /// the one the new face is made beside.
    LoopSense {
        /// The face.
        face: FaceId,
    },
    /// The new face's side is not decided: a normal is missing where it meets support 0.
    Side {
        /// The edge.
        edge: EdgeId,
    },
    /// The draft does not finish.
    Finish(Box<FinishCause>),
    /// An id table is full.
    Full,
    /// A lineage record is refused.
    Lineage(LineageError),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the blend.
    Stopped,
    /// A foot the step needs was not read: its inversion failed for a cause other than the
    /// budget or a stop, which is not "no foot" (row `PF1555`).
    Foot(crate::Unread),
    /// A new face runs through the cavity behind a wall (row `BL40`).
    BreaksThrough(Box<crate::room::BreaksThrough>),
    /// Two rounds at a turn so near straight that their mitre's place is not certified
    /// within the model's reach (row `BL39`): the corner, the sine of the turn and the bound
    /// on the mitre's drift along the rounds, in mm.
    NearStraight {
        /// The corner's vertex.
        vertex: VertexId,
        /// The sine of the angle between the rounds' axes.
        sine: f64,
        /// The bound on the mitre's drift along them, in mm.
        drift: f64,
    },
    /// A size too large for the body: a chamfer too wide for the others at its corner (the
    /// mitre point of their planes lies outside the corner, so neither the facet nor the
    /// mitre closes it, row `BL43`), or a blend whose faces overlap or leave the part (rows
    /// `BL42`). `fits` is the largest size of `edge`'s ask ([`Size::scale`]) that builds, the
    /// asks held in their ratios. Where rounds' bands meet or a rail leaves its faces it is
    /// the pin's fit of that cause, read at stations ([`FIT_BASIS`](crate::FIT_BASIS));
    /// otherwise the blend was built at it to find it. Made by [`InsertError::too_large`].
    TooLarge {
        /// An edge of the ask that limits: for a corner, the chamfer's.
        edge: EdgeId,
        /// The largest size that builds, in mm; 0 where none is named: the blend of one
        /// size was built at its fit and refused ([`blend_with`], the pin's #27797).
        fits: f64,
        /// Where the bound is, where the fit names it: the face a rail runs off or the
        /// bands meet on (the pin's `FaceFit` and `BandFit`, #24997).
        site: Option<FitSite>,
    },
    /// A size too small to change the part (within its tolerance, row `BL42`). `fits` is
    /// the least size of `edge`'s ask that builds, the asks held in their ratios.
    TooSmall {
        /// An edge of the ask.
        edge: EdgeId,
        /// The least size that builds, in mm.
        fits: f64,
    },
}

impl InsertError {
    /// [`InsertError::TooLarge`] on `edge`, fitting `fits` mm, at no named site.
    #[must_use]
    pub const fn too_large(edge: EdgeId, fits: f64) -> Self {
        Self::TooLarge {
            edge,
            fits,
            site: None,
        }
    }

    /// [`InsertError::TooLarge`] on `edge`, fitting `fits` mm, its bound at `site`.
    #[must_use]
    pub const fn too_large_at(edge: EdgeId, fits: f64, site: Option<FitSite>) -> Self {
        Self::TooLarge { edge, fits, site }
    }

    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::OtherDocument
            | Self::BreaksThrough(_)
            | Self::BandsCross { .. }
            | Self::FaceClosesToPoint { .. }
            | Self::NearStraight { .. }
            | Self::TooLarge { .. }
            | Self::TooSmall { .. }
            | Self::IntoMaterial { .. }
            // a setback with no corner to set back is the caller's to fix
            | Self::ViaSetback {
                why: SetbackWhy::AtEnd,
                ..
            }
            // the 3x2 corner's crossing past the side face's extension: the pin refuses it
            // (row `PF2366`)
            | Self::CornerSolve {
                cause:
                    CornerError::Mixed(crate::mixed::MixedError::ThreeTwo {
                        step: crate::mixed::ThreeTwoStep::PastSideExtension { .. },
                    }),
                ..
            } => ErrorKind::Refused,
            Self::Unrolled { why, .. } if why.refuses() => ErrorKind::Refused,
            Self::Overflow(_)
            | Self::Unrolled { .. }
            | Self::LoopSense { .. }
            | Self::Corner { .. }
            | Self::CliffTouch { .. }
            | Self::RailsCross { .. }
            | Self::MixedRounds { .. }
            | Self::MixedOfFourEdges { .. }
            | Self::Crowded { .. }
            | Self::ViaSetback { .. }
            | Self::WrapSeam { .. }
            | Self::Consumed { .. }
            | Self::Ring { .. }
            | Self::Strip { .. }
            | Self::OneCurve { .. }
            | Self::Unbounded { .. }
            | Self::AtSeam { .. }
            | Self::PastFace { .. }
            // the pin's section mitre refused where the rails graze: the pin's Join over the
            // gap, a route not built yet (row `PF1613`); a side-face turn's cut off the side
            // face, on its surface continued (row `PF1631`)
            | Self::CornerSolve {
                cause:
                    CornerError::SectionMitre {
                        reason: crate::turn::SectionMiss::Grazes,
                    }
                    | CornerError::SideCutOffFace { .. },
                ..
            }
            // the mixed corner's unblended edge neither a line nor a conic between analytic
            // faces (row PF1602), or its pin-shaped patch folded over a curved one (row
            // PF1683): routes not built yet
            | Self::CornerSolve {
                cause:
                    CornerError::Mixed(crate::mixed::MixedError::ThreeTwo {
                        step:
                            crate::mixed::ThreeTwoStep::UnblendedNotLine { .. }
                            | crate::mixed::ThreeTwoStep::Folded { .. }
                            | crate::mixed::ThreeTwoStep::SplitAcrossPasses { .. },
                    }),
                ..
            } => ErrorKind::Unsupported,
            Self::Plan(cause) => cause.kind(),
            Self::TurnRefused { why, .. } => why.kind(),
            Self::Fill { cause, .. } => cause.kind(),
            Self::EndFaces { cause, .. } => cause.kind(),
            Self::Swallowed { cause, .. } => cause.kind(),
            Self::Geom { cause, .. } => cause.kind(),
            Self::Joint { cause, .. } | Self::BandSample { cause, .. } => cause.kind(),
            Self::BandCrossings { cause, .. } => cause.kind(),
            Self::Mitre { cause, .. } => cause.kind(),
            Self::Crease { cause, .. } => cause.kind(),
            Self::Kept { cause, .. } => cause.kind(),
            Self::SplitBack { cause, .. } => cause.kind(),
            Self::Flatten { cause, .. }
            | Self::Fans { cause, .. }
            | Self::ClosedTurn { cause, .. } => cause.kind(),
            Self::Touching { cause, .. } => cause.kind(),
            Self::RimCone { cause, .. } => cause.kind(),
            Self::Trim { .. }
            | Self::CornerSolve { .. }
            | Self::Rib { .. }
            | Self::Loop { .. }
            | Self::Side { .. }
            | Self::Finish(_)
            | Self::SeamAcross { .. }
            | Self::Full
            | Self::Lineage(_) => ErrorKind::Defect,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Foot(cause) => cause.kind(),
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::OtherDocument => "blend_other_document",
            Self::Plan(cause) => cause.name(),
            Self::Overflow(_) => "blend_overflow",
            Self::Unrolled { .. } => "blend_unrolled",
            Self::Crease { .. } => "blend_crease",
            Self::Kept { .. } => "blend_kept_feature",
            Self::SplitBack { .. } => "blend_split_back",
            Self::Flatten { .. } => "blend_flatten",
            Self::Fans { .. } => "blend_fans",
            Self::ClosedTurn { .. } => "blend_closed_turn",
            Self::SeamAcross { .. } => "blend_seam_across",
            Self::Touching { .. } => "blend_touching_faces",
            Self::RimCone { .. } => "blend_rim_cone",
            Self::Corner { .. } => "blend_corner",
            Self::CliffTouch { .. } => "blend_cliff_touch",
            Self::RailsCross { .. } => "blend_rails_cross",
            Self::FaceClosesToPoint { .. } => "blend_face_closes_to_point",
            Self::BandsCross { .. } => "blend_bands_cross",
            Self::MixedRounds { .. } => "blend_mixed_rounds",
            Self::MixedOfFourEdges { .. } => "blend_mixed_of_four_edges",
            Self::TurnRefused { .. } => "blend_turn_refused",
            Self::Crowded { .. } => "blend_crowded",
            Self::ViaSetback { .. } => "blend_via_setback",
            Self::WrapSeam { .. } => "blend_wrap_seam",
            Self::EndFaces { .. } => "blend_end_faces",
            Self::Swallowed { .. } => "blend_swallowed",
            Self::Fill { .. } => "blend_setback_fill",
            Self::CornerSolve { .. } => "blend_corner_solve",
            Self::Mitre { .. } => "blend_mitre",
            Self::Geom { cause, .. } => cause.name(),
            Self::Joint { cause, .. } | Self::BandSample { cause, .. } => cause.name(),
            Self::BandCrossings { cause, .. } => cause.name(),
            Self::Unbounded { .. } => "blend_unbounded",
            Self::AtSeam { .. } => "blend_rail_at_seam",
            Self::Trim { .. } => "blend_trim",
            Self::PastFace { .. } => "blend_past_face",
            Self::IntoMaterial { .. } => "blend_into_material",
            Self::Consumed { .. } => "blend_consumed",
            Self::Ring { .. } => "blend_ring",
            Self::Strip { .. } => "blend_strip",
            Self::OneCurve { .. } => "blend_one_curve",
            Self::Rib { .. } => "blend_rib",
            Self::Loop { .. } => "blend_loop",
            Self::LoopSense { .. } => "blend_loop_sense",
            Self::Side { .. } => "blend_side",
            Self::Finish(_) => "blend_finish",
            Self::Full => "blend_full",
            Self::Lineage(_) => "blend_lineage",
            Self::Exhausted(_) => "blend_exhausted",
            Self::Stopped => "blend_stopped",
            Self::Foot(_) => "blend_foot",
            Self::BreaksThrough(_) => "blend_breaks_through",
            Self::NearStraight { .. } => "blend_near_straight",
            Self::TooLarge { .. } => "blend_too_large",
            Self::TooSmall { .. } => "blend_too_small",
        }
    }

    /// This refusal, of a corner whose Roll-over was refused before it for `why`.
    fn after_rolling(mut self, why: Option<Box<Self>>) -> Self {
        if let Self::RailsCross { rolled, .. }
        | Self::MixedRounds { rolled, .. }
        | Self::MixedOfFourEdges { rolled, .. } = &mut self
        {
            *rolled = why;
        }
        self
    }

    /// The plan row that builds what was refused, where it is one (research 80's task
    /// table).
    #[must_use]
    pub const fn row(&self) -> Option<&'static str> {
        match self {
            Self::Overflow(_) | Self::Unrolled { .. } => Some("BL16"),
            Self::Corner { kind, .. } => Some(match kind {
                CornerKind::Join(JoinKind::Cliff) => "BL12",
                CornerKind::End(EndKind::RunsOut | EndKind::AtSmooth { .. }) => "BL10",
                _ => "BL9",
            }),
            Self::ViaSetback {
                why: SetbackWhy::AtEnd,
                ..
            }
            | Self::TurnRefused {
                why: crate::SweptRefusal::NoRoom { .. },
                ..
            } => None,
            Self::Crowded { .. } | Self::ViaSetback { .. } => Some("BL14g"),
            Self::EndFaces { .. } => Some("BL14h"),
            Self::Swallowed { .. } => Some("PF2798"),
            Self::CornerSolve {
                cause:
                    CornerError::SectionMitre {
                        reason: crate::turn::SectionMiss::Grazes,
                    },
                ..
            } => Some("PF1613"),
            Self::CornerSolve {
                cause: CornerError::SideCutOffFace { .. },
                ..
            } => Some("PF1631"),
            Self::TurnRefused { .. } => Some("PT8b"),
            Self::Geom {
                cause: GeomError::NeedsFitter { .. },
                ..
            } => Some("BL8n"),
            Self::Geom {
                cause: GeomError::RibNeedsGeneral { .. } | GeomError::RibTrace { .. },
                ..
            } => Some("BL7n"),
            _ => None,
        }
    }
}

/// The end of a Mixed corner's message: what stopped its Roll-over, where one was tried.
fn after_roll(f: &mut fmt::Formatter<'_>, why: Option<&InsertError>) -> fmt::Result {
    match why {
        Some(why) => write!(
            f,
            "; rolling one round over the other was tried first: {why}"
        ),
        None => Ok(()),
    }
}

impl fmt::Display for InsertError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OtherDocument => write!(f, "the body is under another document's resolution"),
            Self::Plan(cause) => write!(f, "{cause}"),
            Self::LoopSense { .. } => write!(
                f,
                "a loop on the face turns no way its certified area shows (research 80, EC2)"
            ),
            Self::Overflow(o) => write!(f, "a rail leaves its face early: {o} (row BL16)"),
            Self::Unrolled { why, .. } => {
                write!(f, "the overflow is not built: {why} (row BL16)")
            }
            Self::Corner { kind, .. } => write!(
                f,
                "the corner at the vertex is {kind} (row {})",
                self.row().unwrap_or("BL9")
            ),
            Self::CliffTouch { .. } => write!(
                f,
                "a rail of the closed round at the tangent cliff lies within rounding of the \
                 tolerance from the cliff's plane, so neither its cut nor its region is taken"
            ),
            Self::FaceClosesToPoint { .. } => write!(
                f,
                "a face beside the blend's edge narrows to a point at the vertex, where the edge \
                 touches another edge of that face tangentially, so no blend of any size fits there"
            ),
            Self::RailsCross { rolled, .. } => {
                write!(
                    f,
                    "the blends of two edges leave the vertex along one tangent, one convex \
                     and one concave: their rails cross before the corner, which is not built \
                     (research 80, BL35j)"
                )?;
                after_roll(f, rolled.as_deref())
            }
            Self::BandsCross { at, .. } => write!(
                f,
                "the blends of two edges overlap on the face they share: their rails cross at \
                 ({}, {}, {}) mm",
                at.x, at.y, at.z
            ),
            Self::MixedRounds { rolled, .. } => {
                write!(
                    f,
                    "the convex and concave rounds of two edges run into each other at \
                     the vertex, where their common face narrows to zero width: the corner they \
                     need there is not built, so neither round is made (row PT15f)"
                )?;
                after_roll(f, rolled.as_deref())
            }
            Self::MixedOfFourEdges { rolled, .. } => {
                write!(
                    f,
                    "a convex and a concave round meeting at a vertex of four edges are not \
                     supported unless one continues the other across a tangent seam: they lie \
                     on opposite sides of their faces there and have no crossing to mitre on, at \
                     any size"
                )?;
                after_roll(f, rolled.as_deref())
            }
            Self::TurnRefused { why, .. } => write!(f, "at the vertex: {why}"),
            Self::Crowded { .. } => write!(
                f,
                "the chain ends on a face at the vertex, a vertex of more than three edges (row BL14g)"
            ),
            Self::ViaSetback {
                why: SetbackWhy::AtEnd,
                ..
            } => write!(
                f,
                "a setback was asked at the vertex, where its round ends: only a corner where \
                 blended edges meet is set back"
            ),
            Self::ViaSetback { event, why, .. } => write!(
                f,
                "the corner at the vertex is {event}, for the vertex blend: {why}, a hole the fill does not take yet (row BL14g)"
            ),
            Self::WrapSeam { .. } => write!(
                f,
                "the wrap's link at the vertex has a seam leaving the section plane, which the \
                 wrap does not take (row PT67f)"
            ),
            Self::Fill { cause, .. } => {
                write!(f, "the setback corner at the vertex is not filled: {cause}")
            }
            Self::EndFaces { cause, .. } => write!(
                f,
                "the round ending on two end faces at the vertex (row BL14h) is not built: {cause}"
            ),
            Self::Swallowed { cause, .. } => write!(
                f,
                "an asked edge that another round of the same blend takes away whole is not \
                 rounded (row PF2798): {cause}"
            ),
            Self::CornerSolve { cause, .. } => {
                write!(f, "the corner at the vertex does not close: {cause}")
            }
            Self::Mitre { cause, .. } => {
                write!(
                    f,
                    "the mitre of two nets at the vertex is not traced: {cause}"
                )
            }
            Self::Geom { chain, cause } => write!(f, "chain {chain}'s faces: {cause}"),
            Self::Crease { chain, cause } => {
                write!(f, "chain {chain}'s crease trim: {cause} (row BL36c)")
            }
            Self::Kept { cause, .. } => {
                write!(
                    f,
                    "a feature in a round's band is not kept: {cause} (row PT202)"
                )
            }
            Self::SplitBack { cause, .. } => {
                write!(
                    f,
                    "a split taken out for the blend is not put back: {cause}"
                )
            }
            Self::Fans { cause, .. } => write!(
                f,
                "the vertex where the body touches itself is not split by its fans: {cause} (row PF1564)"
            ),
            Self::SeamAcross { cause, .. } => write!(
                f,
                "the seam the blend ran across was not cut across its hole: {cause}"
            ),
            Self::ClosedTurn { cause, .. } => write!(
                f,
                "the closed edge meeting itself at an angle is not split in two: {cause} (row PF1930)"
            ),
            Self::RimCone { cause, .. } => write!(f, "{cause}"),
            Self::Touching { cause, .. } => write!(
                f,
                "two flat faces only touch at this corner, and the round between them, which the edges' rounds end on, is not cut ahead of them: {cause} (row PF2082)"
            ),
            Self::Flatten { cause, .. } => write!(
                f,
                "the NURBS planes at the corner at the vertex are not put on their planes: {cause} (row BL60)"
            ),
            Self::Unbounded { .. } => {
                write!(f, "the rail of the edge on the face has no certified bound")
            }
            Self::AtSeam { .. } => write!(
                f,
                "a closed edge's rail on the face meets its seam with no crossing found"
            ),
            Self::Trim { .. } => write!(
                f,
                "the edge at the vertex cannot be trimmed back to a rail's end"
            ),
            Self::PastFace { .. } => {
                write!(f, "the edge does not reach the rib cut past the end face")
            }
            Self::IntoMaterial { .. } => write!(
                f,
                "a round's rail leaves its face into the body's material, beyond a wall"
            ),
            Self::Joint { cause, .. } => write!(
                f,
                "the joint a round's rail leaves its face across cannot be read: {cause}"
            ),
            Self::BandSample { cause, .. } => write!(
                f,
                "a point of the band check cannot be placed on or off its face: {cause}"
            ),
            Self::BandCrossings { cause, .. } => write!(
                f,
                "where a rail meets another round's band on its face cannot be searched: {cause}"
            ),
            Self::Consumed { loops, .. } => {
                write!(
                    f,
                    "the blend takes a part of the face that holds one of its {loops} loops"
                )
            }
            Self::Ring { .. } => write!(
                f,
                "the face is left a ring of no width between two closed edges"
            ),
            Self::Strip { .. } => write!(
                f,
                "the face is left a strip of no width between two rails that run together"
            ),
            Self::OneCurve { .. } => write!(
                f,
                "whether two edges of the face lie on one curve is not decided \
                 (research 80, EC2b)"
            ),
            Self::Rib { .. } => write!(f, "a rib at the vertex ends at no rail's end"),
            Self::Loop { .. } => write!(f, "a loop of the face does not close"),
            Self::Side { .. } => write!(f, "the side of the edge's face is not decided"),
            Self::Finish(cause) => write!(f, "the blended draft is not a body: {cause}"),
            Self::Full => write!(f, "an id table is full"),
            Self::Lineage(cause) => write!(f, "{cause}"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "the blend was stopped"),
            Self::Foot(cause) => write!(f, "{cause} (row PF1555)"),
            Self::BreaksThrough(b) => match b.fit() {
                Some(fit) => write!(
                    f,
                    "{} breaks through the wall behind it; the largest radius that fits is {} mm",
                    b.by(),
                    fit.mm()
                ),
                None => write!(f, "{} breaks through the wall behind it", b.by()),
            },
            Self::TooLarge { fits, .. } if *fits > 0.0 => write!(
                f,
                "the size asked along the edge is too large; it builds up to {fits} mm \
                 (rows BL42, BL43)"
            ),
            Self::TooLarge { .. } => write!(
                f,
                "the size asked along the edge is too large; no size shown to build is named \
                 (rows BL42, BL43, PF3038)"
            ),
            Self::TooSmall { fits, .. } => write!(
                f,
                "the size asked along the edge is too small to change the part; it builds \
                 from {fits} mm (row BL42)"
            ),
            Self::NearStraight { sine, drift, .. } => write!(
                f,
                "the rounds at the vertex turn by a sine of {sine:e}, too near straight to place \
                 their mitre: it may drift {drift:e} mm along them (row BL39)"
            ),
        }
    }
}

impl std::error::Error for InsertError {}

/// Why an asked edge an earlier pass of the blend took away whole is not carried into the
/// result ([`InsertError::Swallowed`], row `PF2798`). It is carried as its own round on the
/// body asked, and the region that round takes away is taken from what the passes built: the
/// joint request where the rounds take material away (the intersection of the single rounds,
/// ruling `PF2689`), and where a concave round adds material away from that region.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SwallowedWhy {
    /// The edge's own round adds material (a concave round), which no region taken away
    /// carries; or the region its round takes away meets a face a concave round of the passes
    /// made, so the material that round added rests on what the carry takes away and neither
    /// order is the joint request.
    Adds,
    /// The edge's round alone on the body asked is not built.
    Alone(InsertError),
    /// The intersection with the edge's round alone did not finish.
    Boolean(BooleanError),
}

impl SwallowedWhy {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Adds => ErrorKind::Unsupported,
            Self::Alone(cause) => cause.kind(),
            Self::Boolean(cause) => cause.kind(),
        }
    }
}

impl fmt::Display for SwallowedWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Adds => write!(
                f,
                "its round adds material, or what it takes away meets a concave round's"
            ),
            Self::Alone(cause) => write!(f, "its round alone is not built: {cause}"),
            Self::Boolean(cause) => {
                write!(
                    f,
                    "the intersection with its round alone did not finish: {cause}"
                )
            }
        }
    }
}

impl From<Exhausted> for InsertError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for InsertError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

impl From<TableFull> for InsertError {
    fn from(_: TableFull) -> Self {
        Self::Full
    }
}

impl From<LineageError> for InsertError {
    fn from(e: LineageError) -> Self {
        Self::Lineage(e)
    }
}

/// `body` with `asks` blended (the module docs), within `cx.doc`'s resolution, with the
/// default options: [`blend_with`] and [`BlendOptions::default`].
///
/// # Errors
///
/// As [`blend_with`].
pub fn blend(body: &Brep, asks: &[BlendAsk], cx: &mut Cx<'_>) -> Result<Blended, InsertError> {
    blend_with(body, asks, &BlendOptions::default(), cx)
}

/// `body` with `asks` blended under `opts` (the module docs), within `cx.doc`'s resolution.
/// Every refusal is decided before the draft is written. The work is the plan's and the
/// faces', plus one unit per face inserted, and each setback corner's fill's
/// ([`crate::setback_fill`]) plus one unit for its corner and one per fill face.
///
/// An edge picked twice (in one ask, or in two asks of one size and section) is one pick (07
/// §12 rule 5, row `PF3132`). A setback no geometry honours (off its edge, where its round
/// only ends, or along an edge no ask blends and no turn reads) is left out up front and
/// named by a [`WarningKind::PickNotHonoured`] warning on its edge (07 §12 rule 4; rows
/// `PF3034`, `PF3126`, `PF3127`).
///
/// Splits of one surface that end where asked edges meet are taken out first, on a copy (row
/// `PF898`): the result's changes tell the faces merged and the edges joined by it, and a
/// joined edge's faces name the ask its surviving edge was in.
///
/// A read on the way whose refusal is taken as the pin takes it ([`crate::retried`]: RD13,
/// RD14, RD15) is noted on the operation, and the result records it owing
/// [`Owed::PinRetry`] (`scx_brep::op::record_owed`), its warnings joined to the report's.
///
/// Where rounds of both convexities meet and every such corner is the pin's concave N x N
/// corner (every edge at the vertex blended, [`CornerRoute::ConcaveNxN`]) with at most one
/// convex round, the blend is one pass, as the pin's one call (row `PF1712`). At any other
/// such corner
/// ([`CornerEvent::Mixed`], row `BL11`) the blend is
/// two passes: the concave edges of `asks` on `body`, then the convex ones on that body, each
/// pass's corners of one convexity; the changes are the two passes' composed
/// ([`Changes::then`]), and each [`MadeFace`] names the chain and the ask of the plan of
/// `asks` on `body`. Where the concave round leaves a tangent arc that two convex rounds of
/// one size and section run on into from both ends, the convex pass rounds that arc too, so
/// the round wraps around the concave one as the two blends one after another would (row
/// `BL32`); the arc's face is named by the asked edge at one of its ends. A pass refuses as
/// one blend does; a second pass that meets a mixed corner again is
/// [`InsertError::ViaSetback`].
///
/// # Errors
///
/// - [`InsertError::OtherDocument`] for a body under another resolution than `cx.doc`'s.
/// - [`InsertError::Plan`] naming a setback's edge ([`PlanError::Read`]) or vertex
///   ([`PlanError::NoVertex`]) not in the body.
/// - By name, with its row ([`InsertError::row`]): [`InsertError::Overflow`],
///   [`InsertError::Unrolled`], [`InsertError::Corner`], [`InsertError::ViaSetback`],
///   [`InsertError::Crowded`], a wrap's link whose seam leaves its section plane
///   ([`InsertError::WrapSeam`], row `PT67f`) unless every Mixed corner is the pin's concave
///   N x N corner, blended in one pass (row `PT67g'a`) and built by its corner
///   ([`CornerRoute::ConcaveNxN`], rows `PT67g'b1`, `PT67g'b2`), and a [`InsertError::Geom`] of [`GeomError::NeedsFitter`],
///   [`GeomError::RibNeedsGeneral`] or [`GeomError::RibTrace`]. A pass with a round ending
///   on two end faces (row `BL14h`) that cannot finish answers [`InsertError::EndFaces`],
///   the pass's own refusal its cause. A corner
///   on NURBS planes put on their planes (row `BL60`) whose flat pass is refused, or whose
///   flat corner does not close, answers its [`SetbackWhy::NotPlanar`], as before the row.
/// - [`InsertError::Plan`] and [`InsertError::Geom`] for the plan's and the faces' causes;
///   [`InsertError::Fill`] for a setback corner's hole or fill refused other than by name;
///   [`InsertError::Unbounded`] for a rail with no certified bound.
/// - A defect ([`InsertError::CornerSolve`], [`InsertError::Trim`], [`InsertError::Rib`],
///   [`InsertError::Loop`], [`InsertError::Side`], [`InsertError::Finish`],
///   [`InsertError::Full`], [`InsertError::Lineage`]) when the faces cannot be stitched in.
/// - [`InsertError::Exhausted`] and [`InsertError::Stopped`].
///
/// A blend of one size refused as [`InsertError::TooLarge`] names its fit only where the
/// blend builds at it: the fit is built once, every ask at it, and where that build is
/// refused the refusal names no size (`fits` 0), never one not shown to build (the pin's
/// `blend_impl`, #27797; [`fit_named_if_built`]).
pub fn blend_with(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    match blend_given(body, asks, opts, cx) {
        Err(
            refused @ (InsertError::TooLarge { .. }
            | InsertError::Plan(PlanError::Trace {
                cause: crate::TraceError::TooTight { .. },
                ..
            })),
        ) => Err(fit_named_if_built(body, asks, opts, refused, cx)),
        made => made,
    }
}

/// The pin's `blend_impl` around a refusal as too large (#27797): where every ask is of
/// one size, a radius, a chord width or an equal chamfer's distance (the sizes a fit is
/// named in), and `refused` names a fit under it ([`named_fit`]), the blend is built once
/// with every ask at that fit (the same options). Where it builds, `refused` stands; where
/// it is refused for any cause (a ball standing still at the fit included, row `PF3315`),
/// `refused` names no size ([`unnamed`]), keeping its edge, face and site. Any other
/// refusal is `refused` as it is. A stop or an exhausted budget of the build is the answer.
///
/// Not a retry: the answer is always the refusal; the build only decides whether the size
/// it names is shown to build (the pin's own build, "one blend more for a refusal, never a
/// search").
// perf: one blend more on a sized refusal of one size (the pin's same build, #27797),
// measured in the PF3038 slice report; a TooTight refusal too (PF3315: the foot round of 8
// on the bulged bar 9.9G -> 13.2G instructions, the pin 11.0G).
fn fit_named_if_built(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    refused: InsertError,
    cx: &mut Cx<'_>,
) -> InsertError {
    // the ask's size and the fit's word: a radius, a chord width or a distance
    let one = |s: &crate::Size| match s {
        crate::Size::Radius(l) => Some((0, l.mm())),
        crate::Size::ChordWidth(l) => Some((1, l.mm())),
        crate::Size::Chamfer(crate::Chamfer::Equal(l)) => Some((2, l.mm())),
        _ => None,
    };
    let first = asks.first().and_then(|a| one(&a.size));
    let Some((_, asked)) = first.filter(|_| asks.iter().all(|a| one(&a.size) == first)) else {
        return refused;
    };
    let Some(fits) = named_fit(&refused, asked) else {
        return refused;
    };
    if !(fits.is_finite() && fits > 0.0 && fits < asked) {
        return refused;
    }
    let at = Length::from_mm(fits);
    let each: Vec<BlendAsk> = asks
        .iter()
        .map(|a| BlendAsk {
            size: match a.size {
                crate::Size::Radius(_) => crate::Size::Radius(at),
                crate::Size::ChordWidth(_) => crate::Size::ChordWidth(at),
                _ => crate::Size::Chamfer(crate::Chamfer::Equal(at)),
            },
            ..a.clone()
        })
        .collect();
    match blend_given(body, &each, opts, cx) {
        Ok(_) => refused,
        Err(e @ (InsertError::Exhausted(_) | InsertError::Stopped)) => e,
        Err(_) => unnamed(refused),
    }
}

/// The size `refused` names in the ask's own size, `asked`: a refusal as too large names
/// its fit; a face curving tighter than the ball's offset off it
/// ([`crate::TraceError::TooTight`], the pin's `TooLarge` "the rolling ball does not fit a
/// face it rolls on") names the largest offset, read in the ask's size by the ratio of the
/// asked size to the refused offset (a round's offset is its radius; an equal chamfer's
/// distance per offset is kept at the wedge, as [`ends_past_side_fit`] reads it). `None` for
/// any other refusal.
fn named_fit(refused: &InsertError, asked: f64) -> Option<f64> {
    match *refused {
        InsertError::TooLarge { fits, .. } => Some(fits),
        InsertError::Plan(PlanError::Trace {
            cause: crate::TraceError::TooTight { offset, fits, .. },
            ..
        }) => (offset > 0.0).then(|| {
            if offset == asked {
                fits
            } else {
                fits * asked / offset
            }
        }),
        _ => None,
    }
}

/// `refused` naming no size: its fit 0, its edge, face and site kept ([`named_fit`]'s
/// refusals; any other as it is).
fn unnamed(refused: InsertError) -> InsertError {
    match refused {
        InsertError::TooLarge { edge, site, .. } => InsertError::TooLarge {
            edge,
            fits: 0.0,
            site,
        },
        InsertError::Plan(PlanError::Trace {
            ask,
            cause:
                crate::TraceError::TooTight {
                    edge,
                    face,
                    offset,
                    sampled,
                    ..
                },
        }) => InsertError::Plan(PlanError::Trace {
            ask,
            cause: crate::TraceError::TooTight {
                edge,
                face,
                offset,
                fits: 0.0,
                sampled,
            },
        }),
        refused => refused,
    }
}

/// [`blend_with`] without naming a refused fit only where it builds: the passes inside a
/// blend (a Roll-over's first pass) read their refusals as the blend makes them.
pub(crate) fn blend_given(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    // an edge picked twice in one request is one pick (07 §12 rule 5, row `PF3132`); an edge
    // asked at two sizes is still refused by the plan ([`PlanError::Twice`]). An ask left out
    // whole renumbers the rest: the made faces and refusals name the asks as given.
    let Some(once) = one_pick_each(asks) else {
        return blend_picked_once(body, asks, opts, cx);
    };
    blend_picked_once(body, &once.asks, opts, cx)
        .map(|made| once.made_as_given(made))
        .map_err(|e| once.error_as_given(e))
}

/// [`blend_with`] on asks that pick each edge once.
fn blend_picked_once(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    // setbacks no geometry honours, read from the asks up front: the rest is blended as if
    // they were not asked, and each is named by a warning (row `PF3114`, 07 §12)
    let (honoured, unhonoured) = unhonoured_setbacks(body, asks, opts, cx)?;
    let opts = honoured.as_ref().unwrap_or(opts);
    // rounds whose chain passes a vertex where two plane faces only touch: the round between
    // those faces cut first, then the chain on what it left (row `PF2082`, pin #26813)
    let mut made = match crate::touching_faces::first(body, asks, opts, cx)? {
        Some(made) => made,
        None => blend_past_touching(body, asks, opts, cx)?,
    };
    if !unhonoured.is_empty() {
        let warnings = &mut made.done.report.warnings;
        warnings.extend(unhonoured);
        warnings.sort();
    }
    Ok(made)
}

/// The asks of a request with each edge picked once ([`one_pick_each`]), and the given
/// index of each.
struct OnePickEach {
    /// The asks kept, each with its edges picked once.
    asks: Vec<BlendAsk>,
    /// Each kept ask's index in the asks given.
    given: Vec<usize>,
}

impl OnePickEach {
    /// `made` with each face's ask the index the caller gave it (`MadeFace::ask`'s contract:
    /// an index into the asks given).
    fn made_as_given(&self, mut made: Blended) -> Blended {
        for m in &mut made.made {
            m.ask = self.given_of(m.ask);
        }
        made
    }

    /// `e` with each ask it names the index the caller gave it, the refusals it carries
    /// (an [`InsertError::EndFaces`] pass's cause, a corner's Roll-over refusal) included.
    fn error_as_given(&self, mut e: InsertError) -> InsertError {
        self.as_given(&mut e);
        e
    }

    /// [`Self::error_as_given`] in place.
    fn as_given(&self, e: &mut InsertError) {
        match e {
            InsertError::Plan(
                PlanError::NoEdges { ask }
                | PlanError::SweptNotRound { ask }
                | PlanError::Trace { ask, .. },
            ) => *ask = self.given_of(*ask),
            InsertError::BreaksThrough(b) => b.ask_as(|ask| self.given_of(ask)),
            InsertError::EndFaces { cause, .. } => self.as_given(cause),
            InsertError::RailsCross { rolled, .. }
            | InsertError::MixedRounds { rolled, .. }
            | InsertError::MixedOfFourEdges { rolled, .. } => {
                if let Some(rolled) = rolled {
                    self.as_given(rolled);
                }
            }
            // `Swallowed`'s `Alone` is the refusal of a request of that one edge, its asks
            // its own; the rest name edges, vertices and chains, not asks
            _ => {}
        }
    }

    /// Kept ask `ask`'s index in the asks given.
    fn given_of(&self, ask: usize) -> usize {
        self.given.get(ask).copied().unwrap_or(ask)
    }
}

/// `asks` with each edge picked again in an equal ask (the same size and section, the same
/// ask included) left out, and an ask whose every edge an earlier equal ask names left out
/// with them: one pick, as 07 §12 rule 5 reads it (row `PF3132`; the pin refuses the repeat,
/// `Error::Argument`). `None` where no pick repeats. An edge in two asks of different sizes
/// or sections is two requests for one edge, kept for the plan to refuse
/// ([`PlanError::Twice`]); an ask with no edge is kept for [`PlanError::NoEdges`].
///
/// A law ([`Size::Law`]) not yet placed is read along its own ask's chain from its `from`
/// ([`crate::law_split`]), so two equal laws are one request only over the same edges: equal
/// laws over different edge sets that share an edge give that edge two radii, kept for the
/// plan to refuse ([`PlanError::Twice`]).
fn one_pick_each(asks: &[BlendAsk]) -> Option<OnePickEach> {
    let edge_set = |a: &BlendAsk| a.edges.iter().copied().collect::<BTreeSet<EdgeId>>();
    let same = |a: &BlendAsk, b: &BlendAsk| {
        a.size == b.size
            && a.section == b.section
            && (!matches!(a.size, crate::Size::Law(_)) || edge_set(a) == edge_set(b))
    };
    // each ask's edges less those an earlier pick of an equal ask (its own included) names
    let kept: Vec<Vec<EdgeId>> = asks
        .iter()
        .enumerate()
        .map(|(i, a)| {
            let earlier: Vec<&BlendAsk> = asks.iter().take(i).filter(|b| same(a, b)).collect();
            let mut edges: Vec<EdgeId> = Vec::with_capacity(a.edges.len());
            for &e in &a.edges {
                if !edges.contains(&e) && !earlier.iter().any(|b| b.edges.contains(&e)) {
                    edges.push(e);
                }
            }
            edges
        })
        .collect();
    if asks
        .iter()
        .zip(&kept)
        .all(|(a, k)| a.edges.len() == k.len())
    {
        return None;
    }
    let (given, asks) = asks
        .iter()
        .zip(kept)
        .enumerate()
        .filter(|(_, (a, edges))| a.edges.is_empty() || !edges.is_empty())
        .map(|(i, (a, edges))| {
            let ask = BlendAsk {
                edges,
                size: a.size.clone(),
                section: a.section,
            };
            (i, ask)
        })
        .unzip();
    Some(OnePickEach { asks, given })
}

/// The setbacks of `opts` that no geometry honours, each as a
/// [`WarningKind::PickNotHonoured`] warning on its edge, and `opts` without them (`None` where
/// every setback is honoured). Decided from the input and the plan of `asks` on `body`, before
/// anything is built: not a retry.
///
/// - A setback whose vertex is no end of its edge ([`NotHonoured::SetbackOffItsEdge`], row
///   `PF3034`): no corner reads it.
/// - A setback along a blended edge at a vertex where its round only ends
///   ([`NotHonoured::SetbackAtRoundEnd`], row `PF3126`): there is no corner to set back. The
///   pin refuses the blend (`arguments_are_checked_before_the_kernel`, `PF1372`); scx builds
///   the rest under the 12-12 pick-warnings ruling (docs/12 `setback-at-round-end-refused`).
///   A setback naming no vertex is asked at both ends: one warning for each end where the
///   round only ends, and the setback left out only where the round only ends at both (the
///   other end's corner reads it as before).
/// - A setback along an edge no ask blends ([`NotHonoured::SetbackOnEdgeNotBlended`], row
///   `PF3127`), unless it is the sharp edge of a planned turn at the vertex it names (either
///   end where it names none), which the turn's fill reads (row `PF933`).
///
/// The plan is read only where some setback's vertex is an end of its edge (or it names
/// none).
///
/// # Errors
///
/// [`PlanError::Read`] ([`crate::TraceError::NoEdge`]) for a setback's edge not in the body
/// and [`PlanError::NoVertex`] for its vertex not in the body: the caller's ids, refused;
/// the plan's budget and stop.
fn unhonoured_setbacks(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<(Option<BlendOptions>, Vec<Warning>), InsertError> {
    if opts.setbacks.is_empty() {
        return Ok((None, Vec::new()));
    }
    let mut ends = Vec::with_capacity(opts.setbacks.len());
    for s in &opts.setbacks {
        let Some(edge) = body.edge(s.edge) else {
            return Err(InsertError::Plan(PlanError::Read {
                edge: s.edge,
                cause: crate::TraceError::NoEdge { edge: s.edge },
            }));
        };
        if let Some(vertex) = s.vertex
            && body.vertex(vertex).is_none()
        {
            return Err(InsertError::Plan(PlanError::NoVertex { vertex }));
        }
        ends.push(edge.ends());
    }
    let blended = |e: EdgeId| asks.iter().any(|a| a.edges.contains(&e));
    let off = |s: &crate::SetBack, ends: &[VertexId; 2]| s.vertex.filter(|v| !ends.contains(v));
    // perf: one plan of `asks` before the blend, only where a setback lies on its edge's ends
    // (rows `PF3126`, `PF3127`; a setback naming no vertex of a blended edge since
    // pickwarn-review-2); the blend plans again on its own body
    let planned = opts
        .setbacks
        .iter()
        .zip(&ends)
        .any(|(s, ends)| off(s, ends).is_none());
    // a law along a chain of edges (or of several pieces) is planned on its edges cut at its
    // breaks, as the blend plans it (`crate::law_split`): uncut, its plan refuses
    // (`SizeError::LawNotOnEdge`). The cut keeps each asked edge's id on its first piece;
    // `back` reads the others as the edge they are part of.
    // perf: where a setback is read against such a law, the cut is drafted twice, here and in
    // the blend (rows `PF3126`, `PF3127`)
    let cut = if planned {
        // the blend's own cut refuses as this one does, on the body it is given
        crate::law_split::cut(body, asks, cx).ok().flatten()
    } else {
        None
    };
    let (plan_body, plan_asks) = match &cut {
        Some(c) => (&c.body, c.asks.as_slice()),
        None => (body, asks),
    };
    let asked_as = |e: &EdgeId| -> EdgeId {
        cut.as_ref()
            .and_then(|c| c.back.get(e).copied())
            .unwrap_or(*e)
    };
    let plan = if planned {
        let mut budget = cx.budget();
        let tolerance = cx.doc.resolution().approx();
        let plan = crate::plan::plan(plan_body, plan_asks, tolerance, &mut budget, cx.stop);
        cx.scratch.note_charged(budget.used());
        match plan {
            Ok(plan) => Some(plan),
            Err(e @ (PlanError::Exhausted(_) | PlanError::Stopped)) => {
                return Err(InsertError::Plan(e));
            }
            // the blend's own plan refuses as this one does, on the body it is given
            Err(_) => None,
        }
    } else {
        None
    };
    // each setback's causes, and whether no geometry honours any of it (the setback is left
    // out of the blend): a setback naming no vertex is asked at both ends of its edge, so it is
    // named at each end where its round only ends, and left out only where both are such
    let why = |s: &crate::SetBack, ends: &[VertexId; 2]| -> (Vec<NotHonoured>, bool) {
        if let Some(vertex) = off(s, ends) {
            return (vec![NotHonoured::SetbackOffItsEdge { vertex }], true);
        }
        let Some(plan) = plan.as_ref() else {
            return (Vec::new(), false);
        };
        if blended(s.edge) {
            let round_ends = |v: &VertexId| {
                plan.corner(*v).is_some_and(|c| {
                    matches!(c.kind(), CornerKind::End(_))
                        && c.blended().iter().any(|e| asked_as(e) == s.edge)
                })
            };
            let at: Vec<VertexId> = match s.vertex {
                Some(v) => vec![v],
                None if ends[0] == ends[1] => vec![ends[0]],
                None => ends.to_vec(),
            };
            let whys: Vec<NotHonoured> = at
                .iter()
                .filter(|v| round_ends(v))
                .map(|&vertex| NotHonoured::SetbackAtRoundEnd { vertex })
                .collect();
            let none_read = whys.len() == at.len();
            (whys, none_read)
        } else {
            let read = |v: &VertexId| {
                plan.corner(*v)
                    .is_some_and(|c| c.kind() == CornerKind::Turn && c.others().contains(&s.edge))
            };
            let read = match s.vertex {
                Some(v) => read(&v),
                None => ends.iter().any(read),
            };
            if read {
                (Vec::new(), false)
            } else {
                let why = NotHonoured::SetbackOnEdgeNotBlended { vertex: s.vertex };
                (vec![why], true)
            }
        }
    };
    let whys: Vec<(Vec<NotHonoured>, bool)> = opts
        .setbacks
        .iter()
        .zip(&ends)
        .map(|(s, ends)| why(s, ends))
        .collect();
    let warnings: Vec<Warning> = opts
        .setbacks
        .iter()
        .zip(&whys)
        .flat_map(|(s, (whys, _))| {
            whys.iter().map(|&why| Warning {
                entity: Entity::Edge(s.edge),
                kind: WarningKind::PickNotHonoured { why },
            })
        })
        .collect();
    if warnings.is_empty() {
        return Ok((None, warnings));
    }
    let mut kept = opts.clone();
    kept.setbacks = opts
        .setbacks
        .iter()
        .zip(&whys)
        .filter(|(_, (_, left_out))| !left_out)
        .map(|(s, _)| *s)
        .collect();
    Ok((Some(kept), warnings))
}

/// [`blend_with`] past the cut of a round between touching faces: the pin's
/// `blend_impl_in` with its turns taken (`InTurn::Yes`), `MitreFirst`'s arm included.
pub(crate) fn blend_past_touching(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    if !opts.any_mitre_first() {
        return blend_as(body, asks, opts, Entry::Asked, cx);
    }
    // MitreFirst (row `PF2086`, pin #27140): the blend with every such turn mitred; where
    // that is refused, for any reason but a stop (a size too large included: a swept turn can
    // leave a round more room than the mitre does), Auto's turns on the untouched `body`.
    // Blends that are not all rounds have no swept turn and are mitred.
    let mitred = blend_as(
        body,
        asks,
        &opts.mitre_first_as(TurnChoice::Mitre),
        Entry::Asked,
        cx,
    );
    let rounds = asks.iter().all(|a| {
        a.section == scx_surface::blend::Section::Circle
            && matches!(a.size, crate::Size::Radius(_) | crate::Size::Law(_))
    });
    match mitred {
        Err(mitred)
            if rounds && !matches!(mitred, InsertError::Exhausted(_) | InsertError::Stopped) =>
        {
            // the pin's own retry (`blend_impl_in`'s MitreFirst arm, RD77): the whole blend
            // again with Auto's turns, its result owing PinRetry
            // perf: where the mitre is refused the blend runs twice (RD77, PF2086)
            match blend_as(
                body,
                asks,
                &opts.mitre_first_as(TurnChoice::Auto),
                Entry::Asked,
                cx,
            ) {
                Ok(mut done) => {
                    let mark = cx.scratch.owed_mark();
                    cx.scratch.owe(Owed::PinRetry, None);
                    if let Some(more) = record_owed(&mut done.done.body, cx.scratch, mark) {
                        let warnings = &mut done.done.report.warnings;
                        warnings.extend(more);
                        warnings.sort();
                        warnings.dedup();
                    }
                    Ok(done)
                }
                Err(e @ (InsertError::Exhausted(_) | InsertError::Stopped)) => Err(e),
                Err(swept) => Err(larger_fit(mitred, swept)),
            }
        }
        other => other,
    }
}

/// Of a mitre's refusal and a swept turn's, the one to report (the pin's `larger_fit`): the
/// size refusal whose largest fit is larger where both are size refusals, else the mitre's.
fn larger_fit(mitred: InsertError, swept: InsertError) -> InsertError {
    match (&mitred, &swept) {
        (InsertError::TooLarge { fits: m, .. }, InsertError::TooLarge { fits: s, .. }) if s > m => {
            swept
        }
        _ => mitred,
    }
}

/// Which pass of a blend [`blend_as`] runs: the steps before the build differ for the
/// Roll-over's second pass, as the pin's `pass` reads its `roll_over` step.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Entry {
    /// The blend asked, or a pass of it other than the one below.
    Asked,
    /// The Roll-over's second pass: its concave chain, blended on the first pass's body
    /// (`crate::rollover::cusp::roll`; the pin's `RollOverStep::Concave`). A single open
    /// round's seam turn ([`crate::seam_pieces::off_open_round`]) is not taken there, as the
    /// pin takes it only on a pass with no Roll-over step.
    ConcaveChain,
}

/// [`blend_with`] as the pass `pass`.
pub(crate) fn blend_as(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    pass: Entry,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mark = cx.scratch.owed_mark();
    // an asked closed edge meeting itself at an angle, split in two first (row `PF1930`, the
    // pin's closed Turn): its two halves turn at its vertex as two rounds at a side edge
    let closed = crate::closed_turn::split(body, asks, cx)?;
    let (body, asks) = match &closed {
        None => (body, asks),
        Some(s) => (&s.body, s.asks.as_slice()),
    };
    // an asked edge's end where the body touches itself, split by its fans first and joined
    // again after (row `PF1564`, the pin's `SplitBlendedVertexFans`)
    let split = crate::blended_fans::split(body, asks, cx)?;
    let (body, blended) = match &split {
        None => (body, blend_asked(body, asks, opts, pass, cx)),
        Some(s) => (
            &s.body,
            blend_asked(&s.body, asks, opts, pass, cx)
                .and_then(|done| crate::blended_fans::join(s.changes.clone(), &s.points, done, cx)),
        ),
    };
    match blended {
        // a corner refused at a vertex where a face beside an asked edge closes to a point:
        // that face is why (row `NG8`, the pin's `narrowed`)
        Err(refused @ InsertError::Corner { .. }) => Err(crate::narrowing::named(
            body,
            asks,
            refused,
            &mut cx.budget(),
            cx.stop,
        )?),
        // the retries the blend took on the way, as the pin takes them (`crate::retried`),
        // recorded on its result
        Ok(mut done) => {
            if let Some(more) = record_owed(&mut done.done.body, cx.scratch, mark) {
                let warnings = &mut done.done.report.warnings;
                warnings.extend(more);
                warnings.sort();
                warnings.dedup();
            }
            Ok(done)
        }
        refused => refused,
    }
    .map(|done| match &closed {
        Some(s) => crate::closed_turn::join(s, done),
        None => done,
    })
    .and_then(|done| seams_across(done, cx))
}

/// `blended` with each cylinder's, cone's or sphere's own seam that the blend's band ran across cut
/// across the hole the band left (row `PF2138`, [`scx_brep::seam::cut_across_holes`]): the
/// pin turns a cylinder's seam out of the band before the blend and back after
/// (solidcore#3459, `seam_turns_off_chain` and `seams_back`), and its turn back cuts the
/// seam there; scx's band runs across the seam as it is (LP1-NG1), so the cut is made here,
/// on the faces the blend made or changed, decided from the geometry. A face with no hole
/// across its seam is left as it is. The pin refuses the cone's case (its turned cone
/// builds an invalid blend, so it takes no turn there and the band's rail fails at the
/// seam); scx builds it with the seam cut, as for a cylinder.
///
/// # Errors
///
/// [`InsertError::SeamAcross`] where a cut decided is not written, and
/// [`InsertError::Finish`] where the cut draft does not finish.
fn seams_across(blended: Blended, cx: &Cx<'_>) -> Result<Blended, InsertError> {
    let body = &blended.done.body;
    let faces = &blended.done.changes.faces;
    let cylinders: Vec<FaceId> = faces
        .created
        .iter()
        .map(|(f, _)| *f)
        .chain(faces.replaced.iter().map(|(f, _)| *f))
        .filter(|&f| {
            body.face(f).is_some_and(|x| {
                matches!(
                    x.surface(),
                    Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_)
                ) && x.record().loops.len() >= 2
            })
        })
        .collect();
    if cylinders.is_empty() {
        return Ok(blended);
    }
    let mut draft = body.edit();
    let mut cut = false;
    // perf: one certified crossing count per edge of each such face (PF2138)
    for f in cylinders {
        cut |= scx_brep::seam::cut_across_holes(&mut draft, f, cx.doc)
            .map_err(|cause| InsertError::SeamAcross { face: f, cause })?;
    }
    if !cut {
        return Ok(blended);
    }
    let (body, back) = draft
        .finish(cx.doc)
        .map_err(|u| InsertError::Finish(Box::new(u.cause)))?;
    let Blended { done, made, fills } = blended;
    let changes = done.changes.then(back, &body, |o| o);
    let report = reported(&body, done.report.work);
    Ok(Blended::new(Done::new(body, changes, report), made, fills))
}

/// [`blend_with`], its corner refusals as the blend gives them.
fn blend_asked(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    pass: Entry,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    // a swept turn is a ball's: every ask a circular round, decided before anything is read
    // (row `PF1376`, the pin's argument check; a chord has no swept turn to answer). An ask may
    // take a swept turn where one of its edges has a swept rule ([`EdgeTurn`]) or has none
    // while the blend's turn is swept (the pin's `any_swept` over its `EdgeEndTurns`)
    let swept_at = |e: &EdgeId| {
        let mut rules = opts.edge_turns.iter().filter(|t| t.edge == *e).peekable();
        if rules.peek().is_none() {
            opts.turn == TurnChoice::Swept
        } else {
            rules.any(|t| t.turn == TurnChoice::Swept)
        }
    };
    if let Some(ask) = asks.iter().position(|a| {
        (a.section != scx_surface::blend::Section::Circle
            || !matches!(a.size, crate::Size::Radius(_) | crate::Size::Law(_)))
            && a.edges.iter().any(swept_at)
    }) {
        return Err(InsertError::Plan(PlanError::SweptNotRound { ask }));
    }
    // a straight NURBS edge with no speed at an end is the line it is, by an even parameter,
    // before anything reads it (row `PF1211`)
    let straight = crate::still_line::straightened(body, asks, *cx.doc)?;
    let body = straight.as_ref().unwrap_or(body);
    crate::law_split::zero_ends(body, asks)?;
    // a radius law on a closed edge that ends at another radius than it starts at, refused
    // before the edges are prepared (the pin's `refuse_law_ends_apart`)
    crate::law_split::ends_apart(body, asks)?;
    // the pin's refusal of a round too small to change the part or to build, before the
    // edges are prepared (`refuse_rounds_too_small`)
    if let Some(refused) =
        crate::too_small::rounds_too_small(body, asks, &mut cx.budget(), cx.stop)?
    {
        return Err(refused);
    }
    // a convex polygon face its blends take whole, refused naming the depth that leaves some
    // of it (pin #2401, `refuse_polygons_taken_whole`)
    if let Some(refused) = crate::taken_whole::taken_whole(body, asks, cx)? {
        return Err(refused);
    }
    // the splits of one surface where asked edges meet, taken out (row `PF898`); the pin
    // takes them out in ops (`without_splits_with_ends`) before its session sizes anything
    let clean = crate::own_splits::out(body, asks, opts, cx);
    // a straight edge its corners take whole, refused naming the length that leaves some
    // of it (the fork's a3d6d81, `corner_takes_per_radius`), on the body without those
    // splits, as the pin's session sees it: a split that cuts a corner's edge short is not an
    // edge the corner takes (row `PF2400`)
    // perf: own_splits is read here, before the refusals below, once (it was read after them)
    let (sized_body, sized_asks) = clean
        .as_ref()
        .map_or((body, asks), |c| (&c.body, c.asks.as_slice()));
    if let Some(refused) = crate::taken_whole::corners_take(sized_body, sized_asks, cx)? {
        return Err(refused);
    }
    // a knife edge's equal chamfer whose chord takes the whole part, refused naming the
    // distance that keeps some of it (pin #15250, `knife_chamfer_keeps_nothing`)
    if let Some(refused) = crate::keeps_nothing::keeps_nothing(body, asks, cx)? {
        return Err(refused);
    }
    // chamfers whose bands reach past each other across an edge not asked, in two passes:
    // decided from the geometry before the band check, which refuses them as overlapping
    // (the pin refuses there, then builds them in turns: `crossing_in_turns`, #19967)
    if let Some(made) = crossing_ends_in_turns(body, asks, opts, cx)? {
        return Ok(made);
    }
    // chamfer bands on a plane they share that overlap, refused before the build naming the
    // fit (the pin's `refuse_overlapping_bands` with its planar certificate)
    if let Some(refused) = bands_before(body, asks, cx)? {
        return Err(refused);
    }
    // a boss or cut standing in a round's band, kept (row `PT202`, the pin's
    // `keep_features_in_bands`): the blend of the body without it, then the Booleans
    let kept = crate::keep_features::ahead(body, asks, cx)?;
    if kept.retried.is_some() {
        // a contact read took a refusal as none, as the pin takes it (RD11)
        cx.scratch.owe(Owed::PinRetry, None);
    }
    if let Some(kept) = kept.value {
        return crate::keep_features::blend_kept(body, asks, &kept, opts, cx);
    }
    // the splits of one surface where asked edges meet, taken out first (row `PF898`)
    let Some(clean) = clean else {
        return blend_clean(body, asks, opts, pass, cx);
    };
    let Blended {
        done,
        mut made,
        fills,
    } = blend_clean(
        &clean.body,
        &clean.asks,
        &BlendOptions {
            edge_turns: clean.turns,
            ..opts.clone()
        },
        pass,
        cx,
    )?;
    for m in &mut made {
        m.ask = clean.places.get(m.ask).copied().unwrap_or(m.ask);
    }
    let changes = clean.changes.then(done.changes, &done.body, |o| o);
    let report = reported(&done.body, done.report.work);
    Ok(Blended::new(
        Done::new(done.body, changes, report),
        made,
        fills,
    ))
}

/// [`blend_with`] on a body with no split of one surface where asked edges meet: its closed
/// faces' seams turned off the chains first, or off a refused end after.
fn blend_clean(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    pass: Entry,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    // two faces of one cylinder or cone split at its seam, an asked edge cut by the split
    // where it runs on: the faces joined across the split and the pieces joined first, then
    // blended as scx's own body of the part (pin #23833, row PF2226)
    // perf: PF2226: the test reads each asked edge end's other edges once (+<0.01% on a blend
    // it does not apply to); where it applies, two face turns, a merge and two joins
    if let Some(off) = crate::seam_pieces::off_seam_splits(body, asks, cx)? {
        let Blended { done, made, fills } = blend_clean(&off.body, &off.asks, opts, pass, cx)?;
        let changes = off.changes.then(done.changes, &done.body, |o| o);
        let report = reported(&done.body, done.report.work);
        return Ok(Blended::new(
            Done::new(done.body, changes, report),
            made,
            fills,
        ));
    }
    // a chain that splits a closed face's seam is blended with the seam turned off it and
    // the chain's pieces joined (pin #24554)
    if let Some(off) = crate::seam_pieces::off_split_seams(body, asks, cx)? {
        return blend_off(off, opts, 0, cx);
    }
    // a closed face's own seam that ends within an ask's reach of a chain's end, where the
    // band would cross it: turned clear first (row `PF39`, pin #23810)
    if let Some(off) = crate::seam_pieces::off_near_ends(body, asks, opts, cx)? {
        return blend_off(off, opts, 0, cx);
    }
    // a closed face's own seam that cuts off a piece of the chain no longer than the blend
    // reaches: turned clear first (pin #19691)
    if let Some(off) = crate::seam_pieces::off_short_pieces(body, asks, opts, cx) {
        return blend_off(off, opts, 0, cx);
    }
    // a single open round beside a cylinder whose seam its End may reach: the seam turned
    // into the widest gap the round's edge leaves first, and put back after (pin #24782);
    // not on the Roll-over's second pass (the pin's `roll_over == RollOverStep::No`)
    if pass == Entry::Asked
        && let Some((off, turned)) = crate::seam_pieces::off_open_round(body, asks, opts, cx)
    {
        return blend_turned_back(off, &turned, opts, blend_placed, cx);
    }
    // a contact past its support's split, read before the blend: blended with the split out
    // (rows `PF899`, `PF996`)
    let mut budget = cx.budget();
    let merged = crate::split_support::ahead(body, asks, opts, &mut budget, cx)?;
    if merged.retried.is_some() {
        // a contact read took a refusal as none, as the pin takes it (RD11)
        cx.scratch.owe(Owed::PinRetry, None);
    }
    if let Some(on) = merged.value {
        return crate::split_support::blend_merged(on, opts, &mut budget, cx);
    }
    // a split of one surface ending on a corner's sharp edge within reach: blended with the
    // split out, then put back (rows PF2374, PF2375, ruled 12-08)
    // perf: the test reads each asked edge end's other edges once; where it applies, a merge,
    // up to two joins and one imprint
    if let Some(back) = crate::split_back::ahead(body, asks, opts, cx) {
        return crate::split_back::blend_put_back(back, opts, &mut budget, cx);
    }
    // a closed face's own seam that ends at an asked edge's end where the end would be refused
    // with it in place: turned clear first, decided from the body (row `PF915`)
    if let Some(vertex) = crate::seam_pieces::seam_end_to_turn(body, asks, cx)?
        && let Some(off) = crate::seam_pieces::off_crowded_ends(body, asks, opts, vertex, cx)
    {
        return blend_off(off, opts, 0, cx);
    }
    blend_placed(body, asks, opts, cx)
}

/// The blend of a body with seams turned off its asks, `work` spent before, its changes told
/// from the body the seams were turned on.
fn blend_off(
    off: crate::seam_pieces::Off,
    opts: &BlendOptions,
    work: u64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    blend_off_by(off, opts, work, blend_placed, cx)
}

/// One blend of a body: [`blend_placed`], or [`blend_once`] for a pass of
/// [`overflow_first`].
type BlendBy = fn(&Brep, &[BlendAsk], &BlendOptions, &mut Cx<'_>) -> Result<Blended, InsertError>;

/// [`blend_off`] blended by `by`.
fn blend_off_by(
    off: crate::seam_pieces::Off,
    opts: &BlendOptions,
    work: u64,
    by: BlendBy,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let Blended { done, made, fills } = by(&off.body, &off.asks, opts, cx)?;
    let changes = off.changes.then(done.changes, &done.body, |o| o);
    let report = reported(&done.body, work + done.report.work);
    Ok(Blended::new(
        Done::new(done.body, changes, report),
        made,
        fills,
    ))
}

/// [`blend_off`] of a single open round on its turned body, each turned seam put back
/// after ([`crate::seam_pieces::seams_back`]), blended by `by`.
fn blend_turned_back(
    off: crate::seam_pieces::Off,
    turned: &[scx_brep::seam::Turned],
    opts: &BlendOptions,
    by: BlendBy,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let blended = blend_off_by(off, opts, 0, by, cx)?;
    let Some((body, back)) = crate::seam_pieces::seams_back(&blended.done.body, turned, cx) else {
        return Ok(blended);
    };
    let Blended { done, made, fills } = blended;
    let changes = done.changes.then(back, &body, |o| o);
    let report = reported(&body, done.report.work);
    Ok(Blended::new(Done::new(body, changes, report), made, fills))
}

/// [`blend_with`] on a body whose chains split no seam: a law cut at its breaks first.
pub(crate) fn blend_placed(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    // an asked edge whose faces are tangent inside it is cut there, the round two runs
    // vanishing at each cut, decided from the geometry (row PF1255)
    let Some(split) = crate::tangent_split::split(body, asks, cx)? else {
        return blend_lawful(body, asks, opts, cx);
    };
    let Blended {
        done,
        mut made,
        fills,
    } = blend_lawful(&split.body, &split.asks, opts, cx)?;
    for m in &mut made {
        if let Some(&e) = split.back.get(&m.edge) {
            m.edge = e;
        }
    }
    let changes = split.changes.then(done.changes, &done.body, |o| o);
    let report = reported(&done.body, done.report.work);
    Ok(Blended::new(
        Done::new(done.body, changes, report),
        made,
        fills,
    ))
}

/// [`blend_placed`] on a body whose asked edges have no interior tangent point: a law cut at
/// its breaks first.
fn blend_lawful(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    // a law of several pieces is blended on its edge cut at its breaks (row PT200)
    let Some(cut) = crate::law_split::cut(body, asks, cx)? else {
        return blend_uncut(body, asks, opts, cx);
    };
    let Blended {
        done,
        mut made,
        fills,
    } = blend_uncut(&cut.body, &cut.asks, opts, cx)?;
    for m in &mut made {
        if let Some(&e) = cut.back.get(&m.edge) {
            m.edge = e;
        }
    }
    let changes = cut.changes.then(done.changes, &done.body, |o| o);
    let report = reported(&done.body, done.report.work);
    Ok(Blended::new(
        Done::new(done.body, changes, report),
        made,
        fills,
    ))
}

/// [`blend_with`] on a body whose asked laws are each one piece on its edge: in two turns
/// where chamfers turn over ([`turned_over_in_turns`]) or their Ends meet across an
/// edge not asked ([`crossing_ends_in_turns`]), else at once ([`blend_seams`]).
fn blend_uncut(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    if let Some(made) = turned_over_in_turns(body, asks, opts, cx)? {
        return Ok(made);
    }
    // an equal chamfer of a bore's rim (or a boss's) that a modelled thread's groove crosses,
    // an event of the geometry, read where the pin reads it (after the turned-over chamfers):
    // the blend refuses every such rim, where the flat face narrows to a point beside the
    // groove, so there the chamfer is the cut by its cone and nothing else is tried (row
    // `PF2588`, [`crate::rim_cone::chamfer_by_cone`]); on any other edge it does not apply
    // perf: a read of the topology and the faces' kinds on every equal chamfer (no
    // evaluation); where it applies, a revolve, two Booleans and a volume (PF2588)
    if let Some(made) = crate::rim_cone::chamfer_by_cone(body, asks, opts, cx)? {
        return Ok(made);
    }
    if let Some(made) = crossing_ends_in_turns(body, asks, opts, cx)? {
        return Ok(made);
    }
    // an End whose cut reaches past another asked edge's End, in two passes, the other
    // first (row `PF2326`, [`crate::past_ends`]): decided from the geometry before the build
    // perf: PF2326, SD248: topology only on a blend without such a pair of Ends; where one
    // is, a reach bound from the supports' surfaces (`past_ends::out_of_reach`), and only
    // where that does not settle it the reaching edge's plan and face geometry alone, once,
    // before the build. TG89 up+cove 0.5, which stays joint, is settled by the bound (SD248:
    // chamfer 1285M to 805M instructions, round 2938M to 1930M; the pin's chamfer op 1825M);
    // up+cove 1, which passes, still pays the plan
    if let Some(turns) = crate::past_ends::passes(body, asks, opts, cx)?
        && let Some(made) = in_turns(body, asks, &turns, 0, false, opts, cx)?
    {
        return Ok(made);
    }
    match blend_seams(body, asks, opts, cx) {
        Err(e @ (InsertError::Exhausted(_) | InsertError::Stopped)) => Err(e),
        Err(refused) => {
            // an equal chamfer or a constant round refused or not built: carried on past its
            // edges' ends until it leaves the part, where every edge is straight between
            // planes and the part falls away past its ends (the pin's `blend_running_out`,
            // tried where and on what the pin tries it: before the full round in turns; the
            // pin's own retry, each face it makes owing PinRetry, RD47)
            if carries_on(&refused)
                && let Some(made) = crate::carry_on::carry_on(body, asks, opts, cx)?
            {
                return Ok(made);
            }
            // rounds whose bands cross only past free ends of their edges, in turns (the
            // pin's `crossing_in_turns`, #22798, tried where the pin tries it: after the
            // run-out, before the full round)
            if let Some(made) = crossing_in_turns(body, asks, opts, &refused, cx)? {
                return Ok(made);
            }
            Ok(full_round_in_turns(body, asks, opts, cx)?.ok_or(refused)?)
        }
        done => done,
    }
}

/// Whether a blend's refusal `e` is one the pin carries an equal chamfer or a constant round
/// on past its edges' ends after (its `NoRoom`, `TooLarge`, `Status` and `BlendFailed`;
/// coordinator 12-06, RD47): a refusal or a case not supported, never a defect, the budget,
/// the stop, or the caller's own argument (the pin's `Argument`: a body of another document,
/// no edges, an edge asked twice, a ring with no vertex, a sweep that is no round, a setback
/// with no corner).
fn carries_on(e: &InsertError) -> bool {
    let argument = matches!(
        e,
        InsertError::OtherDocument
            | InsertError::ViaSetback {
                why: SetbackWhy::AtEnd,
                ..
            }
            | InsertError::Plan(
                PlanError::NoEdges { .. }
                    | PlanError::Twice { .. }
                    | PlanError::NoVertex { .. }
                    | PlanError::SweptNotRound { .. }
            )
    );
    !argument && matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported)
}

/// (pin #25477, #23551) The asked edges of one round that have no length at its radius: a
/// line between two planes as long as the round's diameter (to the body's resolution), at
/// each end a corner where exactly three asked edges meet, lines square to each other between
/// planes, so the two corner balls are one ball (a plate's upright edge rounded at half the
/// plate's thickness). With the radius; `None` unless every ask is a circular round of that
/// one radius, no setback is asked, at least one edge is such a short edge, every such edge
/// is convex (not an L plate's inner corner), and no corner holds two of them (a cube's or a
/// square bar's corner, which is not a full round).
///
/// # Errors
///
/// A spent budget or a stop reading an edge's bend.
fn full_round_shorts(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &Cx<'_>,
) -> Result<Option<(Length, Vec<EdgeId>)>, InsertError> {
    let Some(first) = asks.first() else {
        return Ok(None);
    };
    let crate::Size::Radius(radius) = first.size else {
        return Ok(None);
    };
    let one_round = |a: &BlendAsk| {
        a.size == crate::Size::Radius(radius) && a.section == scx_surface::blend::Section::Circle
    };
    if !opts.setbacks.is_empty() || !asks.iter().all(one_round) {
        return Ok(None);
    }
    let asked: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let res = body.resolution().approx().mm();
    let r = radius.mm();
    // a line between two planes: its unit direction from `from` and its length
    let line_from = |e: EdgeId, from: VertexId| -> Option<(Vec3, f64)> {
        let edge = body.edge(e)?;
        let EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } = edge.shape()
        else {
            return None;
        };
        let planes = edge.fins().len() == 2
            && edge.fins().all(|f| {
                body.face(f.face)
                    .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
            });
        let (a, b) = (edge.start(), edge.end());
        let d = if a.id() == from {
            b.point() - a.point()
        } else {
            a.point() - b.point()
        };
        let length = d.length();
        (planes && length > 0.0).then(|| (d * (1.0 / length), length))
    };
    // three asked lines meet at `v`, square to each other
    let square_corner = |v: VertexId, own: EdgeId| -> Option<[EdgeId; 3]> {
        let star: Vec<EdgeId> = body.vertex(v)?.edges().map(scx_brep::Edge::id).collect();
        let [a, b, c] = <[EdgeId; 3]>::try_from(star).ok()?;
        if !([a, b, c].contains(&own) && [a, b, c].iter().all(|e| asked.contains(e))) {
            return None;
        }
        let dirs = [a, b, c].map(|e| line_from(e, v));
        let [Some((u, _)), Some((w, _)), Some((x, _))] = dirs else {
            return None;
        };
        let square = |p: Vec3, q: Vec3| p.dot(q).abs() <= res / (2.0 * r);
        (square(u, w) && square(w, x) && square(u, x)).then_some([a, b, c])
    };
    let mut budget = cx.budget();
    let mut shorts = Vec::new();
    let mut corners: Vec<[EdgeId; 3]> = Vec::new();
    for &e in &asked {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        let [va, vb] = [edge.start().id(), edge.end().id()];
        let Some((_, length)) = line_from(e, va) else {
            continue;
        };
        if (length - 2.0 * r).abs() > res {
            continue;
        }
        let (Some(at_a), Some(at_b)) = (square_corner(va, e), square_corner(vb, e)) else {
            continue;
        };
        // a concave short (an L plate's inner corner) is no full round: the request stands
        if !crate::plan::convex(body, e, r, &mut budget, cx.stop).map_err(InsertError::Plan)? {
            return Ok(None);
        }
        shorts.push(e);
        corners.extend([at_a, at_b]);
    }
    let two_at_a_corner = corners
        .iter()
        .any(|c| c.iter().filter(|e| shorts.contains(e)).count() > 1);
    if shorts.is_empty() || two_at_a_corner {
        return Ok(None);
    }
    Ok(Some((radius, shorts)))
}

/// (pin #25477, #23551) Rounds of one radius refused at once where some asked edges have no
/// length at it ([`full_round_shorts`]): a plate's twelve edges at half its thickness, each
/// upright edge's two corner balls one ball. Built in two turns: those short edges first, then
/// the other asked edges with the arcs the first turn left on the faces it rounds to (the
/// sharp edges of the faces it made), so no round of no length is ever asked. Here (one
/// radius, convex edges, square corners whose balls coincide) either order takes the same
/// solid. The changes are the two turns' composed; each [`MadeFace`] names its ask in `asks`,
/// a cap's face the ask of the short edge whose face it bounds, its chain numbered on from the
/// first turn's chains.
///
/// `None` where the rounds are not such, or a turn is refused: the first refusal then stands.
/// Runs on a refusal only, never on a blend that builds.
///
/// # Errors
///
/// A spent budget or a stop, in the decision or a turn.
fn full_round_in_turns(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    // a swept turn is tried in turns too, where the pin keeps the blend's refusal
    // (`!any_swept(turn, edge_turns)`): a full round's turns all run on tangentially, so no
    // corner takes the rule, and the plate is the same whichever turn is asked
    let mark = cx.scratch.owed_mark();
    let Some((radius, shorts)) = full_round_shorts(body, asks, opts, cx)? else {
        return Ok(None);
    };
    let ask_of = |e: EdgeId| asks.iter().position(|a| a.edges.contains(&e));
    let round = |edges: Vec<EdgeId>| BlendAsk {
        edges,
        size: crate::Size::Radius(radius),
        section: scx_surface::blend::Section::Circle,
    };
    let first = match blend_seams(body, &[round(shorts.clone())], opts, cx) {
        Ok(done) => done,
        Err(e @ (InsertError::Exhausted(_) | InsertError::Stopped)) => return Err(e),
        Err(_) => return Ok(None),
    };
    // the second turn: each ask's other edges, and each cap with the ask of its face's short
    let mut second: Vec<(usize, Vec<EdgeId>)> = asks
        .iter()
        .enumerate()
        .map(|(i, a)| {
            (
                i,
                a.edges
                    .iter()
                    .copied()
                    .filter(|e| !shorts.contains(e))
                    .collect(),
            )
        })
        .collect();
    let at = &first.done.body;
    let mut budget = cx.budget();
    for m in &first.made {
        let Some(face) = at.face(m.face) else {
            continue;
        };
        let place = ask_of(m.edge).unwrap_or(m.ask);
        for e in face
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(|u| u.edge().id())
        {
            if second.iter().any(|(_, edges)| edges.contains(&e)) {
                continue;
            }
            let sharp = match crate::plan::character(at, e, radius.mm(), &mut budget, cx.stop) {
                Ok(c) => c != crate::plan::Character::Smooth,
                Err(e @ (PlanError::Exhausted(_) | PlanError::Stopped)) => {
                    return Err(InsertError::Plan(e));
                }
                Err(_) => return Ok(None),
            };
            if let (true, Some((_, edges))) = (sharp, second.get_mut(place)) {
                edges.push(e);
            }
        }
    }
    second.retain(|(_, edges)| !edges.is_empty());
    let turn: Vec<BlendAsk> = second
        .iter()
        .map(|(_, edges)| round(edges.clone()))
        .collect();
    // the second turn's rules (#25510): each asked edge's own, and on each cap the rule of the
    // highest group among them (the pin's `cap_turn`), or the blend's turn in group 0 where
    // none of them has one; no rules where none were asked
    let caps: Vec<EdgeId> = second
        .iter()
        .flat_map(|(i, edges)| {
            edges
                .iter()
                .copied()
                .filter(|e| !asks.get(*i).is_some_and(|a| a.edges.contains(e)))
        })
        .collect();
    let asked_again: Vec<EdgeId> = second
        .iter()
        .flat_map(|(_, edges)| edges.iter().copied())
        .filter(|e| !caps.contains(e))
        .collect();
    let mut rules = turn_rules(&asked_again, None, opts);
    if !opts.edge_turns.is_empty() {
        let (turn, group) = rules
            .iter()
            .max_by_key(|t| t.group)
            .map_or((opts.turn, 0), |t| (t.turn, t.group));
        rules.extend(caps.iter().map(|&edge| EdgeTurn::new(edge, turn, group)));
    }
    let then = BlendOptions {
        edge_turns: rules,
        ..opts.clone()
    };
    let done = match blend_seams(at, &turn, &then, cx) {
        Ok(done) => done,
        Err(e @ (InsertError::Exhausted(_) | InsertError::Stopped)) => return Err(e),
        Err(_) => return Ok(None),
    };
    let chains = first.made.iter().map(|x| x.chain + 1).max().unwrap_or(0);
    let mut made: Vec<MadeFace> = first
        .made
        .into_iter()
        .map(|mut x| {
            x.ask = ask_of(x.edge).unwrap_or(x.ask);
            x
        })
        .collect();
    made.extend(done.made.into_iter().map(|mut x| {
        x.ask = second.get(x.ask).map_or(x.ask, |(i, _)| *i);
        x.chain += chains;
        x
    }));
    let mut fills = first.fills;
    fills.extend(done.fills);
    let work = first.done.report.work + done.done.report.work;
    let changes = first
        .done
        .changes
        .then(done.done.changes, &done.done.body, |o| o);
    // the pin's full round in turns, tried after the blend's refusal (RD10, PF1205)
    let mut body = done.done.body;
    for m in &made {
        cx.scratch.owe(Owed::PinRetry, Some(Entity::Face(m.face)));
    }
    let _ = record_owed(&mut body, cx.scratch, mark);
    let report = reported(&body, work);
    Ok(Some(Blended::new(
        Done::new(body, changes, report),
        made,
        fills,
    )))
}

/// (pins #24186, #24756) Chamfers some of whose edges turn over
/// ([`crate::mixed::turned_over`]: a convex edge and a concave one meeting tangentially at a
/// vertex, folding back) built in two turns, the convex edges first and the concave ones that
/// turn over (and those running on from them) on what the first turn left, as [`in_turns`]
/// builds them, whatever the chamfers' sizes: one distance, two, or a distance and an angle.
///
/// `None` where an ask is not a chamfer, a setback is asked, or no asked edge turns over. The
/// order is decided from the geometry before anything is built.
///
/// # Errors
///
/// The refusal of a turn: built together instead, the two bevels would meet in a Mixed corner,
/// which is not this shape (the concave bevel is not cut by the convex one). A spent budget or
/// a stop, in the decision or a turn.
fn turned_over_in_turns(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let chamfer = |a: &BlendAsk| matches!(a.size, crate::Size::Chamfer(_));
    if !opts.setbacks.is_empty() || !asks.iter().all(chamfer) {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let turns = crate::mixed::turned_over(body, asks, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used());
    let turns = turns.map_err(InsertError::Plan)?;
    if turns.retried.is_some() {
        // a convexity read refused, taken as not sharp as the pin takes it (RD13)
        cx.scratch.owe(Owed::PinRetry, None);
    }
    let Some(turns) = turns.value else {
        return Ok(None);
    };
    in_turns(body, asks, &turns, budget.used(), false, opts, cx)
}

/// (pin #19065, `blend_corner::crossing_ends`) Equal chamfers whose Ends meet across an
/// edge not asked ([`crate::crossing_ends::passes`]: a box's top edges after its upright
/// edges were chamfered past the upright chamfers' short top edges) built in turns, two or
/// more, no two meeting edges in one turn, each turn as [`blend_seams`] builds it: a chamfer between
/// planes keeps a half-space near the corner, and intersections commute. The changes and
/// each [`MadeFace`] are as [`turned_over_in_turns`] gives them.
///
/// `None` where no two asked edges meet that way or a setback is asked (the chamfers are
/// then built together). The turns are decided from the geometry before anything is built,
/// so a refused turn is the answer, as the pin's `crossing_end_passes` returns it; it is
/// not built again another way (PF1218).
///
/// # Errors
///
/// A convexity that cannot be read, and a turn's refusal ([`in_turns`]), including a spent
/// budget or a stop.
fn crossing_ends_in_turns(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if !opts.setbacks.is_empty() {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let facet = opts.chamfer_corner == crate::ChamferCorner::Facet;
    let turns = crate::crossing_ends::passes(body, asks, facet, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used());
    let Some(turns) = turns.map_err(InsertError::Plan)? else {
        return Ok(None);
    };
    in_turns(body, asks, &turns, budget.used(), false, opts, cx)
}

/// `ask` of an earlier body as it is asked of `at`, which the edits `before` made of it: an
/// edge kept is itself, an edge split is its pieces, an edge taken out and made again from it
/// alone is the edges made, and a chamfer's first face is, for each
/// edge, the piece of it that edge bounds, so `ask` is one ask for each such piece. An edge or
/// a first face that is gone is asked as it was, for the blend to refuse by name.
fn carried(ask: &BlendAsk, before: &Changes, at: &Brep) -> Vec<BlendAsk> {
    let mut out: Vec<BlendAsk> = Vec::new();
    let mut pieces: Vec<EdgeId> = Vec::new();
    for e in &ask.edges {
        if let Some(s) = before.edges.split_of(*e) {
            pieces.extend_from_slice(&s.pieces);
            continue;
        }
        // an edge the edit took out and made again, shortened, from it alone (a chamfer of
        // an earlier turn passing over its end: pin #3184's top chamfers at 3)
        let remade: Vec<EdgeId> = if before.edges.removed.contains(e) {
            before
                .edges
                .created
                .iter()
                .filter(|(_, o)| o.as_slice() == [Origin::Edge(*e)])
                .map(|(x, _)| *x)
                .collect()
        } else {
            Vec::new()
        };
        if remade.is_empty() {
            pieces.push(*e);
        } else {
            pieces.extend(remade);
        }
    }
    for &edge in &pieces {
        let size = match &ask.size {
            crate::Size::Chamfer(c) => crate::Size::Chamfer(c.with_along(|along| {
                let cut = before.faces.split_of(along);
                at.edge(edge)
                    .into_iter()
                    .flat_map(scx_brep::Edge::fins)
                    .map(|f| f.face)
                    .find(|f| cut.is_some_and(|s| s.pieces.contains(f)))
                    .unwrap_or(along)
            })),
            size => size.clone(),
        };
        match out.iter_mut().find(|a| a.size == size) {
            Some(a) => a.edges.push(edge),
            None => out.push(BlendAsk {
                edges: vec![edge],
                size,
                section: ask.section,
            }),
        }
    }
    out
}

/// Whether `p`'s foot on `edge` of `body` is an end of the edge that no other edge of
/// `blended` meets, within `tol`: `p` lies past a free end of the edge (the pin's band check,
/// `fillet_executive::session` `past_free_end`, #22798). The foot is past an end where it
/// lies outside the edge's interval, or within `tol` of an end. A closed edge (both ends one
/// point) has no end, and nor does a curve whose foot is no closed form (a NURBS curve above
/// degree 1), as the pin's failed drop has none. Closed form: one inversion and the ends of
/// the other blended edges.
fn past_free_end(body: &Brep, edge: EdgeId, blended: &[EdgeId], p: Point3, tol: f64) -> bool {
    let Some(x) = body.edge(edge) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = x.shape() else {
        return false;
    };
    let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
    if (ends[0] - ends[1]).length() <= tol {
        return false;
    }
    let Ok(inv) = curve.invert(p, Some(interval)) else {
        return false;
    };
    let foot = inv.foot().point;
    // the end the foot is at: outside the interval, the nearer end; inside, an end within `tol`
    let near = |q: Point3| (foot - q).length();
    let end = match inv {
        Inversion::Outside(_) => Some(if near(ends[0]) <= near(ends[1]) {
            ends[0]
        } else {
            ends[1]
        }),
        Inversion::Inside(_) => ends.into_iter().find(|&q| near(q) <= tol),
    };
    let Some(end) = end else {
        return false;
    };
    // a corner: another blended edge meets the edge at that end
    !blended.iter().filter(|&&e| e != edge).any(|&e| {
        body.edge(e).is_some_and(|o| {
            [o.start().point(), o.end().point()]
                .iter()
                .any(|&q| (q - end).length() <= tol)
        })
    })
}

/// Whether `p`'s foot on `edge` of `body` (its closest point on the edge, an end where `p`
/// lies past it) lies within `|p - foot|` (plus `apart`, ten times `tol`) of an end that no
/// other edge of `blended` meets, and farther than that from the other end (the pin's band
/// check, `fillet_executive::session` `near_free_end`, #19967). False for a closed edge and a
/// curve whose foot is no closed form, as in [`past_free_end`]. Closed form: one inversion
/// and the ends of the other blended edges.
fn near_free_end(body: &Brep, edge: EdgeId, blended: &[EdgeId], p: Point3, tol: f64) -> bool {
    let apart = 10.0 * tol;
    let Some(x) = body.edge(edge) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = x.shape() else {
        return false;
    };
    let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
    if (ends[0] - ends[1]).length() <= tol {
        return false;
    }
    let Ok(inv) = curve.invert(p, Some(interval)) else {
        return false;
    };
    let near = |q: Point3, at: Point3| (at - q).length();
    // the pin's drop is over the edge's interval: past it, the nearer end
    let foot = match inv {
        Inversion::Outside(_) => {
            let f = inv.foot().point;
            if near(ends[0], f) <= near(ends[1], f) {
                ends[0]
            } else {
                ends[1]
            }
        }
        Inversion::Inside(_) => inv.foot().point,
    };
    let reach = (p - foot).length() + apart;
    let corner = |q: Point3| {
        blended.iter().filter(|&&e| e != edge).any(|&e| {
            body.edge(e).is_some_and(|o| {
                [o.start().point(), o.end().point()]
                    .iter()
                    .any(|&c| (c - q).length() <= tol)
            })
        })
    };
    [(ends[0], ends[1]), (ends[1], ends[0])]
        .into_iter()
        .any(|(q, other)| near(q, foot) <= reach && near(other, foot) > reach && !corner(q))
}

/// (pin #22798, solidcore-ops `crossing_in_turns`) Rounds refused only because their bands
/// cross past free ends of their edges (`refused` is [`InsertError::BandsCross`] with its
/// `past_ends` pairs: two edges that end on a face beyond, their rails running on past those
/// ends and crossing on the face they share, as on the top of a block whose corners a sphere
/// trims), built in turns as [`in_turns`] builds them: no two that cross in one turn, each
/// turn on what the earlier ones left. The later round runs on into the earlier one's face and
/// the two are trimmed at their mitre, the curve where their surfaces cross. The crossings
/// are past free ends of both edges, so neither ball, along its own edge, rolls on what the
/// other takes off: the result is the body less both rounds' removal regions, whichever goes
/// first.
///
/// (pin #25865, #19967) Equal chamfers whose bands meet past free ends of their edges are
/// built the same way, with two differences the pin makes for them. A tangent chain of the
/// asked edges is one turn ([`chains_of`]): an edge of it alone cannot end its chamfer where
/// the chain runs on, so a crossing inside one chain leaves the refusal standing. And a later
/// turn is built only while each of its edges is whole ([`in_turns`]' `whole`): a chamfer
/// keeps the half-space on the material's side of its plane near its edge, and intersections
/// commute, only while the earlier turns have not cut that edge.
///
/// Each asked edge takes the first turn that none of the edges it crosses has taken, in the
/// body's edge order (so the turns do not depend on the order of selection). The turns are
/// built in that order, else, where a turn refuses, the other way round (the pin's: where the
/// rounds only just cross, the later turn can refuse one order and build the other). Both are
/// the pin's own retries after the blend's refusal, so every face the turns make owes
/// [`Owed::PinRetry`] (RD64, PF1612).
///
/// `None` where `refused` names no such pairs, the asks are not all rounds of constant radius
/// or all equal chamfers, a setback is asked, two crossing chamfers are on one tangent chain,
/// fewer than two turns are needed, or the turns refuse in both orders: the first refusal
/// then stands.
///
/// # Errors
///
/// A spent budget or a stop in a turn.
fn crossing_in_turns(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    refused: &InsertError,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let InsertError::BandsCross {
        past_ends,
        near_ends,
        ..
    } = refused
    else {
        return Ok(None);
    };
    let round = |a: &BlendAsk| {
        matches!(a.size, crate::Size::Radius(_)) && a.section == scx_surface::blend::Section::Circle
    };
    let chamfer = |a: &BlendAsk| {
        matches!(a.size, crate::Size::Chamfer(crate::Chamfer::Equal(_)))
            && a.section == scx_surface::blend::Section::Chord
    };
    let chamfers = asks.iter().all(chamfer);
    // (#19967) chamfers also take the pairs that meet near free ends (the pin's
    // `bands_meeting_at_free_ends`); rounds only those that cross past them
    let pairs: Vec<[EdgeId; 2]> = if chamfers {
        past_ends.iter().chain(near_ends).copied().collect()
    } else {
        past_ends.clone()
    };
    let past_ends = &pairs;
    if past_ends.is_empty() || !opts.setbacks.is_empty() || !(chamfers || asks.iter().all(round)) {
        return Ok(None);
    }
    // the asked edges in the body's edge order, each with its ask
    let mut edges: Vec<(EdgeId, usize)> = asks
        .iter()
        .enumerate()
        .flat_map(|(i, a)| a.edges.iter().map(move |&e| (e, i)))
        .collect();
    edges.sort_unstable();
    edges.dedup_by_key(|x| x.0);
    // (#19967) a chamfer's tangent chain is one turn; a round's every edge its own
    let chain_of = if chamfers {
        let ids: Vec<(EdgeId, Option<Length>)> = edges
            .iter()
            .map(|&(e, i)| {
                let size = match asks.get(i).map(|a| &a.size) {
                    Some(crate::Size::Chamfer(crate::Chamfer::Equal(d))) => Some(*d),
                    _ => None,
                };
                (e, size)
            })
            .collect();
        match chains_of(body, &ids) {
            Some(c) => c,
            // an asked edge whose joint cannot be read: the refusal stands, as the pin's
            // `chains_among` error leaves it
            None => return Ok(None),
        }
    } else {
        (0..edges.len()).collect()
    };
    let chain = |i: usize| chain_of.get(i).copied().unwrap_or(i);
    let place = |e: EdgeId| edges.iter().position(|x| x.0 == e);
    let same_chain = |&[a, b]: &[EdgeId; 2]| match (place(a), place(b)) {
        (Some(i), Some(j)) => chain(i) == chain(j),
        _ => false,
    };
    if past_ends.iter().any(same_chain) {
        return Ok(None);
    }
    let mut turn_of: Vec<Option<usize>> = vec![None; edges.len()];
    for i in 0..edges.len() {
        if turn_of.get(i).copied().flatten().is_some() {
            continue;
        }
        let members: Vec<usize> = (0..edges.len()).filter(|&j| chain(j) == chain(i)).collect();
        let mine = |e: EdgeId| place(e).is_some_and(|j| members.contains(&j));
        let taken: Vec<usize> = past_ends
            .iter()
            .filter_map(|&[a, b]| match (mine(a), mine(b)) {
                (true, _) => Some(b),
                (_, true) => Some(a),
                _ => None,
            })
            .filter_map(place)
            .filter_map(|j| turn_of.get(j).copied().flatten())
            .collect();
        // at most as many turns are taken as it has crossings, so one is free
        let first = (0..=taken.len()).find(|t| !taken.contains(t));
        for j in members {
            if let Some(slot) = turn_of.get_mut(j) {
                *slot = first;
            }
        }
    }
    let turns = turn_of.iter().flatten().max().map_or(0, |&t| t + 1);
    if turns < 2 {
        return Ok(None);
    }
    // each turn's asks: the edges of one ask that the turn takes, as one ask
    let turn = |t: usize| -> Vec<BlendAsk> {
        let mut out: Vec<(usize, BlendAsk)> = Vec::new();
        for (&(e, i), _) in edges.iter().zip(&turn_of).filter(|(_, x)| **x == Some(t)) {
            match out.iter_mut().find(|(j, _)| *j == i) {
                Some((_, a)) => a.edges.push(e),
                None => {
                    if let Some(a) = asks.get(i) {
                        out.push((
                            i,
                            BlendAsk {
                                edges: vec![e],
                                size: a.size.clone(),
                                section: a.section,
                            },
                        ));
                    }
                }
            }
        }
        out.into_iter().map(|(_, a)| a).collect()
    };
    let mark = cx.scratch.owed_mark();
    let forward: Vec<Vec<BlendAsk>> = (0..turns).map(turn).collect();
    let backward: Vec<Vec<BlendAsk>> = forward.iter().rev().cloned().collect();
    for sequence in [forward, backward] {
        let done = match in_turns(body, asks, &sequence, 0, chamfers, opts, cx) {
            Ok(Some(done)) => done,
            Err(e @ (InsertError::Exhausted(_) | InsertError::Stopped)) => return Err(e),
            Ok(None) | Err(_) => continue,
        };
        let Blended { done, made, fills } = done;
        // the pin's rounds in turns, tried after the blend's refusal (RD64, PF1612)
        let mut out = done.body;
        for m in &made {
            cx.scratch.owe(Owed::PinRetry, Some(Entity::Face(m.face)));
        }
        let _ = record_owed(&mut out, cx.scratch, mark);
        let report = reported(&out, done.report.work);
        return Ok(Some(Blended::new(
            Done::new(out, done.changes, report),
            made,
            fills,
        )));
    }
    Ok(None)
}

/// `turns` of `asks` built one after another, each on what the one before left, as
/// [`blend_seams`] builds it, `work` spent before. A later turn's asks are carried through
/// the turns before ([`carried`]). The changes are the turns' composed ([`Changes::then`]);
/// each [`MadeFace`] names its ask in `asks`, its chain numbered on from the turns before.
///
/// With `whole` (the pin's `Turned::whole`, #25865), a later turn is built only while each
/// of its edges is as it was: carried as one edge whose ends are the asked edge's ends, in
/// either order, within the edge's accuracy ([`same_ends`]); `None` where one is not (cut,
/// shortened or gone).
///
/// # Errors
///
/// The first error of a turn: its refusal, a spent budget or a stop.
fn in_turns(
    body: &Brep,
    asks: &[BlendAsk],
    turns: &[Vec<BlendAsk>],
    mut work: u64,
    whole: bool,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    // each turn's asks' places in `asks`
    let place = |a: &BlendAsk| {
        asks.iter()
            .position(|x| a.edges.first().is_some_and(|e| x.edges.contains(e)))
    };
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    let (mut made, mut fills) = (Vec::new(), Vec::new());
    let mut chains = 0;
    for turn in turns {
        // the turn's asks on `at`, each one's place in `asks`, and the turn rules of its
        // asked edges carried to the edges the turn blends (the pin's `turns_for_at`, #25510)
        let (mut asked, mut places, mut rules) = (Vec::new(), Vec::new(), Vec::new());
        for a in turn {
            let now = match &changes {
                None => vec![a.clone()],
                Some(before) => carried(a, before, &at),
            };
            if whole
                && let Some(before) = &changes
                && !a.edges.iter().all(|&e| kept_whole(body, e, before, &at))
            {
                return Ok(None);
            }
            rules.extend(turn_rules(&a.edges, changes.as_ref(), opts));
            places.extend(now.iter().map(|_| place(a)));
            asked.extend(now);
        }
        let done = blend_seams(
            &at,
            &asked,
            &BlendOptions {
                edge_turns: rules,
                ..opts.clone()
            },
            cx,
        )?;
        let Blended {
            done,
            made: m,
            fills: f,
        } = done;
        let next = chains + m.iter().map(|x| x.chain + 1).max().unwrap_or(0);
        for mut x in m {
            x.ask = places.get(x.ask).copied().flatten().unwrap_or(x.ask);
            x.chain += chains;
            made.push(x);
        }
        chains = next;
        fills.extend(f);
        work += done.report.work;
        changes = Some(match changes {
            None => done.changes,
            Some(first) => first.then(done.changes, &done.body, |o| o),
        });
        at = done.body;
    }
    let report = reported(&at, work);
    Ok(Some(Blended::new(
        Done::new(at, changes.unwrap_or_default(), report),
        made,
        fills,
    )))
}

/// The turn rules ([`EdgeTurn`]) `opts` asks of `edges`, each on the edges the edits `before`
/// made of its edge: the edge itself where it is kept, each of its pieces where it is split
/// (the pin carries its `Picked` tag, and the rule with it, to every piece). A rule of an edge
/// none of `edges` is dropped: a turn takes only its own edges' rules (the pin's
/// `turns_for_at`).
fn turn_rules(edges: &[EdgeId], before: Option<&Changes>, opts: &BlendOptions) -> Vec<EdgeTurn> {
    let mut rules = Vec::new();
    for &e in edges {
        let pieces = before
            .and_then(|b| b.edges.split_of(e))
            .map_or_else(|| core::slice::from_ref(&e), |s| s.pieces.as_slice());
        for t in opts.edge_turns.iter().filter(|t| t.edge == e) {
            rules.extend(pieces.iter().map(|&edge| EdgeTurn { edge, ..*t }));
        }
    }
    rules
}

/// Whether `edge` of `body` is whole on `at`, which the edits `before` made of `body`: not
/// split, still there, and its ends where they were ([`same_ends`], within its accuracy on
/// `at`; the pin's `in_turns` check with `edge_end_points` and `edge::tolerance`).
fn kept_whole(body: &Brep, edge: EdgeId, before: &Changes, at: &Brep) -> bool {
    if before.edges.split_of(edge).is_some() {
        return false;
    }
    let (Some(was), Some(now)) = (body.edge(edge), at.edge(edge)) else {
        return false;
    };
    same_ends(
        [now.start().point(), now.end().point()],
        [was.start().point(), was.end().point()],
        crate::chain::accuracy(at, now),
    )
}

/// Whether `now`'s ends are `was`'s, in either order, within `tol` (the pin's `same_ends`).
fn same_ends(now: [Point3; 2], was: [Point3; 2], tol: f64) -> bool {
    let near = |p: Point3, q: Point3| (p - q).length() <= tol;
    let [a0, a1] = now;
    let [b0, b1] = was;
    (near(a0, b0) && near(a1, b1)) || (near(a0, b1) && near(a1, b0))
}

/// Which tangent chain among `edges` each is on (the pin's `blend_refusal::chains_among`):
/// one number per edge, the same for two edges exactly when a run of `edges` joins them,
/// each running on into the next at a shared vertex by the joint test a blended chain is
/// held to ([`crate::chain::rolls_on`] at the edge's size: parallel to rounding, or turned
/// within the pin's tangency, 10 degrees, its `BAND_CHAIN_TANGENCY`); an edge not in `edges`
/// joins nothing. `None` where a joint cannot be read. The work is one joint test per pair
/// of edges sharing a vertex.
fn chains_of(body: &Brep, edges: &[(EdgeId, Option<Length>)]) -> Option<Vec<usize>> {
    let mut chain: Vec<usize> = (0..edges.len()).collect();
    let mut ends = Vec::with_capacity(edges.len());
    for &(e, _) in edges {
        let x = body.edge(e)?;
        ends.push([x.start().id(), x.end().id()]);
    }
    for (i, (&(a, size), ea)) in edges.iter().zip(&ends).enumerate() {
        for (j, (&(b, _), eb)) in edges.iter().zip(&ends).enumerate().skip(i + 1) {
            for &v in ea.iter().filter(|v| eb.contains(v)) {
                match crate::chain::rolls_on(body, a, b, v, size) {
                    Ok(true) => {}
                    Ok(false) => continue,
                    Err(_) => return None,
                }
                if let (Some(&keep), Some(&gone)) = (chain.get(i), chain.get(j)) {
                    for c in &mut chain {
                        if *c == gone {
                            *c = keep;
                        }
                    }
                }
            }
        }
    }
    Some(chain)
}

/// [`blend_with`] of `asks` at once, each asked edge of a constant size first run on across
/// the seams' vertices it reaches (the pin's parameter setup, `p2.rs`, #2864): a seam is the
/// surface's parameterisation, not a feature, so no round ends at one. Decided once, before
/// the plan, as the pin does (PF1515); a law is not run on.
fn blend_seams(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    // perf: SD46: the walk runs on every blend (+0.005% on one that does not run on); the
    // #21938 open shaft flat's fits run on into both pieces and cost 522x (round 3.9704) and
    // 748x (chamfer 0.9774) the pin's op, round 3 17.8x, nearly all of it the certified blend
    // net (`scx_surface::blend::net`: `Blend::nurbs`, `system_series`, `certify`)
    // a mitre's half between two tubes, or a chain whose faces' seams end together: the seams
    // turned through its end first, so that the run-on below sees one edge (pin #27115,
    // `seam_pieces::tip_turns`, `across_seams`; row PF2274)
    // perf: PF2274: the test reads each asked edge's faces once (+<0.01% on a blend it
    // does not apply to); where it applies, two seam turns and joins before the blend
    if let Some(off) = crate::seam_pieces::off_mitre_tips(body, asks, cx) {
        let Blended { done, made, fills } = blend_run_on(&off.body, &off.asks, opts, cx)?;
        let changes = off.changes.then(done.changes, &done.body, |o| o);
        let report = reported(&done.body, done.report.work);
        return Ok(Blended::new(
            Done::new(done.body, changes, report),
            made,
            fills,
        ));
    }
    blend_run_on(body, asks, opts, cx)
}

/// [`blend_asks`] of `asks` run on across seams' vertices ([`runs_on_across_seams`]).
fn blend_run_on(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    match runs_on_across_seams(body, asks)? {
        Some(more) => blend_asks(body, &more, opts, cx),
        None => blend_asks(body, asks, opts, cx),
    }
}

/// [`blend_with`] of `asks` as asked. `Auto`'s turns are chosen up front, at each corner
/// ([`crate::corner::classify`]): a turn the swept construction cannot finish is refused
/// there and takes the mitre's routes (row `PT8b`), so no blend is tried twice.
fn blend_asks(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    blend_turned(body, asks, opts, cx)
}

/// [`blend_with`] with the turns as `opts` asks.
fn blend_turned(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    // the pin's first refusal of the build (`refuse_rolled_ends_unbuilt`, T-4583), before
    // the trace
    if let Some(refused) = rolled_ends_unbuilt(body, asks, cx)? {
        return Err(refused);
    }
    match blend_once(body, asks, opts, cx) {
        Err(e @ (InsertError::Trim { .. } | InsertError::Rib { .. } | InsertError::Finish(_))) => {
            // a blend whose rails run on across a support's own seam (research 80, `SE1h`)
            // and fail to stitch fails at that crossing, not at its size: the crossing is
            // refused by name, and no smaller size is tried for it
            match asks
                .iter()
                .flat_map(|a| &a.edges)
                .find_map(|&x| crate::trace::seam_of_edge(body, x))
            {
                Some((face, seam)) => Err(InsertError::AtSeam { seam, face }),
                // the pin's fits, in the order of its checks: bands that meet
                // (`refuse_overlapping_bands`, before the build), then a rail that leaves its
                // face (`largest_size_on_its_faces`); the trial builds only where neither
                // names one
                None => Err(
                    match bands_fit(body, asks, cx).and_then(|b| match b {
                        Some(b) => Ok(Some(b)),
                        None => faces_fit(body, asks, cx, FitScope::All),
                    }) {
                        Ok(Some(refused)) => refused,
                        Ok(None) => e,
                        Err(stopped) => stopped,
                    },
                ),
            }
        }
        // a rail rolled over a smooth far edge (`crate::tangent_roll`) whose other rail is
        // proved off its face (the pin's `refuse_rollover_past_its_fit`, #16016): refused as
        // too large where the rolled ball's fit on the faces it rolls on names a size, else as
        // it is
        // an overflowing rail at a sheet's open end (#24959): the pin trims no crease there,
        // and refuses the size where a rail leaves its face (`largest_size_on_its_faces`); so
        // does an overflow that keeps nothing of the part where its limit is not read off the
        // geometry ([`crate::keeps_nothing`], the pin's `OverflowKeepsNothing` fallback)
        Err(e @ InsertError::Unrolled { why, .. })
            if match why {
                RollWhy::Corner { vertex } => crate::plan::open_at(body, vertex),
                RollWhy::KeepsNothing { .. } => true,
                _ => false,
            } =>
        {
            Err(match faces_fit(body, asks, cx, FitScope::All) {
                Ok(Some(refused)) => refused,
                Ok(None) => e,
                Err(stopped) => stopped,
            })
        }
        // a round's rail into the material beyond a wall (the pin's `RoundIntoMaterial`,
        // PF1375): refused naming the largest size whose rails stay on their faces, as the
        // pin's `note_fit_on_its_faces` names it, else as it is
        Err(e @ InsertError::IntoMaterial { .. }) => {
            Err(match faces_fit(body, asks, cx, FitScope::All) {
                Ok(Some(refused)) => refused,
                Ok(None) => e,
                Err(stopped) => stopped,
            })
        }
        // a ball off the face it keeps where no asked edge rolls over (an L bracket's inside
        // bend past both its sharp-edged faces, PF3037): the pin's `RailLeavesFace`, named by
        // every edge's fit on its faces (`note_fit_on_its_faces`); a rolled one as above
        Err(
            e @ InsertError::Unrolled {
                why: RollWhy::OffFace { .. },
                ..
            },
        ) => Err(match faces_fit(body, asks, cx, FitScope::OffKept) {
            Ok(Some(refused)) => refused,
            Ok(None) => e,
            Err(stopped) => stopped,
        }),
        // a rail that rolls over a smooth edge of its face partway along, onto a face the
        // march does not roll on (the pin's
        // rollover failing, then `refuse_rollover_past_its_fit`, #15767): refused as too large
        // where its fit on its own faces names a size, else as it is (row `PF1143`)
        Err(
            e @ (InsertError::Plan(PlanError::Trace {
                cause: crate::TraceError::RollOn { .. },
                ..
            })
            | InsertError::Geom {
                cause: GeomError::MidRun { .. },
                ..
            }),
        ) => Err(match faces_fit(body, asks, cx, FitScope::All) {
            Ok(Some(refused)) => refused,
            Ok(None) => e,
            Err(stopped) => stopped,
        }),
        // a crest's cap with no thickness (row NG4, #23675): the pin refuses it as too large,
        // naming the radius whose rail the side edge reaches (`describe_end_edge_grazing_rail`)
        Err(InsertError::Geom {
            cause: GeomError::Grazes { edge, fits, .. },
            ..
        }) if fits > 0.0 => Err(InsertError::too_large(edge, fits)),
        // a ball off its face past a smooth edge onto a face beyond that does not carry it
        // (the pin's crease trim refusing `CreaseAcrossTangentEdge`, wr696): refused as too
        // large where the rails' fit on the face it is off names a size (the pin's
        // `note_fit_on_face` of that face), else as it is
        Err(InsertError::Unrolled {
            overflow,
            why: why @ RollWhy::Folds { .. },
        }) => {
            let off = match *overflow {
                Overflow::Off { face, edge, .. } => Some((face, edge)),
                _ => None,
            };
            let e = InsertError::Unrolled { overflow, why };
            let Some((face, folds)) = off else {
                return Err(e);
            };
            Err(
                match faces_fit(body, asks, cx, FitScope::OnFace { face, folds }) {
                    Ok(Some(refused)) => match folds_past_fit(body, asks, &refused, cx) {
                        Ok(true) => refused,
                        Ok(false) => e,
                        Err(stopped) => stopped,
                    },
                    Ok(None) => e,
                    Err(stopped) => stopped,
                },
            )
        }
        // two rounds meeting at a corner past the face they share, whose rail runs out at an
        // end, whose end face's cut has no piece between the rails' ends (their rails taken
        // to end past the edges' ends, `plan::beyond_end_section`) or whose stations fold (the pin's `refuse_corner_past_its_face` after its rails'
        // trim fails on the solver's edge, #20359): refused as too large where the fit at the
        // failed edge's corners names a size, else as it is
        Err(
            e @ (InsertError::Geom {
                cause: GeomError::RunOut { edge, .. } | GeomError::RibNeedsGeneral { edge, .. },
                ..
            }
            | InsertError::Plan(PlanError::Trace {
                cause: crate::TraceError::Folds { edge, .. },
                ..
            })),
        ) => {
            let corners = body.edge(edge).map_or_else(Vec::new, |x| x.ends().to_vec());
            Err(match corners_fit(body, asks, &corners, cx) {
                Ok(Some(refused)) => refused,
                Ok(None) => e,
                Err(stopped) => stopped,
            })
        }
        // the same where the corner's mitre is not resolved, or a rail leaves its face before
        // the corner (row `PF1144`: with the rails past a fitted edge's open end on the centre
        // curve, the box cut by a torus at 0.0959 and 0.1): at the mitre's vertex, else at
        // every vertex two asked rounds share
        // or the corner's ball does not close onto its three faces there, its feet apart
        // (row `PF1144` past r*: the box cut by a torus at 0.0959, whose ball's foot on the
        // torus lies past the face's rim)
        Err(
            e @ (InsertError::Mitre { vertex, .. }
            | InsertError::CornerSolve {
                vertex,
                cause: CornerError::Apart { .. },
            }),
        ) => Err(match corners_fit(body, asks, &[vertex], cx) {
            Ok(Some(refused)) => refused,
            Ok(None) => e,
            Err(stopped) => stopped,
        }),
        // a round wholly off one of its faces whose links the analytic roll does not take
        // (the pin's `untraced_round_leaves_its_face` after its trace finds no point, #18506):
        // refused as too large where the largest ball still reaching that face across its side
        // edges names a size, else as it is
        Err(e @ InsertError::Unrolled { .. }) if wholly_off(&e).is_some() => {
            let Some((face, edge)) = wholly_off(&e) else {
                return Err(e);
            };
            Err(match reaching_fit(body, asks, face, edge, cx) {
                Ok(Some(refused)) => refused,
                Ok(None) => e,
                Err(stopped) => stopped,
            })
        }
        Err(e @ InsertError::Unrolled { .. }) if leaves(&e) => Err(
            match corners_fit(body, asks, &shared_vertices(body, asks), cx) {
                Ok(Some(refused)) => refused,
                Ok(None) => e,
                Err(stopped) => stopped,
            },
        ),
        // a run-out rail past its side edge's far end, over a side edge of the other
        // convexity, or over its end face, refused naming the radius of the ball whose rail
        // still ends there: an equal chamfer names it as its distance, as the pin reads every
        // radius fit of a chamfer through the chamfer's definition (its `chamfer_sized`;
        // pt-c968874193b59312, row PF1980)
        Err(InsertError::Geom { chain, cause }) if radius_fit(&cause).is_some() => {
            let Some((edge, fits)) = radius_fit(&cause) else {
                return Err(InsertError::Geom { chain, cause });
            };
            let named = match chamfer_distance_per_radius(body, asks, edge, cx) {
                Ok(Some(per)) => fits * per,
                Ok(None) => fits,
                Err(stopped) => return Err(stopped),
            };
            Err(InsertError::Geom {
                chain,
                cause: with_fit(cause, named),
            })
        }
        // the pin's fit of blends whose bands cross (`creation_bands_meet`): named where it
        // finds one, else the crossing is refused as it is (the pin names no other fit)
        Err(e @ InsertError::BandsCross { .. }) => Err(match bands_fit(body, asks, cx) {
            Ok(Some(refused)) => refused,
            Ok(None) => e,
            Err(stopped) => stopped,
        }),
        // a ball refused along its edge (the pin's `refuse_irregular_balls`): its End's rail
        // that runs past its side edge's far end is a second cause, named where its fit is
        // smaller (row `PF1691`)
        Err(
            e @ InsertError::Plan(PlanError::Trace {
                ask,
                cause:
                    crate::TraceError::TooTight {
                        edge, offset, fits, ..
                    }
                    | crate::TraceError::BallFolds {
                        edge,
                        radius: offset,
                        fits: Some(fits),
                    },
            }),
        ) => Err(
            match ends_past_side_fit(body, asks.get(ask), edge, offset, fits, cx) {
                Ok(Some(refused)) => refused,
                Ok(None) => e,
                Err(stopped) => stopped,
            },
        ),
        done => done,
    }
}

/// The edge and radius fit of an End's refusal that names the ball whose rail still ends on
/// its side edge or end face ([`GeomError::PastSideEdge`], [`GeomError::OverflowsSideEdge`],
/// [`GeomError::PassesOverEndFace`]); `None` for any other cause.
fn radius_fit(cause: &GeomError) -> Option<(EdgeId, f64)> {
    match *cause {
        GeomError::PastSideEdge { edge, fits, .. }
        | GeomError::OverflowsSideEdge { edge, fits, .. }
        | GeomError::PassesOverEndFace { edge, fits, .. } => Some((edge, fits)),
        _ => None,
    }
}

/// `cause` naming `fits` in place of its own fit (an End's refusal of [`radius_fit`]).
fn with_fit(cause: GeomError, fits: f64) -> GeomError {
    match cause {
        GeomError::PastSideEdge { edge, face, .. } => GeomError::PastSideEdge { edge, face, fits },
        GeomError::OverflowsSideEdge { edge, face, .. } => {
            GeomError::OverflowsSideEdge { edge, face, fits }
        }
        GeomError::PassesOverEndFace { edge, face, .. } => {
            GeomError::PassesOverEndFace { edge, face, fits }
        }
        cause => cause,
    }
}

/// For an equal chamfer asked on `edge`, its distance per radius of the ball it rolls there:
/// the asked distance over the ball's radius (its offset at the edge's wedge,
/// [`crate::size`]), which names a radius fit in the chamfer's distance, as
/// [`edge_fit`] reads a fit back through the chamfer. `None` for any other ask, and in a cusp,
/// where the chamfer is the chord of the ball of its distance.
fn chamfer_distance_per_radius(
    body: &Brep,
    asks: &[BlendAsk],
    edge: EdgeId,
    cx: &Cx<'_>,
) -> Result<Option<f64>, InsertError> {
    let Some(ask) = asks.iter().find(|a| a.edges.contains(&edge)) else {
        return Ok(None);
    };
    let crate::Size::Chamfer(crate::Chamfer::Equal(d)) = ask.size else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    let Some((ball, m)) = edge_ball(body, edge, d.mm(), &mut budget, cx.stop)? else {
        return Ok(None);
    };
    let Some(wedge) = m.wedge else {
        return Ok(None);
    };
    let Ok(at) = ask.size.at_wedge(edge, ball.faces, wedge, ask.section) else {
        return Ok(None);
    };
    let o = at.offsets[0];
    Ok((o.is_finite() && o > 0.0).then(|| d.mm() / o))
}

/// The pin's second cause beside a ball refused along its edge (`refuse_irregular_balls`,
/// its `creation_end_fit_past_side_edges`, the fork's 41a39ec): at each open End of `ask`'s
/// edges, the radius whose rail still reaches its side edge's far end
/// ([`crate::runout::past_side_fit_before_trace`]) for the refused ball of radius `offset`;
/// where the least is below `fits` (the ball refusal's own), the refusal
/// [`InsertError::TooLarge`] naming it in the ask's size (a chamfer's distance by the ratio of
/// its distance to its ball's radius, which its offsets keep at the wedge they are measured
/// at, as the pin names a chamfer's radius fit). Only one ball rolls on a round or an equal
/// chamfer; `None` for any other ask and where no End names a smaller fit.
// perf: runs only on a TooTight or folding-ball refusal of a round or equal chamfer; the
// open shaft's two refusals cost 7.9e6 -> 30.5e6 instructions with it (the pin's same
// refusals cost about 26e9 each). Built cases are untouched.
fn ends_past_side_fit(
    body: &Brep,
    ask: Option<&BlendAsk>,
    refused_on: EdgeId,
    offset: f64,
    fits: f64,
    cx: &Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let Some(ask) = ask else {
        return Ok(None);
    };
    let scale = match ask.size {
        crate::Size::Radius(r) | crate::Size::Chamfer(crate::Chamfer::Equal(r)) => r.mm(),
        _ => return Ok(None),
    };
    if !(offset > 0.0 && fits > 0.0) {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let mut least: Option<(f64, EdgeId)> = None;
    for &e in &ask.edges {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        let Some((ball, _)) = edge_ball(body, e, scale, &mut budget, cx.stop)? else {
            continue;
        };
        let tol = crate::chain::accuracy(body, edge);
        for v in edge.ends() {
            let found = crate::runout::past_side_fit_before_trace(
                body,
                e,
                v,
                ball.faces,
                ball.surfaces,
                ball.sides,
                offset,
                tol,
                &mut budget,
                cx.stop,
            );
            let fit = match found {
                Ok(fit) => fit,
                Err(crate::runout::Missed::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(crate::runout::Missed::Stopped) => return Err(InsertError::Stopped),
                // an End not read names no fit: the ball's refusal stands
                Err(_) => None,
            };
            if let Some(fit) = fit
                && least.is_none_or(|(l, _)| fit < l)
            {
                least = Some((fit, e));
            }
        }
    }
    Ok(least
        .filter(|&(fit, _)| fit > 0.0 && fit < fits)
        .map(|(fit, e)| {
            let edge = if ask.edges.contains(&refused_on) {
                e
            } else {
                refused_on
            };
            // a round's fit is its radius; an equal chamfer's the distance rolling that ball
            let named = if scale == offset {
                fit
            } else {
                fit * scale / offset
            };
            InsertError::too_large(edge, named)
        }))
}

/// `asks` with each ask's edges run on across seams' vertices into the rest of their own
/// curves ([`crate::chain::across_seam_vertices`], pin #2864,
/// `fillet_executive::p2` `parameters_runs_on_across_seams`), each continuation taking its
/// ask's size and section; `None` where no edge runs on. A chamfer's distances name their
/// face, which the continuation shares, so none is swapped. A law's ask is not run on: its
/// law gives no size past its own edge, and its End there stays refused as an End at a smooth
/// vertex (the pin refuses it too, `blend_corner::end::RUNS_ON_ACROSS_SEAM`). Nor is a run
/// whose curves hold more than [`crate::chain::RUN_ON_SPANS`] knot spans: its blend would
/// cost far past the pin's. Topology, knot reads and one tangent test per end of each asked
/// edge.
pub(crate) fn runs_on_across_seams(
    body: &Brep,
    asks: &[BlendAsk],
) -> Result<Option<Vec<BlendAsk>>, InsertError> {
    let mut taken: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let mut out: Option<Vec<BlendAsk>> = None;
    for (i, a) in asks.iter().enumerate() {
        if matches!(a.size, crate::Size::Law(_)) {
            continue;
        }
        let more = crate::chain::across_seam_vertices(body, &a.edges, &mut taken)
            .map_err(|cause| InsertError::Plan(PlanError::Trace { ask: i, cause }))?;
        // a run too fine to blend at about the pin's cost is not run on (`RUN_ON_SPANS`)
        let more = match more {
            Some(edges)
                if crate::chain::run_on_spans(body, &edges)
                    .map_err(|cause| InsertError::Plan(PlanError::Trace { ask: i, cause }))?
                    > crate::chain::RUN_ON_SPANS =>
            {
                None
            }
            more => more,
        };
        if let Some(edges) = more {
            let all = out.get_or_insert_with(|| asks.to_vec());
            if let Some(slot) = all.get_mut(i) {
                slot.edges = edges;
            }
        }
    }
    Ok(out)
}

/// The pin's fit of blends whose rails leave the faces they roll on
/// (`FilletExecutive::note_fit_on_its_faces`, `refuse_rollover_past_its_fit`): for each asked
/// edge of a constant size, the largest size at which its rails stay on its faces
/// ([`crate::fit::largest_size_on_its_faces`]); where an ask lies past that bound by more
/// than its edge's accuracy, the refusal [`InsertError::TooLarge`] naming the least such
/// bound less the pin's fit margin ([`crate::plan::FIT_MARGIN`] accuracies: the bound is open,
/// at it a rail ends at a point of the boundary), at the face and boundary point of that
/// bound. `None` where no asked edge is past its bound. A law is not sized (no single size).
/// An edge whose rail rolls over onto the face beyond ([`crate::tangent_roll::decide`]) is
/// sized on the faces it rolls on ([`crate::fit::Rolled`]); `scope` says which edges and
/// rails are sized.
fn faces_fit(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &Cx<'_>,
    scope: FitScope,
) -> Result<Option<InsertError>, InsertError> {
    let mut budget = cx.budget();
    let tolerance = cx.doc.resolution().approx();
    let mut least = LeastFit::default();
    let mut offer = |e: EdgeId, fit: Option<(f64, f64, FitSite)>| {
        if let (Some((fit, own, site)), Some(edge)) = (fit, body.edge(e)) {
            least.offer(e, own, fit, crate::chain::accuracy(body, edge), site);
        }
    };
    // under `OffKept`, the edges that do not roll over, sized only where none does (sizing
    // them while one rolls is wasted: the rolled edges alone are named)
    let mut unrolled = Vec::new();
    let mut any_rolled = false;
    for ask in asks {
        for &e in &ask.edges {
            let Some(sizing) = edge_sizing(body, e, ask, tolerance, scope, &mut budget, cx.stop)?
            else {
                continue;
            };
            if matches!(scope, FitScope::OffKept) && sizing.rolled.is_none() {
                if !any_rolled {
                    unrolled.push((e, sizing));
                }
                continue;
            }
            any_rolled |= sizing.rolled.is_some();
            offer(e, sizing.fit(body, e, &mut budget, cx.stop)?);
        }
    }
    if !any_rolled {
        for (e, sizing) in &unrolled {
            offer(*e, sizing.fit(body, *e, &mut budget, cx.stop)?);
        }
    }
    Ok(least.refusal())
}

/// The pin's `refuse_rolled_ends_unbuilt` (T-4583): rounds of several whose rail rolls over a
/// smooth far edge of its face onto a face that no face at an open end of its edge meets
/// ([`crate::rolled_end`]) have no face to end on there; the least of their limits (the
/// largest radius whose rail stays on its face) is refused as too large, less the pin's fit
/// margin ([`crate::plan::FIT_MARGIN`] accuracies: the bound is open, at it the rail reaches
/// the smooth edge), at the face that rail lies past. `None` where no round is so. What the
/// reads owe is noted on `cx`.
fn rolled_ends_unbuilt(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let mut budget = cx.budget();
    let tolerance = cx.doc.resolution().approx();
    let found = match crate::rolled_end::unbuilt(body, asks, tolerance, &mut budget, cx.stop) {
        Ok(found) => found.noted(cx),
        Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(PlanError::Stopped) => return Err(InsertError::Stopped),
        Err(cause) => return Err(InsertError::Plan(cause)),
    };
    let mut least = LeastFit::default();
    for u in found {
        let Some(edge) = body.edge(u.edge) else {
            continue;
        };
        let site = FitSite {
            face: u.face,
            at: None,
        };
        least.offer(
            u.edge,
            u.own,
            u.limit,
            crate::chain::accuracy(body, edge),
            site,
        );
    }
    Ok(least.refusal())
}

/// The least fit named over the edges sized ([`faces_fit`], [`corners_fit`]): the one path
/// that turns a bound into the refusal's size.
#[derive(Default)]
struct LeastFit(Option<(f64, EdgeId, FitSite)>);

impl LeastFit {
    /// Edge `e` asked at `own` against its bound `fit` at `site`: past the bound by more than
    /// the edge's `accuracy` (within it the blend is at the bound, not past it), the bound
    /// less the pin's fit margin ([`crate::plan::FIT_MARGIN`] accuracies: the bound is open),
    /// kept where it is the least so far.
    fn offer(&mut self, e: EdgeId, own: f64, fit: f64, accuracy: f64, site: FitSite) {
        if !(own > fit + accuracy) {
            return;
        }
        let named = (fit - crate::plan::FIT_MARGIN * accuracy).max(0.0);
        if self.0.is_none_or(|(l, ..)| named < l) {
            self.0 = Some((named, e, site));
        }
    }

    /// The refusal [`InsertError::TooLarge`] naming the least fit, at its site.
    fn refusal(self) -> Option<InsertError> {
        self.0
            .map(|(fits, edge, site)| InsertError::too_large_at(edge, fits, Some(site)))
    }
}

/// Whether `e` is a rail that leaves its face before the run's end ([`Overflow::Leaves`]).
fn leaves(e: &InsertError) -> bool {
    matches!(e, InsertError::Unrolled { overflow, .. } if matches!(**overflow, Overflow::Leaves { .. }))
}

/// The face and edge of a round wholly off that face ([`Overflow::Off`]) whose links the
/// analytic roll does not take ([`RollWhy::NotLine`]).
fn wholly_off(e: &InsertError) -> Option<(FaceId, EdgeId)> {
    match e {
        InsertError::Unrolled {
            overflow,
            why: RollWhy::NotLine { .. },
        } => match **overflow {
            Overflow::Off { face, edge, .. } => Some((face, edge)),
            _ => None,
        },
        _ => None,
    }
}

/// The pin's sizing of `untraced_round_leaves_its_face` (#18506): the round of `asks` on
/// `edge`, a constant ball wholly off `face`, sized by the largest ball that still reaches
/// that face across its side edges ([`crate::fit::largest_reaching_face`]); where the round
/// is past that by more than its edge's accuracy, the refusal [`InsertError::TooLarge`] naming
/// it less the pin's fit margin ([`crate::plan::FIT_MARGIN`] accuracies), at the face and side
/// edge point. Only where the ball's contact is off that face at every section judged
/// between the edge's ends ([`crate::fit::wholly_off_face`], the pin's judge), and only where
/// at the size named it is not (scx's check; the pin names it regardless). `None` where
/// it is not a constant round, `face` is not one of its ball's, its contact is on that face
/// at some section, or no ball reaches the face.
fn reaching_fit(
    body: &Brep,
    asks: &[BlendAsk],
    face: FaceId,
    edge: EdgeId,
    cx: &Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let Some(ask) = asks.iter().find(|a| a.edges.contains(&edge)) else {
        return Ok(None);
    };
    let crate::Size::Radius(r) = &ask.size else {
        return Ok(None);
    };
    let own = r.mm();
    let mut budget = cx.budget();
    let Some((ball, _)) = edge_ball(body, edge, own, &mut budget, cx.stop)? else {
        return Ok(None);
    };
    let (Some(rail), Some(blended)) = (ball.faces.iter().position(|f| *f == face), body.edge(edge))
    else {
        return Ok(None);
    };
    let accuracy = crate::chain::accuracy(body, blended);
    // the pin's judge: off that face at every section between the edge's ends
    if !crate::fit::wholly_off_face(body, &ball, rail, own, accuracy, &mut budget, cx.stop)? {
        return Ok(None);
    }
    let Some((fit, site)) =
        crate::fit::largest_reaching_face(body, edge, &ball, rail, own, &mut budget, cx.stop)?
    else {
        return Ok(None);
    };
    // a size the round is still wholly off the face at is no fit (beyond the pin, which names
    // it: past a slanted slot the ball reaching a side edge still has its contact off the face
    // all along, `chain_beside_a_window`)
    let named = fit - crate::plan::FIT_MARGIN * accuracy;
    if named > 0.0
        && crate::fit::wholly_off_face(body, &ball, rail, named, accuracy, &mut budget, cx.stop)?
    {
        return Ok(None);
    }
    let mut least = LeastFit::default();
    least.offer(edge, own, fit, accuracy, site);
    Ok(least.refusal())
}

/// The vertices two edges of `asks` share: where two asked rounds meet at a corner.
fn shared_vertices(body: &Brep, asks: &[BlendAsk]) -> Vec<VertexId> {
    let mut seen: Vec<VertexId> = Vec::new();
    let mut shared = Vec::new();
    for e in asks.iter().flat_map(|a| &a.edges) {
        let Some(edge) = body.edge(*e) else {
            continue;
        };
        for v in edge.ends() {
            if seen.contains(&v) {
                if !shared.contains(&v) {
                    shared.push(v);
                }
            } else {
                seen.push(v);
            }
        }
    }
    shared
}

/// The pin's `FilletExecutive::refuse_corner_past_its_face` (#20359): two rounds that roll
/// on one face and meet at a corner, a vertex both asked edges hold, where the corner's ball
/// (touching that face and the other face of each) has its contact with the shared face past
/// that face's boundary ([`crate::fit::corner_leaves_face`]): each round's rail on the face
/// would run from where it leaves the face to the corner, which lies past it, so the rounds
/// have no length on the face. Where a round's radius lies past that bound by more than its
/// edge's accuracy, the refusal [`InsertError::TooLarge`] naming the least such bound less the
/// pin's fit margin ([`crate::plan::FIT_MARGIN`] accuracies: the bound is open), at the face
/// and boundary point of that bound. `None` where no corner is past its face. Only constant
/// rounds are sized (the pin's balls), and only at `corners` (the pin's: the corners of the
/// solver edge whose trim failed).
fn corners_fit(
    body: &Brep,
    asks: &[BlendAsk],
    corners: &[VertexId],
    cx: &Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    use crate::fit::{Round, corner_leaves_face};
    let mut budget = cx.budget();
    let mut rounds: Vec<(Round<'_>, [VertexId; 2], f64, f64)> = Vec::new();
    for ask in asks {
        let crate::Size::Radius(r) = ask.size else {
            continue;
        };
        for &e in &ask.edges {
            let Some(edge) = body.edge(e) else {
                continue;
            };
            let ends = [edge.start().id(), edge.end().id()];
            if !ends.iter().any(|v| corners.contains(v)) {
                continue;
            }
            let accuracy = crate::chain::accuracy(body, edge);
            let Some((ball, _)) = edge_ball(body, e, r.mm(), &mut budget, cx.stop)? else {
                continue;
            };
            rounds.push((Round { edge: e, ball }, ends, r.mm(), accuracy));
        }
    }
    let mut least = LeastFit::default();
    for (a, ends_a, own, accuracy) in &rounds {
        let mut bound: Option<(f64, FitSite)> = None;
        for (b, ends_b, ..) in &rounds {
            if a.edge == b.edge {
                continue;
            }
            for &corner in ends_a
                .iter()
                .filter(|v| ends_b.contains(v) && corners.contains(v))
            {
                let found = corner_leaves_face(body, a, b, corner, *own, &mut budget, cx.stop)?;
                if let Some((limit, site)) = found
                    && bound.is_none_or(|(l, _)| limit < l)
                {
                    bound = Some((limit, site));
                }
            }
        }
        if let Some((limit, site)) = bound {
            least.offer(a.edge, *own, limit, *accuracy, site);
        }
    }
    Ok(least.refusal())
}

/// Whether `refused`'s fit on the face a round is off ([`FitScope::OnFace`]) is the largest
/// size that builds: a round just past the bound (by the fit margin) does not roll over onto
/// the face beyond either, as the plan reads it at that size ([`crate::plan::plan`]): its
/// ball folds there, or its rail rolls over only partway (a trace refusal). Where the plan at
/// that size rolls the edge over the whole length (a round smaller than the rim beyond,
/// past a narrow strip), sizes past the bound build and the bound names no fit: the refusal
/// stays as it is (scx's, not the pin's: the pin names the bound there too, docs/12
/// `fit-named-below-a-rollover`). Only a round of a radius is judged so; any other ask names
/// the bound as the pin does.
fn folds_past_fit(
    body: &Brep,
    asks: &[BlendAsk],
    refused: &InsertError,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let InsertError::TooLarge { edge, fits, .. } = *refused else {
        return Ok(true);
    };
    let Some(k) = asks.iter().position(|a| a.edges.contains(&edge)) else {
        return Ok(true);
    };
    let (Some(crate::Size::Radius(_)), Some(record)) =
        (asks.get(k).map(|a| &a.size), body.edge(edge))
    else {
        return Ok(true);
    };
    let margin = crate::plan::FIT_MARGIN * crate::chain::accuracy(body, record);
    // past the bound (`fits` plus the margin) by the margin again
    let mut past = asks.to_vec();
    if let Some(a) = past.get_mut(k) {
        a.size = crate::Size::Radius(Length::from_mm(fits + 2.0 * margin));
    }
    let mut budget = cx.budget();
    let tolerance = cx.doc.resolution().approx();
    match crate::plan::plan(body, &past, tolerance, &mut budget, cx.stop) {
        Ok(p) => Ok(p.rolled_over().iter().all(|s| s.edge != edge)),
        Err(PlanError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(PlanError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(true),
    }
}

/// Which edges and rails [`faces_fit`] sizes.
#[derive(Clone, Copy, Debug)]
enum FitScope {
    /// Every rail of every asked edge (the pin's `note_fit_on_its_faces`).
    All,
    /// After a ball refused off the face it keeps ([`RollWhy::OffFace`]): where some asked
    /// edge's rail rolls over onto the face beyond, only such edges
    /// (`refuse_rollover_past_its_fit`); where none does, every edge, as the pin names the fit
    /// of its `RailLeavesFace` (`note_fit_on_its_faces`, PF3037: an L bracket's inside bend
    /// past both its sharp-edged faces).
    OffKept,
    /// Only the rails on `face` (the pin's `note_fit_on_face`, `largest_size_on_its_faces`
    /// with `only`), after the ball of edge `folds` was refused off `face` because the face
    /// beyond folds ([`RollWhy::Folds`]): that edge's rail on `face` did not roll over, so its
    /// sides are not decided again.
    OnFace {
        /// The face.
        face: FaceId,
        /// The edge whose ball folds.
        folds: EdgeId,
    },
    /// Every rail of every asked edge on the faces it was asked on, no roll-over read: the
    /// pin's check at the blend's setup, before its roll-overs are decided
    /// (`check_conic_room`).
    Asked,
}

/// The pin's `check_conic_room` (`session/two_offsets.rs`, #15243): the largest size of
/// `ask` at edge `e` whose rails stay on the faces asked (no roll-over read, as at the pin's
/// setup: [`FitScope::Asked`]), in the ask's [`Size::scale`](crate::Size::scale), with the face
/// and boundary point where it is least; `None` where no boundary point bounds it. Sampled,
/// as every fit ([`crate::FIT_BASIS`]). Its caller refuses an ask past it.
///
/// # Errors
///
/// [`crate::TraceError::Exhausted`] and [`crate::TraceError::Stopped`]: the fit's search fails
/// by nothing else ([`crate::fit::largest_size_on_its_faces`]).
pub(crate) fn room_on_asked_faces(
    body: &Brep,
    e: EdgeId,
    ask: &BlendAsk,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, FitSite)>, crate::TraceError> {
    let tolerance = body.resolution().approx();
    match edge_fit(body, e, ask, tolerance, FitScope::Asked, budget, stop) {
        Ok(fit) => Ok(fit.map(|(fit, _, site)| (fit, site))),
        Err(InsertError::Exhausted(x)) => Err(crate::TraceError::Exhausted(x)),
        // the search's only other failure is a stop (`largest_size_on_its_faces`, `edge_ball`)
        Err(_) => Err(crate::TraceError::Stopped),
    }
}

/// [`faces_fit`] of one edge of `ask`: the bound and the ask's own size, both in the ask's
/// [`Size::scale`], and where the bound is; `None` for a law, an edge that does not read, or
/// no bound. `tolerance` is the trace's, which decides the roll-over and matches a rolled
/// ball's contact.
#[allow(clippy::too_many_arguments)] // each read
fn edge_fit(
    body: &Brep,
    e: EdgeId,
    ask: &BlendAsk,
    tolerance: Length,
    scope: FitScope,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64, FitSite)>, InsertError> {
    match edge_sizing(body, e, ask, tolerance, scope, budget, stop)? {
        Some(sizing) => sizing.fit(body, e, budget, stop),
        None => Ok(None),
    }
}

/// What [`edge_fit`] sizes of one edge, read before the search: the ball on the faces it
/// rolls on, what is sized, and whether a rail rolls over ([`crate::tangent_roll::decide`]).
struct EdgeSizing<'b> {
    ball: crate::fit::Ball<'b>,
    kind: crate::fit::FitKind,
    size: f64,
    ratio: [f64; 2],
    /// The factor that names a fit in the ask's own size.
    named: f64,
    /// The ask's own size ([`crate::Size::scale`]).
    own: f64,
    rolled: Option<crate::fit::Rolled>,
    only: Option<FaceId>,
}

impl EdgeSizing<'_> {
    /// The search ([`crate::fit::largest_size_on_its_faces`]): the bound and the ask's own
    /// size, both in the ask's scale, and where the bound is; `None` where there is no bound.
    fn fit(
        &self,
        body: &Brep,
        e: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, f64, FitSite)>, InsertError> {
        Ok(crate::fit::largest_size_on_its_faces(
            body,
            e,
            &self.ball,
            self.kind,
            self.size,
            self.ratio,
            self.rolled.as_ref(),
            self.only,
            budget,
            stop,
        )?
        .map(|(fit, site)| (fit * self.named, self.own, site)))
    }
}

/// [`edge_fit`] up to its search ([`EdgeSizing`]); `None` for a law or an edge that does
/// not read.
#[allow(clippy::too_many_arguments)] // each read
fn edge_sizing<'b>(
    body: &'b Brep,
    e: EdgeId,
    ask: &BlendAsk,
    tolerance: Length,
    scope: FitScope,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeSizing<'b>>, InsertError> {
    use crate::Size;
    use crate::fit::FitKind;
    let own = ask.size.scale().mm();
    let Some((mut ball, m)) = edge_ball(body, e, own, budget, stop)? else {
        return Ok(None);
    };
    // what is sized, the blend's own size of that kind, its offsets' ratio, and the factor
    // that names a fit in the ask's own size
    let (kind, size, ratio, named) = match &ask.size {
        Size::Radius(_) => (FitKind::Radius, own, [1.0, 1.0], 1.0),
        Size::ChordWidth(_) => (FitKind::Chord, own, [1.0, 1.0], 1.0),
        // in a cusp (a knife edge, no wedge) an equal chamfer is the chord of the ball of
        // its distance (`trace::in_cusp`): sized as that ball, as the pin sizes it
        Size::Chamfer(crate::Chamfer::Equal(_)) if m.wedge.is_none() => {
            (FitKind::Radius, own, [1.0, 1.0], 1.0)
        }
        Size::Chamfer(_) => {
            let Some(wedge) = m.wedge else {
                return Ok(None);
            };
            let Ok(at) = ask.size.at_wedge(e, ball.faces, wedge, ask.section) else {
                return Ok(None);
            };
            let [o0, o1] = at.offsets;
            if !(o0 > 0.0 && o1 > 0.0) {
                return Ok(None);
            }
            if (o1 - o0).abs() <= scx_num::math::EFF_ZERO * (1.0 + o0) {
                // offsets that are one roll the ball of that offset (the pin's `rolls_a_ball`
                // on a chamfer solver), sized as its radius (`largest_size_on_its_faces`,
                // `FitKind::Radius`), rolled rails included; the fit is read back through the
                // chamfer by the offsets' factor, `fit / r_1` (`chamfer_fit`, PF1897)
                (FitKind::Radius, o0, [1.0, 1.0], own / o0)
            } else {
                // two offsets scaled together: a factor of the offsets is the same factor of
                // the ask's scale
                (FitKind::Scale, 1.0, at.offsets, own)
            }
        }
        Size::Law(_) => return Ok(None),
    };
    // the sides that roll over onto the face beyond, as the plan decided them: the ball
    // rolls on that face, on the side of it the ball is on of the face rolled off, turned
    // where the two faces' material lies on opposite sides of their surfaces
    let decided = match scope {
        // the plan found this edge's ball folding off the face, not rolling
        FitScope::OnFace { folds, .. } if folds == e => crate::tangent_roll::Decided::default(),
        // at the setup no roll-over is decided yet
        FitScope::Asked => crate::tangent_roll::Decided::default(),
        _ => match crate::tangent_roll::decide(
            body,
            e,
            &ask.size,
            ask.section,
            tolerance,
            budget,
            stop,
        ) {
            Ok(d) => d,
            Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(None),
        },
    };
    let mut off = [None; 2];
    for side in decided.rolled.iter().filter(|s| s.edge == e) {
        let Some(k) = ball.faces.iter().position(|f| *f == side.off) else {
            continue;
        };
        let (Some(from), Some(onto)) = (body.face(side.off), body.face(side.onto)) else {
            continue;
        };
        let solid_front =
            |x: scx_brep::Face<'_>| x.shell(scx_brep::FaceSide::Front).region().is_solid();
        let flip = solid_front(from) != solid_front(onto);
        if let (Some(face), Some(surface), Some(ball_side), Some(was)) = (
            ball.faces.get_mut(k),
            ball.surfaces.get_mut(k),
            ball.sides.get_mut(k),
            off.get_mut(k),
        ) {
            *face = side.onto;
            *surface = onto.surface();
            if flip {
                *ball_side = match *ball_side {
                    scx_surface::blend::Side::Front => scx_surface::blend::Side::Back,
                    scx_surface::blend::Side::Back => scx_surface::blend::Side::Front,
                };
            }
            *was = Some(side.off);
        }
    }
    let rolled = off.iter().any(Option::is_some).then(|| crate::fit::Rolled {
        off,
        // the ball's radius: a round's, or an equal chamfer's one offset
        radius: if kind == FitKind::Radius { size } else { own },
        tolerance: tolerance.mm(),
        accuracy: body
            .edge(e)
            .map_or(0.0, |edge| crate::chain::accuracy(body, edge)),
    });
    let only = match scope {
        FitScope::OnFace { face, .. } => Some(face),
        FitScope::All | FitScope::OffKept | FitScope::Asked => None,
    };
    Ok(Some(EdgeSizing {
        ball,
        kind,
        size,
        ratio,
        named,
        own,
        rolled,
        only,
    }))
}

/// The ball a blend of size `own` (mm, the knife-edge rule's scale) rolls on edge `e`, with
/// the edge's reading; `None` where the edge does not read or has no curve.
pub(crate) fn edge_ball<'b>(
    body: &'b Brep,
    e: EdgeId,
    own: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(crate::fit::Ball<'b>, crate::chain::Measured)>, InsertError> {
    use crate::TraceError;
    let quiet = |r: TraceError| match r {
        TraceError::Exhausted(x) => Err(InsertError::Exhausted(x)),
        TraceError::Stopped => Err(InsertError::Stopped),
        _ => Ok(None),
    };
    let chain = match crate::chain::Chain::new(body, &[e]) {
        Ok(c) => c,
        Err(r) => return quiet(r),
    };
    let Some(m) = crate::chain::measure_chain(body, &chain, own, budget, stop)
        .into_iter()
        .next()
    else {
        return Ok(None);
    };
    let reading = match &m.reading {
        Ok(r) => *r,
        Err(r) => return quiet(*r),
    };
    let sides = match crate::chain::sides(body, e, own, budget, stop) {
        Ok(s) => s,
        Err(r) => return quiet(r),
    };
    let (Some(f0), Some(f1)) = (body.face(reading.faces[0]), body.face(reading.faces[1])) else {
        return Ok(None);
    };
    let (curve, [a, z]) = match crate::chain::curve_of(body, e) {
        Ok(c) => c,
        Err(r) => return quiet(r),
    };
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let closed = edge.start().id() == edge.end().id();
    let Some(interval) = Extent1d::new(a, z) else {
        return Ok(None);
    };
    let ball = crate::fit::Ball {
        faces: reading.faces,
        surfaces: [f0.surface(), f1.surface()],
        sides,
        spine: (curve, interval, closed),
        zone: body.resolution().zone().mm(),
    };
    Ok(Some((ball, m)))
}

/// The pin's fit of blends whose bands cross on a face they share
/// (`creation_bands_meet`, `refuse_overlapping_bands`): for each pair of asked edges that
/// share a face and no vertex, both rounds of one radius, the radius below which their bands
/// clear ([`crate::fit::bands_meet_at`], each edge of the pair in turn), and where any is
/// named, the refusal [`InsertError::TooLarge`] naming the least on its edge and the face the
/// bands meet on (the pin names it as it is, with no margin: the radius is a closed bound,
/// where the bands just touch; the search names no point).
/// A chamfer whose offsets are one rolls the ball of that offset here too, its fit named in
/// its own size by their ratio (the pin's `bands_meet_at` on a chamfer solver), except a pair
/// of chamfer bands on a plane they share: those are fitted in closed form
/// ([`chamfer_bands_fit`]), never by the search. The least of either is named. `None` where
/// no pair names one: laws, chamfers of unequal offsets off a plane, and blends of different
/// radii.
fn bands_fit(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    use scx_num::math::EFF_ZERO;
    let mut budget = cx.budget();
    let (chamfers, every) = chamfered_edges(body, asks, &mut budget, cx.stop)?;
    let mut rolls = Vec::new();
    for ask in asks {
        // a round's radius, or a chamfer whose offsets are one: its ball's, the fit named in
        // the ask's own size by their ratio
        let radius = |e: EdgeId| match ask.size {
            crate::Size::Radius(r) => Some((r.mm(), 1.0)),
            crate::Size::Law(_) => None,
            _ => {
                let (c, scale) = chamfers.iter().find(|(c, _)| c.edge == e)?;
                let [o0, o1] = c.offsets.map(f64::abs);
                ((o0 - o1).abs() <= EFF_ZERO * (1.0 + o0) && o0 > 0.0).then(|| (o0, scale / o0))
            }
        };
        for &e in &ask.edges {
            let Some((own, factor)) = radius(e) else {
                continue;
            };
            let Some((ball, _)) = edge_ball(body, e, own, &mut budget, cx.stop)? else {
                continue;
            };
            let (Some(f0), Some(f1)) = (body.face(ball.faces[0]), body.face(ball.faces[1])) else {
                continue;
            };
            let supports = [
                Arc::new(f0.surface().clone()),
                Arc::new(f1.surface().clone()),
            ];
            let Some(edge) = body.edge(e) else {
                continue;
            };
            let ends = [edge.start().id(), edge.end().id()];
            let accuracy = crate::chain::accuracy(body, edge);
            rolls.push((
                e,
                ends,
                own,
                crate::fit::Rolling {
                    ball,
                    supports,
                    accuracy,
                },
                factor,
            ));
        }
    }
    let mut least: Option<(f64, EdgeId, FitSite)> = None;
    let chamfer_of = |e: EdgeId| chamfers.iter().find(|(c, _)| c.edge == e).map(|(c, _)| c);
    for (ea, ends_a, own, this, factor) in &rolls {
        for (eb, ends_b, other_own, other, _) in &rolls {
            if ea == eb || ends_a.iter().any(|v| ends_b.contains(v)) {
                continue;
            }
            // no single size: their radii differ
            if !((other_own - own).abs() <= EFF_ZERO * (1.0 + own)) {
                continue;
            }
            for (mine, fa) in this.ball.faces.iter().enumerate() {
                for (theirs, fb) in other.ball.faces.iter().enumerate() {
                    if fa != fb {
                        continue;
                    }
                    // two chamfer bands on a plane meet in closed form, never by the search
                    if let (Some(ca), Some(cb)) = (chamfer_of(*ea), chamfer_of(*eb))
                        && crate::planar_bands::supports(body, ca, cb, [mine, theirs])
                    {
                        continue;
                    }
                    let Some(size) = crate::fit::bands_meet_at(
                        this,
                        &other.ball,
                        mine,
                        theirs,
                        *own,
                        &mut budget,
                        cx.stop,
                    )?
                    else {
                        continue;
                    };
                    let size = size * factor;
                    if least.is_none_or(|(l, ..)| size < l) {
                        least = Some((
                            size,
                            *ea,
                            FitSite {
                                face: *fa,
                                at: None,
                            },
                        ));
                    }
                }
            }
        }
    }
    if let Some(found) = chamfer_bands_fit(body, asks, &chamfers, every, &mut budget, cx.stop)?
        && least.is_none_or(|(l, ..)| found.0 < l)
    {
        least = Some(found);
    }
    Ok(least.map(|(fits, edge, site)| InsertError::too_large_at(edge, fits, Some(site))))
}

/// The pin's band check before the build (`refuse_overlapping_bands`, its planar
/// certificate `planar_bands_overlap`): where two asked chamfer edges sharing a face and no
/// vertex have bands on it that overlap ([`chamfer_bands_fit`]), the refusal [`bands_fit`]
/// names, as a failed build's would. Read only where two such edges share a face.
fn bands_before(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    use scx_surface::blend::Section;
    // each asked chord edge's ends and faces, read once
    let chords: Vec<([VertexId; 2], [FaceId; 2])> = asks
        .iter()
        .filter(|a| a.section == Section::Chord && !matches!(a.size, crate::Size::Law(_)))
        .flat_map(|a| a.edges.iter().copied())
        .filter_map(|e| {
            let edge = body.edge(e)?;
            Some((
                [edge.start().id(), edge.end().id()],
                crate::tight::faces_of(body, e)?,
            ))
        })
        .collect();
    let paired = chords.iter().enumerate().any(|(i, (ends_a, faces_a))| {
        chords.iter().skip(i + 1).any(|(ends_b, faces_b)| {
            !ends_a.iter().any(|v| ends_b.contains(v))
                && faces_a.iter().any(|f| faces_b.contains(f))
        })
    });
    if !paired {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let (chamfers, every) = chamfered_edges(body, asks, &mut budget, cx.stop)?;
    if chamfer_bands_fit(body, asks, &chamfers, every, &mut budget, cx.stop)?.is_none() {
        return Ok(None);
    }
    bands_fit(body, asks, cx)
}

/// Each asked chamfer edge (a chord section that is not a law) as its bands are read, with
/// its ask's size, and whether every ask is one: the edge's faces and sides from its ball at
/// that size, its setbacks and offsets at its measured wedge. An edge with no wedge or ball
/// is left out.
fn chamfered_edges<'b>(
    body: &'b Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<(crate::planar_bands::Chamfered<'b>, f64)>, bool), InsertError> {
    use crate::planar_bands::Chamfered;
    use scx_surface::blend::Section;
    let mut chamfers = Vec::new();
    let mut every = true;
    for ask in asks {
        let chamfer = ask.section == Section::Chord && !matches!(ask.size, crate::Size::Law(_));
        every &= chamfer;
        if !chamfer {
            continue;
        }
        let own = ask.size.scale().mm();
        for &e in &ask.edges {
            let Some((ball, measured)) = edge_ball(body, e, own, budget, stop)? else {
                continue;
            };
            let Some(wedge) = measured.wedge else {
                continue;
            };
            let Ok(at) = ask.size.at_wedge(e, ball.faces, wedge, Section::Chord) else {
                continue;
            };
            let Some(edge) = body.edge(e) else {
                continue;
            };
            let (curve, interval, _) = ball.spine;
            chamfers.push((
                Chamfered {
                    edge: e,
                    faces: ball.faces,
                    surfaces: ball.surfaces,
                    sides: ball.sides,
                    curve,
                    interval: [interval.min(), interval.max()],
                    setbacks: at.setbacks,
                    offsets: at.offsets,
                    tol: crate::chain::accuracy(body, edge),
                },
                own,
            ));
        }
    }
    Ok((chamfers, every))
}

/// The pin's fit of chamfers whose bands meet on a planar face they share
/// (`creation_bands_meet`, its `planar_bands` arm): for each pair of asked chamfers that
/// share no vertex, on each face each rests on, where their bands are two planar bands on one
/// face ([`crate::planar_bands::supports`]) that overlap at the asked size, the scale at which
/// they touch ([`crate::planar_bands::contact`]), named in the size of the first edge's ask.
/// The least over the pairs, with its edge, its face and the point where the bands touch;
/// `None` where no pair names one. Every other asked
/// edge is a neighbour whose strip a witness keeps clear of. A call of chamfers alone whose
/// offsets are not all one names its scales with the pin's margin.
fn chamfer_bands_fit(
    body: &Brep,
    asks: &[BlendAsk],
    chamfers: &[(crate::planar_bands::Chamfered<'_>, f64)],
    every: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, EdgeId, FitSite)>, InsertError> {
    use crate::planar_bands::{contact, corner_band, overlap_candidate, straight, supports};
    use scx_num::math::EFF_ZERO;
    if chamfers.len() < 2 {
        return Ok(None);
    }
    let first = chamfers
        .first()
        .and_then(|(c, _)| c.offsets.first())
        .map_or(0.0, |o| o.abs());
    let common = chamfers.iter().all(|(c, _)| {
        c.offsets
            .iter()
            .all(|o| (o.abs() - first).abs() <= EFF_ZERO * (1.0 + first))
    });
    let as_scale = every && !common;
    let blended: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let ends_of = |e: EdgeId| body.edge(e).map(|x| [x.start().id(), x.end().id()]);
    // each band read once for the pin's O(1) prune (#16645)
    let mut straights = Vec::with_capacity(chamfers.len());
    for (c, _) in chamfers {
        straights.push([
            straight(body, c, 0, &blended, budget, stop)?,
            straight(body, c, 1, &blended, budget, stop)?,
        ]);
    }
    let mut least: Option<(f64, EdgeId, FitSite)> = None;
    for ((a, own), sa) in chamfers.iter().zip(&straights) {
        for ((b, _), sb) in chamfers.iter().zip(&straights) {
            let (Some(ends_a), Some(ends_b)) = (ends_of(a.edge), ends_of(b.edge)) else {
                continue;
            };
            if a.edge == b.edge || ends_a.iter().any(|v| ends_b.contains(v)) {
                continue;
            }
            for ra in 0..2 {
                for rb in 0..2 {
                    if !supports(body, a, b, [ra, rb]) {
                        continue;
                    }
                    if let (Some(Some(x)), Some(Some(y))) = (sa.get(ra), sb.get(rb))
                        && !overlap_candidate(x, y)
                    {
                        continue;
                    }
                    let Some(&shared) = a.faces.get(ra) else {
                        continue;
                    };
                    let corners: Vec<_> = blended
                        .iter()
                        .filter(|&&e| e != a.edge && e != b.edge)
                        .filter_map(|&e| {
                            let c = chamfers.iter().find(|(c, _)| c.edge == e).map(|(c, _)| c);
                            Some(corner_band(body, e, ends_of(e)?, c, shared))
                        })
                        .collect();
                    let Some(found) = contact(
                        body,
                        a,
                        b,
                        [ra, rb],
                        &blended,
                        &corners,
                        as_scale,
                        budget,
                        stop,
                    )?
                    else {
                        continue;
                    };
                    if !found.overlapping {
                        continue;
                    }
                    let fits = found.scale * own;
                    if fits.is_finite() && fits > 0.0 && least.is_none_or(|(l, ..)| fits < l) {
                        let site = FitSite {
                            face: shared,
                            at: Some(found.at),
                        };
                        least = Some((fits, a.edge, site));
                    }
                }
            }
        }
    }
    Ok(least)
}

/// Row `PF1204`: whether [`once`] on `plan` would refuse a leave past its planar end face
/// ([`Plan::beyond`]), so that leave runs out at the end face from the start
/// ([`crate::plan::plan_run_out`]). Decided before anything is built, from the route `once`
/// takes and the leave's rounds and end cuts, as the pin decides an end face's trim from the
/// corner up front (`fillet_corner/p3.rs` `adjust_topology_nx2_with`, research 88 `PF985`).
/// The analytic roll ([`plan_overflow`]) takes the plan's overflows in order and refuses the
/// first leave it does not cut off ([`RollWhy::Partway`]); where that leave is past its end
/// face and comes before any round off its face:
/// - on the crease trim's route (every corner built here), the roll declines and the crease
///   trim decides: run out where it refuses that leave at its rounds or end cuts
///   ([`crate::crease::beyond_refused`]: an end cut with a gap at an uneven turn, or one that
///   would run on past the end face);
/// - on the routed path with no setback corner, the roll's refusal is that leave's: run out.
///
/// `false` everywhere else, where `once` decides as before: a round off its face rolled
/// first, an unsupported corner, a corner refusal, a closed round at a tangent cliff.
#[allow(clippy::too_many_arguments)]
fn runs_out_first(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &[(VertexId, CornerRoute)],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    if !plan.has_beyond()
        || routes
            .iter()
            .any(|(_, r)| matches!(r, CornerRoute::Unsupported { .. }))
        || matches!(plan.corners(), [c] if c.kind() == CornerKind::Join(JoinKind::Cliff))
        || refuse_corners(body, plan, asks, opts, routes).is_err()
    {
        return Ok(false);
    }
    // the first overflow the analytic roll does not pass over: a leave past its end face here
    let first = plan.overflows().iter().find(|o| match **o {
        Overflow::Leaves { chain, run, leave } => {
            !crate::overflow::past_cap(body, plan, chain, run, &leave)
                && !crate::overflow::past_nxn(body, plan, asks, chain, run, &leave)
        }
        Overflow::Off { .. } | Overflow::End { .. } => true,
        Overflow::Unsettled { .. } => false,
    });
    let Some(&Overflow::Leaves { chain, run, leave }) = first else {
        return Ok(false);
    };
    if !plan.beyond(chain, run, &leave) {
        return Ok(false);
    }
    let two = plan.corners().iter().zip(routes).any(|(c, (_, r))| {
        *r == CornerRoute::Built(CornerEvent::End(EndKind::OnEndFace)) && c.others().len() == 3
    });
    let built = routes
        .iter()
        .all(|(_, r)| matches!(r, CornerRoute::Built(_)));
    // the crease trim's route: every corner built here and a leave it is for (with an end's
    // or an unsettled overflow it is not, and the routed path decides)
    if !two
        && built
        && let Some(o) = crate::crease::leaves(body, plan)
    {
        return match o {
            Overflow::Leaves { chain, run, leave } if plan.beyond(chain, run, &leave) => {
                crate::crease::beyond_refused(body, plan, asks, o, budget, cx)
            }
            _ => Ok(false),
        };
    }
    // the routed path: its setback corners' fills come first, and a refusal with an edge at
    // two end faces, or at a plane turn, is named by the corner
    let plane = plan.corners().iter().zip(routes).any(|(c, (_, r))| {
        *r == CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre))
            && crate::turn::plane_turn(body, plan, c)
    });
    Ok(!two
        && !plane
        && !routes
            .iter()
            .any(|(_, r)| matches!(r, CornerRoute::ViaSetback { .. })))
}

/// Whether `e` is the crease's refusal of a chamfer off its face whose links are not lines
/// between planes, on a plan of one convex chain off a face along all its links (row
/// `BL63c`). Only a chord section: the trim's wall is the chord between the feet, not a
/// round's arc (row `PF1174`, [`chord_ask`]).
fn off_not_line(body: &Brep, plan: &Plan, asks: &[BlendAsk], e: &InsertError) -> bool {
    // the trim takes one convex chain only (the chains are the asks', not the trace's, so
    // the plan past the face has the same ones): any other plan declines before it is made
    let [one] = plan.chains() else {
        return false;
    };
    one.bend() == Bend::Convex
        && chord_ask(asks, one.ask())
        && matches!(
            e,
            InsertError::Unrolled {
                why: RollWhy::NotLine { .. },
                ..
            }
        )
        && plan.overflows().iter().any(|o| match o {
            Overflow::Off { face, .. } => along_every_link(body, one.chain(), *face),
            _ => false,
        })
}

/// Whether `face` is a face of every link of `chain`: the face the chain runs off, whose
/// support the plan past the face ([`crate::plan::plan_past`]) continues the whole chain's
/// length (row `BL63c-cost`). Where the face is one link's only, the other links' rails
/// stay on their own faces, so at each join a section on the continued support meets one
/// on another surface. That is the trim's scope, not a proof that such a plan fails: it is
/// decided on the topology before the trace past the face, whose march can stall on the
/// continued support (`round-slot-back-wall-across-a-rounded-groove-r0-9#25`: a ball of
/// 0.9 in a groove round of 1, its centre on an ellipse 0.2 across, stalled after the
/// trace's whole span budget).
pub(crate) fn along_every_link(body: &Brep, chain: &crate::Chain, face: FaceId) -> bool {
    chain.links().iter().all(|l| {
        body.edge(l.edge())
            .is_some_and(|x| x.fins().any(|f| f.face == face))
    })
}

/// Row `BL63d`: the chain of a plan of several chains that [`off_not_line`] would take
/// alone: `e` is the crease's `NotLine` refusal, the plan's one `Off` overflow is that chain's,
/// the chain is convex and the face it runs off is a face of every link of it.
fn off_among(body: &Brep, plan: &Plan, asks: &[BlendAsk], e: &InsertError) -> Option<usize> {
    if plan.chains().len() < 2
        || !matches!(
            e,
            InsertError::Unrolled {
                why: RollWhy::NotLine { .. },
                ..
            }
        )
    {
        return None;
    }
    let mut offs = plan.overflows().iter().filter_map(|o| match o {
        Overflow::Off { chain, face, .. } => Some((*chain, *face)),
        _ => None,
    });
    let (chain, face) = offs.next()?;
    if offs.next().is_some() {
        return None;
    }
    let one = plan.chains().get(chain)?;
    (one.bend() == Bend::Convex
        && chord_ask(asks, one.ask())
        && along_every_link(body, one.chain(), face))
    .then_some(chain)
}

/// Whether ask `ask` of `asks` is a chamfer (a [`scx_surface::blend::Section::Chord`]), the one section the
/// sampled crease trim builds (row `PF1174`): its wall is the loft through the chords
/// between the feet ([`crate::crease_trim`]), a round's arc is not, so a round is decided
/// before the trace past its face and keeps the crease's refusal.
fn chord_ask(asks: &[BlendAsk], ask: usize) -> bool {
    asks.get(ask)
        .is_some_and(|a| a.section == scx_surface::blend::Section::Chord)
}

/// Row `BL63d`: the pin traces and trims every chain of one blend at once
/// (`trim_at_creases`); here the chains other than `off` are blended first, as their own
/// plan, and `off` is then traced past its face and trimmed ([`trimmed`]) on that body. The
/// other pass keeps `off`'s edges (an insert keeps the ids of what it does not take), so
/// `off` is asked by the same edges. `None` where the other pass refuses, `off`'s edges or
/// the faces it made do not survive as they were, or the trim does not take it: the caller
/// keeps its refusal.
#[allow(clippy::too_many_arguments)]
fn others_then_trimmed(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    off: usize,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Blended>, InsertError> {
    let Some(round) = plan.chains().get(off) else {
        return Ok(None);
    };
    let Some(ask) = asks.get(round.ask()) else {
        return Ok(None);
    };
    let edges: Vec<EdgeId> = round
        .chain()
        .links()
        .iter()
        .map(crate::chain::Link::edge)
        .collect();
    let mut others = Vec::new();
    for (i, a) in asks.iter().enumerate() {
        let rest: Vec<EdgeId> = plan
            .chains()
            .iter()
            .enumerate()
            .filter(|&(c, x)| c != off && x.ask() == i)
            .flat_map(|(_, x)| x.chain().links().iter().map(crate::chain::Link::edge))
            .collect();
        if !rest.is_empty() {
            others.push(BlendAsk {
                edges: rest,
                size: a.size.clone(),
                section: a.section,
            });
        }
    }
    let first = match blend_once(body, &others, opts, cx) {
        Ok(b) => b,
        Err(e) if e.kind() == ErrorKind::Unsupported => return Ok(None),
        Err(e) => return Err(e),
    };
    // the round's links as they were: the same edges between the same faces
    let kept = edges.iter().all(|&e| {
        let faces = |b: &Brep| {
            b.edge(e).map(|x| {
                let mut f: Vec<FaceId> = x.fins().map(|f| f.face).collect();
                f.sort_unstable();
                f
            })
        };
        faces(body).is_some() && faces(body) == faces(&first.done.body)
    });
    if !kept {
        return Ok(None);
    }
    let alone = [BlendAsk {
        edges,
        size: ask.size.clone(),
        section: ask.section,
    }];
    // the first pass's faces, each with the edge whose blend made it (none for a fill)
    let faces: Vec<(FaceId, Option<EdgeId>)> = first
        .made
        .iter()
        .map(|m| (m.face, Some(m.edge)))
        .chain(
            first
                .fills
                .iter()
                .flat_map(|m| m.faces.iter().map(|&f| (f, None))),
        )
        .collect();
    let Some((out, changes, made, fills)) = unroomed(
        &first.done.body,
        &alone,
        &faces,
        cx.doc.resolution().approx(),
        budget,
        cx,
    )?
    else {
        return Ok(None);
    };
    // the first pass's faces are kept by the trim's Boolean, or the pass is not taken; asked
    // before the room check, which a pass not taken need not pay
    let gone = |f: FaceId| {
        out.face(f).is_none()
            || changes.faces.removed.contains(&f)
            || changes.faces.split_of(f).is_some()
    };
    if faces.iter().any(|&(f, _)| gone(f)) {
        return Ok(None);
    }
    crate::room::room(&out, &changes, &made, &fills, budget, cx.stop)?;
    let changes = first.done.changes.then(changes, &out, |o| o);
    let mut all = first.made;
    all.extend(made);
    // name each face by the chain and the ask of the plan the caller asked
    for m in &mut all {
        if let Some((chain, c)) = plan
            .chains()
            .iter()
            .enumerate()
            .find(|(_, c)| c.chain().links().iter().any(|l| l.edge() == m.edge))
        {
            m.chain = chain;
            m.ask = c.ask();
        }
    }
    all.sort_by_key(|m| m.chain);
    let mut every = first.fills;
    every.extend(fills);
    let report = reported(&out, budget.used() + first.done.report.work);
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        all,
        every,
    )))
}

/// How near two new vertices at one old vertex are one (and a new edge's curve to a vertex
/// it ends at): four times the plan's tolerance `tol` and the runs' largest `bound`. One
/// test with [`crate::geom`]'s rib reach, so geom's "a rail end at a side edge's far vertex"
/// is insert's edge collapse there (row `BL33`).
pub(crate) fn vertex_reach(tol: f64, bound: f64) -> f64 {
    4.0 * tol + bound
}

/// Row `BL63c`: the chain traced past its face ([`crate::plan::plan_past`]) and cut at the
/// creases on sampled sections ([`crate::crease_trim`]); `None` where the plan or the trim
/// does not take it.
fn trimmed(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<crate::crease_trim::Creased>, InsertError> {
    let Some(made) = unroomed(body, asks, &[], tolerance, budget, cx)? else {
        return Ok(None);
    };
    crate::room::room(&made.0, &made.1, &made.2, &made.3, budget, cx.stop)?;
    Ok(Some(made))
}

/// [`trimmed`] before its room check ([`crate::room::room`]), refused
/// [`InsertError::BandsCross`] where it is proved to cut a face of `kept` that another edge's
/// blend made (row `PF831`, [`crate::crease_trim`]).
fn unroomed(
    body: &Brep,
    asks: &[BlendAsk],
    kept: &[(FaceId, Option<EdgeId>)],
    tolerance: Length,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<crate::crease_trim::Creased>, InsertError> {
    let past = match crate::plan::plan_past(body, asks, tolerance, budget, cx.stop) {
        Ok(p) => p,
        Err(e @ (PlanError::Exhausted(_) | PlanError::Stopped)) => {
            return Err(InsertError::Plan(e));
        }
        Err(_) => return Ok(None),
    };
    crate::crease_trim::crease_trim(body, &past, kept, budget, cx)
}

/// Row `BL63b`: a plan with a rail whose crossing does not settle
/// ([`Overflow::Unsettled`]: a double root, as across a tangent seam or cusp) is planned again
/// with the leaves read across the seams' fences ([`crate::plan_across_seams`]), and that plan
/// is taken where it settles every crossing on the chains' own faces (no neighbour trace, no
/// second roll-on, which the insert does not splice). Any other plan, and a retry that does
/// not settle, keeps `plan`: only a plan the first pass leaves unsettled pays the second.
fn across_seams(
    body: &Brep,
    asks: &[BlendAsk],
    plan: Plan,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, InsertError> {
    let unsettled = |p: &Plan| {
        p.overflows()
            .iter()
            .any(|o| matches!(o, Overflow::Unsettled { .. }))
    };
    // row PF2489: a plan with a face rolled off ([`Overflow::Off`]) whose plan across seams
    // settles every crossing on neighbours is built on that plan
    let off = |p: &Plan| {
        p.overflows()
            .iter()
            .any(|o| matches!(o, Overflow::Off { .. }))
    };
    if !unsettled(&plan) && !off(&plan) {
        return Ok(plan);
    }
    let again = crate::plan::plan_across_seams_after(body, asks, tolerance, &plan, budget, stop);
    match again {
        Ok(p) if !p.on_neighbours() && !unsettled(&p) && unsettled(&plan) => Ok(p),
        Ok(p) if p.on_neighbours() && p.overflows().is_empty() && off(&plan) => Ok(p),
        Err(e @ (PlanError::Exhausted(_) | PlanError::Stopped)) => Err(InsertError::Plan(e)),
        _ => Ok(plan),
    }
}

/// The blend of `asks` on `body` with the faces of `with` on their planes ([`crate::flat`]),
/// asked for by the corner `vertex`; `None` where `with` is empty or that pass cannot finish
/// (a refusal, or a corner of the flat body that does not close), so the caller answers as it
/// did without it. A spent budget or a stop is answered as it is.
fn flattened(
    body: &Brep,
    asks: &[BlendAsk],
    vertex: VertexId,
    with: &[(FaceId, Surface)],
    opts: &BlendOptions,
    budget: &Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if with.is_empty() {
        return Ok(None);
    }
    let tol = cx.doc.resolution().approx().mm();
    let (flat, first) = match crate::flat::flatten(body, with, tol, cx) {
        Ok(Some(flat)) => flat,
        Ok(None) => return Ok(None),
        // the caller did not ask for the planes: where they do not fit, its refusal stands
        Err(cause) if matches!(cause.kind(), ErrorKind::Unsupported | ErrorKind::Refused) => {
            return Ok(None);
        }
        Err(cause) => return Err(InsertError::Flatten { vertex, cause }),
    };
    match on_edited(&flat, first, asks, opts, cx, budget) {
        Ok(made) => Ok(Some(made)),
        Err(e)
            if e.kind() == ErrorKind::Unsupported
                || matches!(e, InsertError::CornerSolve { .. }) =>
        {
            Ok(None)
        }
        Err(e) => Err(e),
    }
}

/// Row `PF2594`: `plan` without the leaves read on a run's reach past a join whose turn is
/// swept, where the leave is proved out of that turn's reach. The plan reads each run past
/// its joins (as far as a mitre reaches, or on to where the rail leaves its face), and a
/// rail's crossing out of its face there is no crossing of the swept turn's: that turn ends
/// both rounds on their sections through the side edge ([`crate::corner::swept`], the pin's
/// `classify_swept` turn) and its horn torus lies within the radius of the side edge
/// ([`corner::out_of_reach`]). The pin finds its overflows on the rails its corners trimmed,
/// so it never reads such a leave. A leave at or before the vertex section
/// ([`past_the_section`]), or one the swept turn may reach, stays, and the corner is planned
/// with it as before. The route is read only where a leave passes those tests, and only at
/// the corner there.
fn swept_short(
    body: &Brep,
    plan: Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
) -> Result<Plan, InsertError> {
    let mut drop = Vec::new();
    for o in plan.overflows() {
        let Overflow::Leaves { chain, run, leave } = *o else {
            continue;
        };
        budget.charge(1)?;
        let Some(r) = plan
            .chains()
            .get(chain)
            .and_then(|c| c.trace())
            .and_then(|t| t.runs().get(run))
        else {
            continue;
        };
        let Some(v) = body
            .edge(r.edge())
            .and_then(|x| x.ends().get(leave.end()).copied())
        else {
            continue;
        };
        let Some(c) = plan.corner(v) else {
            continue;
        };
        if !past_the_section(body, r.edge(), v, leave.point()) {
            continue;
        }
        let Some(radius) = corner::size_of(&plan, asks, r.edge()) else {
            continue;
        };
        if !corner::out_of_reach(body, c, radius, leave.point(), leave.bound()) {
            continue;
        }
        if classify(body, &plan, asks, c, opts)
            == CornerRoute::Built(CornerEvent::Turn(TurnKind::Swept))
        {
            drop.push((chain, run, leave));
        }
    }
    Ok(if drop.is_empty() {
        plan
    } else {
        plan.without_leaves(&drop)
    })
}

/// Whether `point`, on the reach of edge `e`'s run past its vertex `v`, lies past the section
/// through `v` square to `e` by more than the body's approximation tolerance (row `PF2594`):
/// on the rail the mitre runs on past the vertex and the swept turn does not; `false` where
/// the tangent is not read.
fn past_the_section(body: &Brep, e: EdgeId, v: VertexId, point: Point3) -> bool {
    let (Some(t), Some(at)) = (crate::runout::leaving(body, e, v), body.vertex(v)) else {
        return false;
    };
    (point - at.point()).dot(t) < -body.resolution().approx().mm() * t.length()
}

/// One blend of `asks` on `body`. Its work is noted on the scratch
/// ([`scx_brep::op::Scratch::note_charged`]) however it ends, for a blend tried again on the
/// rest of the same budget.
fn blend_once(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    blend_after(body, asks, opts, &[], cx)
}

/// [`blend_once`] as a later pass of one blend (row `PF2368`, the pin's `overflow_first`
/// second pass, `Pass::earlier`): `earlier` are the faces the earlier pass made, which the
/// plan reads as the other rounds of the same blend ([`crate::plan::plan_after`]).
fn blend_after(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    earlier: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mut budget = cx.budget();
    let done = blend_metered(body, asks, opts, earlier, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    done
}

/// [`blend_once`] on `budget`.
fn blend_metered(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    earlier: &[FaceId],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Blended, InsertError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(InsertError::OtherDocument);
    }
    let tolerance = cx.doc.resolution().approx();
    let plan = crate::plan::plan_after(body, asks, earlier, tolerance, budget, cx.stop)
        .map_err(InsertError::Plan)?;
    let plan = across_seams(body, asks, plan, tolerance, budget, cx.stop)?;
    let plan = swept_short(body, plan, asks, opts, budget)?;
    if plan.retried().is_some() {
        // a read of the plan took a refusal as the pin takes it (RD14, RD15)
        cx.scratch.owe(Owed::PinRetry, None);
    }
    // a run's trace that fell back to the edge's own march (row PF1616, `Run::retried`)
    for owed in plan.runs_retried() {
        cx.scratch.owe(owed, None);
    }
    // a convex blend that would take all of the part between its rails somewhere along its
    // edge, cutting it in pieces, refused naming the size that keeps it whole (row `PF1258`,
    // the pin's `refuse_blends_cutting_the_part`, #21937): after the trace, as the pin's
    // comes in `create_fillet_brep` after its trace and corners refuse
    if let Some(refused) = crate::band_cut::cuts_the_part(body, asks, cx)? {
        return Err(refused);
    }
    // the rounds wider than their faces go first, the others round what they leave (row
    // PF1271, the pin's `overflow_first`), decided from the plan
    if let Some(done) = overflow_first(body, &plan, asks, opts, cx, budget)? {
        return Ok(done);
    }
    // corners of three plane rounds with one odd round (row PF2160, the pin's
    // `mixed_saddle_passes`): the odd rounds first, then the others with the arcs they left,
    // decided from the plan
    if let Some(done) = saddle_first(body, &plan, asks, opts, cx, budget)? {
        return Ok(done);
    }
    let routes = route(body, &plan, asks, opts);
    // row BL60: corners refused NotPlanar (or, row PT8, a turn refused) only because their
    // supports are NURBS planes along NURBS lines are blended on the body with those faces put
    // on their planes; the faces
    // stay NURBS planes no more, so the second call finds none
    let with = crate::flat::corner_flats(body, &plan, &routes, budget, cx)?;
    let first_flat = plan
        .corners()
        .iter()
        .zip(&routes)
        .find_map(|(c, (_, r))| crate::flat::flattens(r).then(|| c.vertex()));
    if let Some(vertex) = first_flat
        && let Some(done) = flattened(body, asks, vertex, &with, opts, budget, cx)?
    {
        return Ok(done);
    }
    // the corner Roll-over at a cusp (row PF22, pin #23442) or a ledge (row PF901, pin #10876):
    // a convex and a concave round the routed path refuses at their corner, built in two
    // passes, the convex round first; where it does not build, the refusal stands
    // a cusp with an edge beyond, its end face split along a line through it: the splits of
    // one surface taken out first and the asks blended on that body, as the pin's roll-over
    // does (#23441); its answer stands
    // a ring read through a face whose foot was refused, as the pin reads it (RD18), is
    // noted on the operation
    if let Some((edited, first)) =
        crate::rollover::cusp::splits_out(body, &plan, asks, &routes, cx, budget)?.noted(cx)
    {
        return on_edited(&edited, first, asks, opts, cx, budget);
    }
    let cusps =
        crate::rollover::cusp::cusps(body, &plan, asks, &routes, tolerance.mm(), budget, cx.stop)?;
    let ledges =
        crate::rollover::ledge::ledges(body, &plan, asks, tolerance.mm(), budget, cx.stop)?;
    let mut corners = cusps.noted(cx);
    corners.extend(ledges.noted(cx));
    let mut refused = None;
    if !corners.is_empty() {
        match crate::rollover::cusp::roll(body, &plan, asks, &corners, opts, budget, cx)? {
            Rolled::Built(made) => return Ok(*made),
            Rolled::Refused(why) => refused = why,
        }
    }
    match passes(body, &plan, &routes, asks, opts, cx, budget) {
        // a concave chain whose end face is split on its own plane, as a Roll-over's first pass
        // leaves it: blended on the body with the two faces one (the second pass, and the same
        // chain asked as its own later feature)
        Err(e) if !crate::rollover::cusp::passes_on(&e) => {
            if let Some((level, first)) = crate::rollover::ledge::level(body, &plan, cx) {
                match on_edited(&level, first, asks, opts, cx, budget) {
                    Err(why) if !crate::rollover::cusp::passes_on(&why) => {}
                    answer => return answer,
                }
            }
            Err(e.after_rolling(refused))
        }
        made => made,
    }
}

/// Row `PF1271`, the pin's `overflow_first` (solidcore-ops `blend.rs`): where `plan` holds
/// rounds wider than their faces all across ([`Overflow::Off`]) beside asks that are not,
/// the asks of the Off chains (the lead) are blended first on their own, on `body`. Each
/// other asked edge is then what the lead left of it: the edge itself where it lives on, and
/// the edges cut from it. What is left is blended in a second pass on the lead's body, its
/// asks' sizes and sections kept. An asked edge with nothing left is not dropped (the pin's
/// `dropped`, docs/12 `overflowed-round-drops-an-asked-edge`): its round alone is carried
/// into the result ([`carry_swallowed`], row `PF2798`).
/// `None` where no ask or every ask is Off: the asks go together, as before.
///
/// The pin's lead is each ask that overflows alone and in the call of every ask. An Off
/// chain is read at its edge's middle from its own edge, faces and size (the trace's first
/// station), so it is off alone exactly where it is off in `plan`: the two are one test
/// here, decided before anything is built. The pin's unclassified lead (#10843: an edge whose
/// blend alone fails in its trace, not a refusal, goes as the call of every edge found it)
/// has no counterpart: nothing is blended alone to classify, so no ask is unclassified (the
/// #10843 plate, `tests/overflow_first.rs`).
///
/// The second pass is handed the lead's faces (row `PF2368`, `PF1271`'s rest, the pin's
/// `Pass::earlier`): where what is left meets them it is blended as one blend with them, no
/// asked edge ending smoothly into an edge of theirs ([`crate::plan::plan_after`]).
///
/// A lead of one open round takes the single open round's seam turn
/// ([`crate::seam_pieces::off_open_round`], put back after; row `PF1972`), as the pin's
/// one-edge `together` pass is its ordinary `pass`.
///
/// A round mitred to a lead round at a face's concave corner goes first with it, through
/// every pair ([`mitred_asks`], row `PF1438`, the pin's `coupled`); where that takes every ask,
/// the asks go together.
///
/// # Errors
///
/// Either pass's refusal, as [`blend_once`] gives it.
fn overflow_first(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Blended>, InsertError> {
    // an ask goes first when a chain off its face holds one of its edges: a chain links
    // asks of one size and section that run on into each other (row `PF1299`, #10843: a
    // plate's top outline asked one edge per ask is one chain, named by its first ask)
    // row PF3187: where a convex chain's rail leaves its face across a sharp edge and the plan
    // also holds concave chains, none with a vertex in common with a convex one, the convex
    // chains go first, together. The crease trim that ends such a rail takes the rounds as
    // regions of one bend only (a mix is refused, `RollWhy::Concave`); the concave rounds,
    // apart from them, round what they leave, as the two build one after the other in either
    // order (a notched block's floor front edge just short of its height, with the notch's
    // inner edge)
    let ends_of = |c: &crate::plan::Planned| -> Vec<VertexId> {
        c.chain()
            .links()
            .iter()
            .filter_map(|l| body.edge(l.edge()))
            .flat_map(|e| e.ends().to_vec())
            .collect()
    };
    let (concave, convex): (Vec<&crate::plan::Planned>, Vec<&crate::plan::Planned>) = plan
        .chains()
        .iter()
        .partition(|c| c.bend() == Bend::Concave);
    let apart = || {
        let held: Vec<VertexId> = concave.iter().flat_map(|c| ends_of(c)).collect();
        convex
            .iter()
            .all(|c| ends_of(c).iter().all(|v| !held.contains(v)))
    };
    let convex_first = !concave.is_empty()
        && plan.overflows().iter().any(|o| {
            matches!(o, Overflow::Leaves { chain, leave, .. }
                if !leave.smooth()
                    && plan.chains().get(*chain).is_some_and(|c| c.bend() == Bend::Convex))
        })
        && apart();
    let holds = |c: &crate::plan::Planned, i: usize| {
        c.ask() == i
            || asks.get(i).is_some_and(|a| {
                c.chain()
                    .links()
                    .iter()
                    .any(|l| a.edges.contains(&l.edge()))
            })
    };
    let lead_of = |i: usize| {
        (convex_first && convex.iter().any(|c| holds(c, i)))
            || plan.overflows().iter().any(|o| match *o {
                Overflow::Off { chain, .. } => {
                    plan.chains().get(chain).is_some_and(|c| holds(c, i))
                }
                _ => false,
            })
    };
    let mut first: Vec<bool> = (0..asks.len()).map(lead_of).collect();
    if !first.contains(&true) || !first.contains(&false) {
        return Ok(None);
    }
    // row PF1438 (the pin's `coupled`, #13757): a round mitred to one that goes first goes
    // first with it, through every pair
    let pairs = mitred_asks(body, plan, asks, budget, cx.stop).map_err(InsertError::Plan)?;
    let mut grew = true;
    while grew {
        grew = false;
        for &(a, b) in &pairs {
            if first.get(a) != first.get(b) {
                for i in [a, b] {
                    if let Some(flag) = first.get_mut(i) {
                        *flag = true;
                    }
                }
                grew = true;
            }
        }
    }
    let (lead, rest): (Vec<usize>, Vec<usize>) =
        (0..asks.len()).partition(|&i| first.get(i).copied().unwrap_or(false));
    if lead.is_empty() || rest.is_empty() {
        return Ok(None);
    }
    let pick = |is: &[usize]| -> Vec<BlendAsk> {
        is.iter().filter_map(|&i| asks.get(i).cloned()).collect()
    };
    // a lead of one open round beside a cylinder whose seam its End may reach takes the seam
    // turn as any single open round does (row PF1972, the pin's `together` pass is its `pass`,
    // `chain_seams::seam_turns_for_open_round`)
    let lead_asks = pick(&lead);
    let first = match crate::seam_pieces::off_open_round(body, &lead_asks, opts, cx) {
        Some((off, turned)) => blend_turned_back(off, &turned, opts, blend_once, cx)?,
        None => blend_once(body, &lead_asks, opts, cx)?,
    };
    // what the lead left of each other asked edge (the pin reads it by the edge's tag)
    let left = |e: EdgeId| left_of(&first.done, e);
    // the asked edges the lead took away whole, carried after (row PF2798)
    let mut swallowed = Vec::new();
    let (mut second, mut places) = (Vec::new(), Vec::new());
    // each edge's turn rule carried to the pieces the lead left of it (row PF1268, the pin's
    // `rest_turns`)
    let mut turns = Vec::new();
    for &i in &rest {
        let Some(a) = asks.get(i) else { continue };
        let mut edges = Vec::new();
        for &e in &a.edges {
            let pieces = left(e);
            if pieces.is_empty() {
                swallowed.push((i, e));
            }
            turns.extend(
                opts.edge_turns
                    .iter()
                    .filter(|t| t.edge == e)
                    .flat_map(|t| pieces.iter().map(|&edge| EdgeTurn { edge, ..*t })),
            );
            edges.extend(pieces);
        }
        if !edges.is_empty() {
            second.push(BlendAsk {
                edges,
                size: a.size.clone(),
                section: a.section,
            });
            places.push(i);
        }
    }
    // each asked edge the lead took away whole, named by a warning (row PF3045)
    let lead_edges: Vec<EdgeId> = lead_asks.iter().flat_map(|a| a.edges.clone()).collect();
    let taken = taken_whole(body, &first.done, &lead_edges, &swallowed);
    // each made face named by its ask in `asks` and the chain of `plan` that ask has
    let chain_of = |ask: usize| plan.chains().iter().position(|c| c.ask() == ask);
    let named = |mut m: MadeFace, places: &[usize]| {
        m.ask = places.get(m.ask).copied().unwrap_or(m.ask);
        m.chain = chain_of(m.ask).unwrap_or(m.chain);
        m
    };
    let Blended {
        done,
        made,
        mut fills,
        ..
    } = first;
    // the faces the lead made, which the second pass meets as one blend's (the pin's `first`)
    let earlier: Vec<FaceId> = made
        .iter()
        .map(|m| m.face)
        .chain(fills.iter().flat_map(|f| f.faces.iter().copied()))
        .collect();
    let mut made: Vec<MadeFace> = made.into_iter().map(|m| named(m, &lead)).collect();
    let (out, changes, work) = if second.is_empty() {
        (done.body, done.changes, done.report.work)
    } else {
        let opts = BlendOptions {
            edge_turns: turns,
            ..opts.clone()
        };
        let then = blend_after(&done.body, &second, &opts, &earlier, cx)?;
        made.extend(then.made.into_iter().map(|m| named(m, &places)));
        fills.extend(then.fills);
        let changes = done.changes.then(then.done.changes, &then.done.body, |o| o);
        (
            then.done.body,
            changes,
            done.report.work + then.done.report.work,
        )
    };
    made.sort_by_key(|m| m.chain);
    let report = reported(&out, budget.used() + work);
    let built = Blended::new(Done::new(out, changes, report), made, fills);
    if swallowed.is_empty() {
        return Ok(Some(built));
    }
    settle_swallowed(body, plan, asks, opts, &swallowed, taken, built, cx).map(Some)
}

/// Row `PF3045` (the owner's 12-12 ruling on a picked edge another round removes: each edge
/// rounded alone, the results intersected; warn where a round contributes nothing): the
/// asked edges `swallowed` (each with its ask's place in `asks`) that an earlier pass of this
/// blend took away whole, settled into `built`, the passes' blend of `body`, as
/// [`BlendOptions::taken_whole`] says. Carried ([`TakenWhole::Carry`], [`carry_swallowed`]),
/// a pick is named by its warning of `taken` ([`taken_whole`]) only where its round alone
/// left no face in the result: it takes nothing from what the passes built, or only what
/// is thinner than the resolution (removed by the Boolean, which names it). Left out
/// ([`TakenWhole::Drop`], the pin's body), every one is named.
///
/// # Errors
///
/// [`carry_swallowed`]'s, under [`TakenWhole::Carry`].
#[allow(clippy::too_many_arguments)]
fn settle_swallowed(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    swallowed: &[(usize, EdgeId)],
    taken: Vec<Warning>,
    built: Blended,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let (mut out, named) = match opts.taken_whole {
        TakenWhole::Carry => {
            let (out, empty) = carry_swallowed(body, plan, asks, opts, swallowed, built, cx)?;
            let named: Vec<Warning> = taken
                .into_iter()
                .filter(|w| matches!(w.entity, Entity::Edge(e) if empty.contains(&e)))
                .collect();
            (out, named)
        }
        TakenWhole::Drop => (built, taken),
    };
    let warnings = &mut out.done.report.warnings;
    warnings.extend(named);
    warnings.sort();
    warnings.dedup();
    Ok(out)
}

/// Row `PF3045`: a warning for each asked edge of `swallowed` (with its ask's place) that the
/// lead pass `first` of `body` took away whole, [`NotHonoured::TakenByRound`] naming the
/// first of `lead` (the lead's asked edges, in ask order) that shares with it a face of
/// `body` the lead took away whole.
fn taken_whole(
    body: &Brep,
    first: &Done<NoItems>,
    lead: &[EdgeId],
    swallowed: &[(usize, EdgeId)],
) -> Vec<Warning> {
    let faces_of = |e: EdgeId| -> Vec<FaceId> {
        body.edge(e)
            .map_or_default(|x| x.fins().map(|f| f.face).collect())
    };
    swallowed
        .iter()
        .map(|&(_, edge)| {
            let gone: Vec<FaceId> = faces_of(edge)
                .into_iter()
                .filter(|&f| first.body.face(f).is_none())
                .collect();
            let by = lead
                .iter()
                .copied()
                .find(|&l| faces_of(l).iter().any(|f| gone.contains(f)));
            Warning {
                entity: Entity::Edge(edge),
                kind: WarningKind::PickNotHonoured {
                    why: NotHonoured::TakenByRound { by },
                },
            }
        })
        .collect()
}

/// Row `PF2798` (docs/07 §12, the owner's selection-intent ruling, which generalises
/// `PF2689`): the asked edges `swallowed`, each with its ask's place in `asks`, that an
/// earlier pass of this blend took away whole, carried into `built`, the passes' blend of
/// `body`. Each one's round alone on `body` (its ask's size and section, its turn rule),
/// `alone`, takes away the region `body − alone`; the carry takes that region from what the
/// passes built: `built − (body − alone)`. Where every round of `plan` is convex the passes
/// lie in `body`, and that is `built ∩ alone`, the `A ∩ B` the one-pass blend builds wherever
/// it builds the joint round (`tests/short_edge_mitre.rs`, ruling `PF2689`), which a round of
/// the successor edge in place of the asked one is not (it takes away more); that one
/// Boolean is then taken. With a concave round in `plan` the passes add material outside
/// `body`, which `∩ alone` would cut away and `− (body − alone)` keeps: the region is
/// first built and then taken away (two Booleans). The carried round's faces are named by
/// its ask and that ask's chain in `plan`; the faces the passes made are carried through.
///
/// Also gives the swallowed edges whose round left no face in the result (row `PF3045`).
///
/// Not a retry: the passes' body is kept, and each carried round is added work decided by
/// what the passes took away. The route (one Boolean or two) is chosen up front from the
/// plan's bends.
///
/// # Errors
///
/// [`InsertError::Swallowed`] naming the first edge not carried: [`SwallowedWhy::Adds`]
/// where the edge's own round is concave (it adds material, which no region taken away
/// carries) or where the region its round takes away meets a face a concave round of the
/// passes made (the material that round added rests on what the carry takes away; reading
/// either first is not the joint request); the edge's round alone refused; or a Boolean not
/// finished. A budget spent or a stop as such.
fn carry_swallowed(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    swallowed: &[(usize, EdgeId)],
    built: Blended,
    cx: &mut Cx<'_>,
) -> Result<(Blended, Vec<EdgeId>), InsertError> {
    // the swallowed edges whose round left no face in the result (row PF3045)
    let mut empty = Vec::new();
    let refuse = |edge: EdgeId, why: SwallowedWhy| InsertError::Swallowed {
        edge,
        cause: Box::new(why),
    };
    let convex = plan.chains().iter().all(|c| c.bend() == Bend::Convex);
    let chain_of = |ask: usize| plan.chains().iter().position(|c| c.ask() == ask);
    let concave_chain = |c: usize| {
        plan.chains()
            .get(c)
            .is_some_and(|c| c.bend() == Bend::Concave)
    };
    let Blended {
        done,
        mut made,
        mut fills,
    } = built;
    let (mut at, mut changes, mut work) = (done.body, done.changes, done.report.work);
    let tool = scx_brep::Operand::from_raw(1);
    for &(i, edge) in swallowed {
        let Some(a) = asks.get(i) else { continue };
        if corner::bend_of(plan, edge) == Some(Bend::Concave) {
            return Err(refuse(edge, SwallowedWhy::Adds));
        }
        let one = [BlendAsk {
            edges: vec![edge],
            size: a.size.clone(),
            section: a.section,
        }];
        let rules = BlendOptions {
            edge_turns: opts
                .edge_turns
                .iter()
                .filter(|t| t.edge == edge)
                .copied()
                .collect(),
            ..opts.clone()
        };
        // perf: one more blend and one Boolean per swallowed edge (two with a concave round
        // in the plan), where main dropped the edge (PF2798): the 20 mm cube's R21 with two
        // R5 uprights costs 149.2M instructions:u for the op, main's drop 66.3M (2.25x), the
        // pin's drop 150.1M (0.99x); ib-review-1's F1 (a concave boss root beside, two
        // Booleans) 124.0M, main's drop 62.7M (1.98x)
        let alone = match blend_once(body, &one, &rules, cx) {
            Ok(b) => b,
            Err(e @ (InsertError::Stopped | InsertError::Exhausted(_))) => return Err(e),
            Err(e) => return Err(refuse(edge, SwallowedWhy::Alone(e))),
        };
        // the tool of the cut and, for each of its entities, the round alone's entity it came
        // from (`Operand(tool, e)`) or the body asked's (`Face(f)` and the like)
        let region = if convex {
            None
        } else {
            let r = boolean(body, &alone.done.body, BooleanOp::Subtract, cx)
                .map_err(|e| refuse(edge, SwallowedWhy::Boolean(e)))?;
            work += r.report.work;
            Some(r)
        };
        let cut = match &region {
            None => boolean(&at, &alone.done.body, BooleanOp::Intersect, cx),
            Some(r) => boolean(&at, &r.body, BooleanOp::Subtract, cx),
        }
        .map_err(|e| refuse(edge, SwallowedWhy::Boolean(e)))?;
        work += alone.done.report.work + cut.report.work;
        // what a tool entity stands for, over the round alone's entities and the body asked's
        let via = |e: Entity| -> Vec<Origin> {
            let Some(r) = &region else {
                return vec![Origin::Operand(tool, e)];
            };
            let created = match e {
                Entity::Face(x) => r.changes.faces.origins(x),
                Entity::Edge(x) => r.changes.edges.origins(x),
                Entity::Vertex(x) => r.changes.vertices.origins(x),
                _ => None,
            };
            match created {
                Some(os) => os
                    .iter()
                    .map(|o| match *o {
                        Origin::Operand(op, x) if op.raw() == 1 => Origin::Operand(tool, x),
                        Origin::Operand(..) => Origin::Free,
                        o => o,
                    })
                    .collect(),
                None => vec![match e {
                    Entity::Face(x) => Origin::Face(x),
                    Entity::Edge(x) => Origin::Edge(x),
                    Entity::Vertex(x) => Origin::Vertex(x),
                    _ => Origin::Free,
                }],
            }
        };
        // the region the carried round takes away meets material a concave round of the
        // passes added: a face of the body asked that bounds the region comes out as a face
        // of the cut (the region opened into that material, which lies outside the body
        // asked), or a face that round made is reached
        let opened = region.is_some()
            && cut.changes.faces.created.iter().any(|(p, os)| {
                cut.body.face(*p).is_some()
                    && os.iter().any(|o| match *o {
                        Origin::Operand(op, x) if op.raw() == 1 => {
                            via(x).iter().any(|v| !matches!(v, Origin::Operand(..)))
                        }
                        _ => false,
                    })
            });
        let reached = |f: FaceId| -> bool {
            let c = &cut.changes;
            let face_hit = c.faces.removed.contains(&f)
                || c.faces.touch(f).is_some()
                || c.faces.split_of(f).is_some()
                || c.faces
                    .created
                    .iter()
                    .any(|(_, os)| os.contains(Origin::Face(f)));
            face_hit
                || at.face(f).is_some_and(|x| {
                    x.loops().flat_map(scx_brep::Loop::uses).any(|u| {
                        let g = u.edge().id();
                        c.edges.removed.contains(&g)
                            || c.edges.touch(g).is_some()
                            || c.edges.split_of(g).is_some()
                    })
                })
        };
        if opened
            || made
                .iter()
                .any(|m| concave_chain(m.chain) && reached(m.face))
        {
            return Err(refuse(edge, SwallowedWhy::Adds));
        }
        // the pieces of a face of the round alone, in the cut
        let pieces = |f: FaceId| -> Vec<FaceId> {
            cut.changes
                .faces
                .created
                .iter()
                .filter(|(p, os)| {
                    cut.body.face(*p).is_some()
                        && os.iter().any(|o| match *o {
                            Origin::Operand(op, x) if op.raw() == 1 => {
                                via(x).contains(&Origin::Operand(tool, Entity::Face(f)))
                            }
                            _ => false,
                        })
                })
                .map(|(p, _)| *p)
                .collect()
        };
        let mut carried: Vec<MadeFace> = Vec::new();
        for m in &alone.made {
            for face in pieces(m.face) {
                carried.push(MadeFace {
                    face,
                    edge,
                    chain: chain_of(i).unwrap_or(m.chain),
                    ask: i,
                    blend: m.blend.clone(),
                });
            }
        }
        let mut carried_fills = alone.fills.clone();
        for fill in &mut carried_fills {
            fill.faces = fill.faces.iter().flat_map(|&f| pieces(f)).collect();
        }
        // the round alone's and the body asked's entities stand for the body's they came
        // from, where the passes left them
        let live = |x: &Origin| -> Origin {
            let here = match *x {
                Origin::Face(f) => at.face(f).is_some(),
                Origin::Edge(g) => at.edge(g).is_some(),
                Origin::Vertex(v) => at.vertex(v).is_some(),
                _ => false,
            };
            if here { *x } else { Origin::Free }
        };
        let of_alone = |e: Entity| -> Vec<Origin> {
            let created = match e {
                Entity::Face(x) => alone.done.changes.faces.origins(x),
                Entity::Edge(x) => alone.done.changes.edges.origins(x),
                Entity::Vertex(x) => alone.done.changes.vertices.origins(x),
                _ => None,
            };
            match created {
                Some(os) => os.iter().map(live).collect(),
                None => vec![live(&match e {
                    Entity::Face(x) => Origin::Face(x),
                    Entity::Edge(x) => Origin::Edge(x),
                    Entity::Vertex(x) => Origin::Vertex(x),
                    _ => Origin::Free,
                })],
            }
        };
        let of_tool = |e: Entity| -> Vec<Origin> {
            via(e)
                .iter()
                .flat_map(|o| match *o {
                    Origin::Operand(_, x) => of_alone(x),
                    o => vec![live(&o)],
                })
                .collect()
        };
        let mapped = crate::keep_features::operand_origins(cut.changes.clone(), of_tool);
        crate::keep_features::carry_made(&mut made, &mut fills, &mapped, &cut.body);
        if carried.is_empty() {
            empty.push(edge);
        }
        made.extend(carried);
        fills.extend(carried_fills);
        changes = changes.then(mapped, &cut.body, |o| o);
        at = cut.body;
    }
    made.sort_by_key(|m| m.chain);
    let report = reported(&at, work);
    Ok((
        Blended::new(Done::new(at, changes, report), made, fills),
        empty,
    ))
}

/// What a first pass `done` left of the edge `e` of the body it was run on: the edge itself
/// where it lives on, and the edges cut from it (the pin reads them by the edge's tag).
fn left_of(done: &Done<NoItems>, e: EdgeId) -> Vec<EdgeId> {
    let out = &done.body;
    let mut pieces: Vec<EdgeId> = out.edge(e).map(|_| e).into_iter().collect();
    pieces.extend(
        done.changes
            .edges
            .created
            .iter()
            .filter(|(p, os)| os.contains(Origin::Edge(e)) && out.edge(*p).is_some())
            .map(|(p, _)| *p),
    );
    pieces
}

/// Row `PF2160`, the pin's `mixed_saddle_passes` (solidcore-ops `blend.rs`, #26824): where
/// `plan` has saddle corners ([`corner::saddle::saddle`]), the odd rounds go first, on
/// `body`; then what that pass left of every other asked edge, with the tangent arc it left
/// at each saddle corner added to the pair's ask ([`saddle_arc`]), on that body, each edge's
/// sizes, section and turn rule kept. The arc's faces are named by the pair edge it runs on
/// from. `None` where no corner is one.
///
/// # Errors
///
/// Either pass's refusal, as [`blend_once`] gives it; [`InsertError::Full`] where a saddle
/// corner's pair keeps no piece or its arc is not found after a first pass that built, which
/// the corner's own proofs rule out (scx's defect, not a refusal of the input).
fn saddle_first(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Blended>, InsertError> {
    let Some(saddle) = corner::saddle::saddle(body, plan, asks) else {
        return Ok(None);
    };
    // the asks split by edge: the odd edges first, each part keeping its ask's size and section
    let part = |odd: bool| -> (Vec<BlendAsk>, Vec<usize>) {
        let mut out = Vec::new();
        let mut places = Vec::new();
        for (i, a) in asks.iter().enumerate() {
            let edges: Vec<EdgeId> = a
                .edges
                .iter()
                .copied()
                .filter(|e| saddle.first.contains(e) == odd)
                .collect();
            if !edges.is_empty() {
                out.push(BlendAsk {
                    edges,
                    size: a.size.clone(),
                    section: a.section,
                });
                places.push(i);
            }
        }
        (out, places)
    };
    let (lead, lead_places) = part(true);
    let (rest, rest_places) = part(false);
    let first = blend_once(body, &lead, opts, cx)?;
    // the asked edges the odd rounds took away whole, carried after (row PF2798)
    let mut swallowed = Vec::new();
    let (mut second, mut places, mut turns) = (Vec::new(), Vec::new(), Vec::new());
    for (a, &i) in rest.iter().zip(&rest_places) {
        let mut edges = Vec::new();
        for &e in &a.edges {
            let pieces = left_of(&first.done, e);
            if pieces.is_empty() {
                swallowed.push((i, e));
            }
            turns.extend(
                opts.edge_turns
                    .iter()
                    .filter(|t| t.edge == e)
                    .flat_map(|t| pieces.iter().map(|&edge| EdgeTurn { edge, ..*t })),
            );
            edges.extend(pieces);
        }
        if !edges.is_empty() {
            second.push(BlendAsk {
                edges,
                size: a.size.clone(),
                section: a.section,
            });
            places.push(i);
        }
    }
    // each asked edge the odd rounds took away whole, named by a warning (row PF3045)
    let lead_edges: Vec<EdgeId> = lead.iter().flat_map(|a| a.edges.clone()).collect();
    let taken = taken_whole(body, &first.done, &lead_edges, &swallowed);
    // the arcs the first pass left, each joining the pieces of one corner's pair along the
    // pair's shared face (the pin's `prepare_second_pass` and `find_arc_chain`)
    let mut bridged: Vec<(EdgeId, EdgeId)> = Vec::new();
    if !second.is_empty() {
        let at = &first.done.body;
        let made_faces: Vec<FaceId> = first.made.iter().map(MadeFace::face).collect();
        for c in &saddle.corners {
            let pieces = c.pair.map(|e| left_of(&first.done, e));
            let arcs = saddle_arc(at, &made_faces, &pieces);
            // Neither can happen once the first pass built (the pin's `NoRoom` here is never
            // reached by geometry): the odd edge is a line square to the shared plane, so its
            // round of radius R meets that plane in a circle arc from wall to wall, tangent to
            // both, at R cot(theta) from the vertex along each pair edge; the corner was taken
            // only where both pair edges outrun that setback (and every other corner's on them)
            // by ten tolerances, so each keeps a piece ending on the arc. A miss is scx's own
            // defect, hence `Full`, not a room refusal.
            let Some(ask) = second
                .iter()
                .position(|a| pieces[0].iter().any(|e| a.edges.contains(e)))
            else {
                return Err(InsertError::Full);
            };
            if arcs.is_empty() {
                return Err(InsertError::Full);
            }
            for arc in arcs {
                if bridged.iter().any(|&(a, _)| a == arc) {
                    continue;
                }
                if let Some(a) = second.get_mut(ask) {
                    a.edges.push(arc);
                }
                turns.extend(
                    opts.edge_turns
                        .iter()
                        .filter(|t| t.edge == c.pair[0])
                        .map(|t| EdgeTurn {
                            edge: arc,
                            vertex: None,
                            ..*t
                        }),
                );
                bridged.push((arc, c.pair[0]));
            }
        }
    }
    let chain_of = |ask: usize| plan.chains().iter().position(|c| c.ask() == ask);
    let named = |mut m: MadeFace, places: &[usize]| {
        m.ask = places.get(m.ask).copied().unwrap_or(m.ask);
        m.chain = chain_of(m.ask).unwrap_or(m.chain);
        m
    };
    let Blended {
        done,
        made,
        mut fills,
    } = first;
    let mut made: Vec<MadeFace> = made.into_iter().map(|m| named(m, &lead_places)).collect();
    let (out, changes, work) = if second.is_empty() {
        (done.body, done.changes, done.report.work)
    } else {
        let opts = BlendOptions {
            edge_turns: turns,
            ..opts.clone()
        };
        let then = blend_once(&done.body, &second, &opts, cx)?;
        made.extend(then.made.into_iter().map(|mut m| {
            if let Some(&(_, asked)) = bridged.iter().find(|(arc, _)| *arc == m.edge) {
                m.edge = asked;
            }
            named(m, &places)
        }));
        fills.extend(then.fills);
        let changes = done.changes.then(then.done.changes, &then.done.body, |o| o);
        (
            then.done.body,
            changes,
            done.report.work + then.done.report.work,
        )
    };
    made.sort_by_key(|m| m.chain);
    let report = reported(&out, budget.used() + work);
    let built = Blended::new(Done::new(out, changes, report), made, fills);
    if swallowed.is_empty() {
        return Ok(Some(built));
    }
    settle_swallowed(body, plan, asks, opts, &swallowed, taken, built, cx).map(Some)
}

/// The edges of `at` (a saddle's first pass) that join the pieces `pieces` of a saddle
/// corner's pair along the face they share (the pin's `find_arc_chain`): edges between a face
/// the first pass made (`made`) and a face both pairs' pieces bound, from a vertex of the
/// first pair's pieces to one of the second's. One edge where one does (the arc), else the
/// shortest run of them (an arc split by a seam), by a breadth-first walk over those edges;
/// empty where none joins them.
fn saddle_arc(at: &Brep, made: &[FaceId], pieces: &[Vec<EdgeId>; 2]) -> Vec<EdgeId> {
    let faces_of = |ps: &[EdgeId]| -> Vec<FaceId> {
        ps.iter()
            .filter_map(|&e| at.edge(e))
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect()
    };
    let ends_of = |ps: &[EdgeId]| -> Vec<VertexId> {
        ps.iter()
            .filter_map(|&e| at.edge(e))
            .flat_map(scx_brep::Edge::ends)
            .collect()
    };
    let [pa, pb] = pieces;
    let fb = faces_of(pb);
    let shared: Vec<FaceId> = faces_of(pa)
        .into_iter()
        .filter(|f| fb.contains(f))
        .collect();
    let (starts, targets) = (ends_of(pa), ends_of(pb));
    let arcs: Vec<(EdgeId, VertexId, VertexId)> = at
        .edges()
        .filter(|e| !pa.contains(&e.id()) && !pb.contains(&e.id()))
        .filter_map(|e| {
            let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            let &[f0, f1] = fins.as_slice() else {
                return None;
            };
            let on = (made.contains(&f0) && shared.contains(&f1))
                || (made.contains(&f1) && shared.contains(&f0));
            let [u, v] = e.ends();
            (on && u != v).then_some((e.id(), u, v))
        })
        .collect();
    if let Some(&(e, _, _)) = arcs.iter().find(|&&(_, u, v)| {
        (starts.contains(&u) && targets.contains(&v))
            || (starts.contains(&v) && targets.contains(&u))
    }) {
        return vec![e];
    }
    // an arc in pieces: breadth first from the first pair's ends
    let mut seen: Vec<(VertexId, Option<(usize, EdgeId)>)> = Vec::new();
    for &s in &starts {
        if !seen.iter().any(|(v, _)| *v == s) {
            seen.push((s, None));
        }
    }
    let mut head = 0;
    while let Some(&(cur, from)) = seen.get(head) {
        if from.is_some() && targets.contains(&cur) {
            let mut path = Vec::new();
            let mut node = head;
            while let Some(&(_, Some((prev, e)))) = seen.get(node) {
                path.push(e);
                node = prev;
            }
            path.reverse();
            return path;
        }
        for &(e, u, v) in &arcs {
            let next = if u == cur {
                v
            } else if v == cur {
                u
            } else {
                continue;
            };
            if !seen.iter().any(|(x, _)| *x == next) {
                seen.push((next, Some((head, e))));
            }
        }
        head += 1;
    }
    Vec::new()
}

/// The pairs of asks (their indices in `asks`) whose rounds are mitred at a face's concave
/// corner: the fork's mitred pairs (tangency-labs/smlib `9ba2b12`, the pin's `mitred_edges`, an
/// Nx2 corner whose `IsMitre` is set by the mixed-convexity mitre, WR-642). Here a
/// [`CornerKind::Turn`] of two asks at a vertex of three edges whose third edge is sharp and
/// bends the other way from the two rounds, read from the plan before anything is built. The
/// pin sets `IsMitre` only there (`FilletCorner` topology, `total == 3` with
/// `mixed_convexity`): a turn at a vertex of four or more edges is two rounds mitred on one
/// fillet-by-fillet edge, not paired (row `PF1271`, slice 3).
///
/// Not the pin's: the pin's `overflow_end_pairs` (an overflowing round's end section running off its end face past a
/// side run's far vertex, paired with the asked edge there on the rail's face), which the pin
/// reads from its classified rails and scx finds only once the ends are built
/// ([`crate::end_fits`]). It is row `PF1438`'s rest.
///
/// # Errors
///
/// [`crate::plan::character`]'s, reading a sharp edge.
fn mitred_asks(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(usize, usize)>, PlanError> {
    let mut pairs = Vec::new();
    for c in plan.corners() {
        let (CornerKind::Turn, [a, b]) = (c.kind(), c.blended()) else {
            continue;
        };
        let (Some(pa), Some(pb)) = (corner::planned_of(plan, *a), corner::planned_of(plan, *b))
        else {
            continue;
        };
        // the pin's mitre: a vertex of three edges, the third bending the other way
        if pa.ask() == pb.ask() || pa.bend() != pb.bend() || c.others().len() != 1 {
            continue;
        }
        let size = asks.get(pa.ask()).map_or(0.0, |x| x.size.scale().mm());
        let mut sharp = 0;
        let mut mixed = true;
        for &o in c.others() {
            match crate::plan::character(body, o, size, budget, stop)? {
                crate::plan::Character::Smooth => {}
                crate::plan::Character::Sharp(bend) => {
                    sharp += 1;
                    mixed &= bend != pa.bend();
                }
            }
        }
        if mixed && sharp > 0 {
            pairs.push((pa.ask(), pb.ask()));
        }
    }
    Ok(pairs)
}

/// `asks` blended on `edited`, which `first` made of the body they were asked on, with the
/// changes of both. The edited body's edges are its own, so its trace chooses afresh.
fn on_edited(
    edited: &Brep,
    first: Changes,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
    budget: &Budget,
) -> Result<Blended, InsertError> {
    let Blended { done, made, fills } = blend_once(edited, asks, opts, cx)?;
    let changes = first.then(done.changes, &done.body, |o| o);
    let report = reported(&done.body, budget.used() + done.report.work);
    Ok(Blended::new(
        Done::new(done.body, changes, report),
        made,
        fills,
    ))
}

/// [`blend_once`]'s `plan` through its `routes`: one pass, or at a Mixed corner the concave
/// rounds' and then the convex ones'.
#[allow(clippy::too_many_arguments)]
fn passes(
    body: &Brep,
    plan: &Plan,
    routes: &[(VertexId, CornerRoute)],
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Blended, InsertError> {
    let tolerance = cx.doc.resolution().approx();
    if !routes
        .iter()
        .any(|(_, r)| *r == CornerRoute::Built(CornerEvent::Mixed))
    {
        // where the run-out plan's notes begin: settled on whichever result follows it
        let mark = cx.scratch.owed_mark();
        // row BL23, PF1204: a rail leaving past its planar end face that the first route
        // would refuse runs out at the end face instead (row BL35's end), decided before
        // anything is built ([`runs_out_first`]); a blend that route builds keeps its route.
        // Where the run-out plan's corners are Mixed (taken apart below, not here), the plan
        // as made answers.
        // perf: the decision reads the leave's rounds and end cuts once more, and a plan that
        // runs out is made twice (PF1204)
        let ran_out = if runs_out_first(body, plan, asks, routes, opts, budget, cx)? {
            let plan = crate::plan::plan_run_out(body, asks, tolerance, plan, budget, cx.stop)
                .map_err(InsertError::Plan)?;
            let routes = route(body, &plan, asks, opts);
            (!routes
                .iter()
                .any(|(_, r)| *r == CornerRoute::Built(CornerEvent::Mixed)))
            .then_some((plan, routes))
        } else {
            None
        };
        // whether the blend was planned again with its leaves run out, whose chains `plan`
        // does not hold
        let replanned = ran_out.is_some();
        let tried = match &ran_out {
            Some((plan, routes)) => once(body, plan, asks, routes, opts, budget, cx),
            None => once(body, plan, asks, routes, opts, budget, cx),
        };
        let (out, changes, made, fills) = match tried {
            // row BL63c: a round off its face from the start whose links are not lines
            // between planes is traced past its face and cut at the creases on sampled
            // sections; a plan the trim does not take keeps the refusal
            Err(e) if off_not_line(body, plan, asks, &e) => {
                match trimmed(body, asks, tolerance, budget, cx)? {
                    Some(made) => made,
                    None => return Err(e),
                }
            }
            Err(e) => {
                // row BL63d: the same round with other chains apart from it: they are blended
                // first, then the round is trimmed on that body
                if let Some(off) = off_among(body, plan, asks, &e) {
                    return match others_then_trimmed(body, plan, asks, off, opts, cx, budget)? {
                        Some(b) => Ok(settled(b, cx, mark)),
                        None => Err(e),
                    };
                }
                // row PF835: a round that runs out at an end face that is a plane written as
                // NURBS, or whose cut by it is not traced, is blended with the walls at its
                // edge's ends on their planes
                if let InsertError::Geom {
                    cause: GeomError::RunOut { edge, face } | GeomError::RibTrace { edge, face, .. },
                    ..
                } = &e
                    && let Some((vertex, with)) =
                        crate::flat::run_out_flats(body, *edge, *face, budget, cx)?
                    && let Some(done) = flattened(body, asks, vertex, &with, opts, budget, cx)?
                {
                    return Ok(settled(done, cx, mark));
                }
                // the pin's `end_passing_over_end_face` (#19454), once nothing else built the
                // chain: refused as too large where one of its Ends passes over its end face
                return Err(match e {
                    InsertError::Geom { chain, cause } if !replanned => InsertError::Geom {
                        chain,
                        cause: crate::geom::passes_over(body, plan, chain, cause, budget, cx.stop),
                    },
                    e => e,
                });
            }
            Ok(made) => made,
        };
        let mut out = out;
        let _ = record_owed(&mut out, cx.scratch, mark);
        return Ok(Blended::new(
            {
                let report = reported(&out, budget.used());
                Done::new(out, changes, report)
            },
            made,
            fills,
        ));
    }
    // the pin's Mixed corner of rounds (row PT15f, pin #22151) is refused before either
    // pass traces, as the pin refuses it before it builds either round
    for corner in plan.corners() {
        let at = corner.vertex();
        if routes
            .iter()
            .any(|(v, r)| *v == at && *r == CornerRoute::Built(CornerEvent::Mixed))
            && let Some(ring) =
                corner::mixed_rounds(body, plan, asks, corner, tolerance.mm(), budget, cx.stop)?
                    .noted(cx)
        {
            return Err(InsertError::MixedRounds {
                vertex: at,
                edges: [ring.convex, ring.concave],
                rolled: None,
            });
        }
    }
    // a convex and a concave round at a vertex of four edges that is not the pin's Mixed
    // corner (above) is refused, as the pin's `FilletCorner::create` refuses it
    // (`MIXED_CORNER_OF_FOUR_EDGES`, #10876): on their common face the convex round lies in
    // the material and the concave one outside it, so they have no crossing to mitre on, at
    // any size. Decided from the plan's topology and convexities before either pass; the
    // Roll-overs among them (the ledge, row PF901) were tried before this
    for corner in plan.corners() {
        let at = corner.vertex();
        if routes
            .iter()
            .any(|(v, r)| *v == at && *r == CornerRoute::Built(CornerEvent::Mixed))
            && let Some(edges) = corner::mixed_of_four_edges(plan, asks, corner)
        {
            return Err(InsertError::MixedOfFourEdges {
                vertex: at,
                edges,
                rolled: None,
            });
        }
    }
    // the pin's concave N x N corner (`SmFilletCorner::Create`'s `ConcaveNByN`, row PF1712):
    // where every Mixed corner is one whose two alike rounds are concave, the pin blends
    // every round in its one call and fills each such corner with its patch; chosen up front
    // from the plan, never after a refusal. Also two convex rounds about a concave chamfer
    // (row PF2421), or of two radii about a concave round (row PF2424). A Mixed corner that is not the pin's
    // concave N x N corner (`one_pass` gives `None`) keeps BL11's passes, where BL32 wraps
    // the convex round around the concave one (its closed-form truth)
    if (concave_pair_corners(plan, routes)
        || chamfered_concave_corners(plan, asks, routes)
        || rounded_k_corners(plan, asks, routes))
        && let Some(routes) = one_pass(plan, asks, routes)
    {
        let (out, changes, made, fills) = once(body, plan, asks, &routes, opts, budget, cx)?;
        return Ok(Blended::new(
            {
                let report = reported(&out, budget.used());
                Done::new(out, changes, report)
            },
            made,
            fills,
        ));
    }
    // a mixed corner (row BL11): the concave rounds first, then the convex ones on that
    // body, so each pass's corners are of one convexity; the edges kept their ids
    let (concave, convex) = split_by_bend(plan, asks);
    let mut passes = Vec::with_capacity(2);
    let mut bridged: Vec<(EdgeId, EdgeId)> = Vec::new();
    // the 3x2 corners split across the passes (row PF2005): the asked vertex's point and
    // the corner's two rounds
    let mut split_3x2: Vec<(Point3, [EdgeId; 2])> = Vec::new();
    let mut at = body.clone();
    for part in [concave, convex] {
        if part.is_empty() {
            continue;
        }
        let mut part = part;
        let mut p =
            crate::plan::plan(&at, &part, tolerance, budget, cx.stop).map_err(InsertError::Plan)?;
        // the concave rounds' tangent arcs that join two convex chains of one ask (row BL32)
        let found = wraps(body, &p, &part);
        if !found.is_empty() {
            // row PT67f: a link the wrap's rib cannot take is refused before the pass is drawn
            if let Some(vertex) = off_section(&at, &part, &found, tolerance.mm()) {
                // the pin blends every round in one pass, each such corner its concave
                // N x N corner (row PT67g'a); a Mixed corner of another kind stays refused
                let routes =
                    one_pass(plan, asks, routes).ok_or(InsertError::WrapSeam { vertex })?;
                let (out, changes, made, fills) =
                    once(body, plan, asks, &routes, opts, budget, cx)?;
                return Ok(Blended::new(
                    {
                        let report = reported(&out, budget.used());
                        Done::new(out, changes, report)
                    },
                    made,
                    fills,
                ));
            }
            for &(ask, arc, asked) in &found {
                if let Some(a) = part.get_mut(ask) {
                    a.edges.push(arc);
                }
                bridged.push((arc, asked));
            }
            p = crate::plan::plan(&at, &part, tolerance, budget, cx.stop)
                .map_err(InsertError::Plan)?;
        }
        // row PF2005: a 3x2 corner of the asked plan whose two rounds this split puts in
        // different passes: built by the second pass on the first pass's round where
        // `splits_buildable` takes its shape, else refused before the first pass is drawn
        // (decided from the routes and the asked body, never after a pass)
        if passes.is_empty() {
            for (vertex, edges) in routes.iter().filter_map(|(v, r)| match r {
                CornerRoute::ThreeTwo { edges } => Some((*v, *edges)),
                _ => None,
            }) {
                let solve = |cause| match cause {
                    CornerError::Exhausted(x) => InsertError::Exhausted(x),
                    CornerError::Stopped => InsertError::Stopped,
                    cause => InsertError::CornerSolve { vertex, cause },
                };
                if !crate::mixed::three_two::splits_buildable(
                    body, plan, vertex, edges, budget, cx.stop,
                )
                .map_err(solve)?
                {
                    return Err(InsertError::CornerSolve {
                        vertex,
                        cause: CornerError::Mixed(crate::mixed::MixedError::ThreeTwo {
                            step: crate::mixed::ThreeTwoStep::SplitAcrossPasses { edges },
                        }),
                    });
                }
                let vp = body
                    .vertex(vertex)
                    .map(scx_brep::Vertex::point)
                    .ok_or(InsertError::Full)?;
                split_3x2.push((vp, edges));
            }
        } else {
            // the second pass: each split corner's convex round now ends on the first
            // pass's concave round, at its end nearest the corner's vertex
            for &(vp, edges) in &split_3x2 {
                if let Some(w) = on_first_round(&at, &p, vp, edges) {
                    p.end_on_round(w.0, w.1);
                }
            }
        }
        let r = route(&at, &p, &part, opts);
        if let Some((vertex, _)) = r
            .iter()
            .find(|(_, r)| *r == CornerRoute::Built(CornerEvent::Mixed))
        {
            return Err(InsertError::ViaSetback {
                vertex: *vertex,
                event: CornerEvent::Mixed,
                why: SetbackWhy::MixedConvexity,
            });
        }
        let (out, changes, made, fills) = once(&at, &p, &part, &r, opts, budget, cx)?;
        at = out;
        passes.push((changes, made, fills));
    }
    let mut made = Vec::new();
    let mut fills = Vec::new();
    let mut changes: Option<Changes> = None;
    for (c, m, f) in passes {
        changes = Some(match changes {
            None => c,
            Some(first) => first.then(c, &at, |o| o),
        });
        made.extend(m);
        fills.extend(f);
    }
    let changes = changes.ok_or(InsertError::Full)?;
    // name each face by the chain and the ask of the one plan the caller asked
    for m in &mut made {
        // a wrapped arc is named by the asked edge it runs on from
        let edge = bridged
            .iter()
            .find(|(arc, _)| *arc == m.edge)
            .map_or(m.edge, |&(_, asked)| asked);
        if let Some((chain, c)) = plan
            .chains()
            .iter()
            .enumerate()
            .find(|(_, c)| c.chain().links().iter().any(|l| l.edge() == edge))
        {
            m.chain = chain;
            m.ask = c.ask();
        }
    }
    made.sort_by_key(|m| m.chain);
    Ok(Blended::new(
        {
            let report = reported(&at, budget.used());
            Done::new(at, changes, report)
        },
        made,
        fills,
    ))
}

/// The second pass's end of a 3x2 corner split across the mixed passes (row `PF2005`): the
/// vertex of the corner's round asked in this pass `plan` (on `body`, the first pass's
/// result) nearest `vp`, the asked corner's point, with the face there of the other round
/// (the first pass's), where the plan ends that round there at a smooth vertex.
fn on_first_round(
    body: &Brep,
    plan: &Plan,
    vp: Point3,
    edges: [EdgeId; 2],
) -> Option<(VertexId, FaceId)> {
    let asked = |e: EdgeId| {
        plan.chains()
            .iter()
            .any(|c| c.chain().links().iter().any(|l| l.edge() == e))
    };
    let (this, first) = match edges.map(asked) {
        [true, false] => (edges[0], edges[1]),
        [false, true] => (edges[1], edges[0]),
        _ => return None,
    };
    let e = body.edge(this)?;
    let w = e
        .ends()
        .into_iter()
        .filter_map(|v| Some((v, (body.vertex(v)?.point() - vp).length())))
        .min_by(|a, b| a.1.total_cmp(&b.1))?
        .0;
    let corner = plan.corner(w)?;
    if !matches!(corner.kind(), CornerKind::End(EndKind::AtSmooth { .. })) {
        return None;
    }
    // the first pass's round: the face at w on neither of this round's faces, made from the
    // first round's edge
    let own: Vec<FaceId> = e.fins().map(|f| f.face).collect();
    let _ = first;
    let mut round = None;
    for &x in corner.others() {
        for f in body.edge(x)?.fins() {
            if !own.contains(&f.face) {
                round = Some(f.face);
            }
        }
    }
    Some((w, round?))
}

/// `b` with the notes made since `mark` (a run-out plan's, PF1204) settled on its body, its report's
/// warnings read again where any was. Costs nothing where none was made.
fn settled(b: Blended, cx: &mut Cx<'_>, mark: scx_brep::op::OwedMark) -> Blended {
    let Blended { done, made, fills } = b;
    let (mut body, changes, report) = (done.body, done.changes, done.report);
    let report = match record_owed(&mut body, cx.scratch, mark) {
        Some(_) => reported(&body, report.work),
        None => report,
    };
    Blended::new(Done::new(body, changes, report), made, fills)
}

/// A blend's report of `work` units: a warning for each entity of `body` that is Sampled
/// (04 §1, 12-01), naming its owed proof and so the pin method it was built by.
pub(crate) fn reported(body: &Brep, work: u64) -> Report<NoItems> {
    Report::new(sampled_warnings(body), Vec::new(), Vec::new(), work)
}

/// The edges the concave pass made (absent from `body`) that the convex pass's `plan` of
/// `asks` runs on into at both ends ([`EndKind::AtSmooth`]) from chains of one size and
/// section: the tangent arc a concave round leaves on an end face between two convex rounds
/// it joins (row `BL32`). Each is `(ask, arc, the asked edge at one of its ends)`, at most
/// once.
///
/// Blending the convex rounds one after another around the concave one wraps the round
/// around that arc (a torus about the concave round's axis); stopping each at a cap would
/// leave the arc sharp between them, a corner the asked sequence does not make. An arc
/// with one end on an asked round keeps the cap (row `BL11`).
fn wraps(body: &Brep, plan: &Plan, asks: &[BlendAsk]) -> Vec<(usize, EdgeId, EdgeId)> {
    let ask_of = |e: EdgeId| asks.iter().position(|a| a.edges.contains(&e));
    let mut ends: Vec<(EdgeId, usize, EdgeId)> = Vec::new();
    for c in plan.corners() {
        if let (CornerKind::End(EndKind::AtSmooth { edge }), [asked]) = (c.kind(), c.blended())
            && body.edge(edge).is_none()
            && let Some(ask) = ask_of(*asked)
        {
            ends.push((edge, ask, *asked));
        }
    }
    // asks of one size and section link, as the plan links them (`plan::same_ask`)
    let alike = |a: usize, b: usize| match (asks.get(a), asks.get(b)) {
        (Some(x), Some(y)) => x.size == y.size && x.section == y.section,
        _ => false,
    };
    let mut out: Vec<(usize, EdgeId, EdgeId)> = Vec::new();
    for (i, &(arc, ask, asked)) in ends.iter().enumerate() {
        let twice = ends
            .iter()
            .skip(i + 1)
            .any(|&(a, k, _)| a == arc && alike(k, ask));
        if twice && !out.iter().any(|&(_, a, _)| a == arc) {
            out.push((ask, arc, asked));
        }
    }
    out
}

/// The first end of a wrapped arc of `found` ([`wraps`]) on `at`, the concave pass's body,
/// whose seam leaves the section plane there (row `PT67f`); `None` where every link's does
/// not.
///
/// The wrap cuts its rib at each link vertex in the plane through it normal to the asked
/// chain's tangent there, between the two supports the convex rounds share and swap. The rails
/// meet that rib only where the concave round's other boundary at the vertex (the seam, an
/// edge neither asked nor the arc) lies in that plane, as the straight seam of a cylinder
/// round does (row `BL32`'s L-block). A seam with a point farther than `tol` from the plane
/// leaves it: the rib's ends then meet no rail's end, a defect after the whole pass is drawn.
/// The points read are the seam's ends and middle, so a refusal is proven and a seam that
/// leaves only between them is left to the pass as before. Topology, one tangent per link and
/// three points per seam.
fn off_section(
    at: &Brep,
    asks: &[BlendAsk],
    found: &[(usize, EdgeId, EdgeId)],
    tol: f64,
) -> Option<VertexId> {
    let asked = |x: EdgeId| asks.iter().any(|a| a.edges.contains(&x));
    for &(_, arc, _) in found {
        let Some(edge) = at.edge(arc) else {
            continue;
        };
        for v in edge.ends() {
            let Some(vertex) = at.vertex(v) else {
                continue;
            };
            let o = vertex.point();
            let others = || vertex.edges().filter(|x| x.id() != arc);
            let Some(normal) = others().filter(|x| asked(x.id())).find_map(|x| {
                let EdgeShape::Curve { curve, interval } = x.shape() else {
                    return None;
                };
                if x.ends()[0] == v {
                    curve.tangent_dir(interval.min(), Approach::Above)
                } else {
                    curve.tangent_dir(interval.max(), Approach::Below)
                }
            }) else {
                continue;
            };
            let leaves = others().filter(|x| !asked(x.id())).any(|x| {
                let EdgeShape::Curve { curve, interval } = x.shape() else {
                    return false;
                };
                [interval.min(), interval.mid(), interval.max()]
                    .into_iter()
                    .any(|t| (curve.point(t) - o).dot(*normal).abs() > tol)
            });
            if leaves {
                return Some(v);
            }
        }
    }
    None
}

/// Whether at every Mixed corner of `plan` at most one blended edge is convex (row `PF1712`):
/// at a concave N x N corner the two alike rounds are then the concave ones, and BL11's
/// convex pass would end the convex round at a smooth vertex where no wrap (row `BL32`)
/// can take it. Work: topology.
fn concave_pair_corners(plan: &Plan, routes: &[(VertexId, CornerRoute)]) -> bool {
    plan.corners()
        .iter()
        .zip(routes)
        .filter(|(_, (_, r))| *r == CornerRoute::Built(CornerEvent::Mixed))
        .all(|(c, _)| {
            c.blended()
                .iter()
                .filter(|&&e| corner::bend_of(plan, e) == Some(Bend::Convex))
                .count()
                <= 1
        })
}

/// Whether some Mixed corner of `plan` has one concave blended edge, a chamfer, among convex
/// rounds (row `PF2421`): BL11's convex pass wraps a convex round around the concave blend's
/// tangent arc (row `BL32`), and a chamfer's sides are no such arc, so the pin's one call
/// with its concave N x N corner takes it. Work: topology.
fn chamfered_concave_corners(
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &[(VertexId, CornerRoute)],
) -> bool {
    plan.corners()
        .iter()
        .zip(routes)
        .filter(|(_, (_, r))| *r == CornerRoute::Built(CornerEvent::Mixed))
        .any(|(c, _)| {
            let concave: Vec<EdgeId> = c
                .blended()
                .iter()
                .copied()
                .filter(|&e| corner::bend_of(plan, e) == Some(Bend::Concave))
                .collect();
            matches!(concave[..], [e] if corner::ask_of(plan, asks, e)
                .is_some_and(|a| a.section == scx_surface::blend::Section::Chord))
        })
}

/// Whether some Mixed corner of `plan` is two convex rounds of different radii and one
/// concave round `K` (row `PF2424`): the pin's one call fills it as its concave N x N corner,
/// decided up front from the plan and the asks. BL11's passes would end the larger convex
/// round at the smooth vertex where its edge runs on into `K`'s arc, since BL32's wrap
/// carries one radius around that arc. Convex rounds of one radius keep BL32's wrap, the
/// closed-form truth the pin also builds (`mixed_wrap`'s L-block, brep-bench
/// `l-block-end-mixed-corner`), which this corner's one pass misses at `r` 2. Work: topology.
fn rounded_k_corners(plan: &Plan, asks: &[BlendAsk], routes: &[(VertexId, CornerRoute)]) -> bool {
    plan.corners()
        .iter()
        .zip(routes)
        .filter(|(_, (_, r))| *r == CornerRoute::Built(CornerEvent::Mixed))
        .any(|(c, _)| {
            let bends: Vec<Option<Bend>> = c
                .blended()
                .iter()
                .map(|&e| corner::bend_of(plan, e))
                .collect();
            let convex: Vec<EdgeId> = c
                .blended()
                .iter()
                .zip(&bends)
                .filter(|(_, b)| **b == Some(Bend::Convex))
                .map(|(&e, _)| e)
                .collect();
            c.blended().len() == 3
                && c.blended()
                    .iter()
                    .all(|&e| corner::ball_round(plan, asks, e))
                && convex.len() == 2
                && bends.iter().filter(|b| **b == Some(Bend::Concave)).count() == 1
                && !corner::equal_sizes(plan, asks, &convex)
        })
}

/// `routes` with each Mixed corner of `plan` routed as the pin's concave N x N corner
/// ([`CornerRoute::ConcaveNxN`]), for one pass of every round; `None` where a Mixed corner is
/// not one.
fn one_pass(
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &[(VertexId, CornerRoute)],
) -> Option<Vec<(VertexId, CornerRoute)>> {
    plan.corners()
        .iter()
        .zip(routes)
        .map(|(c, (v, r))| match r {
            CornerRoute::Built(CornerEvent::Mixed) => {
                corner::concave_nxn(plan, asks, c).then_some((*v, CornerRoute::ConcaveNxN))
            }
            r => Some((*v, r.clone())),
        })
        .collect()
}

/// Each planned corner's route ([`classify`]).
fn route(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
) -> Vec<(VertexId, CornerRoute)> {
    plan.corners()
        .iter()
        .map(|c| (c.vertex(), classify(body, plan, asks, c, opts)))
        .collect()
}

/// `asks` split into their concave edges and the rest, each part keeping its ask's size and
/// section; an ask with no edge in a part is left out of it.
fn split_by_bend(plan: &Plan, asks: &[BlendAsk]) -> (Vec<BlendAsk>, Vec<BlendAsk>) {
    let (mut concave, mut convex) = (Vec::new(), Vec::new());
    for (i, ask) in asks.iter().enumerate() {
        let (mut cc, mut cx) = (Vec::new(), Vec::new());
        for c in plan.chains().iter().filter(|c| c.ask() == i) {
            let to = if c.bend() == Bend::Concave {
                &mut cc
            } else {
                &mut cx
            };
            to.extend(c.chain().links().iter().map(crate::chain::Link::edge));
        }
        for (edges, to) in [(cc, &mut concave), (cx, &mut convex)] {
            if !edges.is_empty() {
                to.push(BlendAsk {
                    edges,
                    size: ask.size.clone(),
                    section: ask.section,
                });
            }
        }
    }
    (concave, convex)
}

/// The pin's `RoundIntoMaterial` (`rails_fit_their_faces_judged`, `is_concave_edge_at`,
/// PF1375): the first rail of a convex chain whose section is not a chord that leaves its
/// face partway, between its edge's ends ([`Overflow::Leaves`], not across a smooth seam nor
/// across the run's own edge), across an edge concave at the crossing. Past it the rail would run on inside the
/// material (a wall or a boss standing on the face), where the face the ball rolls on is not;
/// the crease trim would build the round as if the wall were not there and leave the wall's
/// foot hanging over it. The pin refuses it (naming the fit where one bounds it, which
/// [`blend_turned`] adds), as here. A concave chain's overflow adds material and is the crease
/// trim's (row `BL36d`); a chord (the pin's linear generator) is not judged so, as in the pin.
/// The convexity is read at the crossing's edge parameter with no tangent band (the pin's zero
/// angular tolerance); an edge it does not decide there is not judged into the material.
fn into_material(body: &Brep, plan: &Plan, asks: &[BlendAsk]) -> Result<(), InsertError> {
    // the pin's zero angular tolerance: the least angle the reading takes (its band is open
    // at zero); a smooth crossing is passed over before it is read
    let smooth = f64::MIN_POSITIVE;
    for o in plan.overflows() {
        let Overflow::Leaves { chain, run, leave } = *o else {
            continue;
        };
        let Some(planned) = plan.chains().get(chain) else {
            continue;
        };
        if planned.bend() != Bend::Convex
            || asks
                .get(planned.ask())
                .is_none_or(|a| a.section == scx_surface::blend::Section::Chord)
            || leave.smooth()
        {
            continue;
        }
        let Some(r) = planned.trace().and_then(|t| t.runs().get(run)) else {
            continue;
        };
        // only a rail that leaves between the edge's ends (the pin's `fit`): one that leaves
        // at or past an end is the end's (a run-out, a cap, the end face's cut)
        let between = match body.edge(r.edge()).map(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve { interval, .. }) => {
                let [a, b] = leave.t();
                a.min(b) > interval.min() && a.max(b) < interval.max()
            }
            _ => false,
        };
        if !between || leave.edge() == r.edge() {
            continue;
        }
        // the face the rail leaves: a leave is made from its run's own rail faces
        // (`leave::leaves`), so its rail always indexes them (`onto` is the face across, the
        // wrong one to name)
        let Some(&face) = r.faces().get(leave.rail()) else {
            continue;
        };
        // the query's error is the refusal's, as the pin's `?` (stopped and out of budget as
        // themselves), never read as "not concave"
        let joint = scx_bodyq::convex_at_param(body, leave.edge(), leave.at(), smooth).map_err(
            |cause| match cause {
                scx_bodyq::BodyqError::Cancelled => InsertError::Stopped,
                scx_bodyq::BodyqError::Exhausted { limit } => {
                    InsertError::Exhausted(Exhausted { limit })
                }
                cause => InsertError::Joint {
                    edge: r.edge(),
                    across: leave.edge(),
                    cause,
                },
            },
        )?;
        if joint == scx_bodyq::Convexity::Concave {
            return Err(InsertError::IntoMaterial {
                edge: r.edge(),
                across: leave.edge(),
                face,
            });
        }
    }
    Ok(())
}

/// One pass of [`blend_with`]: `plan`'s chains inserted into one draft of `body`.
///
/// A round ending on two end faces (row `BL14h`) is tried; where any step of the pass
/// cannot finish (an [`ErrorKind::Unsupported`] answer), the pass answers
/// [`InsertError::EndFaces`], the step's own refusal kept as its cause. A turn of a cylinder and a torus on one plane support (row
/// `BL54d`) is tried the same way: past it, an unfinished pass answers its refusal before
/// the row ([`SetbackWhy::NotPlanar`]). A defect, a spent budget or a stop is answered as
/// it is.
fn once(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &[(VertexId, CornerRoute)],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Changes, Vec<MadeFace>, Vec<MadeFill>), InsertError> {
    // a convex round whose rail leaves its face into the material, beyond a wall (the pin's
    // `RoundIntoMaterial`, PF1375): refused before any overflow is built
    into_material(body, plan, asks)?;
    // a concave round wider than the face it rolls off, whose far edge is sharp and convex:
    // the ball rolls on that edge (row LP1-NG2), built whole; a decided roll whose region is
    // refused falls through to the routed path owing ScxRetry (RD72, `on_edge` module docs)
    if plan
        .overflows()
        .iter()
        .any(|o| matches!(o, Overflow::Off { .. }))
        && let Some(made) = crate::on_edge::roll(body, plan, asks, budget, cx)?
    {
        crate::room::room(&made.0, &made.1, &made.2, &made.3, budget, cx.stop)?;
        return Ok(made);
    }
    // a concave chain along a plane's whole boundary on a cylinder, ending where the
    // cylinder runs on into rounds at a rim (research 80 `BL15r`): built whole, where the
    // routed path refuses its ends or the crease trim would take the plan (an overflow that
    // leaves). The pin classifies this Roll-over's second pass (`rollover::concave_chain_ends`)
    // before it trims at creases; `read` decides it from the plan and the body, up front
    // (PF1515: a fin's top round run on across the tube's seam asks both pieces, whose round
    // is off the fin's top where the root round flares)
    if (routes
        .iter()
        .any(|(_, r)| matches!(r, CornerRoute::Unsupported { .. }))
        || crate::crease::leaves(body, plan).is_some())
        && let Some(made) = crate::rollover::concave(body, plan, asks, budget, cx)?
    {
        crate::room::room(&made.0, &made.1, &made.2, &made.3, budget, cx.stop)?;
        return Ok(made);
    }
    refuse_corners(body, plan, asks, opts, routes)?;
    // a closed concave round at a tangent cliff whose rail on the wall is proved clear of the
    // cliff (row FC12-1): its region turned whole, cut by the cliff's plane and added, as the
    // pin's crease trim builds it; decided from the geometry before anything is built (a rail
    // that reaches the cliff keeps the cut route)
    if let [c] = plan.corners()
        && c.kind() == CornerKind::Join(JoinKind::Cliff)
        && let [(_, CornerRoute::Built(_))] = routes
        && let Some(cliff) = crate::cliff::tangent_cliff(body, plan, c)
        && let Some(made) =
            crate::crease::tangent_ring(body, plan, asks, c.vertex(), cliff, budget, cx)?
    {
        crate::room::room(&made.0, &made.1, &made.2, &made.3, budget, cx.stop)?;
        return Ok(made);
    }
    let two = plan.corners().iter().zip(routes).find_map(|(c, (v, r))| {
        let end = CornerEvent::End(EndKind::OnEndFace);
        (*r == CornerRoute::Built(end) && c.others().len() == 3).then_some(*v)
    });
    // a rail leaving partway, or a round off its face that the analytic roll does not take:
    // the rounds continued and cut at the creases (rows BL36c, BL36d), on plans whose corners
    // are all built here (a setback corner keeps the routed path). The roll answered here is
    // kept for the routed path, so it is solved once. An end on two end faces (`two`) keeps
    // the routed path, except at an end of a round off its face (row PF824): the analytic
    // roll takes only vertices of three edges, so the routed path refuses that end as
    // crowded, and the crease trim caps it on the face both rails reach first (row PF1436,
    // `crease::short_face`), as the pin's cliff overflow ends the round there.
    let built = routes
        .iter()
        .all(|(_, r)| matches!(r, CornerRoute::Built(_)));
    let mut rolled = None;
    if built
        && let Some(overflow) = crate::crease::leaves(body, plan)
        && two.is_none_or(|v| off_ends_at(body, plan, &overflow, v))
    {
        // a round wider than a face all across beside one curved (NURBS) edge, rolled off
        // it (row PF1986): the analytic roll and the crease trim take straight edges only, so
        // this is decided here from the edge's kind, before either: the round's sheet traced
        // on the supports continued and cut at the body's faces (the pin's
        // `FilletSession::trim_at_creases`), written as `W` and taken from the body
        // ([`crate::cone_wall`]); where that does not build, the refusal is the crease
        // trim's for a curved edge, given at once
        if let Some(edge) = off_curved(body, plan, asks, &overflow) {
            let made = crate::cone_wall::cone_wall(body, plan, asks, None, budget, cx)?
                .ok_or_else(|| InsertError::Unrolled {
                    overflow: Box::new(overflow),
                    why: RollWhy::NotLine { edge },
                })?;
            crate::room::room(&made.0, &made.1, &made.2, &made.3, budget, cx.stop)?;
            return Ok(made);
        }
        let rolls = rolls(body, plan, asks, budget, cx)?;
        if rolls.is_none() {
            // a closed concave round at a cylinder boss's foot whose rail leaves the other
            // face across sharp edges (pin #17016): the run's net whole round the edge,
            // written into the faces it crosses ([`crate::crease_ring`]); decided from the
            // plan, before the crease trim of lines between planes
            if let Some(made) = crate::crease_ring::ring(body, plan, asks, budget, cx)? {
                crate::room::room(&made.0, &made.1, &made.2, &made.3, budget, cx.stop)?;
                return Ok(made);
            }
            let made = crate::crease::crease(body, plan, asks, overflow, budget, cx)?;
            crate::room::room(&made.0, &made.1, &made.2, &made.3, budget, cx.stop)?;
            return Ok(made);
        }
        rolled = rolls;
    }
    // two rounds whose rails run out on one planar end face from either side (row PF978):
    // the body less each region, the crease trim's route decided here once by the meeting
    // ends, its refusal the answer (row PF1219); otherwise the routed path, as before
    if two.is_none()
        && built
        && let Some(made) = crate::crease::meet(body, plan, asks, budget, cx)?
    {
        crate::room::room(&made.0, &made.1, &made.2, &made.3, budget, cx.stop)?;
        return Ok(made);
    }
    // a turn of a cylinder and a torus on one plane support (row BL54d): a pass that cannot
    // finish elsewhere answers the refusal the corner had before the row
    let plane = plan.corners().iter().zip(routes).find_map(|(c, (v, r))| {
        (*r == CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre))
            && crate::turn::plane_turn(body, plan, c))
        .then_some(*v)
    });
    let made = once_routed(
        body,
        plan,
        asks,
        routes,
        rolled,
        Ends::Judged,
        opts,
        budget,
        cx,
    )
    .and_then(|pass| match pass {
        Pass::Made(made) => Ok(*made),
        // a section off its end face (row PF819): cut at the creases too
        Pass::Overflows(o) => {
            let hollow = meets_hollow(body, plan, asks, &o, budget, cx)?;
            if hollow && let Some(e) = no_room(body, plan, asks, routes, opts, budget, cx)? {
                return Err(e);
            }
            match crate::crease::crease(body, plan, asks, o, budget, cx) {
                Err(e @ (InsertError::Unrolled { .. } | InsertError::Crease { .. })) if !hollow => {
                    Err(no_room(body, plan, asks, routes, opts, budget, cx)?.unwrap_or(e))
                }
                made => made,
            }
        }
    })
    .map_err(|e| match (two, plane) {
        (Some(vertex), _) if e.kind() == ErrorKind::Unsupported => InsertError::EndFaces {
            vertex,
            cause: Box::new(e),
        },
        (None, Some(vertex)) if e.kind() == ErrorKind::Unsupported => InsertError::ViaSetback {
            vertex,
            event: CornerEvent::Turn(TurnKind::Mitre),
            why: SetbackWhy::NotPlanar,
        },
        _ => e,
    })?;
    crate::room::room(&made.0, &made.1, &made.2, &made.3, budget, cx.stop)?;
    Ok(made)
}

/// Whether the end section of `overflow` meets a convex edge of its end face: a hollow lies
/// behind it, which the blend would open.
fn meets_hollow(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    overflow: &Overflow,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Overflow::End {
        chain,
        met: Some(edge),
        ..
    } = *overflow
    else {
        return Ok(false);
    };
    let Some(ask) = plan.chains().get(chain).and_then(|c| asks.get(c.ask())) else {
        return Ok(false);
    };
    match crate::plan::convex(body, edge, ask.size.scale().mm(), budget, cx.stop) {
        Ok(convex) => Ok(convex),
        Err(PlanError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(PlanError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(false),
    }
}

/// The room check's refusal ([`crate::room::breaks`]) of the blend trimmed on its end faces whether
/// or not its sections lie on them, where it has one: a size that opens a pocket is refused
/// as such, with the size that fits, and not for what the crease trim does not take.
fn no_room(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &[(VertexId, CornerRoute)],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let made = match once_routed(
        body,
        plan,
        asks,
        routes,
        None,
        Ends::AsTrimmed,
        opts,
        budget,
        cx,
    ) {
        Ok(Pass::Made(made)) => made,
        Err(e @ (InsertError::Exhausted(_) | InsertError::Stopped)) => return Err(e),
        Ok(Pass::Overflows(_)) | Err(_) => return Ok(None),
    };
    match crate::room::breaks(&made.0, &made.1, &made.2, &made.3, budget, cx.stop) {
        Ok(()) => Ok(None),
        Err(e @ InsertError::BreaksThrough(_)) => Ok(Some(e)),
        Err(e) => Err(e),
    }
}

/// Whether a routed pass asks that its end sections lie on their end faces.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Ends {
    /// Asked ([`crate::end_fits`]).
    Judged,
    /// Not asked: each end face is trimmed on its section.
    AsTrimmed,
}

/// What a pass made.
type Made = (Brep, Changes, Vec<MadeFace>, Vec<MadeFill>);

/// How a routed pass ends.
enum Pass {
    /// Every face inserted.
    Made(Box<Made>),
    /// Nothing written: the section of this end does not lie on its end face
    /// ([`crate::end_fits`]).
    Overflows(Overflow),
}

/// Whether `surface` holds the segment from `at` to `to` as a ruling, decided from its kind
/// before any curve is made (row `PF966`): every segment of a plane; on a cylinder, one along
/// its axis (`to` within `approx` of the axis line through `at`); on a cone, one on a line
/// through its apex (the apex within `approx` of the segment's line). The pcurves
/// ([`scx_surface::pcurve_of`]) then check that the segment lies on the surface.
/// Whether plane `pl` is square to cylinder `cy`'s axis, so that they meet on a circle (row
/// `PF1871`): the axis leans off the plane's normal by less than the part resolves over the
/// radius (a circle `r` across tilted by `a` is an ellipse whose long axis exceeds it by
/// about `r a^2 / 2`, and its points move by up to `r a`).
fn square_to_axis(cy: &scx_surface::Cylinder, pl: &scx_surface::Plane, approx: f64) -> bool {
    let z: Vec3 = cy.frame().z().into();
    let n: Vec3 = pl.frame().z().into();
    z.cross(n).length() * cy.radius().mm() <= approx
}

fn ruled_through(surface: &Surface, at: Point3, to: Point3, approx: f64) -> bool {
    let d = to - at;
    match surface {
        Surface::Plane(_) => true,
        Surface::Cylinder(c) => {
            let z: Vec3 = c.frame().z().into();
            d.cross(z).length() <= approx
        }
        Surface::Cone(c) => {
            let z: Vec3 = c.frame().z().into();
            let (r0, k) = (c.radius().mm(), c.slope());
            let len = d.length();
            if !(k.abs() > 0.0 && len > 0.0) {
                return false;
            }
            // the apex, where the radius `r0 + k h` along the sensed axis is nought
            let apex = c.frame().origin() + z * (c.sense().sign() * (-r0 / k));
            d.cross(apex - at).length() / len <= approx
        }
        _ => false,
    }
}

/// Row PF1986: the edge of `overflow` where it is a round's rail off its face all across
/// ([`Overflow::Off`]) on a plan of one chain of one curved edge (a NURBS curve, not a line
/// stored as one), asked as a radius: the case [`crate::cone_wall`] takes and neither the
/// analytic roll nor the crease trim does.
fn off_curved(body: &Brep, plan: &Plan, asks: &[BlendAsk], overflow: &Overflow) -> Option<EdgeId> {
    let Overflow::Off { edge, .. } = *overflow else {
        return None;
    };
    let [planned] = plan.chains() else {
        return None;
    };
    let [link] = planned.chain().links() else {
        return None;
    };
    let radius = asks
        .iter()
        .any(|a| a.edges.contains(&edge) && matches!(a.size, crate::Size::Radius(_)));
    match body.edge(edge)?.shape() {
        EdgeShape::Curve {
            curve: c @ Curve::Nurbs(_),
            ..
        } if link.edge() == edge && radius && c.as_line().is_none() => Some(edge),
        _ => None,
    }
}

/// Whether `overflow` is a round off its face, on an open chain of one edge, whose edge ends
/// at `v` (row PF824): the roll refuses such an end only as crowded. A longer chain the roll
/// refuses as a chain, as the pin refuses it, and keeps the routed path.
fn off_ends_at(body: &Brep, plan: &Plan, overflow: &Overflow, v: VertexId) -> bool {
    let Overflow::Off { chain, edge, .. } = overflow else {
        return false;
    };
    let single = plan
        .chains()
        .get(*chain)
        .is_some_and(|c| c.chain().links().len() == 1 && !c.chain().is_closed());
    single && body.edge(*edge).is_some_and(|e| e.ends().contains(&v))
}

/// The analytic roll ([`plan_overflow`]) of a plan with an [`Overflow::Off`], where it takes
/// every one: a strip of one line edge between planes (or a rim) is rolled, every other off
/// chain is the crease trim's (`None`, as for a plan with no off chain).
fn rolls(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<OverflowPlan>, InsertError> {
    if !plan
        .overflows()
        .iter()
        .any(|o| matches!(o, Overflow::Off { .. }))
    {
        return Ok(None);
    }
    let tolerance = cx.doc.resolution().approx();
    let res = Resolution::new(tolerance * 2.0).ok_or(InsertError::Full)?;
    match plan_overflow(body, plan, asks, tolerance.mm(), res, budget, cx.stop) {
        Ok(rolls) => Ok(Some(rolls)),
        // a roll blocked on its face (both rails off, or a new end off the edge it trims)
        // is the crease trim's too: its region runs off the faces across their cliffs, the
        // pin's cliff overflow, and the faces it changes are checked (row BL16-rest)
        Err(InsertError::Unrolled { why, .. }) if !why.refuses() => Ok(None),
        Err(e) => Err(e),
    }
}

/// [`once`] past its corner refusals.
#[allow(clippy::too_many_arguments)]
fn once_routed(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &[(VertexId, CornerRoute)],
    rolled: Option<OverflowPlan>,
    ends: Ends,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Pass, InsertError> {
    let tolerance = cx.doc.resolution().approx();
    // the proofs owed for retries the corners and caps take on the way (`crate::retried`)
    let mut retried: Vec<Owed> = Vec::new();
    // each setback corner's fill (row BL14d), or its refusal, before any face is read
    let mut fills = Vec::new();
    for (c, (vertex, route)) in plan.corners().iter().zip(routes) {
        if let CornerRoute::ViaSetback { event, why, .. } = route {
            let fill =
                corner_fill(body, plan, asks, c, opts, budget, cx.stop).map_err(|cause| {
                    // a corner no fill takes: the pin builds no Setback there (`classify_setback`;
                    // rows BL14g, PF1005)
                    // a join of unequal radii no fill takes names the smaller as the size
                    // that builds (row PF1137, the pin's `join::unequal_blends`)
                    let via = match unequal_join_fit(body, plan, asks, c, *why) {
                        Some((edge, fits)) => InsertError::too_large(edge, fits),
                        None => InsertError::ViaSetback {
                            vertex: *vertex,
                            event: *event,
                            why: *why,
                        },
                    };
                    match cause {
                        FillError::Hole(h)
                            if h.row() == Some("BL14g") && h.kind() == ErrorKind::Unsupported =>
                        {
                            via
                        }
                        FillError::BelowG2 { .. }
                        | FillError::UnlikeSections { .. }
                        | FillError::TangentOnly { .. } => via,
                        cause => InsertError::Fill {
                            vertex: *vertex,
                            cause,
                        },
                    }
                })?;
            fills.push((*vertex, fill));
        }
    }
    let res = Resolution::new(tolerance * 2.0).ok_or(InsertError::Full)?;
    let rolls = match rolled {
        Some(rolls) => rolls,
        None => plan_overflow(body, plan, asks, tolerance.mm(), res, budget, cx.stop)?,
    };
    // the runs at a mitre of two net rounds, whose rib is sampled (row `BL61b`): their nets
    // are the pin's sampled fit; at any other turn mitre the solve decides on the nets
    // themselves, so they are proved under any proofs (row PF2539)
    let mut mitred: Vec<EdgeId> = Vec::new();
    let mut turned: Vec<EdgeId> = Vec::new();
    for (c, (_, r)) in plan.corners().iter().zip(routes) {
        if *r == CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre)) {
            let into = if crate::turn::round_mitre(body, plan, c) {
                &mut mitred
            } else {
                &mut turned
            };
            into.extend(c.blended().iter().copied());
        }
    }
    let nets = crate::geom::NetPlan {
        mitred: &mitred,
        turned: &turned,
        proofs: cx.settings.proofs,
    };
    let mut all = Vec::with_capacity(plan.chains().len());
    let mut blends_of = Vec::with_capacity(plan.chains().len());
    for chain in 0..plan.chains().len() {
        let closed = rolls.roll(chain).and_then(|r| r.face().zip(r.blend()));
        let (got, blends) = match closed {
            Some((face, blend)) => (vec![face.clone()], vec![blend.clone()]),
            None => chain_faces(
                body, plan, chain, tolerance, opts.fit, nets, budget, cx.stop,
            )
            .map_err(|cause| InsertError::Geom { chain, cause })?,
        };
        // a net built under `Proofs::Defer` (row PF2482) is noted, so a memo filled meanwhile
        // is kept as deferred (research 99 §6)
        for _ in got
            .iter()
            .filter(|f| f.sampled().is_some_and(|b| b.deferred().is_some()))
        {
            cx.scratch.note_deferred();
        }
        refuse_ends(
            body,
            plan,
            routes,
            &fills,
            &crowded_ends(body, plan, routes, &got),
            chain,
            &got,
        )?;
        for owed in got.iter().filter_map(BlendFace::net_retried) {
            cx.scratch.owe(owed, None);
        }
        all.push(got);
        blends_of.push(blends);
    }
    crate::law_split::apart_at_zeros(body, plan, &all)?;
    // corners after every chain's rails (04, BL8c Q3): each solved from all its rounds
    let tol = tolerance.mm();
    let mut bound = 0.0_f64;
    for (c, faces) in plan.chains().iter().zip(&all) {
        if let Some(trace) = c.trace() {
            for run in trace.runs() {
                // over the rails as built (row TB16): a run-out's rail trimmed short of its
                // trace leaves out the spans past its end
                let mut over: Option<[[f64; 2]; 2]> = None;
                for f in faces.iter().filter(|f| f.edge() == run.edge()) {
                    let [a, b] = f
                        .rails()
                        .each_ref()
                        .map(|r| [r.over().min(), r.over().max()]);
                    over = Some(match over {
                        None => [a, b],
                        Some([x, y]) => [
                            [x[0].min(a[0]), x[1].max(a[1])],
                            [y[0].min(b[0]), y[1].max(b[1])],
                        ],
                    });
                }
                let used = over.map_or_else(|| run.bound(), |o| run.bound_over(o));
                bound = bound.max(used);
            }
        }
    }
    let reach = vertex_reach(tol, bound);
    let mut extra = Vec::new();
    let mut points = Vec::new();
    for (v, route) in routes {
        let solve = |cause| match cause {
            CornerError::NearStraight { sine, drift } => InsertError::NearStraight {
                vertex: *v,
                sine,
                drift,
            },
            CornerError::Exhausted(x) => InsertError::Exhausted(x),
            CornerError::Stopped => InsertError::Stopped,
            CornerError::Trace(cause) => InsertError::Mitre { vertex: *v, cause },
            cause => InsertError::CornerSolve { vertex: *v, cause },
        };
        match route {
            CornerRoute::Built(CornerEvent::Turn(TurnKind::Mitre)) => {
                budget.charge(1)?;
                // a nets' mitre the march found after the intersector declined (RD48)
                retried.extend(
                    corner::mitre(body, &mut all, *v, reach, res, budget, cx.stop)
                        .map_err(solve)?,
                );
            }
            CornerRoute::Built(CornerEvent::Turn(TurnKind::Swept)) => {
                budget.charge(1)?;
                extra.push(
                    corner::swept_turn(body, &mut all, *v, reach, res, budget, cx.stop)
                        .map_err(solve)?,
                );
            }
            CornerRoute::Built(CornerEvent::Ball) => {
                budget.charge(1)?;
                let made =
                    corner::ball(body, plan, asks, &mut all, *v, reach, res, budget, cx.stop);
                extra.extend(made.map_err(solve)?);
            }
            // a rolling ball's law corner (row PT200): the pieces' touch circles, the corner
            // ball's zone at a dip, the pieces' crossing at a peak
            CornerRoute::Built(CornerEvent::Join(JoinKind::Plain)) => {
                if let Some(ends) = crate::law_corner::ends(&all, *v) {
                    budget.charge(1)?;
                    let made = crate::law_corner::solve(
                        body, plan, &mut all, *v, ends, reach, res, budget, cx.stop,
                    );
                    extra.extend(made.map_err(solve)?);
                }
            }
            CornerRoute::Built(CornerEvent::Facet) => {
                budget.charge(1)?;
                extra.extend(corner::facet(body, &mut all, *v, reach, res).map_err(solve)?);
            }
            CornerRoute::Built(CornerEvent::Apex) => {
                budget.charge(1)?;
                // plane chamfers meet in closed form; with a curved support, on their
                // sections from each support's crossing (the pin's bevel corner)
                if corner::plane_chamfers(&all, *v) {
                    corner::apex(body, &mut all, *v, reach, res).map_err(solve)?;
                } else {
                    crate::turn::curved_apex(body, &mut all, *v, reach, res, budget, cx.stop)
                        .map_err(solve)?;
                }
            }
            // row PF102: each bridge once, at its first vertex
            CornerRoute::Built(CornerEvent::Bridge) => {
                for b in plan.bridges().iter().filter(|b| b.vertices[0] == *v) {
                    budget.charge(1)?;
                    extra.push(
                        crate::tight::solve(body, &mut all, b, reach, res, budget, cx.stop)
                            .map_err(solve)?,
                    );
                }
            }
            // a rounded Mixed corner (rows BL65b, BL65c): not reached while refuse_corners
            // refuses every crossing of rails
            CornerRoute::RailsCross { .. } => {
                budget.charge(1)?;
                let solved =
                    crate::mixed::corner(body, plan, &mut all, *v, tolerance, res, budget, cx.stop)
                        .map_err(solve)?;
                extra.extend(solved.faces);
                points.extend(solved.points.into_iter().map(|(p, f)| (*v, p, f)));
            }
            // a 3x2 mixed corner (row PT11e): one plane face through the unblended edge
            CornerRoute::ThreeTwo { edges } => {
                budget.charge(1)?;
                let solved = crate::mixed::three_two::corner(
                    body, plan, asks, &mut all, *v, *edges, tolerance, res, budget, cx.stop,
                )
                .map_err(solve)?;
                extra.extend(solved.faces);
                points.extend(solved.points.into_iter().map(|(p, f)| (*v, p, f)));
            }
            // a 3x2 corner split across the mixed passes, on the round the first pass built
            // (row PF2005)
            CornerRoute::Built(CornerEvent::End(EndKind::OnRound { round })) => {
                budget.charge(1)?;
                let solved = crate::mixed::three_two::after(
                    body, plan, &mut all, *v, *round, tolerance, res, budget, cx.stop,
                )
                .map_err(solve)?;
                extra.extend(solved.faces);
                points.extend(solved.points.into_iter().map(|(p, f)| (*v, p, f)));
            }
            // the pin's concave N x N corner (rows PT67g'b1, PT67g'b2): one tangent Coons face
            CornerRoute::ConcaveNxN => {
                budget.charge(1)?;
                let solved = crate::mixed::concave_nxn::corner(
                    body, plan, asks, &mut all, *v, tolerance, res,
                )
                .map_err(solve)?;
                extra.extend(solved.faces);
                points.extend(solved.points.into_iter().map(|(p, f)| (*v, p, f)));
            }
            // the pin's convex N x N corner of a chord among rounds (row PF2442): its
            // three-sided patch
            CornerRoute::ConvexNxN => {
                budget.charge(1)?;
                let solved =
                    crate::mixed::convex_nxn::corner(body, plan, &mut all, *v, tolerance, res)
                        .map_err(solve)?;
                extra.extend(solved.faces);
                points.extend(solved.points.into_iter().map(|(p, f)| (*v, p, f)));
            }
            _ => {}
        }
    }
    let mut setbacks = Vec::with_capacity(fills.len());
    for (v, fill) in fills {
        budget.charge(1)?;
        let ends = corner::setback(body, &mut all, v, &fill.hole, reach, res, budget, cx.stop)
            .map_err(|cause| InsertError::CornerSolve { vertex: v, cause })?;
        setbacks.push(SetbackCorner {
            vertex: v,
            fill,
            ends,
        });
    }
    // each smooth vertex's cap (row BL10), read off the body
    let mut caps = Vec::new();
    for (c, (v, route)) in plan.corners().iter().zip(routes) {
        let refused = InsertError::Corner {
            vertex: *v,
            kind: c.kind(),
        };
        match (route, c.blended()) {
            (CornerRoute::Built(CornerEvent::End(EndKind::AtSmooth { .. })), [e]) => {
                budget.charge(1)?;
                caps.push(corner::smooth_cap(body, plan, *v, *e).ok_or(refused)?);
            }
            (CornerRoute::Built(CornerEvent::End(EndKind::AtSmooth { .. })), _) => {
                return Err(refused);
            }
            // a run-out end no end face cuts, capped at the vertex (row PT6)
            (CornerRoute::Built(CornerEvent::End(EndKind::RunsOut)), [e]) => {
                if let Some(cap) = corner::runout_cap(body, plan, *v, *e) {
                    budget.charge(1)?;
                    caps.push(cap);
                }
            }
            // a crowded end's free cap (row BL14i)
            (CornerRoute::Built(CornerEvent::End(EndKind::OnEndFace)), [e]) => {
                if let Ok(Some(cap)) = crate::free_cap::free_cap(body, plan, *v, *e) {
                    budget.charge(1)?;
                    caps.push(cap);
                }
            }
            // two rounds ending apart, a free cap each (row BL38b)
            (CornerRoute::Built(CornerEvent::Turn(TurnKind::Apart)), _) => {
                budget.charge(1)?;
                caps.extend(crate::free_cap::two_caps(body, plan, *v).ok_or(refused)?);
            }
            _ => {}
        }
    }
    // the retries the caps took on the way (`Cap::retried`), noted with the pass's result
    retried.extend(caps.iter().flat_map(|c| c.retried.iter().copied()));
    if ends == Ends::Judged
        && let Some(o) = crate::end_fits::overflow(body, plan, &all, reach, res, budget, cx.stop)?
    {
        return Ok(Pass::Overflows(o));
    }
    let crowded = crowded_ends(body, plan, routes, all.iter().flatten());
    let open = open_run_outs(body, plan, &all, reach, budget, cx.stop)?;
    let mut draft = body.edit();
    let mut made = Vec::new();
    let mut filled = Vec::with_capacity(setbacks.len());
    let mut ins = Insert {
        draft: &mut draft,
        body,
        plan,
        rolls: &rolls,
        cleared: Cleared::default(),
        reach,
        tol,
        res,
        caps: &caps,
        verts: Vec::new(),
        ribs: Vec::new(),
        splits: Vec::new(),
        gone: Vec::new(),
        collapsed: Vec::new(),
        bared: Vec::new(),
        rings: Vec::new(),
        handed: Vec::new(),
        free_pieces: Vec::new(),
        past: Vec::new(),
        capped: Vec::new(),
        crowded,
        open,
        continued: Vec::new(),
        rail_ends: Vec::new(),
        retried: Vec::new(),
        stood: Vec::new(),
        held: Vec::new(),
        joined: Vec::new(),
        planar: Vec::new(),
        stepped: Vec::new(),
        stop: cx.stop,
        limit: cx.budget().limit(),
    };
    ins.whole_spokes()?;
    // a Mixed corner's vertices off its rails, before any edge finds its ends (row BL65)
    for (v, p, faces) in points {
        for f in faces {
            ins.vertex_at(v, p, Some(f))?;
        }
    }
    ins.all(
        &all,
        &blends_of,
        &extra,
        &setbacks,
        tol,
        budget,
        &mut made,
        &mut filled,
    )?;
    ins.place_short_seam_holes()?;
    let continued = core::mem::take(&mut ins.continued);
    let rail_ends = core::mem::take(&mut ins.rail_ends);
    let joined = ins.joined.clone();
    let planar = core::mem::take(&mut ins.planar);
    retried.append(&mut ins.retried);
    join_walled_pairs(&mut draft, &caps, *cx.doc)?;
    // the faces built on one group's shared net (row PF2489) become one face across their
    // plain Joins, as the pin's one fillet geometry per smooth sequence split by supports
    crate::made_merge::across_shared_nets(&mut draft, &joined, &planar, &mut made, cx);
    // a side edge and its continuation become one edge where nothing else ends at the corner
    // between them (row PF994): the pin's `remove_topo_edges` deletes each such vertex
    // (`delete_topological_vertex`), joining the two curves; one that does not join keeps
    // its vertex, as the pin's does
    for v in continued {
        let _kept = draft.join_curves_at(v, cx.doc);
    }
    remeasured(&mut draft, &rail_ends);
    cx.stop.check()?;
    let (out, changes) = draft
        .finish(cx.doc)
        .map_err(|u| InsertError::Finish(Box::new(u.cause)))?;
    // blend faces on one surface across an edge become one (row PF2302, the pin's
    // `boolean_post_process` at the fillet's finish)
    let (out, changes) = crate::made_merge::merged(body, out, changes, &mut made, cx)?;
    // the retries the pass's corners, caps and spokes took (RD19, RD48, RD50, PF1216), noted on
    // the operation only for the pass that is made: the blend records them on its result
    for owed in retried {
        cx.scratch.owe(owed, None);
    }
    Ok(Pass::Made(Box::new((out, changes, made, filled))))
}

/// A setback corner's fill and the face ends the corner solve put on its sections, in the
/// hole's loop order.
struct SetbackCorner {
    vertex: VertexId,
    fill: CornerFill,
    ends: Vec<At>,
}

/// A join of two blends of unequal sizes (row `PF1137`, the pin's `join::unequal_blends`,
/// solidcore-blend `fillet_corner/topology/join.rs`): each blend is on its own offsets, so no
/// section ends both at the join. Where the setback fill does not take it, the blend of the
/// larger size is too large and the smaller is the size that builds: the join is then a
/// plain one. The larger edge and the smaller size; `None` for any other corner, other sizes
/// (a law, a chord width, unequal distances or a distance and angle) or sizes the plan did
/// not part (`why` not [`SetbackWhy::UnequalSizes`]).
///
/// The pin compares, side by side, the two blends' offsets from each face. A circular round's
/// offset from either face is its radius, so the comparison is the radii's. Equal chamfers
/// (the pin's constant-distance blends) compare their distances, and only at a tangent cliff
/// join (row `FC12-2`, the pin's `cliff_join`, [`crate::cliff::tangent`]); elsewhere the
/// pin's comparison leaves them alone.
fn unequal_join_fit(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    c: &crate::plan::Corner,
    why: SetbackWhy,
) -> Option<(EdgeId, f64)> {
    if c.kind() != CornerKind::Join(JoinKind::Unequal) || why != SetbackWhy::UnequalSizes {
        return None;
    }
    let [a, b] = c.blended() else {
        return None;
    };
    let size = |e: EdgeId| match corner::ask_of(plan, asks, e)? {
        BlendAsk {
            size: crate::Size::Radius(r),
            section: scx_surface::blend::Section::Circle,
            ..
        } => Some((r.mm(), false)),
        BlendAsk {
            size: crate::Size::Chamfer(crate::Chamfer::Equal(d)),
            section: scx_surface::blend::Section::Chord,
            ..
        } => Some((d.mm(), true)),
        _ => None,
    };
    let ((sa, chord_a), (sb, chord_b)) = (size(*a)?, size(*b)?);
    if chord_a != chord_b || (chord_a && !crate::cliff::tangent(body, plan, c)) {
        return None;
    }
    if sa > sb {
        Some((*a, sb))
    } else if sb > sa {
        Some((*b, sa))
    } else {
        None
    }
}

/// Refuses each corner not routed to a builder here ([`classify`]); the overflows are
/// [`plan_overflow`]'s. A corner routed to the vertex blend is left to the fill
/// ([`crate::setback_fill`]) where it is a meeting or a turn of rounds or a join of unequal ones
/// (row `BL14e`); an end of unequal rounds leaves no hole of its own and is refused.
fn refuse_corners(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    routes: &[(VertexId, CornerRoute)],
) -> Result<(), InsertError> {
    // two rounds, chords or chamfers that would end apart but for their size (rows BL38c,
    // PT8): the first such corner refuses naming the least fit over all of them, the pin's
    // `Limited` across its pairs (row PT36), so the named size clears every corner
    let apart_fits = || {
        plan.corners()
            .iter()
            .zip(routes)
            .filter_map(|(c, (v, r))| apart_fit(body, plan, asks, c, *v, r))
    };
    for (c, (vertex, route)) in plan.corners().iter().zip(routes) {
        if apart_fit(body, plan, asks, c, *vertex, route).is_some()
            && let Some((edge, fits)) = apart_fits().min_by(|a, b| a.1.total_cmp(&b.1))
        {
            return Err(InsertError::too_large(edge, fits));
        }
        match route {
            // a 3x2 mixed corner (row PT11e) and the concave N x N corner (rows PT67g'b1, PT67g'b2) are built
            CornerRoute::Built(_)
            | CornerRoute::ThreeTwo { .. }
            | CornerRoute::ConcaveNxN
            | CornerRoute::ConvexNxN => {}
            CornerRoute::TurnRefused(why) => {
                return Err(InsertError::TurnRefused {
                    vertex: *vertex,
                    why: *why,
                });
            }
            CornerRoute::ViaSetback { .. }
                if matches!(
                    c.kind(),
                    CornerKind::Meet { .. }
                        | CornerKind::Turn
                        | CornerKind::Join(JoinKind::Unequal)
                ) => {}
            CornerRoute::ViaSetback { event, why, .. } => {
                return Err(InsertError::ViaSetback {
                    vertex: *vertex,
                    event: *event,
                    why: *why,
                });
            }
            // the rails cross where the two edges fold back on each other. Two chamfers there
            // are built in turns ([`turned_over_in_turns`]), never in a Mixed corner (row
            // BL65): its concave bevel is not cut by the convex one, a wrong solid (row
            // PF889). So this is a pair asked with a round or a setback elsewhere. Two rounds
            // stay refused as the pin refuses them: their path is ported (rows BL65b, BL65c,
            // `mixed::round`) for when the pin builds it (research 80, BL65c as built)
            CornerRoute::RailsCross { edges } => {
                return Err(InsertError::RailsCross {
                    vertex: *vertex,
                    edges: *edges,
                    rolled: None,
                });
            }
            CornerRoute::Unsupported { event, .. } => {
                if matches!(event, CornerEvent::Facet | CornerEvent::Apex)
                    && let Some((edge, fits)) = corner::too_large(body, plan, asks, c, opts)
                {
                    return Err(InsertError::too_large(edge, fits.mm()));
                }
                return Err(InsertError::Corner {
                    vertex: *vertex,
                    kind: c.kind(),
                });
            }
        }
    }
    Ok(())
}

/// The edge and size that fit where the two blends of a crowded turn at `vertex` would end
/// apart but for their size (rows `BL38c`, `PT8`; [`crate::free_cap::two_caps_room`]): a
/// Crowded round turn or an unsupported chord turn with two or more other edges.
fn apart_fit(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    c: &crate::Corner,
    vertex: VertexId,
    route: &CornerRoute,
) -> Option<(EdgeId, f64)> {
    let crowded = match route {
        CornerRoute::ViaSetback {
            why: SetbackWhy::Crowded,
            ..
        } => c.kind() == CornerKind::Turn,
        CornerRoute::Unsupported {
            event: CornerEvent::Turn(_),
            ..
        } => c.others().len() >= 2,
        _ => false,
    };
    if !crowded {
        return None;
    }
    let (edge, k) = crate::free_cap::two_caps_room(body, plan, vertex)?;
    let fits = corner::planned_of(plan, edge)
        .and_then(|p| asks.get(p.ask()))
        .and_then(|a| corner::scaled_size(&a.size, k))?;
    // a fit within the resolution builds nothing the body can hold (the pin's
    // `check_resolution`): no size is named
    let fits = fits.scale().mm();
    (fits > body.resolution().approx().mm()).then_some((edge, fits))
}

/// An end cut by one face alone at a vertex of three other edges (row `PT15g`,
/// [`crate::runout::end_shape`]; row `PF820`, where the rail does not run out but ends before
/// the face it leaves onto): its vertex, the end face `F`, the support `S_o` whose rail ends
/// on `F`'s surface past the vertex, and the face `G` across from `F` there.
#[derive(Debug, Clone, Copy)]
struct Crowded {
    vertex: VertexId,
    end_face: FaceId,
    ran_out: FaceId,
    across: FaceId,
}

/// Each end at a crowded vertex of four edges ([`Crowded`]) that one face cuts alone; `faces`
/// are the blend faces made.
fn crowded_ends<'a>(
    body: &Brep,
    plan: &Plan,
    routes: &[(VertexId, CornerRoute)],
    faces: impl IntoIterator<Item = &'a BlendFace>,
) -> Vec<Crowded> {
    let mut out = Vec::new();
    for (c, (v, route)) in plan.corners().iter().zip(routes) {
        let (CornerRoute::Built(CornerEvent::End(EndKind::RunsOut)), [e]) = (route, c.blended())
        else {
            continue;
        };
        if let Some((f, Some([ran_out, across]))) = crate::runout::end_shape(body, plan, *v, *e) {
            out.push(Crowded {
                vertex: *v,
                end_face: f,
                ran_out,
                across,
            });
        }
    }
    for f in faces {
        for end in f.ends() {
            if let FaceEnd::Cut { vertex, face, .. } = end
                && !out.iter().any(|c| c.vertex == *vertex)
            {
                out.extend(short_end(body, plan, f, *vertex, *face));
            }
        }
    }
    out
}

/// The end of `blend` at `vertex` cut by `end_face` alone though its rails leave onto two
/// end faces (row `PF820`): the rail that leaves onto the other was cut back to `end_face`'s
/// surface.
fn short_end(
    body: &Brep,
    plan: &Plan,
    blend: &BlendFace,
    vertex: VertexId,
    end_face: FaceId,
) -> Option<Crowded> {
    let c = plan.corner(vertex)?;
    if c.kind() != CornerKind::End(EndKind::OnEndFace) {
        return None;
    }
    let supports = blend.rails().each_ref().map(FaceRail::face);
    let (_, fg) = corner::two_end_faces(body, c.others(), supports)?;
    let end = usize::from(body.edge(blend.edge())?.end().id() == vertex);
    let (_, leaves) = crate::runout::run_of(plan, blend.edge())?;
    let own = |j: usize, f: FaceId| {
        leaves
            .iter()
            .any(|l| l.rail() == j && l.end() == end && l.onto() == f)
    };
    let [f0, f1] = fg;
    if !(own(0, f0) && own(1, f1)) {
        return None;
    }
    let [s0, s1] = supports;
    let (ran_out, across) = match end_face {
        f if f == f1 => (s0, f0),
        f if f == f0 => (s1, f1),
        _ => return None,
    };
    Some(Crowded {
        vertex,
        end_face,
        ran_out,
        across,
    })
}

/// The run-out ends ([`crate::runout::crossing`]) whose crossing is not proved the rail's only
/// one (row `PF853`). It is proved where the last of the rail's pieces along the edge has that
/// place alone on its support's edge on the end face ([`Curve::proved_places`]), continued past
/// the vertex where the rail ends beyond it ([`continued`]), or crosses the end face's plane
/// once, and the other pieces do neither.
fn open_run_outs(
    body: &Brep,
    plan: &Plan,
    all: &[Vec<BlendFace>],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<OpenRail>, InsertError> {
    let mut out = Vec::new();
    for c in plan.corners() {
        let (CornerKind::End(EndKind::RunsOut), [e]) = (c.kind(), c.blended()) else {
            continue;
        };
        let v = c.vertex();
        let (Some(f), Some((run, _)), Some(edge)) = (
            crate::runout::end_face(body, plan, v, *e),
            crate::runout::run_of(plan, *e),
            body.edge(*e),
        ) else {
            continue;
        };
        let end = usize::from(edge.start().id() != v);
        let plane = match body.face(f).map(scx_brep::Face::surface) {
            Some(Surface::Plane(p)) => Some(p.frame()),
            _ => None,
        };
        for (k, ends) in run.ends().iter().enumerate() {
            let Some(crate::TraceEnd::RunsOut { t: reached }) = ends.get(end) else {
                continue;
            };
            let mut pieces: Vec<([usize; 3], &FaceRail)> = all
                .iter()
                .enumerate()
                .flat_map(|(chain, got)| got.iter().enumerate().map(move |(i, g)| (chain, i, g)))
                .filter(|(_, _, g)| g.edge() == *e)
                .filter_map(|(chain, i, g)| Some(([chain, i, k], g.rails().get(k)?)))
                .filter(|(_, r)| !r.is_pole())
                .collect();
            pieces.sort_by(|a, b| a.1.over().min().total_cmp(&b.1.over().min()));
            if end == 1 {
                pieces.reverse();
            }
            let Some(&(end_rail, _)) = pieces.first() else {
                continue;
            };
            for (i, (_, r)) in pieces.iter().enumerate() {
                let over = r.over();
                let here = (i == 0).then_some(if end == 0 { over.min() } else { over.max() });
                let most =
                    plane.and_then(|p| r.curve().plane_crossings(over, p.origin(), p.z().as_vec()));
                if most.is_some_and(|n| n <= usize::from(here.is_some())) {
                    continue;
                }
                let vertex = body.vertex(v);
                let side = vertex.as_ref().and_then(|v| {
                    v.edges().find(|x| {
                        let on = |face| x.fins().any(|fin| fin.face == face);
                        on(f) && on(r.face())
                    })
                });
                let mut gap = 0.0;
                if let Some(EdgeShape::Curve { curve, interval }) = side.as_ref().map(|x| x.shape())
                {
                    let mut along = *interval;
                    if let Some(t) = here {
                        let p = r.curve().point(t);
                        // how far from the vertex the trace went
                        let far =
                            run.blend()
                                .supports()
                                .get(k)
                                .zip(vertex.as_ref())
                                .map(|(s, v)| {
                                    (s.surface().point(s.rail().point(*reached)) - v.point())
                                        .length()
                                });
                        let at = usize::from(side.as_ref().is_some_and(|x| x.start().id() != v));
                        let far = far.unwrap_or(0.0) + reach;
                        along = continued(curve, *interval, at, p, far, budget, stop)?;
                    }
                    let places = r.curve().proved_places(over, curve, along, reach, stop)?;
                    let alone = match (places.as_deref(), here) {
                        (Some([p]), Some(t)) => p.at[0].contains_value(t, 0.0),
                        (Some([]), None) => true,
                        _ => false,
                    };
                    if alone {
                        continue;
                    }
                    if let Some(t) = here {
                        let p = r.curve().point(t);
                        gap = foot_on(curve, &along, p, budget, stop)?.unwrap_or(0.0);
                    }
                }
                // the tag goes on the end, whichever piece is open
                out.push(OpenRail {
                    rail: end_rail,
                    end,
                    gap,
                    owed: Owed::RailEnd,
                });
                break;
            }
        }
    }
    Ok(out)
}

/// The stretch of line or circle `curve`, a rail's side edge, from `interval` on past its end
/// `end` (0 or 1), the vertex, to the foot of `p`, the rail's end, where that lies beyond it.
///
/// The side edge is where the support and the end face's surface meet, and both surfaces run on
/// past the vertex. The round's end is cut by that surface run on (the pin's extended edge,
/// `RailXExtendedEdgeuse`; [`crate::runout::crossing`]), so a rail that passes the vertex ends
/// on the same line or circle run on. A spline has no one way on, and stays as it is.
///
/// It goes no further than `far` from the vertex, where the rail's trace stopped: past that
/// nothing was looked at. Nor does a circle go past half of what the interval leaves of a turn,
/// where its other end is as near. A foot beyond either, past the other end, or inside, leaves
/// `interval` as it is: the place is then not on the stretch, and the end is owed.
fn continued(
    curve: &Curve,
    interval: Extent1d,
    end: usize,
    p: Point3,
    far: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Extent1d, InsertError> {
    if !matches!(curve, Curve::Line(_) | Curve::Circle(_)) {
        return Ok(interval);
    }
    let Some(Inversion::Outside(foot)) = invert_on(curve, &interval, p, budget, stop)? else {
        return Ok(interval);
    };
    let (lo, hi) = (interval.min(), interval.max());
    let mut at = foot.at;
    if matches!(curve, Curve::Circle(_)) {
        // the turn of the foot's angle nearest the interval
        at -= TAU * ((at - 0.5 * (lo + hi)) / TAU).round();
    }
    let (vertex, past) = if end == 0 {
        (lo, lo - at)
    } else {
        (hi, at - hi)
    };
    if !(past > 0.0 && (curve.point(at) - curve.point(vertex)).length() <= far) {
        return Ok(interval);
    }
    // a quarter further, so that the place there is not cut short
    let on = if end == 0 {
        Extent1d::new(lo - 1.25 * past, hi)
    } else {
        Extent1d::new(lo, hi + 1.25 * past)
    };
    Ok(on.unwrap_or(interval))
}

/// Refuses a face end left to the corner step where no corner solve takes it (an unsettled
/// overflow's run is the overflow's; an end face that does not cut both rails needs a cap),
/// and a cut at a vertex of more than three edges.
fn refuse_ends(
    body: &Brep,
    plan: &Plan,
    routes: &[(VertexId, CornerRoute)],
    fills: &[(VertexId, CornerFill)],
    crowded: &[Crowded],
    chain: usize,
    got: &[BlendFace],
) -> Result<(), InsertError> {
    let route = |v: VertexId| routes.iter().find(|(x, _)| *x == v).map(|(_, r)| r);
    for (run, f) in got.iter().enumerate() {
        for end in f.ends() {
            match end {
                FaceEnd::Corner { vertex } => {
                    // an unsettled overflow is at the run's open ends (row PF2207): a corner
                    // at an end whose crossings are read keeps its route, where every open
                    // end is a corner of this face, which its own route answers for
                    let corner_at = |v: VertexId| {
                        f.ends()
                            .iter()
                            .any(|x| matches!(x, FaceEnd::Corner { vertex: c } if *c == v))
                    };
                    let unsettled = plan.overflows().iter().find(|o| match o {
                        Overflow::Unsettled {
                            chain: c,
                            run: r,
                            open,
                            ..
                        } if *c == chain && *r == run => open
                            .iter()
                            .flatten()
                            .any(|&v| v == *vertex || !corner_at(v)),
                        _ => false,
                    });
                    // a Mixed corner's rails run past their crossing, which ends them
                    // (row BL65): the leave there is the corner's; so at a 3x2 corner's
                    // second-pass end on a finished round (row PF2005)
                    let mixed = matches!(
                        route(*vertex),
                        Some(
                            CornerRoute::RailsCross { .. }
                                | CornerRoute::ThreeTwo { .. }
                                | CornerRoute::ConcaveNxN
                                | CornerRoute::ConvexNxN
                                | CornerRoute::Built(CornerEvent::End(EndKind::OnRound { .. })),
                        )
                    );
                    // a ball corner ends each rail at the ball's foot, which its solve finds
                    // within the rail's run, so on its face: the leave is past it
                    let ball =
                        matches!(route(*vertex), Some(CornerRoute::Built(CornerEvent::Ball)));
                    // so is the leave at a stepped turn (row PF528): the rail ends where the
                    // two chamfers meet, short of it or run on past it
                    if let Some(&o) = unsettled
                        && !mixed
                        && !ball
                        && !plan
                            .corner(*vertex)
                            .is_some_and(|c| crate::turn::stepped(body, plan, c))
                    {
                        return Err(InsertError::Overflow(Box::new(o)));
                    }
                    match route(*vertex) {
                        Some(
                            CornerRoute::RailsCross { .. }
                            | CornerRoute::ThreeTwo { .. }
                            | CornerRoute::ConcaveNxN
                            | CornerRoute::ConvexNxN
                            | CornerRoute::Built(
                                CornerEvent::Turn(TurnKind::Mitre | TurnKind::Swept)
                                | CornerEvent::Ball
                                | CornerEvent::Facet
                                | CornerEvent::Apex
                                | CornerEvent::Bridge
                                // a vanishing end has no rib to set back (research 80
                                // `BL52d`); the second pass's 3x2 end is the corner's (row
                                // PF2005, three_two::after)
                                | CornerEvent::End(EndKind::Vanishes | EndKind::OnRound { .. })
                                // a rolling ball's law corner (row PT200, crate::law_corner)
                                | CornerEvent::Join(JoinKind::Plain),
                            ),
                        ) => {}
                        Some(CornerRoute::ViaSetback { .. })
                            if fills.iter().any(|(v, _)| v == vertex) => {}
                        Some(CornerRoute::Built(event @ CornerEvent::End(_))) => {
                            return Err(InsertError::ViaSetback {
                                vertex: *vertex,
                                event: *event,
                                why: SetbackWhy::CapNeedsFill,
                            });
                        }
                        _ => {
                            let kind = plan
                                .corner(*vertex)
                                .map_or(CornerKind::End(EndKind::OnEndFace), crate::Corner::kind);
                            return Err(InsertError::Corner {
                                vertex: *vertex,
                                kind,
                            });
                        }
                    }
                }
                FaceEnd::Cut { vertex, .. } => {
                    // an end face's three edges; a cliff's edges are its classifier's (row
                    // BL12, crate::cliff), any number
                    let cliff = plan.corner(*vertex).map(crate::Corner::kind)
                        == Some(CornerKind::Join(JoinKind::Cliff));
                    let crowd = crowded.iter().any(|c| c.vertex == *vertex);
                    // a support's own seam in a run-out end re-ends on its rail (#2843)
                    let seam = crate::runout::seam_in_end(body, plan, *vertex, f.edge());
                    let others = plan
                        .end_others(*vertex)
                        .map_or(0, |c| c.iter().filter(|&&x| Some(x) != seam).count());
                    if !cliff && !crowd && others != 2 {
                        return Err(InsertError::Crowded { vertex: *vertex });
                    }
                }
                // two end faces' three edges (row BL14h)
                FaceEnd::Cuts {
                    vertex,
                    edges,
                    faces,
                    spoke,
                    ..
                } => {
                    let others = plan.end_others(*vertex).unwrap_or_default();
                    let others = &others[..];
                    // or the end face's two, the shared edge at the far end of one of them
                    // (row BL7n-b, checked as it is built): the supports' two edges and
                    // each shared edge at the vertex (others away beside an end face
                    // beyond, row BL16-cove), and each shared edge the cuts met past
                    // (row PF1003, checked as it is built): one between two of the chain's
                    // faces that is not the chain's
                    let fits = if let Some(s) = spoke {
                        edges.len() == 1 && spoke_fits(others, s)
                    } else {
                        let at = edges.iter().filter(|x| others.contains(x)).count();
                        let passed = others
                            .iter()
                            .filter(|x| !edges.contains(x))
                            .filter(|&&x| {
                                body.edge(x).is_some_and(|e| {
                                    let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
                                    fs.len() == 2 && fs.iter().all(|f| faces.contains(f))
                                })
                            })
                            .count();
                        others.len() == 2 + at + passed
                    };
                    if !fits {
                        return Err(InsertError::Crowded { vertex: *vertex });
                    }
                }
                // a crest end's (row NG4): the end face's two edges, one of them the
                // support's that re-ends where it crosses the cap's plane
                FaceEnd::Crest { vertex, crest, .. } => {
                    let others = plan.corner(*vertex).map_or(&[][..], crate::Corner::others);
                    if !(others.len() == 2 && others.contains(&crest.edge)) {
                        return Err(InsertError::Crowded { vertex: *vertex });
                    }
                }
                // the lens past a chain's end (row PF997): the plan read the run before's
                // leaves across the side edges at the chain's end
                FaceEnd::Join { .. }
                | FaceEnd::Rounded { .. }
                | FaceEnd::Seam { .. }
                | FaceEnd::Capped { .. }
                | FaceEnd::Open { .. }
                | FaceEnd::Mitred { .. }
                | FaceEnd::SideCut { .. }
                | FaceEnd::SideCuts { .. }
                | FaceEnd::Lens { .. } => {}
            }
        }
    }
    Ok(())
}

/// Whether a spoke end's corner (row `BL35s`) has the end face's two edges only, one of them
/// the support's edge that goes.
fn spoke_fits(others: &[EdgeId], s: &crate::Spoke) -> bool {
    others.len() == 2 && others.contains(&s.0.edge)
}

/// Which of a spoke end's two cuts, in order from rail 0's end, lies beyond the end face's
/// edge: the one at the run-out rail's end.
fn spoke_piece(s: &crate::Spoke) -> usize {
    usize::from(s.0.rail != 0)
}

/// A spoke end to build ([`Insert::add_spoke`]): the old vertex, the end face, the shape,
/// the cut beyond the end face's edge and its pcurve on that face's surface.
/// A free rail piece to splice: the support, the rail's uses, its end vertices and the old
/// vertex (see `Insert::free_pieces`).
type FreePiece = (FaceId, Vec<EdgeUse>, [VertexId; 2], VertexId);

/// A rail piece on one face: its uses and its end vertices.
type FacePiece = (Vec<EdgeUse>, [VertexId; 2]);

type SpokeEnd = (VertexId, FaceId, crate::Spoke, EdgeId, Curve2);

/// A crest end as made (row `NG4`, [`FaceEnd::Crest`]): its vertex, end face, the cut's
/// edge (with its pcurve on the face and its span), the section's edge and span, the new
/// vertex `Q` and the cap.
struct CrestEnd {
    vertex: VertexId,
    face: FaceId,
    cut: OnFace,
    section: (EdgeId, Extent1d),
    q: VertexId,
    crest: crate::Crest,
}

/// A lens past a chain's end as made (row `PF997`, [`FaceEnd::Lens`]): the join, the end
/// face, the section's edge and span, the end face's three cuts (from rail 0's end, round
/// the tip, to rail 1's end, with their pcurves on the face), the tip's edge, the lens, and
/// the chain and run of the face before it.
struct LensEnd {
    vertex: VertexId,
    face: FaceId,
    section: (EdgeId, Extent1d),
    tip: EdgeId,
    cuts: Vec<OnFace>,
    lens: crate::Lens,
    at: (usize, usize),
}

/// A side edge continued past its corner to a rail's end ([`Insert::extend_past`], row
/// `TB16`): the new edge from the kept `vertex`, its pcurves on the rail's support and on
/// the end face across.
struct Extension {
    edge: EdgeId,
    vertex: VertexId,
    over: Extent1d,
    support: (FaceId, Curve2),
    across: (FaceId, Curve2),
    /// The rail's vertex lies on both faces of the side edge (row `PT11h`): whichever face
    /// takes a rib there closes its gap with the edge, the other alone.
    both: bool,
}

/// A vertex made at an old vertex's corner, and the supports of the rails that end at it.
struct NewVertex {
    at: VertexId,
    id: VertexId,
    point: Point3,
    faces: Vec<FaceId>,
    /// The reach of the rail end it was made for, where that is known
    /// ([`Reach::Local`]); `None` for a vertex made by any other use, which keeps the
    /// insert's whole reach.
    local: Option<f64>,
}

/// How far from a new vertex a point may be and still be that vertex (row `PF2639`).
#[derive(Debug, Clone, Copy)]
enum Reach {
    /// One distance against every vertex: the insert's whole reach, or a caller's own.
    Wide(f64),
    /// A rail end's reach from its run's bound there ([`Insert::end_reach`]). Against a
    /// vertex made the same way the larger of the two holds; against any other vertex the
    /// insert's whole reach does.
    Local(f64),
}

impl Reach {
    /// Whether a point `d` from new vertex `n` is that vertex: a wide reach against any
    /// vertex; a local one against a vertex made locally (`n_local`) by the larger of the
    /// two, against any other by the insert's `whole` reach.
    fn holds(self, d: f64, n_local: Option<f64>, whole: f64) -> bool {
        match (self, n_local) {
            (Self::Wide(r), _) => d <= r,
            (Self::Local(a), Some(b)) => d <= a.max(b),
            (Self::Local(_), None) => d <= whole,
        }
    }
}

/// An end of a ridge (row `BL59`): its vertex, the vertex's new place, and each other edge
/// there with the end it re-ends (0 or 1) and that end's new parameter.
type RidgeEnd = (VertexId, Point3, Vec<(EdgeId, usize, f64)>);

/// One unit of `budget` charged and `stop` polled: a turn of a loop whose own work charges
/// nothing else (row `PF1443`).
pub(crate) fn spend(budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    Ok(budget.charge(1)?)
}

/// An edge with its pcurve on a face, over its interval.
type OnFace = (EdgeId, Curve2, Extent1d);

/// A shared rib: at an old vertex, a join's section (`None`) or a solved corner's rib
/// (`Some(slot)`).
type RibKey = (VertexId, Option<usize>);

/// Where a smooth End's rib crosses the wall of a step face in its cap's plane
/// ([`Insert::step_wall`]).
#[derive(Debug, Clone, Copy)]
struct StepCross {
    /// The wall: the step face's other edge at the vertex.
    wall: EdgeId,
    /// The wall's other face.
    wall_face: FaceId,
    /// The crossing.
    point: Point3,
    /// The rib's parameter there.
    t_rib: f64,
}

/// What [`Insert::cut_step`] leaves the cap: the rib's piece on it, that piece's ends, and
/// the wall's new edge with its curve and interval.
type StepCut = (Extent1d, [VertexId; 2], (EdgeId, Curve, Extent1d));

/// The insertion of every chain's faces, and the corners', into the draft.
struct Insert<'a> {
    draft: &'a mut Draft,
    /// The body the draft was made from: the side edges' walks across seams' vertices
    /// ([`crate::chain::side_chain`]) read its topology.
    body: &'a Brep,
    plan: &'a Plan,
    rolls: &'a OverflowPlan,
    /// What the rolls cut before the rails were written (row `PF1871`): the far edges cut at
    /// open ends, and the pieces consumed.
    cleared: Cleared,
    /// How far apart two ends may be and still be one vertex: over every run's spans
    /// that meet its rails as built, the whole insert's (a rail end's own is
    /// [`Insert::end_reach`]).
    reach: f64,
    /// The tolerance the reach is made from ([`vertex_reach`]).
    tol: f64,
    res: Resolution,
    /// The smooth vertices' caps.
    caps: &'a [Cap],
    verts: Vec<NewVertex>,
    ribs: Vec<(RibKey, EdgeId)>,
    /// Each support whose closed rail was split at a seam, with the rail's pieces.
    splits: Vec<(FaceId, Vec<EdgeId>)>,
    /// Each support a pole's rail took the last edge of (row `BL31b`), or a blend consumed
    /// (row `BL33`), removed.
    gone: Vec<FaceId>,
    /// Each edge whose two ends re-ended at one point (row `BL33`): the face between a rail
    /// and the edge across is consumed.
    collapsed: Vec<EdgeId>,
    /// Each support a cap's whole spoke took an edge from ([`SpokeKind::Whole`]): it may be
    /// left between its rail and the edge across, as high as the round (row `PF1855`), and
    /// is consumed as a collapse's face is (row `BL33`).
    bared: Vec<FaceId>,
    /// Each support of a whole-circle rail, one piece (row `BL57`): it may be left a ring
    /// of no width, between the rail and its other closed edge.
    rings: Vec<FaceId>,
    /// Each rail piece past a same-surface edge at a plain join, with the face across it
    /// (row `BL9o`).
    handed: Vec<(FaceId, (EdgeId, Curve2, Extent1d))>,
    /// Each rail of a roll-on piece to a free end (row `PF953`), put in its support's loop
    /// once the corner's edges there are trimmed (the gap it fills is the one they leave):
    /// the support, the rail's uses, its end vertices and the old vertex.
    free_pieces: Vec<FreePiece>,
    /// Each end face whose rib was cut past the face, on its continued surface (row
    /// `PT10c`).
    past: Vec<FaceId>,
    /// Each seam a roll's strip took the foot of, with its vertex there (#15767, a boss's
    /// seam inside the strip the roll takes; [`Self::reend_across_seams`]): the rail does
    /// not cross it, so it re-ends where the turned-back cap crosses it
    /// ([`Self::cap_rolled_back`]).
    capped: Vec<(EdgeId, VertexId)>,
    /// Each crowded run-out end (row `PT15g`, [`crowded_ends`]).
    crowded: Vec<Crowded>,
    /// What rails owe for being read at samples only (row `PF853`).
    open: Vec<OpenRail>,
    /// Each side edge's corner kept between it and its continuation (row `TB16`), joined
    /// once the insert is done (row `PF994`).
    continued: Vec<VertexId>,
    /// Each vertex first recorded by a rail end owed at samples ([`Owed::RailEnd`]), its
    /// accuracy measured again from what is built once the insert is done ([`remeasured`],
    /// row `PF1583`).
    rail_ends: Vec<VertexId>,
    /// The retries the edges made took on the way: a spoke traced by the general intersector
    /// whose answer owes PF1216's [`Owed::ScxRetry`] ([`corner::SpokePiece::owed`]).
    retried: Vec<Owed>,
    /// Each traced cut's edge with its pcurves' certified distance from it ([`Rib::stands`]),
    /// recorded on its uses once the faces are written (row `PF1562`).
    stood: Vec<(EdgeId, f64)>,
    /// Each standoff rib's edge with its sampled record ([`Rib::standoff`]), recorded on its
    /// uses once the faces are written.
    held: Vec<(EdgeId, Arc<Recorded>)>,
    /// The shared sections of plain Joins ([`FaceEnd::Join`]): each blend face ends on its
    /// own rib's iso, which the pin's Join holds within the intersection tolerance of the
    /// one section both share (row `PF115`, [`Insert::owe_between`]).
    joined: Vec<EdgeId>,
    /// The plain Joins' ribs of the faces of a planar group (row `PF2540`, [`BlendFace`]'s
    /// `plane_group`), each with its face's group: once per face that ends on it.
    planar: Vec<(EdgeId, (usize, usize))>,
    /// Each smooth End's rib split where it crosses the wall of a step face in its cap's
    /// plane (the pin's `split_smooth_end_at_step_face`, [`Insert::step_wall`]): the rib's
    /// edge, now its piece outside the step face, and its piece on the step face. The round
    /// takes both.
    stepped: Vec<(EdgeId, EdgeId)>,
    stop: &'a Stop,
    /// The work limit of the operation's settings: each inversion that is not metered by a
    /// caller's budget starts from it (PF1489).
    limit: u64,
}

/// What a sample in a band's run-on past its edge's end comes to
/// ([`Insert::past_end_band`], #18563).
enum PastEndBand {
    /// Off its face, or outside a corner's wedge (#21749): not in the band.
    Clear,
    /// Inside a corner's wedge: refused.
    Refused,
    /// Past a free end of the band's edge: refused unless past a free end of the sample's
    /// own edge too (#22798), then noted.
    FreeEnd,
}

/// How far `edge` stands from its faces, for the band test's tolerance (the pin's accuracy of
/// a blend's edge, `fillet_executive/p2.rs:821-830`, row `PF2279`): the accuracy the edge
/// records ([`crate::chain::accuracy`]), except one taken from a file and not measured
/// ([`Basis::Stated`], an imported record's stored tolerance) past the zone. The pin measures
/// such an edge's gap from its faces (`parameters_edge_gap`) and takes it, at least the
/// B-rep's tolerance and never more than the stored one: so here the largest certified gap
/// of the edge's curve from a face ([`scx_brep::need::face_gap`], to the zone: each face's
/// the smaller of its whole surface's and its uses' lifts'; the one measure the tightening
/// of stated accuracies reads too, row `PF2298`), at least the zone, at most the stated
/// accuracy. A recorded accuracy of any other basis is the gap scx measured or proved when it
/// made or read the edge.
///
/// Where no gap is bounded on a face (neither answer reads it: a range that is not finite, a
/// procedural surface whose net is not certified and no use's lift), the stated accuracy
/// stands, as the pin's `parameters_edge_gap` takes the stored tolerance where it measures
/// no use. This is the pin's own route for an unmeasured edge, not a second try: no gap is
/// searched again.
///
/// The band test reads only the largest accuracy of its edges, so `held` (at least the zone)
/// is the largest the caller already has: an accuracy at or under it is not measured, as the
/// answer cannot move the caller's (row `PF2325`). The answer is then any value at or under
/// `held`; above it, the accuracy above.
///
/// perf: two certified gap searches per face of each blended edge whose stated accuracy is
/// past `held` (the whole surface's and each use's lift's, each skipped where it cannot move
/// the answer, [`scx_brep::need::face_gap`]; only bodies read from records that state
/// tolerances); none otherwise.
fn band_accuracy(
    body: &Brep,
    edge: scx_brep::Edge<'_>,
    held: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, InsertError> {
    let zone = body.resolution().zone().mm();
    let recorded = crate::chain::accuracy(body, edge);
    let stated = edge
        .accuracy()
        .is_some_and(|r| matches!(r.basis, Basis::Stated));
    if !stated || recorded <= zone.max(held) {
        return Ok(recorded);
    }
    let gap =
        scx_brep::need::face_gap(edge, zone, held.max(zone), budget, stop).map_err(
            |u| match u {
                Unsettled::Exhausted(x) => InsertError::Exhausted(x),
                Unsettled::Stopped => InsertError::Stopped,
            },
        )?;
    Ok(gap.map_or(recorded, |g| g.max(zone).min(recorded)))
}

/// A rail whose end or meetings rest on samples (row `PF853`): its chain, face and rail, the
/// end whose vertex records it, how far that vertex is from the edge it ends on, and the
/// proof owed.
#[derive(Debug, Clone, Copy)]
struct OpenRail {
    rail: [usize; 3],
    end: usize,
    gap: f64,
    owed: Owed,
}

/// Row `PF1583`: each of `ids` still owing only [`Owed::RailEnd`] records how far its point
/// lies from the ends of its edges' curves and of their uses' pcurves' lifts, as built, in
/// place of the gap measured where the rail's end was found. That gap is the rail end's
/// distance from the side edge it was read against, which is the vertex's own distance
/// from its geometry only where the vertex ends on that edge; where the round is capped
/// past the vertex (the lobed disc's run-on to the crest, 49.5 to 49.9) the cap's edge
/// spans that distance and the vertex lies on all its geometry to 2.3e-10, not 0.2 mm. The
/// ends are read, not sampled along, so the figure is the built gap at the vertex; the
/// basis stays Sampled, the crossing's being the only one still owed.
fn remeasured(draft: &mut Draft, ids: &[VertexId]) {
    for &v in ids {
        let Some(vertex) = draft.vertex(v) else {
            continue;
        };
        let owes_rail_end = vertex
            .accuracy()
            .is_some_and(|r| r.basis.owed() == Some(Owed::RailEnd));
        if !owes_rail_end {
            continue;
        }
        let p = vertex.point();
        let mut gap: f64 = 0.0;
        for e in vertex.edges() {
            let Some(EdgeShape::Curve { curve, interval }) = e.shape() else {
                continue;
            };
            let ends = [
                e.start().map(scx_brep::Vertex::id),
                e.end().map(scx_brep::Vertex::id),
            ];
            for (k, t) in [interval.min(), interval.max()].into_iter().enumerate() {
                if ends.get(k).copied().flatten() != Some(v) {
                    continue;
                }
                gap = gap.max((curve.point(t) - p).length());
                for u in e.uses().flatten() {
                    let UseGeom::Pcurve {
                        curve: pc,
                        interval: over,
                    } = u.geom()
                    else {
                        continue;
                    };
                    let Some(face) = draft.face(u.fin().face) else {
                        continue;
                    };
                    let s = if k == 0 { over.min() } else { over.max() };
                    gap = gap.max((face.surface().point(pc.point(s)) - p).length());
                }
            }
        }
        let Some(acc) = Accuracy::new(Length::from_mm(gap.max(f64::EPSILON))) else {
            continue;
        };
        if let Some(rec) = draft.vertex_mut(v) {
            rec.accuracy = Some(Arc::new(Recorded {
                acc,
                basis: Basis::Sampled {
                    owed: Owed::RailEnd,
                },
            }));
        }
    }
}

/// The free pieces to splice ([`Insert::splice_piece`]), two on one face that run on from
/// each other at a new vertex joined into one (row `PF1495`: a sliver's rail and the next
/// link's piece fill one gap of the face rolled onto, end to end).
fn joined_on(mut pieces: Vec<FreePiece>) -> Vec<FreePiece> {
    let mut i = 0;
    while i < pieces.len() {
        let mut merged = false;
        for j in 0..pieces.len() {
            if i == j {
                continue;
            }
            let (Some(a), Some(b)) = (pieces.get(i), pieces.get(j)) else {
                continue;
            };
            // `a` turned or `b` turned so that `a` runs on into `b`
            let (turn_a, turn_b) = match (a.2, b.2) {
                _ if a.0 != b.0 => continue,
                ([_, a1], [b0, _]) if a1 == b0 => (false, false),
                ([_, a1], [_, b1]) if a1 == b1 => (false, true),
                ([a0, _], [b0, _]) if a0 == b0 => (true, false),
                _ => continue,
            };
            let mut b = pieces.remove(j);
            let k = if j < i { i - 1 } else { i };
            if turn_b {
                turned_uses(&mut b.1);
                b.2.reverse();
            }
            if let Some(a) = pieces.get_mut(k) {
                if turn_a {
                    turned_uses(&mut a.1);
                    a.2.reverse();
                }
                a.1.extend(b.1);
                a.2[1] = b.2[1];
            }
            merged = true;
            break;
        }
        if !merged {
            i += 1;
        }
    }
    pieces
}

/// `uses` run the other way: last to first, each turned.
fn turned_uses(uses: &mut [EdgeUse]) {
    uses.reverse();
    for u in uses {
        u.sense = u.sense.reversed();
    }
}

/// The slot a roll-on's seam rib (row `BL47b`) is shared under at its join vertex, apart
/// from the join's own section there (`None`) and a solved corner's ribs (small slots).
const SEAM_RIB: Option<usize> = Some(usize::MAX);

/// The old vertices a face's new vertices are made at: its edge's ends, except that a
/// roll-on's seam end (row `BL47b`) is made at the join it rolls on to.
fn seam_keys(f: &BlendFace, ends: [VertexId; 2]) -> [VertexId; 2] {
    let key = |end: &FaceEnd, v: VertexId| match end {
        FaceEnd::Seam { vertex, .. } => *vertex,
        _ => v,
    };
    let ([a, b], [va, vb]) = (f.ends(), ends);
    [key(a, va), key(b, vb)]
}

/// The supports where rails run together (`along` in `knots`, row `PF833`), each once.
fn along(knots: &[Knot]) -> Vec<FaceId> {
    let mut on: Vec<FaceId> = knots
        .iter()
        .filter(|k| k.along)
        .map(|k| k.support)
        .collect();
    on.sort_unstable();
    on.dedup();
    on
}

/// Two uses of one loop, not neighbours, that run over one curve between the same two
/// vertices, the opposite ways ([`Insert::part`]).
struct Bridge {
    /// The loop's index in its face.
    in_loop: usize,
    /// The first use's index in the loop.
    first: usize,
    /// The second use's index, after the first.
    second: usize,
    /// The two uses' edges.
    pair: [EdgeId; 2],
}

/// Two neighbouring uses of a loop that turn back along one curve ([`Insert::unfold`]).
struct Fold {
    /// The loop's index in its face.
    in_loop: usize,
    /// The first use's index in the loop.
    first: usize,
    /// The two uses' edges.
    pair: [EdgeId; 2],
    /// The vertex they come from and go back to.
    far: VertexId,
}

/// A rail split where another blend's rail meets it (row `LP1-NG7`): its chain, face and
/// rail, the curve's parameter there, the vertex, and the support the two share.
struct Knot {
    chain: usize,
    face: usize,
    rail: usize,
    t: f64,
    vertex: VertexId,
    support: FaceId,
    /// Whether the two rails run together from here (row `PF833`).
    along: bool,
}

/// Where a rail is cut at an edge that crosses it ([`Insert::crossings`]): its parameter, how
/// far the edge is from it, and whether it is proved the two's only crossing.
#[derive(Debug, Clone, Copy)]
struct Cut {
    t: f64,
    gap: f64,
    proved: bool,
}

/// What [`Insert::crossings`] finds at one end of a rail: the cuts, and whether an edge there
/// was found not to cross the rail without proof.
#[derive(Debug, Default)]
struct Crossings {
    cuts: Vec<Cut>,
    unproved: bool,
}

/// One piece of a rail: its edge, end vertices and run of spine parameters.
type Piece = (EdgeId, [VertexId; 2], Extent1d);

/// One chain's rails, each its pieces in increasing spine parameter (one, except where a
/// closed edge's rail is split at a seam).
type Rails = Vec<[Vec<Piece>; 2]>;

impl Insert<'_> {
    /// Inserts every chain's faces in plan order, then the corners' faces: all rails first,
    /// then the ribs, then each corner's other edges re-ended once, then the faces.
    #[allow(clippy::too_many_arguments)]
    fn all(
        &mut self,
        all: &[Vec<BlendFace>],
        blends_of: &[Vec<Blend>],
        extra: &[CornerFace],
        setbacks: &[SetbackCorner],
        tol: f64,
        budget: &mut Budget,
        made: &mut Vec<MadeFace>,
        filled: &mut Vec<MadeFill>,
    ) -> Result<(), InsertError> {
        // the old edges' ends, before anything is written but the faces rolls consume
        self.cleared = self.rolls.clear(self.draft)?;
        self.drop_short_seams()?;
        let mut corners = Vec::new();
        let mut rails: Vec<Rails> = Vec::with_capacity(all.len());
        // rails of two blends meeting at a point on one support (row LP1-NG7): each is
        // split there, at one vertex, and the support's loops through it become one
        let knots = self.touch_knots(all, budget)?;
        for (chain, got) in all.iter().enumerate() {
            let mut olds = Vec::with_capacity(got.len());
            for f in got {
                let e = f.edge();
                let ends =
                    self.draft
                        .edge(e)
                        .map(scx_brep::Edge::ends)
                        .ok_or(InsertError::Geom {
                            chain,
                            cause: GeomError::Empty { edge: e },
                        })?;
                corners.extend(ends);
                olds.push(seam_keys(f, ends));
            }
            rails.push(self.rails(got, &olds, chain, &knots, budget)?);
        }
        corners.sort_unstable();
        corners.dedup();
        // ribs: a join's is shared by its two faces (or twice by a closed edge's), a solved
        // corner's by the faces naming its slot
        let mut ribs = Vec::with_capacity(all.len());
        // a mitred end's chain of ribs (row BL22), by chain, face and end; empty elsewhere
        let mut mitred: Vec<(usize, usize, usize, Vec<EdgeId>)> = Vec::new();
        let mut cuts = Vec::new();
        let mut capped = Vec::new();
        let mut spokes = Vec::new();
        // each side face's cut, its blend face's chain and run, and how far off its pcurves are
        let mut side_cuts = Vec::new();
        let mut crests = Vec::new();
        // the lenses past chains' ends (row PF997)
        let mut lenses: Vec<LensEnd> = Vec::new();
        // the supports a mitred corner's chamfers cut beside a sharp edge (row PF1297)
        let mut support_cuts: Vec<(FaceId, (EdgeId, Curve2, Extent1d))> = Vec::new();
        // the corners whose two end faces' shared edge is not at the vertex (row BL7n-b)
        let mut past: Vec<(VertexId, EdgeId)> = Vec::new();
        // the ends whose rail ends past its side edge's far end (the pin's #15767), with
        // their cuts
        let mut turned: Vec<(VertexId, TurnedBack, OnFace)> = Vec::new();
        // a plain Join whose one side's section is a closed form and the other's a fit (a
        // still ball's meridian beside a round's sampled end, row PF2208) shares the closed
        // form: the fit's face takes its pcurve on it by fitting, the closed form's face could
        // not take one on the fit
        let exact_joins: Vec<(VertexId, &Rib)> = all
            .iter()
            .flatten()
            .flat_map(BlendFace::ends)
            .filter_map(|end| match end {
                FaceEnd::Join { vertex, rib } if !matches!(rib.curve(), Curve::Nurbs(_)) => {
                    Some((*vertex, rib))
                }
                _ => None,
            })
            .collect();
        for (c, got) in all.iter().enumerate() {
            let mut chain_ribs = Vec::with_capacity(got.len());
            for (r, f) in got.iter().enumerate() {
                spend(budget, self.stop)?;
                let mut pair = [None, None];
                for (k, (slot, end)) in pair.iter_mut().zip(f.ends()).enumerate() {
                    // a round that vanishes at its vertex (research 80 `BL52d`): its rails
                    // end at one vertex, its rib there collapsed
                    if let FaceEnd::Corner { vertex } = end
                        && self.vanishes(*vertex)
                    {
                        *slot = Some(self.vanished(f, k, *vertex)?);
                        continue;
                    }
                    *slot = Some(match end {
                        FaceEnd::Join { vertex, rib } => {
                            let rib = if matches!(rib.curve(), Curve::Nurbs(_)) {
                                exact_joins
                                    .iter()
                                    .find(|(v, _)| v == vertex)
                                    .map_or(rib, |&(_, exact)| exact)
                            } else {
                                rib
                            };
                            let id = self.shared(*vertex, None, rib)?;
                            self.joined.push(id);
                            if let Some(g) = f.plane_group {
                                self.planar.push((id, g));
                            }
                            id
                        }
                        FaceEnd::Rounded { vertex, slot, rib } => {
                            self.shared(*vertex, Some(*slot), rib)?
                        }
                        FaceEnd::Seam { vertex, rib } => self.seam_shared(*vertex, rib)?,
                        FaceEnd::Cut { vertex, face, rib } => {
                            let id = self.rib(*vertex, rib.curve(), rib.over())?;
                            self.sampled(id, rib);
                            if self.plan.corner(*vertex).map(crate::Corner::kind)
                                == Some(CornerKind::Join(JoinKind::Cliff))
                            {
                                // a plane cliff's cut ends on the cliff too: its apex edge
                                // re-ends at the cut's end on the running rail (row BL12)
                                self.on_cliff(id, *face);
                            }
                            let on_face = rib.on_face().ok_or(InsertError::Loop { face: *face })?;
                            self.grow(*face, rib)?;
                            let cut = (id, on_face.clone(), rib.over());
                            match f.turned.get(k).copied().flatten() {
                                Some(tb) => turned.push((*vertex, tb, cut)),
                                None => cuts.push((*face, cut.0, cut.1, cut.2)),
                            }
                            id
                        }
                        FaceEnd::Capped { vertex, rib, wall } => {
                            let id = self.rib(*vertex, rib.curve(), rib.over())?;
                            self.sampled(id, rib);
                            capped.push((*vertex, f.edge(), id, rib.over(), *wall));
                            id
                        }
                        // an open end's section (#24959): a free edge of the round, the
                        // vertex's other edges re-ended at its ends as at any corner
                        FaceEnd::Open { vertex, rib } => {
                            let id = self.rib(*vertex, rib.curve(), rib.over())?;
                            self.sampled(id, rib);
                            id
                        }
                        FaceEnd::Cuts {
                            vertex,
                            faces,
                            edges,
                            cuts: two,
                            spoke,
                        } => {
                            let others = self
                                .plan
                                .corner(*vertex)
                                .map_or(&[][..], crate::Corner::others);
                            if spoke.is_none() {
                                for &x in edges.iter().filter(|x| !others.contains(x)) {
                                    past.push((*vertex, x));
                                }
                            }
                            // two ribs through the shared edge's new end (row BL14h), or one
                            // where it ends at a rail's (BL14j), walked as a chain from rail
                            // 0's end; each end face takes its own (three for a face beyond,
                            // row BL16-cove)
                            let mut chain = Vec::with_capacity(two.len());
                            for (i, (f, rib)) in two.iter().enumerate() {
                                let id = self.cut_rib(*vertex, rib, faces)?;
                                let on_face =
                                    rib.on_face().ok_or(InsertError::Loop { face: *f })?;
                                self.grow(*f, rib)?;
                                // a spoke's piece beyond its edge bounds the new face (BL35s)
                                match spoke {
                                    Some(s) if spoke_piece(s) == i => {
                                        spokes.push((*vertex, *f, *s, id, on_face.clone()));
                                    }
                                    _ => cuts.push((*f, id, on_face.clone(), rib.over())),
                                }
                                chain.push(id);
                            }
                            let first = chain.first().copied();
                            mitred.push((c, r, k, chain));
                            first.ok_or(InsertError::Rib { vertex: *vertex })?
                        }
                        // a side face's turn (row BL64a): the mitre shared with the shallower
                        // round, then the cut the side face takes in its gap
                        FaceEnd::SideCut {
                            vertex,
                            slot,
                            face,
                            ribs: two,
                            cut_first,
                            off,
                        } => {
                            let [mitre, cut] = &**two;
                            // where the mitre ends inside `face`, off every rail (row
                            // `PF1619`, a turn ending on its end face), the cut's end there
                            // is a new vertex on that face
                            for t in [cut.over().min(), cut.over().max()] {
                                self.vertex_or_new(*vertex, cut.curve().point(t), *face)?;
                            }
                            let shared = self.shared(*vertex, Some(*slot), mitre)?;
                            let id = self.rib(*vertex, cut.curve(), cut.over())?;
                            self.sampled(id, cut);
                            let on_face = cut.on_face().ok_or(InsertError::Loop { face: *face })?;
                            self.grow(*face, cut)?;
                            cuts.push((*face, id, on_face.clone(), cut.over()));
                            side_cuts.push((id, *face, (c, r), *off));
                            let chain = if *cut_first {
                                vec![id, shared]
                            } else {
                                vec![shared, id]
                            };
                            let first = chain.first().copied();
                            mitred.push((c, r, k, chain));
                            first.ok_or(InsertError::Rib { vertex: *vertex })?
                        }
                        // a crossed turn apart beside both sharp edges (the pin's
                        // `calc_rail_limited_fillet_pair`): a side face's cut, the mitre
                        // shared with the shallower round, the other side face's cut
                        FaceEnd::SideCuts {
                            vertex,
                            slot,
                            faces,
                            ribs: three,
                        } => {
                            let [cut0, mitre, cut1] = &**three;
                            let mut chain = Vec::with_capacity(3);
                            for (i, (face, cut)) in
                                [(faces[0], cut0), (faces[1], cut1)].into_iter().enumerate()
                            {
                                for t in [cut.over().min(), cut.over().max()] {
                                    self.vertex_or_new(*vertex, cut.curve().point(t), face)?;
                                }
                                let id = self.rib(*vertex, cut.curve(), cut.over())?;
                                self.sampled(id, cut);
                                let on_face = cut.on_face().ok_or(InsertError::Loop { face })?;
                                self.grow(face, cut)?;
                                cuts.push((face, id, on_face.clone(), cut.over()));
                                side_cuts.push((id, face, (c, r), [None; 2]));
                                if i == 1 {
                                    chain.push(self.shared(*vertex, Some(*slot), mitre)?);
                                }
                                chain.push(id);
                            }
                            let first = chain.first().copied();
                            mitred.push((c, r, k, chain));
                            first.ok_or(InsertError::Rib { vertex: *vertex })?
                        }
                        // a crest end (row NG4): the end face's cut, then the section to the
                        // run-out rail's end; `Q`, on the support's edge there, is where that
                        // edge re-ends (the corner's re-end finds it on the edge)
                        FaceEnd::Crest {
                            vertex,
                            face,
                            ribs: two,
                            cut_first,
                            crest,
                        } => {
                            let [cut, section] = &**two;
                            let id = self.cut_rib(*vertex, cut, &[*face])?;
                            let on_face = cut.on_face().ok_or(InsertError::Loop { face: *face })?;
                            self.grow(*face, cut)?;
                            let sec = self.rib(*vertex, section.curve(), section.over())?;
                            self.sampled(sec, section);
                            let q = self.vertex_within(
                                *vertex,
                                crest.point,
                                Some(crest.support),
                                Reach::Wide(crest.reach.min(self.reach)),
                            )?;
                            if let Some(n) = self.verts.iter_mut().find(|n| n.id == q)
                                && !n.faces.contains(face)
                            {
                                n.faces.push(*face);
                            }
                            crests.push(CrestEnd {
                                vertex: *vertex,
                                face: *face,
                                cut: (id, on_face.clone(), cut.over()),
                                section: (sec, section.over()),
                                q,
                                crest: crest.as_ref().clone(),
                            });
                            let chain = if *cut_first {
                                vec![id, sec]
                            } else {
                                vec![sec, id]
                            };
                            let first = chain.first().copied();
                            mitred.push((c, r, k, chain));
                            first.ok_or(InsertError::Rib { vertex: *vertex })?
                        }
                        // the run before a link past the chain's end (row PF997): the end
                        // face's cut to the join's section, the section, the cut on to rail
                        // 1's end; the lens takes the section and the face's cut round its tip
                        FaceEnd::Lens {
                            vertex,
                            face,
                            ribs: three,
                            lens,
                        } => {
                            let [c0, section, c1] = &**three;
                            let mut on = Vec::with_capacity(3);
                            for rib in [c0, &lens.cut, c1] {
                                let id = self.cut_rib(*vertex, rib, &[*face])?;
                                let on_face =
                                    rib.on_face().ok_or(InsertError::Loop { face: *face })?;
                                self.grow(*face, rib)?;
                                on.push((id, on_face.clone(), rib.over()));
                            }
                            let sec = self.rib(*vertex, section.curve(), section.over())?;
                            let (Some(first), Some(tip), Some(last)) =
                                (on.first(), on.get(1), on.get(2))
                            else {
                                return Err(InsertError::Rib { vertex: *vertex });
                            };
                            let chain = vec![first.0, sec, last.0];
                            lenses.push(LensEnd {
                                vertex: *vertex,
                                face: *face,
                                section: (sec, section.over()),
                                tip: tip.0,
                                cuts: on,
                                lens: lens.as_ref().clone(),
                                at: (c, r),
                            });
                            let first = chain.first().copied();
                            mitred.push((c, r, k, chain));
                            first.ok_or(InsertError::Rib { vertex: *vertex })?
                        }
                        FaceEnd::Mitred { vertex, ribs, cuts } => {
                            let mut chain = Vec::with_capacity(ribs.len());
                            for (s, rib) in ribs {
                                let id = match cuts.iter().find(|c| c.0 == *s) {
                                    // a support cut beside a sharp edge (row PF1297): the
                                    // support takes it in the gap its re-ended edges leave
                                    Some(&(_, g)) => {
                                        let id = self.cut_rib(*vertex, rib, &[g])?;
                                        let on =
                                            rib.on_face().ok_or(InsertError::Loop { face: g })?;
                                        support_cuts.push((g, (id, on.clone(), rib.over())));
                                        id
                                    }
                                    None => self.shared_free(*vertex, *s, rib)?,
                                };
                                chain.push(id);
                            }
                            let first = chain.first().copied();
                            mitred.push((c, r, k, chain));
                            first.ok_or(InsertError::Rib { vertex: *vertex })?
                        }
                        FaceEnd::Corner { vertex } => {
                            return Err(InsertError::Corner {
                                vertex: *vertex,
                                kind: CornerKind::End(EndKind::OnEndFace),
                            });
                        }
                    });
                }
                let [Some(a), Some(b)] = pair else {
                    return Err(InsertError::Full);
                };
                chain_ribs.push([a, b]);
            }
            ribs.push(chain_ribs);
        }
        // the other edges at the corners, back to the rails' ends, once each; a bounded side
        // edge a rail ran past is continued to it instead (row TB16)
        let mut extended: Vec<Extension> = Vec::new();
        // an open end's cut on the far edge (row PF1871) is where the end face's edge on the
        // face rolled off re-ends
        for c in &self.cleared.cuts {
            self.verts.push(NewVertex {
                at: c.key,
                id: c.vertex,
                point: c.point,
                faces: vec![c.off],
                local: None,
            });
        }
        let is_capped = |v: VertexId| capped.iter().any(|c: &(VertexId, _, _, _, _)| c.0 == v);
        for &v in &corners {
            if is_capped(v) {
                continue;
            }
            if setbacks.iter().any(|sc| sc.vertex == v) {
                // a join's seams end at its fill's vertices, once they are made (add_fill)
                continue;
            }
            let others = self.plan.corner(v).map(|c| c.others().to_vec());
            // a crowded end's edges on the face across from the end face keep ending at the
            // vertex; the run-out rail's support meets the end face from it (row PT15g)
            let crowd = self.crowded.iter().find(|c| c.vertex == v).copied();
            for x in others.unwrap_or_default() {
                if self.rolls.removes(x)
                    || spokes.iter().any(|s| s.2.0.edge == x)
                    || turned.iter().any(|t| t.0 == v && t.1.side == x)
                {
                    continue;
                }
                if let Some(c) = crowd
                    && self
                        .draft
                        .edge(x)
                        .is_some_and(|g| g.fins().any(|f| f.face == c.across))
                {
                    continue;
                }
                let mut ran = false;
                for &(_, s) in past.iter().filter(|p| p.0 == v) {
                    if self.run_past(v, x, s, budget)? {
                        ran = true;
                        break;
                    }
                }
                if ran {
                    continue;
                }
                if let Some(shared) = self.rolled_past(v, x)
                    && self.run_past(v, x, shared, budget)?
                {
                    continue;
                }
                // a sliver's far edge (row PF1495) re-ends where the next link's piece
                // crosses it, at the vertex made at the rounded edge's other end
                if let Some(at) = self.rolls.sliver_reend(x, v) {
                    self.reend(x, v, at, budget)?;
                    continue;
                }
                // row PF2489: the seam a link's run on a neighbour rolls back over onto the
                // link's own face, toward its other end, re-ends where the rails cross it,
                // at the vertex made at that end
                if let Some(at) = self.back_over(x, v) {
                    self.reend(x, v, at, budget)?;
                    continue;
                }
                // a side edge on an end face whose rib ran past it runs on along the face's
                // continued surface to the rail's end, as one past a bounded side edge's end
                // (blend-corner-ends slice 20: a cubic end face's edge, the pin's
                // `OnExtendEdge`)
                match self.reend(x, v, v, budget) {
                    Err(e @ (InsertError::Trim { .. } | InsertError::PastFace { .. })) => {
                        extended.push(self.extend_past(x, v, budget)?.ok_or(e)?);
                    }
                    done => done?,
                }
            }
            if let Some(c) = crowd {
                extended.push(
                    self.extend_crowded(v, c.ran_out, c.end_face, budget)?
                        .ok_or(InsertError::Rib { vertex: v })?,
                );
            }
        }
        for (x, w, v) in self.rolls.reends() {
            self.reend(x, w, v, budget)?;
        }
        // each open end's new edge on the face rolled onto and the end face (row PF1871)
        for c in self.cleared.cuts.clone() {
            spend(budget, self.stop)?;
            extended.push(self.open_cap(&c, budget)?);
        }
        // a pole the blended edges ran through (row PF1369) leaves its faces' loops before
        // their gaps are closed, which its stale use would split
        for &v in &corners {
            if !is_capped(v) && !extended.iter().any(|x| x.vertex == v) {
                self.drop_poles(v)?;
            }
        }
        // a lens past a chain's end (row PF997): the side edges at the chain's end re-end at
        // the rails' ends by the join, the end face takes the three cuts between them, and
        // the end link leaves its supports' loops
        for l in &lenses {
            let others = self.plan.corner(l.lens.end).map(|c| c.others().to_vec());
            for x in others.unwrap_or_default() {
                self.reend(x, l.lens.end, l.vertex, budget)?;
            }
            self.close_gap_with(l.face, &l.cuts)?;
            let on: Vec<FaceId> = self
                .draft
                .edge(l.lens.edge)
                .map_or_default(|x| x.fins().map(|f| f.face).collect());
            for face in on {
                self.draft
                    .edit_face(face, |rec| {
                        for lp in &mut rec.loops {
                            lp.uses.retain(|u| u.edge != l.lens.edge);
                        }
                    })
                    .ok_or(InsertError::Loop { face })?;
            }
            corners.push(l.lens.end);
        }
        // each support a mitred corner cut closes its gap with its cuts (row PF1297)
        let mut cut_faces: Vec<FaceId> = support_cuts.iter().map(|c| c.0).collect();
        cut_faces.sort_unstable();
        cut_faces.dedup();
        for face in cut_faces {
            let pieces: Vec<(EdgeId, Curve2, Extent1d)> = support_cuts
                .iter()
                .filter(|c| c.0 == face)
                .map(|c| c.1.clone())
                .collect();
            self.close_gap_with(face, &pieces)?;
        }
        let free = joined_on(core::mem::take(&mut self.free_pieces));
        // a two-ended sliver's far edge notched at the rails' crossings (row PF2361)
        self.notched_slivers(&free, budget)?;
        // a closed round rolled over slight creases (row PF2075) writes its pieces itself
        // perf: such a round, refused before, now builds at 5.1x the pin's cost, nearly all in
        // certifying its five faces' nets (row SD218)
        let free = self.creased_ring(free, budget)?;
        for (face, news, ends, join) in free {
            self.splice_piece(face, &news, ends, join)?;
        }
        let mut spoke_faces = Vec::new();
        let mut spoke_edges = Vec::new();
        for s in &spokes {
            spend(budget, self.stop)?;
            self.add_spoke(s, &mut spoke_faces, &mut spoke_edges, budget)?;
        }
        for c in &crests {
            spend(budget, self.stop)?;
            self.add_crest(c, &mut spoke_faces, &mut spoke_edges)?;
        }
        for (v, tb, cut) in &turned {
            spend(budget, self.stop)?;
            let caps = self.cap_turned_back(*v, tb, cut)?;
            spoke_edges.extend(caps);
            spoke_faces.extend([tb.support, tb.end_face]);
        }
        // a rail piece handed across a same-surface edge closes its face's gap (row BL9o)
        for (face, piece) in core::mem::take(&mut self.handed) {
            self.close_gap_with(face, &[piece])?;
        }
        // a split closed rail starts where the edge before it now ends
        for (face, pieces) in core::mem::take(&mut self.splits) {
            self.connect(face, &pieces)?;
        }
        // each end face takes its rib in the gap its trimmed edges leave
        // two cuts of one closed round by one cliff (row SE1g) meet at the running rail's
        // vertex and fill one gap together
        let mut paired: Vec<(FaceId, Vec<OnFace>)> = Vec::new();
        let mut taken: Vec<(EdgeId, FaceId)> = Vec::new();
        for (face, id, on_face, over) in cuts {
            // a cut beside a continued side edge closes its face's gap with it (row TB16)
            let rib_ends = self.draft.edge(id).map(scx_brep::Edge::ends);
            let meets = |x: &&Extension| {
                let ends = self.draft.edge(x.edge).map(scx_brep::Edge::ends);
                matches!((rib_ends, ends), (Some(r), Some(e)) if e.iter().any(|v| r.contains(v)))
            };
            let with: Vec<OnFace> = extended
                .iter()
                .filter(meets)
                .filter_map(|x| {
                    if x.across.0 == face {
                        Some((x.edge, x.across.1.clone(), x.over))
                    } else if x.both && x.support.0 == face {
                        Some((x.edge, x.support.1.clone(), x.over))
                    } else {
                        None
                    }
                })
                .collect();
            taken.extend(with.iter().map(|w| (w.0, face)));
            if !with.is_empty() {
                let mut pieces = vec![(id, on_face, over)];
                pieces.extend(with);
                self.close_gap_with(face, &pieces)?;
                continue;
            }
            if let Err(e) = self.close_gap(face, id, on_face.clone(), over) {
                if !matches!(e, InsertError::Loop { .. }) {
                    return Err(e);
                }
                match paired.iter_mut().find(|(f, _)| *f == face) {
                    Some((_, p)) => p.push((id, on_face, over)),
                    None => paired.push((face, vec![(id, on_face, over)])),
                }
            }
        }
        for (face, pieces) in paired {
            self.close_gap_with(face, &pieces)?;
        }
        // and on the rail's support, between the side edge's end and the rail's
        for x in &extended {
            let (face, on) = if x.both && taken.contains(&(x.edge, x.support.0)) {
                &x.across
            } else {
                &x.support
            };
            self.close_gap_with(*face, &[(x.edge, on.clone(), x.over)])?;
        }
        // each cap on its rib and spokes, the spokes put in their faces' gaps
        let mut cap_edges = Vec::new();
        let mut cap_faces = Vec::new();
        // two caps at one vertex (row BL38b) share the spoke on their supports' common edge
        let mut shared = Vec::new();
        for &(v, e, rib, over, wall) in &capped {
            let all_caps = self.caps;
            let at: Vec<&Cap> = all_caps.iter().filter(|c| c.vertex == v).collect();
            let cap = match at.as_slice() {
                [one] => *one,
                _ => at
                    .iter()
                    .copied()
                    .find(|c| c.edge == e)
                    .ok_or(InsertError::Rib { vertex: v })?,
            };
            spend(budget, self.stop)?;
            self.add_cap(
                cap,
                rib,
                over,
                wall,
                &mut shared,
                &mut cap_edges,
                &mut cap_faces,
                budget,
            )?;
        }
        // the faces
        let mut touched: Vec<FaceId> = Vec::new();
        let mut ids: Vec<Vec<FaceId>> = Vec::with_capacity(all.len());
        for (chain, ((got, rail), rib)) in all.iter().zip(&rails).zip(&ribs).enumerate() {
            let planned = self.plan.chains().get(chain).ok_or(InsertError::Geom {
                chain,
                cause: GeomError::NoChain { chain },
            })?;
            let blends = blends_of.get(chain).map_or(&[][..], Vec::as_slice);
            let mut chain_ids = Vec::with_capacity(got.len());
            for (run, ((f, blend), (rail, rib))) in
                got.iter().zip(blends).zip(rail.iter().zip(rib)).enumerate()
            {
                spend(budget, self.stop)?;
                let chains = [0, 1].map(|k| {
                    mitred
                        .iter()
                        .find(|m| (m.0, m.1, m.2) == (chain, run, k))
                        .map_or(&[][..], |m| m.3.as_slice())
                });
                let face = self.add_face(f, rail, *rib, chains, tol, budget)?;
                chain_ids.push(face);
                made.push(MadeFace {
                    face,
                    edge: f.edge(),
                    chain,
                    ask: planned.ask(),
                    blend: MadeBlend::Rolled(blend.clone()),
                });
                touched.extend(f.rails().iter().map(FaceRail::face));
                for end in f.ends() {
                    match end {
                        FaceEnd::Cut { face, .. }
                        | FaceEnd::SideCut { face, .. }
                        | FaceEnd::Crest { face, .. } => {
                            touched.push(*face);
                        }
                        FaceEnd::Cuts { cuts: two, .. } => touched.extend(two.iter().map(|c| c.0)),
                        FaceEnd::SideCuts { faces, .. } => touched.extend(faces),
                        FaceEnd::Lens { face, .. } => touched.push(*face),
                        _ => {}
                    }
                }
            }
            ids.push(chain_ids);
        }
        // each lens past a chain's end (row PF997), its sides the run before's
        let mut lens_edges = Vec::with_capacity(lenses.len());
        for l in &lenses {
            spend(budget, self.stop)?;
            let (chain, run) = l.at;
            let before = ids
                .get(chain)
                .and_then(|x| x.get(run))
                .copied()
                .ok_or(InsertError::Rib { vertex: l.vertex })?;
            let face = self.add_lens(l, before, tol, budget)?;
            let planned = self.plan.chains().get(chain).ok_or(InsertError::Geom {
                chain,
                cause: GeomError::NoChain { chain },
            })?;
            made.push(MadeFace {
                face,
                edge: l.lens.edge,
                chain,
                ask: planned.ask(),
                blend: MadeBlend::Rolled(l.lens.blend.clone()),
            });
            lens_edges.push(l.tip);
        }
        let mut contact_edges = Vec::new();
        // ribs between two faces of one corner (a split apex's, row BL29c; a chamfer corner
        // patch's spokes to its centre, row PF1298), made once
        for cf in extra {
            for seam in &cf.seams {
                let key = (cf.vertex, Some(seam.slot));
                if !self.ribs.iter().any(|(k, _)| *k == key) {
                    let id = self.free_rib(cf.vertex, &seam.curve, seam.over)?;
                    self.ribs.push((key, id));
                    contact_edges.push(id);
                }
            }
        }
        // each support's gap at a corner takes every contact on it at once: a Mixed corner's
        // faces meet one support on a chain of contacts (row BL65); a support may have a gap
        // at each of several corners (a swept turn's, row PT8b)
        // a bridged arc leaves its faces' loops (row PF102): the base closes at the pole
        // between its flanks' rails, the corner cylinder takes the contact in its gap
        for b in self.plan.bridges() {
            for face in [b.base, b.cylinder] {
                self.draft
                    .edit_face(face, |rec| {
                        for l in &mut rec.loops {
                            l.uses.retain(|u| u.edge != b.edge);
                        }
                    })
                    .ok_or(InsertError::Loop { face })?;
            }
        }
        let mut made_contacts = Vec::with_capacity(extra.len());
        let mut gaps: Vec<((FaceId, VertexId), Vec<OnFace>)> = Vec::new();
        for cf in extra {
            let mut out = Vec::with_capacity(cf.contacts.len());
            for c in &cf.contacts {
                let id = self.rib(cf.vertex, &c.curve, c.over)?;
                let piece = (id, c.on_face.clone(), c.over);
                let key = (c.face, cf.vertex);
                match gaps.iter_mut().find(|(f, _)| *f == key) {
                    Some((_, p)) => p.push(piece),
                    None => gaps.push((key, vec![piece])),
                }
                out.push((id, c.on_corner.clone()));
            }
            made_contacts.push(out);
        }
        for ((face, _), pieces) in gaps {
            self.close_gap_with(face, &pieces)?;
        }
        for (cf, contacts) in extra.iter().zip(&made_contacts) {
            spend(budget, self.stop)?;
            touched.extend(cf.contacts.iter().map(|c| c.face));
            contact_edges.extend(contacts.iter().map(|c| c.0));
            self.add_corner_face(cf, contacts, all, &ids)?;
        }
        // each setback corner's fill, its sides put in the rounds' and faces' gaps
        let mut fill_edges = Vec::new();
        for sc in setbacks {
            filled.push(self.add_fill(sc, &ids, budget, &mut touched, &mut fill_edges)?);
        }
        touched.extend(cap_faces);
        touched.extend(spoke_faces);
        touched.extend(extended.iter().flat_map(|x| [x.support.0, x.across.0]));
        touched.sort_unstable();
        touched.dedup();
        let mut new_edges: Vec<EdgeId> = rails
            .iter()
            .flatten()
            .flatten()
            .flatten()
            .map(|p| p.0)
            .collect();
        new_edges.extend(ribs.iter().flatten().flatten());
        new_edges.extend(mitred.iter().flat_map(|m| m.3.iter().skip(1)));
        new_edges.extend(cap_edges);
        new_edges.extend(spoke_edges);
        new_edges.extend(contact_edges);
        new_edges.extend(fill_edges);
        new_edges.extend(extended.iter().map(|x| x.edge));
        new_edges.extend(lens_edges);
        self.consume(&corners, &mut touched, &mut new_edges, budget)?;
        self.rings(&corners, &mut touched, &mut new_edges, budget)?;
        touched.retain(|f| !self.gone.contains(f));
        let mut pinched: Vec<(FaceId, VertexId)> =
            knots.iter().map(|k| (k.support, k.vertex)).collect();
        pinched.sort_unstable();
        pinched.dedup();
        for (face, v) in pinched {
            self.pinch(face, v)?;
        }
        for face in touched {
            self.fit_face(face, &new_edges)?;
        }
        let mut beside = Vec::new();
        for face in along(&knots) {
            self.part(face, &mut beside, &mut new_edges, budget)?;
        }
        beside.sort_unstable();
        beside.dedup();
        for face in beside {
            self.fit_face(face, &new_edges)?;
        }
        self.lies_on_itself(&knots, budget)?;
        for (id, face, (c, r), [on_blend, on_face]) in side_cuts {
            let blend = ids.get(c).and_then(|x| x.get(r)).copied();
            for (face, off) in [(blend, on_blend), (Some(face), on_face)] {
                if let (Some(face), Some(off)) = (face, off) {
                    self.stands_off(face, id, off)?;
                }
            }
        }
        for (id, off) in core::mem::take(&mut self.stood) {
            self.stands_off_all(id, off)?;
        }
        for (id, rec) in core::mem::take(&mut self.held) {
            self.bound_all(id, &rec)?;
        }
        self.owe_between(&new_edges)?;
        for f in all.iter().flatten() {
            self.draft.remove_edge(f.edge());
        }
        for l in &lenses {
            self.draft.remove_edge(l.lens.edge);
        }
        for b in self.plan.bridges() {
            self.draft.remove_edge(b.edge);
        }
        for v in corners {
            // a continued side edge keeps its corner, between it and its continuation, till
            // the two are joined (row PF994)
            if !is_capped(v) && !extended.iter().any(|x| x.vertex == v) {
                self.draft.remove_vertex(v);
            } else {
                // a capped pole stays on the faces that still reach it, and leaves the loop of
                // a face the round cut away from it (one rim edge ending at a pole, PF1624)
                self.drop_stale_poles(v)?;
            }
        }
        self.continued.extend(extended.iter().map(|x| x.vertex));
        self.rolls.sweep(self.draft, &self.cleared);
        Ok(())
    }

    /// Takes each use of a collapsed edge at `v` (a sphere's pole) out of a loop where the
    /// uses beside it no longer meet `v`, and the edge where no use is left: the face no longer
    /// reaches the pole. A loop that still runs through `v` keeps its use.
    fn drop_stale_poles(&mut self, v: VertexId) -> Result<(), InsertError> {
        let Some(vx) = self.draft.vertex(v) else {
            return Ok(());
        };
        let poles: Vec<EdgeId> = vx
            .edges()
            .filter(|e| {
                matches!(e.geometry().shape, EdgeShape::Collapsed) && e.geometry().ends == [v, v]
            })
            .map(scx_brep::Edge::id)
            .collect();
        if poles.is_empty() {
            return Ok(());
        }
        let faces: Vec<FaceId> = self
            .draft
            .faces()
            .filter(|f| {
                f.record()
                    .loops
                    .iter()
                    .any(|l| l.uses.iter().any(|u| poles.contains(&u.edge)))
            })
            .map(scx_brep::Face::id)
            .collect();
        for face in faces {
            let rec = self
                .draft
                .face(face)
                .ok_or(InsertError::Loop { face })?
                .record()
                .clone();
            let ends = self.use_ends(&rec);
            // for each loop, whether each use stays
            let keep: Vec<Vec<bool>> = rec
                .loops
                .iter()
                .zip(&ends)
                .map(|(l, e)| {
                    let n = l.uses.len();
                    (0..n)
                        .map(|k| {
                            let pole = l.uses.get(k).is_some_and(|u| poles.contains(&u.edge));
                            let before = e.get((k + n - 1) % n).copied().flatten();
                            let after = e.get((k + 1) % n).copied().flatten();
                            !pole
                                || (n > 1
                                    && before.is_some_and(|b| b[1] == v)
                                    && after.is_some_and(|a| a[0] == v))
                        })
                        .collect()
                })
                .collect();
            if keep.iter().flatten().all(|k| *k) {
                continue;
            }
            self.draft
                .edit_face(face, |rec| {
                    for (l, keep) in rec.loops.iter_mut().zip(&keep) {
                        let mut i = 0;
                        l.uses.retain(|_| {
                            let k = keep.get(i).copied().unwrap_or(true);
                            i += 1;
                            k
                        });
                    }
                })
                .ok_or(InsertError::Loop { face })?;
        }
        for e in poles {
            if self
                .draft
                .edge(e)
                .is_some_and(|x| x.fins().next().is_none())
            {
                self.draft.remove_edge(e);
            }
        }
        Ok(())
    }

    /// Takes out the collapsed edges at `v` (a sphere's pole the blended edges run through, row
    /// `PF1369`) with their uses, before `v` goes: the rails pass the pole by, so the support
    /// keeps no point of it. The pin's body has no such edge; scx's sphere has one at each pole
    /// its loop passes.
    fn drop_poles(&mut self, v: VertexId) -> Result<(), InsertError> {
        let Some(vx) = self.draft.vertex(v) else {
            return Ok(());
        };
        let poles: Vec<EdgeId> = vx
            .edges()
            .filter(|e| {
                matches!(e.geometry().shape, EdgeShape::Collapsed) && e.geometry().ends == [v, v]
            })
            .map(scx_brep::Edge::id)
            .collect();
        if poles.is_empty() {
            return Ok(());
        }
        let faces: Vec<FaceId> = self
            .draft
            .faces()
            .filter(|f| {
                f.record()
                    .loops
                    .iter()
                    .any(|l| l.uses.iter().any(|u| poles.contains(&u.edge)))
            })
            .map(scx_brep::Face::id)
            .collect();
        for face in faces {
            self.draft
                .edit_face(face, |rec| {
                    for l in &mut rec.loops {
                        l.uses.retain(|u| !poles.contains(&u.edge));
                    }
                })
                .ok_or(InsertError::Loop { face })?;
        }
        for e in poles {
            self.draft.remove_edge(e);
        }
        Ok(())
    }

    /// Each face's rails as edges, and each support's use of the edge replaced by its rail's.
    /// A closed edge's rail is split where it crosses each other edge of its support at the
    /// edge's one vertex that its own end misses ([`Insert::crossings`]).
    fn rails(
        &mut self,
        got: &[BlendFace],
        olds: &[[VertexId; 2]],
        chain: usize,
        knots: &[Knot],
        budget: &mut Budget,
    ) -> Result<Rails, InsertError> {
        // a pole's one vertex first, at both its edge's old ends, so the rails beside it
        // end there
        let mut poles = Vec::new();
        for (i, (f, ends)) in got.iter().zip(olds).enumerate() {
            for (j, r) in f.rails().iter().enumerate() {
                if r.is_pole() {
                    budget.charge(1)?;
                    poles.push((i, j, self.pole(f, r, *ends)?));
                }
            }
        }
        let mut rails = Vec::with_capacity(got.len());
        let mut chained = Vec::new();
        for (i, (f, ends)) in got.iter().zip(olds).enumerate() {
            budget.charge(1)?;
            let mut pair = [Vec::new(), Vec::new()];
            for (j, (slot, r)) in pair.iter_mut().zip(f.rails()).enumerate() {
                if let Some(&(_, _, piece)) = poles.iter().find(|p| (p.0, p.1) == (i, j)) {
                    slot.push(piece);
                    continue;
                }
                let over = r.over();
                let bound_with = |gap: f64| {
                    // rounded up: the sum is widened by its own rounding; no gap leaves the
                    // bound as it was, bit for bit
                    let b = if gap > 0.0 {
                        r.bound().map(|b| (b + gap) * (1.0 + f64::EPSILON))
                    } else {
                        r.bound()
                    };
                    match (f.sampled(), backward_of(f)) {
                        (Some(basis), _) => sampled_bound(b, basis),
                        (None, Some(back)) => backward_bound(b, back),
                        (None, None) => use_bound(b),
                    }
                    .map_err(|Uncertified| InsertError::Unbounded {
                        edge: f.edge(),
                        face: r.face(),
                    })
                };
                let bound = bound_with(0.0)?;
                let is_piece = self.is_piece(f);
                let closed = ends[0] == ends[1] && !is_piece;
                let mut cuts = Vec::new();
                let mut unproved = [false; 2];
                let at_ends = if closed { &ends[..1] } else { &ends[..] };
                for (v, unproved) in at_ends.iter().zip(&mut unproved) {
                    let found = self.crossings(*v, r, closed, budget)?;
                    cuts.extend(found.cuts.into_iter().map(|cut| (cut, *v)));
                    *unproved = found.unproved;
                }
                cuts.sort_by(|a, b| a.0.t.total_cmp(&b.0.t));
                // row PF2639: each end and cut of the rail is told apart from other new
                // vertices by its run's bound there, not by the worst span of any run
                let first = self.vertex_within(
                    ends[0],
                    r.curve().point(over.min()),
                    Some(r.face()),
                    self.end_reach(chain, f, r, over.min(), is_piece),
                )?;
                let mut inner = Vec::with_capacity(cuts.len());
                for (Cut { t, gap, proved }, v) in cuts {
                    let id = self.vertex_within(
                        v,
                        r.curve().point(t),
                        Some(r.face()),
                        self.end_reach(chain, f, r, t, is_piece),
                    )?;
                    if !proved {
                        self.owe(id, gap, Owed::RailEnd);
                    }
                    inner.push((t, id));
                }
                // where another blend's rail meets this one (row LP1-NG7)
                inner.extend(
                    knots
                        .iter()
                        .filter(|k| (k.chain, k.face, k.rail) == (chain, i, j))
                        .map(|k| (k.t, k.vertex)),
                );
                // row PF2402: where the rail crosses a split of its own surface on its way to
                // a free end, a vertex on the split at the crossing
                let split = if is_piece {
                    None
                } else {
                    corner::planned_of(self.plan, f.edge())
                        .and_then(|p| p.split_cross(f.edge(), j))
                        .copied()
                        .filter(|c| over.min() < c.t && c.t < over.max())
                };
                let split_at = match split {
                    Some(c) => {
                        let at = r.curve().point(c.t);
                        let id = self.vertex_at(c.vertex, at, Some(r.face()))?;
                        self.vertex_at(c.vertex, at, Some(c.onto))?;
                        inner.push((c.t, id));
                        Some((c, id))
                    }
                    None => None,
                };
                inner.sort_by(|a, b| a.0.total_cmp(&b.0));
                let mut knots = vec![(over.min(), first)];
                for (t, id) in inner {
                    if knots.iter().all(|k| k.1 != id) {
                        knots.push((t, id));
                    }
                }
                let last = self.vertex_within(
                    ends[1],
                    r.curve().point(over.max()),
                    Some(r.face()),
                    self.end_reach(chain, f, r, over.max(), is_piece),
                )?;
                knots.push((over.max(), last));
                for (id, unproved) in [first, last].into_iter().zip(unproved) {
                    if unproved {
                        self.owe(id, 0.0, Owed::RailEnd);
                    }
                }
                // a rail end found at samples (row PF1144)
                let owed_ends = f.ends_owed.get(j).copied().unwrap_or([None; 2]);
                for (id, owed) in [first, last].into_iter().zip(owed_ends) {
                    if let Some((owed, gap)) = owed {
                        self.owe(id, gap, owed);
                    }
                }
                for o in self.open.clone() {
                    if o.rail == [chain, i, j] {
                        self.owe(if o.end == 0 { first } else { last }, o.gap, o.owed);
                    }
                }
                let mut news = Vec::with_capacity(knots.len() - 1);
                let home_surface = self
                    .draft
                    .face(r.face())
                    .ok_or_else(|| InsertError::Loop { face: r.face() })?
                    .record()
                    .surface
                    .clone();
                // a rail run on past its curve's knots (PF1631) is written on the curve
                // continued over its run (bit for bit inside the knots): an edge's interval
                // stays inside its curve's domain (PF1769)
                let written = match crate::turn::run_curve(r) {
                    Ok(continued) => continued.unwrap_or_else(|| r.curve().clone()),
                    Err(_) => {
                        return Err(InsertError::Trim {
                            edge: f.edge(),
                            vertex: ends[0],
                        });
                    }
                };
                for w in knots.windows(2) {
                    let &[(a, v0), (b, v1)] = w else { continue };
                    let piece = Extent1d::new(a, b).ok_or_else(|| InsertError::Trim {
                        edge: f.edge(),
                        vertex: ends[0],
                    })?;
                    let id = self.draft.add_edge(EdgeGeom::new(
                        EdgeShape::Curve {
                            curve: written.clone(),
                            interval: piece,
                        },
                        [v0, v1],
                    ))?;
                    // a rail lies on its support, not on the edge it is made along: it names the
                    // support, so it is no piece of the blended edge (`Origin::Edge`, row PF1702)
                    self.draft.derive(id, Origin::Face(r.face()))?;
                    // a piece of a rail run on across its unrolled support's seam is named on
                    // the face a length back (research 80, `BL45f`)
                    // the piece's pcurve owes the gap between the unrolled copy it was
                    // traced on and the face (`unroll::copy_gap`, research 80 `BL45g`)
                    let at = r.on_support().point(piece.mid());
                    let (curve, piece_bound) = match crate::unroll::home(&home_surface, at) {
                        (_, Some((m, periods))) => {
                            let at_seam = || InsertError::AtSeam {
                                seam: seam_of(self.draft, r.face()).unwrap_or_else(|| f.edge()),
                                face: r.face(),
                            };
                            let curve = scx_brep::pcurve::shifted(r.on_support(), m, periods)
                                .ok_or_else(at_seam)?;
                            let gap = crate::unroll::home_gap(&home_surface).ok_or_else(at_seam)?;
                            (curve, bound_with(gap)?)
                        }
                        (_, None) => (r.on_support().clone(), bound.clone()),
                    };
                    // a sampled rail meets its support's domain end only as near as its
                    // stations were solved (research 80 `SE1j`): the use owes the overrun
                    let off = off_domain(&home_surface, &curve, piece);
                    let piece_bound = if f.sampled().is_some() && off > 0.0 {
                        bound_with(off)?
                    } else {
                        piece_bound
                    };
                    let mut new = EdgeUse::new(
                        id,
                        Sense::Forward,
                        UseGeom::Pcurve {
                            curve,
                            interval: piece,
                        },
                    );
                    new.bound = piece_bound;
                    news.push(new);
                    slot.push((id, [v0, v1], piece));
                }
                // row PF2402: the part past the split's crossing goes in the face across's
                // loop, as a roll-on piece's rail to a free end does (row PF953); the rest
                // stays the support's
                if let Some((c, id)) = split_at {
                    let m = slot
                        .iter()
                        .position(|p| p.1[1] == id)
                        .map(|k| k + 1)
                        .ok_or(InsertError::Loop { face: c.onto })?;
                    // the uses up to the crossing, and those past it
                    let after = news.split_off(m);
                    let (onto, rest) = if c.end == 0 {
                        (core::mem::take(&mut news), after)
                    } else {
                        (after, core::mem::take(&mut news))
                    };
                    let span = if c.end == 0 { [first, id] } else { [id, last] };
                    // the rail's end there is on the face across, for the end's re-ends
                    let (at, key) = if c.end == 0 {
                        (over.min(), ends[0])
                    } else {
                        (over.max(), ends[1])
                    };
                    self.vertex_at(key, r.curve().point(at), Some(c.onto))?;
                    let onto = self.in_split_window(c.onto, c.seam, r.curve(), c.t, onto)?;
                    self.free_pieces.push((c.onto, onto, span, c.vertex));
                    news = rest;
                    if news.len() > 1 {
                        self.splits
                            .push((r.face(), news.iter().map(|u| u.edge).collect()));
                    }
                    let (old, against) = self.rolls.replaced(r.face(), f.edge(), &self.cleared);
                    let against = against != f.against;
                    self.replace_use(r.face(), old, &news, against)?;
                    continue;
                }
                let handed = crate::handoff::split_off(
                    self.draft, self.plan, *ends, r, &mut news, slot, self.reach,
                );
                self.handed.extend(handed);
                if news.len() > 1 && !closed {
                    chained.push(r.face());
                } else if news.len() > 1 {
                    self.splits
                        .push((r.face(), slot.iter().map(|p| p.0).collect()));
                } else if closed {
                    self.rings.push(r.face());
                }
                // row PF2489: a piece back on its link's own face, whose run lay on a smooth
                // neighbour, takes the link's place there (the run's rail on the face both
                // share has taken it on that one already)
                // (not a closed round's pieces, row PF2075: written together below)
                if is_piece
                    && self.uses(r.face(), f.edge())
                    && self.creased_closed().is_none_or(|(e, _)| e != f.edge())
                {
                    let (old, against) = self.rolls.replaced(r.face(), f.edge(), &self.cleared);
                    let against = against != f.against;
                    self.replace_use(r.face(), old, &news, against)?;
                    continue;
                }
                if is_piece {
                    // a piece to a free end (row PF953): its support's gap is the one the
                    // corner's edges leave once trimmed, and the split it crossed is one of them
                    let free =
                        |e: &FaceEnd| matches!(e, FaceEnd::Cut { .. } | FaceEnd::Cuts { .. });
                    // a piece onto a sliver's face (row PF1495): spliced with the sliver's
                    // rail once the far edge is re-ended
                    // a chained roll-on's piece before the last (row PF1929): its seam ends
                    // at both its ends, and on the face its rolled-on rail shares with the
                    // next piece the two rails fill one gap, end to end
                    let chained_on = f.ends().iter().all(|e| matches!(e, FaceEnd::Seam { .. }));
                    // a closed round rolled over slight creases (row PF2075): its pieces are
                    // written together ([`Self::creased_ring`])
                    let creased = self.creased_closed().is_some_and(|(e, _)| e == f.edge());
                    // the last piece of a chained roll-on (row PF2489): on the face it shares
                    // with the link's piece before it, its rail runs on from that piece's
                    // (the two fill one gap, end to end, as above); its other end joins the
                    // next link's run, on an open edge
                    let open = self
                        .draft
                        .edge(f.edge())
                        .is_some_and(|x| x.ends()[0] != x.ends()[1]);
                    let after_chained = !chained_on
                        && open
                        && f.ends().iter().any(|e| matches!(e, FaceEnd::Join { .. }))
                        && got.iter().any(|g| {
                            g.edge() == f.edge()
                                && g.ends().iter().all(|e| matches!(e, FaceEnd::Seam { .. }))
                                && g.rails().iter().any(|x| x.face() == r.face())
                        });
                    if f.ends().iter().any(free)
                        || self.rolls.sliver_onto(r.face())
                        || chained_on
                        || after_chained
                        || creased
                    {
                        self.free_pieces
                            .push((r.face(), news, [first, last], ends[0]));
                        continue;
                    }
                    // a piece to its run's own end (row PF1002): the seam it rolled on over
                    // now ends where the rails cross it, the part past them taken
                    // (the end the piece runs to: its end that is not the seam's)
                    // (a face read against its edge, row PF2489, has its ends the other way)
                    let own = self.draft.edge(f.edge()).map(|x| {
                        let [a, b] = x.ends();
                        if f.against { [b, a] } else { [a, b] }
                    });
                    let to = own.and_then(|own| {
                        f.ends()
                            .iter()
                            .zip(own)
                            .find(|(end, _)| !matches!(end, FaceEnd::Seam { .. }))
                            .map(|(_, v)| v)
                    });
                    if let Some(v) = to
                        && let Some(seam) = self.end_seam(f.edge(), v)
                        && self.draft.edge(seam).is_some_and(|x| x.ends().contains(&v))
                    {
                        self.reend(seam, v, v, budget)?;
                    }
                    self.splice_piece(r.face(), &news, [first, last], ends[0])?;
                    continue;
                }
                // a sliver's rail (row PF1495): spliced once the far edge is re-ended; and
                // (row PF2489) another link's run across a sliver's face rolled off, which
                // takes the place the rounded edge leaves there
                if self.rolls.sliver_rail(r.face(), f.edge())
                    || (self.rolls.sliver_off(r.face()) && !self.uses(r.face(), f.edge()))
                {
                    self.free_pieces
                        .push((r.face(), news, [first, last], ends[0]));
                    continue;
                }
                let (old, against) = self.rolls.replaced(r.face(), f.edge(), &self.cleared);
                let against = against != f.against;
                self.replace_use(r.face(), old, &news, against)?;
            }
            let [a, b] = pair;
            rails.push([a, b]);
        }
        // a chain's rail split where another edge crosses it: the run of the chain's rails
        // on that face starts at the cut, as a closed rail's does
        chained.sort_unstable();
        chained.dedup();
        for face in chained {
            let pieces = got
                .iter()
                .zip(&rails)
                .flat_map(|(f, pair)| f.rails().iter().zip(pair))
                .filter(|(r, _)| r.face() == face)
                .flat_map(|(_, slot)| slot.iter().map(|p| p.0))
                .collect();
            self.splits.push((face, pieces));
        }
        Ok(rails)
    }

    /// The pin's band test (`geometry_bands_clear_other_rails`, #18823, #20532, #16654,
    /// #19967, #24996, [`crate::touch::rail_in_band`]) on every pair of rails of two chains'
    /// blends on one support whose edges share no vertex: a sample of one rail inside the
    /// other's band, on its face (the
    /// pin's `sample_off_face`), is refused
    /// [`InsertError::BandsCross`] there, which the caller sizes by the bands' fit
    /// (`bands_fit`, the pin's `refuse_overlapping_bands`), as it sizes rails that cross.
    /// Pairs whose edges share a vertex (a chain's neighbours, a corner's) are the corner's
    /// and the meetings'. Each band is judged against its run: its edge and the edges of its
    /// chain that meet it (#18823). Each rail is read at the pin's samples and at the middle
    /// of each piece its meetings with the band's rail within `tol` cut it into (#18178, rows
    /// `PF1970`, `PF2278`, the pin's pieces between `curve_crossings`; [`Curve::meetings`]
    /// in [`crate::touch::rail_in_band`]): a piece that dips into the band between samples
    /// refuses; a tangent touch or a shared run lies on the band's rail, not past it into the
    /// band by more than `tol`, so it does not.
    ///
    /// (#19967) A sample inside the band near a free end of the run (one no other blended
    /// edge meets), within the band's width of it and farther than that from the run's other
    /// end, and near a free end of its own edge too ([`near_free_end`]) is not refused at
    /// once: the pair is noted and refused, once every pair is judged, with its `near_ends`
    /// (the pin's `bands_meeting_at_free_ends`), which equal chamfers build in turns
    /// ([`crossing_in_turns`]).
    ///
    /// A pair is read only where its boxes leave room for a sample inside (the pin's prune,
    /// `band_reach_bound`, #16645, with the pin's margin `100 tol + apart`):
    /// [`crate::touch::band_clear`] on [`crate::touch::band_width_bound`], exact. A band whose
    /// rail is a line is then read in closed form ([`crate::touch::straight_band_clear`], row
    /// `PF2286`): a pair it proves clear is not sampled. A rail read at samples that
    /// passes owes [`Owed::RailBand`] (row `PF1940`): recorded at its first vertex, as
    /// [`Owed::RailMeetings`] is.
    ///
    /// `tol` is the pin's (`band_rails`): its largest solver tolerance, [`TOL_FACTOR`] times
    /// each blended edge's accuracy; `apart` is ten of it.
    ///
    /// perf: per pair of rails on one support that the boxes leave, one meeting search of
    /// the two rails within `tol` and 15 samples (and one per piece the meetings cut) with up
    /// to four drops each on the run's edges and the band's rail, closed form for lines and
    /// circles.
    fn bands_clear(
        &mut self,
        all: &[Vec<BlendFace>],
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let body = self.body;
        let faces: Vec<(usize, usize, &BlendFace)> = all
            .iter()
            .enumerate()
            .flat_map(|(c, got)| got.iter().enumerate().map(move |(i, f)| (c, i, f)))
            .collect();
        let blended: Vec<EdgeId> = faces.iter().map(|x| x.2.edge()).collect();
        // the pin's `band_rails` (session.rs ~5860): the largest solver tolerance, its
        // `approx_tol_3d`, `TOL_FACTOR` times the accuracy of each blend's edge (p2.rs:821-831,
        // [`band_accuracy`]), at least the zone
        // (`TOL_FACTOR` times the largest accuracy: the same float as the largest product)
        let mut held = body.resolution().zone().mm();
        let mut seen = BTreeSet::new();
        for e in blended.iter().filter_map(|&e| body.edge(e)) {
            if seen.insert(e.id()) {
                held = held.max(band_accuracy(body, e, held, budget, self.stop)?);
            }
        }
        let tol = TOL_FACTOR * held;
        let apart = 10.0 * tol;
        let margin = 100.0 * tol + apart;
        let edge_of = |e: EdgeId| {
            let edge = body.edge(e)?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return None;
            };
            Some(((curve, *interval), [edge.start().id(), edge.end().id()]))
        };
        // an end where two blended edges meet (the pin's `corner_ends`, #21749)
        let corner = |q: Point3| {
            blended
                .iter()
                .filter(|&&e| {
                    body.edge(e).is_some_and(|x| {
                        [x.start().point(), x.end().point()]
                            .iter()
                            .any(|&c| (c - q).length() <= tol)
                    })
                })
                .count()
                > 1
        };
        let mut near_ends: Vec<([EdgeId; 2], FaceId, Point3)> = Vec::new();
        // (#22798) the pairs whose bands cross only past free ends of both edges, noted and
        // refused once every pair is judged (the pin's `crossing`)
        let mut crossing: Vec<([EdgeId; 2], FaceId, Point3)> = Vec::new();
        let mut sampled: Vec<[usize; 3]> = Vec::new();
        for &(ca, fa, a) in &faces {
            for &(cb, _, b) in &faces {
                let (Some((_, ends_a)), Some((_, ends_b))) = (edge_of(a.edge()), edge_of(b.edge()))
                else {
                    continue;
                };
                // one chain's faces are one blend's (a law's spans, a chain's edges)
                if ca == cb || a.edge() == b.edge() || ends_a.iter().any(|v| ends_b.contains(v)) {
                    continue;
                }
                if !a
                    .rails()
                    .iter()
                    .any(|ra| b.rails().iter().any(|rb| ra.face() == rb.face()))
                {
                    continue;
                }
                // band `b`'s run: its edge and the edges of its chain that meet it; an end of
                // an edge of the run that no other edge of the run shares is an end of the run
                let members: Vec<EdgeId> = all
                    .get(cb)
                    .into_iter()
                    .flatten()
                    .map(BlendFace::edge)
                    .filter(|&e| {
                        e == b.edge()
                            || edge_of(e)
                                .is_some_and(|(_, ends)| ends.iter().any(|v| ends_b.contains(v)))
                    })
                    .collect();
                let mut run = Vec::with_capacity(members.len());
                for &e in &members {
                    let Some(((curve, over), ends)) = edge_of(e) else {
                        continue;
                    };
                    let free = ends.map(|v| {
                        !members.iter().any(|&o| {
                            o != e && edge_of(o).is_some_and(|(_, ends_o)| ends_o.contains(&v))
                        })
                    });
                    run.push(crate::touch::RunEdge {
                        curve,
                        over,
                        ends: [over.min(), over.max()].map(|t| curve.point(t)),
                        free,
                    });
                }
                // band `b`'s own edge's two ends; a closed edge has none to run on past
                let own = edge_of(b.edge()).and_then(|((curve, over), _)| {
                    let ends = [over.min(), over.max()].map(|t| curve.point(t));
                    ((ends[0] - ends[1]).length() > tol).then_some(ends)
                });
                for (ia, ra) in a.rails().iter().enumerate() {
                    for rb in b.rails() {
                        if ra.face() != rb.face() || ra.is_pole() || rb.is_pole() {
                            continue;
                        }
                        // the pin's prune (`band_reach_bound`)
                        if let Some(wide) = crate::touch::band_width_bound(rb, &run)
                            && crate::touch::band_clear(ra, rb, &run, wide, apart, margin)
                        {
                            continue;
                        }
                        // (PF2286) a straight band's rail: the closed form, no samples owed
                        if crate::touch::straight_band_clear(ra, rb, &run, tol) {
                            continue;
                        }
                        let inside =
                            crate::touch::rail_in_band(ra, rb, &run, own, tol, budget, self.stop)
                                .map_err(|e| match e {
                                TouchError::Exhausted(x) => InsertError::Exhausted(x),
                                TouchError::Crossings { face, cause } => {
                                    InsertError::BandCrossings { face, cause }
                                }
                                // the band test judges no pair of rails for crossing
                                TouchError::Cross(_)
                                | TouchError::PastEnds(_)
                                | TouchError::Stopped => InsertError::Stopped,
                            })?;
                        let edges = [a.edge(), b.edge()];
                        // whether a sample inside the band lies on rail `a`'s face
                        let mut counted = false;
                        for x in &inside {
                            // the pin's `sample_off_face`: a sample off its face is dropped,
                            // beside the edge (#18823) as past its end (#18563)
                            if !crate::planar_bands::face_holds(
                                body,
                                ra.face(),
                                x.point,
                                budget,
                                self.stop,
                            )? {
                                continue;
                            }
                            counted = true;
                            if let Some(end) = x.past_end {
                                match self.past_end_band(
                                    &faces,
                                    b.edge(),
                                    ra.face(),
                                    end,
                                    x.point,
                                    budget,
                                )? {
                                    PastEndBand::Clear => {}
                                    PastEndBand::Refused => {
                                        return Err(InsertError::BandsCross {
                                            edges,
                                            face: ra.face(),
                                            at: x.point,
                                            past_ends: Vec::new(),
                                            near_ends: Vec::new(),
                                        });
                                    }
                                    PastEndBand::FreeEnd => {
                                        // (#22798) past a free end of edge `a` too: noted
                                        if !past_free_end(body, a.edge(), &blended, x.point, tol) {
                                            return Err(InsertError::BandsCross {
                                                edges,
                                                face: ra.face(),
                                                at: x.point,
                                                past_ends: Vec::new(),
                                                near_ends: Vec::new(),
                                            });
                                        }
                                        if !crossing.iter().any(|(p, _, _)| {
                                            *p == edges || *p == [edges[1], edges[0]]
                                        }) {
                                            crossing.push((edges, ra.face(), x.point));
                                        }
                                    }
                                }
                                continue;
                            }
                            let reach = x.width + apart;
                            let near_b = x.free_ends.iter().any(|&(q, other)| {
                                !corner(q)
                                    && (x.foot - q).length() <= reach
                                    && (x.foot - other).length() > reach
                            });
                            if !(near_b && near_free_end(body, a.edge(), &blended, x.point, tol)) {
                                return Err(InsertError::BandsCross {
                                    edges,
                                    face: ra.face(),
                                    at: x.point,
                                    past_ends: Vec::new(),
                                    near_ends: Vec::new(),
                                });
                            }
                            if !near_ends
                                .iter()
                                .any(|(p, _, _)| *p == edges || *p == [edges[1], edges[0]])
                            {
                                near_ends.push((edges, ra.face(), x.point));
                            }
                        }
                        if !counted && !sampled.contains(&[ca, fa, ia]) {
                            sampled.push([ca, fa, ia]);
                        }
                    }
                }
            }
        }
        // (#19967) the pairs meeting near free ends, with those crossing past them (#22798):
        // the pin's `bands_meeting_at_free_ends`
        if let Some(&(edges, face, at)) = near_ends.first() {
            let mut pairs: Vec<[EdgeId; 2]> = near_ends.iter().map(|x| x.0).collect();
            for &(p, _, _) in &crossing {
                if !pairs.iter().any(|q| *q == p || *q == [p[1], p[0]]) {
                    pairs.push(p);
                }
            }
            return Err(InsertError::BandsCross {
                edges,
                face,
                at,
                past_ends: Vec::new(),
                near_ends: pairs,
            });
        }
        // (#22798) the pairs crossing only past free ends of both edges, which the rounds
        // built in turns mitre ([`crossing_in_turns`]): the pin's `bands_crossing_past_ends`
        if let Some(&(edges, face, at)) = crossing.first() {
            return Err(InsertError::BandsCross {
                edges,
                face,
                at,
                past_ends: crossing.iter().map(|x| x.0).collect(),
                near_ends: Vec::new(),
            });
        }
        // a rail read at samples owes their proof (row `PF1940`)
        for rail in sampled {
            self.open.push(OpenRail {
                rail,
                end: 0,
                gap: 0.0,
                owed: Owed::RailBand,
            });
        }
        Ok(())
    }

    /// The pin's judgement of a sample of rail `a` found in band `b`'s run-on past an end
    /// `end` of `b`'s edge (#18563; [`crate::touch::rail_in_band`]'s
    /// [`InBand::past_end`](crate::touch::InBand)), on its `face` (the caller drops one off
    /// it, the pin's `sample_off_face`). Where other blended edges meet
    /// `b`'s edge at `end` (a corner, #21749), the sample refuses only inside the corner's
    /// wedge ([`crate::touch::in_corner_wedge`], over those edges' blends' rails on `face`,
    /// closed edges left out). At a free end, the caller tests edge `a` (#22798).
    fn past_end_band(
        &self,
        faces: &[(usize, usize, &BlendFace)],
        b: EdgeId,
        face: FaceId,
        end: Point3,
        sample: Point3,
        budget: &mut Budget,
    ) -> Result<PastEndBand, InsertError> {
        let body = self.body;
        let tol = body.resolution().approx().mm();
        let apart = 10.0 * tol;
        // `b`'s vertex at `end`, and the other blended edges there
        let Some(edge_b) = body.edge(b) else {
            return Ok(PastEndBand::FreeEnd);
        };
        let at = [edge_b.start(), edge_b.end()]
            .into_iter()
            .find(|v| (v.point() - end).length() <= tol)
            .map(scx_brep::Vertex::id);
        let others: Vec<EdgeId> = at.map_or_else(Vec::new, |v| {
            let mut o: Vec<EdgeId> = faces
                .iter()
                .map(|x| x.2.edge())
                .filter(|&e| {
                    e != b
                        && body
                            .edge(e)
                            .is_some_and(|x| x.start().id() == v || x.end().id() == v)
                })
                .collect();
            o.sort_unstable();
            o.dedup();
            o
        });
        if others.is_empty() {
            return Ok(PastEndBand::FreeEnd);
        }
        // the other open edges' blends' rails on the face
        let open = |e: EdgeId| {
            body.edge(e).is_some_and(|x| match x.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.min()) - curve.point(interval.max())).length() > tol
                }
                EdgeShape::Collapsed => false,
            })
        };
        let rails: Vec<&FaceRail> = faces
            .iter()
            .filter(|x| others.contains(&x.2.edge()) && open(x.2.edge()))
            .flat_map(|x| x.2.rails())
            .filter(|r| r.face() == face)
            .collect();
        let wedge =
            crate::touch::in_corner_wedge(&rails, end, sample, tol, apart, budget, self.stop)
                .map_err(|e| match e {
                    TouchError::Exhausted(x) => InsertError::Exhausted(x),
                    _ => InsertError::Stopped,
                })?;
        Ok(if wedge {
            PastEndBand::Refused
        } else {
            PastEndBand::Clear
        })
    }

    /// The vertices where rails of two blends meet on one support ([`crate::touch`], row
    /// `LP1-NG7`), each with the rail it splits: a meeting at one rail's end splits the
    /// other there, at that end's vertex; one inside both splits both at a new vertex.
    fn touch_knots(
        &mut self,
        all: &[Vec<BlendFace>],
        budget: &mut Budget,
    ) -> Result<Vec<Knot>, InsertError> {
        let surface = |f| self.draft.face(f).map(|x| &x.record().surface);
        let edge = |(chain, face): (usize, usize)| {
            all.get(chain)
                .and_then(|got| got.get(face))
                .map(BlendFace::edge)
        };
        // (#22798) a crossing past free ends of both edges, which the rounds built in turns
        // mitre ([`crossing_in_turns`])
        let blended: Vec<EdgeId> = all.iter().flatten().map(BlendFace::edge).collect();
        let (body, reach) = (self.body, self.reach);
        let past_ends = |x: &crate::touch::Cross| match x.faces.map(edge) {
            [Some(a), Some(b)] => {
                a != b
                    && past_free_end(body, a, &blended, x.point, reach)
                    && past_free_end(body, b, &blended, x.point, reach)
            }
            _ => false,
        };
        // (#19967) a crossing that is not past free ends of both edges but near them: each
        // edge's foot of it near a free end of the edge, or past one
        let near_ends = |a: EdgeId, b: EdgeId, p: Point3| {
            [a, b].into_iter().all(|e| {
                past_free_end(body, e, &blended, p, reach)
                    || near_free_end(body, e, &blended, p, reach)
            })
        };
        let meetings =
            crate::touch::meetings(all, surface, past_ends, self.reach, budget, self.stop)
                .map_err(|e| match e {
                    TouchError::Exhausted(x) => InsertError::Exhausted(x),
                    TouchError::Stopped => InsertError::Stopped,
                    TouchError::Crossings { face, cause } => {
                        InsertError::BandCrossings { face, cause }
                    }
                    TouchError::Cross(x) => match x.faces.map(edge) {
                        [Some(a), Some(b)] => InsertError::BandsCross {
                            edges: [a, b],
                            face: x.support,
                            at: x.point,
                            past_ends: Vec::new(),
                            near_ends: if a != b && near_ends(a, b, x.point) {
                                vec![[a, b]]
                            } else {
                                Vec::new()
                            },
                        },
                        _ => InsertError::Full,
                    },
                    TouchError::PastEnds(xs) => {
                        let pairs: Vec<[EdgeId; 2]> = xs
                            .iter()
                            .filter_map(|x| match x.faces.map(edge) {
                                [Some(a), Some(b)] => Some([a, b]),
                                _ => None,
                            })
                            .collect();
                        match (xs.first(), pairs.first()) {
                            (Some(x), Some(&edges)) => InsertError::BandsCross {
                                edges,
                                face: x.support,
                                at: x.point,
                                past_ends: pairs,
                                near_ends: Vec::new(),
                            },
                            _ => InsertError::Full,
                        }
                    }
                })?;
        self.bands_clear(all, budget)?;
        // a pair that meets at no vertex has none to record what it owes: each rail's own
        // first one does
        for rail in meetings.open.into_iter().flatten() {
            self.open.push(OpenRail {
                rail,
                end: 0,
                gap: 0.0,
                owed: Owed::RailMeetings,
            });
        }
        let mut knots = Vec::with_capacity(2 * meetings.at.len());
        for m in meetings.at {
            let rail = |at: &crate::touch::RailAt| {
                all.get(at.chain)
                    .and_then(|got| got.get(at.face))
                    .and_then(|f| f.rails().get(at.rail).map(|r| (f, r)))
                    .ok_or(InsertError::Full)
            };
            let (_, ra) = rail(&m.a)?;
            let support = ra.face();
            let (split, vertex) = match (m.a.end, m.b.end) {
                (Some(k), None) | (None, Some(k)) => {
                    let (at, other) = if m.a.end.is_some() {
                        (&m.a, m.b)
                    } else {
                        (&m.b, m.a)
                    };
                    let (f, r) = rail(at)?;
                    let ends = self
                        .draft
                        .edge(f.edge())
                        .map(scx_brep::Edge::ends)
                        .ok_or(InsertError::Full)?;
                    let old = seam_keys(f, ends);
                    let t = if k == 0 {
                        r.over().min()
                    } else {
                        r.over().max()
                    };
                    let id = self.vertex_at(
                        old.get(k).copied().ok_or(InsertError::Full)?,
                        r.curve().point(t),
                        Some(support),
                    )?;
                    (vec![other], id)
                }
                _ => {
                    let id = self.draft.add_vertex(VertexRecord::new(m.point))?;
                    // where two rails meet: on their support (row PF1702)
                    self.draft.derive(id, Origin::Face(support))?;
                    (vec![m.a, m.b], id)
                }
            };
            if !m.proved {
                self.owe(vertex, m.gap, Owed::RailMeetings);
            }
            for at in split {
                knots.push(Knot {
                    chain: at.chain,
                    face: at.face,
                    rail: at.rail,
                    t: at.t,
                    vertex,
                    support,
                    along: m.along,
                });
            }
        }
        Ok(knots)
    }

    /// `face`'s two loops through `v`, where two blends' rails meet (row `LP1-NG7`), made
    /// one: the first walked from `v` back to it, then the second.
    fn pinch(&mut self, face: FaceId, v: VertexId) -> Result<(), InsertError> {
        let bad = InsertError::Loop { face };
        let rec = self
            .draft
            .face(face)
            .ok_or_else(|| bad.clone())?
            .record()
            .clone();
        let ends = self.use_ends(&rec);
        let mut through = ends.iter().enumerate().filter_map(|(l, uses)| {
            uses.iter()
                .position(|e| e.is_some_and(|[s, _]| s == v))
                .map(|k| (l, k))
        });
        let (Some((la, ka)), Some((lb, kb))) = (through.next(), through.next()) else {
            return Ok(());
        };
        self.draft
            .edit_face(face, |rec| {
                let mut b = rec.loops.remove(lb).uses;
                b.rotate_left(kb);
                if let Some(a) = rec.loops.get_mut(la) {
                    a.uses.rotate_left(ka);
                    a.uses.extend(b);
                }
            })
            .ok_or(bad)
    }

    /// Row `PF2639`: the reach of rail `r` of face `f` (of chain `chain`) at spine parameter
    /// `t`: [`vertex_reach`] from its run's bound over the spans that hold `t`
    /// ([`crate::Run::bound_held`]), or, for a roll-on's piece (row `BL47b`, traced apart
    /// from the chain's runs), from the rail's own bound. Never wider than the insert's
    /// whole reach; that whole reach where neither is known. Interior spans whose
    /// certificates are loose (a procedural net's wide jets) no longer widen the reach at
    /// every rail end of the insert, where it merged ends 1.7 mm apart.
    fn end_reach(&self, chain: usize, f: &BlendFace, r: &FaceRail, t: f64, piece: bool) -> Reach {
        let held = if piece {
            r.bound()
        } else {
            self.plan
                .chains()
                .get(chain)
                .and_then(crate::Planned::trace)
                .and_then(|tr| tr.runs().iter().find(|run| run.edge() == f.edge()))
                .and_then(|run| run.bound_held(t))
        };
        match held {
            Some(b) if b.is_finite() => Reach::Local(vertex_reach(self.tol, b).min(self.reach)),
            _ => Reach::Wide(self.reach),
        }
    }

    /// Whether `f` is a roll-on's piece past a seam (row `BL47b`): its seam end is at the
    /// join, not at its edge's own vertex there (the run before the seam ends at its own).
    fn is_piece(&self, f: &BlendFace) -> bool {
        let Some(ends) = self.draft.edge(f.edge()).map(scx_brep::Edge::ends) else {
            return false;
        };
        // row PF2075: on a closed edge a face ending at a seam is a piece of the round round
        // it, whatever vertex the seam is at
        let closed = ends[0] == ends[1];
        f.ends()
            .iter()
            .zip(ends)
            .any(|(end, v)| matches!(end, FaceEnd::Seam { vertex, .. } if closed || *vertex != v))
    }

    /// The seam a roll-on's piece to its run's own end `v` on `e` rolled on over (row
    /// `PF1002`, [`crate::trace::Toward::End`]). A link may roll on at both its ends (row
    /// `PF1157`), each piece over its own crossing toward its own end.
    fn end_seam(&self, e: EdgeId, v: VertexId) -> Option<EdgeId> {
        let planned = corner::planned_of(self.plan, e)?;
        let runs = planned.trace()?.runs();
        planned
            .seams()
            .iter()
            .find(|s| {
                s.next.is_none()
                    && s.at.vertex == v
                    && runs.get(s.run).is_some_and(|r| r.edge() == e)
            })
            .map(|s| s.boundary)
    }

    /// Whether `face`'s loops use `edge`.
    fn uses(&self, face: FaceId, edge: EdgeId) -> bool {
        self.draft.face(face).is_some_and(|f| {
            f.record()
                .loops
                .iter()
                .any(|l| l.uses.iter().any(|u| u.edge == edge))
        })
    }

    /// Whether the run of `e` that rolls on toward its end `v` ([`Self::end_seam`]) lies on
    /// `e`'s own two faces (row `PF2489`): `false` for a run on a smooth neighbour of its
    /// edge's face that rolls back onto that face.
    fn end_run_on_own(&self, e: EdgeId, v: VertexId) -> bool {
        let Some(planned) = corner::planned_of(self.plan, e) else {
            return true;
        };
        let Some(runs) = planned.trace().map(crate::trace::Trace::runs) else {
            return true;
        };
        let Some(own) = self
            .body
            .edge(e)
            .map(|x| x.fins().map(|f| f.face).collect::<Vec<_>>())
        else {
            return true;
        };
        planned
            .seams()
            .iter()
            .filter(|s| s.next.is_none() && s.at.vertex == v)
            .filter_map(|s| runs.get(s.run))
            .filter(|r| r.edge() == e)
            .all(|r| own.iter().all(|f| r.faces().contains(f)))
    }

    /// Row `PF2489`: the other end `a` of a link `e` at `v` whose run on a smooth neighbour
    /// rolls back onto `e`'s own face over the seam `x` from `v`, toward `a`
    /// ([`Self::end_run_on_own`]); `None` elsewhere.
    fn back_over(&self, x: EdgeId, v: VertexId) -> Option<VertexId> {
        self.draft.vertex(v)?.edges().find_map(|e| {
            let a = match e.ends() {
                [s, t] if s == v && t != v => t,
                [s, t] if t == v && s != v => s,
                _ => return None,
            };
            (self.end_seam(e.id(), a) == Some(x) && !self.end_run_on_own(e.id(), a)).then_some(a)
        })
    }

    /// Row `PF1157`: where a chain's run at its end `v` rolled on part way along its link
    /// over a seam not at `v` ([`Self::end_seam`]), the edge `x` at `v` of the face rolled
    /// off that runs to the seam's end `W` lies inside the round, as the face's part between
    /// the seam and `v` does: the edge at `W` that is neither `x` nor the seam (the end
    /// face's edge with the face rolled onto), for [`Self::run_past`] to take `x` and `W`
    /// away and re-end the seam and that edge at the rails' new ends. `None` elsewhere.
    fn rolled_past(&self, v: VertexId, x: EdgeId) -> Option<EdgeId> {
        let w = match self.draft.edge(x)?.ends() {
            [a, b] if a == v && b != v => b,
            [a, b] if b == v && a != v => a,
            _ => return None,
        };
        let at_v: Vec<EdgeId> = self
            .draft
            .vertex(v)?
            .edges()
            .map(scx_brep::Edge::id)
            .collect();
        let seam = at_v.iter().find_map(|&e| {
            // a run on a neighbour rolling back onto its own face toward `v` (row PF2489)
            // leaves nothing of that face inside the round
            if !self.end_run_on_own(e, v) {
                return None;
            }
            let seam = self.end_seam(e, v)?;
            let ends = self.draft.edge(seam)?.ends();
            (!ends.contains(&v) && ends.contains(&w)).then_some(seam)
        })?;
        let mut others = self
            .draft
            .vertex(w)?
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&g| g != x && g != seam);
        let shared = others.next()?;
        others.all(|g| g == shared).then_some(shared)
    }

    /// The closed edge of a one-link chain whose run rolls on round it over slight creases
    /// (row `PF2075`, ruled 12-08: the crossings' certified swing within the zone) or smooth
    /// seams (row `PF2381`), and the edges it crosses: decided from the plan alone. Such a
    /// roll-on's pieces join the run itself past the edge's vertex (their `next`); no other
    /// seam of a one-link chain has one.
    fn creased_closed(&self) -> Option<(EdgeId, Vec<EdgeId>)> {
        for c in self.plan.chains() {
            let [link] = c.chain().links() else {
                continue;
            };
            let mut creases: Vec<EdgeId> = c
                .seams()
                .iter()
                .filter(|s| s.next.is_some())
                .map(|s| s.boundary)
                .collect();
            if creases.is_empty() {
                continue;
            }
            let [a, b] = self.body.edge(link.edge())?.ends();
            if a != b {
                continue;
            }
            creases.sort_unstable();
            creases.dedup();
            return Some((link.edge(), creases));
        }
        None
    }

    /// Row `PF2075` (ruled 12-08): the pieces of a closed round that rolls on round its edge
    /// over slight creases ([`Self::creased_closed`]), written into its supports. `free` are
    /// the roll-on pieces' rails, each face's joined end to end ([`joined_on`]); those of
    /// other chains are given back for [`Self::splice_piece`].
    ///
    /// - Each crease edge the rails cross is notched: split at its two crossings (the rails'
    ///   vertices there, the edge's feet within the reach), its middle (inside the round)
    ///   taken out of both its faces. The far face's piece then fills the gap as any piece
    ///   does ([`Self::splice_piece`]).
    /// - The face the round runs on whole (one piece closed on itself, at the edge's vertex)
    ///   takes the ring in place of the edge's use, and its seam at the vertex is re-ended at
    ///   the ring's vertex ([`Self::reend`]).
    /// - The face the rails cross off and back onto loses the edge's loop, and its uses and
    ///   pieces are chained into loops ([`Self::reloop`]): two outer loops are two faces on
    ///   the one surface (the pin's test: one face more than the body and the round).
    ///
    /// # Errors
    ///
    /// [`InsertError::Trim`] where a crease edge is not crossed at exactly two rail vertices;
    /// [`InsertError::Loop`] where a face's loops do not close or turn as read.
    fn creased_ring(
        &mut self,
        free: Vec<FreePiece>,
        budget: &mut Budget,
    ) -> Result<Vec<FreePiece>, InsertError> {
        let Some((edge, creases)) = self.creased_closed() else {
            return Ok(free);
        };
        let Some([v, _]) = self.draft.edge(edge).map(scx_brep::Edge::ends) else {
            return Ok(free);
        };
        // the pieces of this round: those whose join is the edge's vertex
        let (mine, others): (Vec<_>, Vec<_>) = free.into_iter().partition(|p| p.3 == v);
        let mut ends: Vec<VertexId> = mine.iter().flat_map(|p| p.2).collect();
        ends.sort_unstable();
        ends.dedup();
        for crease in creases {
            budget.charge(1)?;
            self.notch_at(crease, &ends, v, budget)?;
        }
        let mut on_faces: Vec<(FaceId, Vec<FacePiece>)> = Vec::new();
        for (face, news, ends, _) in mine {
            if ends[0] == ends[1] {
                self.ring_on(face, edge, v, &news, budget)?;
                continue;
            }
            match on_faces.iter_mut().find(|f| f.0 == face) {
                Some((_, pieces)) => pieces.push((news, ends)),
                None => on_faces.push((face, vec![(news, ends)])),
            }
        }
        for (face, pieces) in on_faces {
            let holds_edge = self.draft.face(face).is_some_and(|f| {
                f.record()
                    .loops
                    .iter()
                    .any(|l| l.uses.iter().any(|u| u.edge == edge))
            });
            if let ([(news, ends)], false) = (pieces.as_slice(), holds_edge) {
                self.splice_piece(face, news, *ends, v)?;
                continue;
            }
            self.reloop(face, edge, pieces)?;
        }
        Ok(others)
    }

    /// Row `PF2361`: each two-ended sliver ([`crate::overflow`]'s `Notched`): its far edge is
    /// notched at the two of the rail pieces' ends on it ([`Self::notch_at`]), so the pieces
    /// on the face rolled onto fill the notch's gap as any piece does
    /// ([`Self::splice_piece`]), and the face rolled off, which lost the rounded edge and the
    /// notch's middle, is chained into its loops ([`Self::reloop`]): the consumed region
    /// runs across it from the far edge to the rounded edge, so its two sides are two faces
    /// (the pin's 21 faces on 17991#8).
    ///
    /// # Errors
    ///
    /// [`InsertError::Trim`] where the far edge is not crossed at exactly two piece ends;
    /// [`InsertError::Loop`] where the face rolled off's loops do not close or turn as read.
    fn notched_slivers(
        &mut self,
        free: &[FreePiece],
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        for n in self.rolls.notched().collect::<Vec<_>>() {
            budget.charge(1)?;
            let mut ends: Vec<VertexId> = free
                .iter()
                .filter(|p| p.0 == n.onto)
                .flat_map(|p| p.2)
                .collect();
            ends.sort_unstable();
            ends.dedup();
            // the old vertex a piece joins, named by a refused notch
            let v = free
                .iter()
                .find(|p| p.0 == n.onto)
                .map(|p| p.3)
                .ok_or(InsertError::Loop { face: n.onto })?;
            self.notch_at(n.far, &ends, v, budget)?;
            self.reloop(n.off, n.edge, Vec::new())?;
        }
        Ok(())
    }

    /// Splits crease edge `crease` at the two of the rails' vertices `ends` on it and takes
    /// its middle out of both its faces' loops ([`Self::creased_ring`]).
    fn notch_at(
        &mut self,
        crease: EdgeId,
        ends: &[VertexId],
        v: VertexId,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let trim = InsertError::Trim {
            edge: crease,
            vertex: v,
        };
        let Some(EdgeShape::Curve { curve, interval }) =
            self.draft.edge(crease).map(|e| e.geometry().shape.clone())
        else {
            return Err(trim);
        };
        let mut on: Vec<(f64, VertexId)> = Vec::with_capacity(2);
        for &w in ends {
            let Some(p) = self.draft.vertex(w).map(scx_brep::Vertex::point) else {
                continue;
            };
            if let Some(Inversion::Inside(foot)) =
                invert_on(&curve, &interval, p, budget, self.stop)?
                && foot.distance <= self.reach
            {
                on.push((foot.at, w));
            }
        }
        on.sort_by(|a, b| a.0.total_cmp(&b.0));
        let [(lo, w_lo), (hi, w_hi)] = on.as_slice() else {
            return Err(trim);
        };
        let (cut_lo, middle) = self
            .draft
            .split_edge(crease, *lo)
            .map_err(|_| trim.clone())?;
        let (cut_hi, _) = self
            .draft
            .split_edge(middle, *hi)
            .map_err(|_| trim.clone())?;
        self.merge_vertex(cut_lo, *w_lo)?;
        self.merge_vertex(cut_hi, *w_hi)?;
        let faces: Vec<FaceId> = self
            .draft
            .edge(middle)
            .map_or_default(|e| e.fins().map(|f| f.face).collect());
        for f in faces {
            self.draft
                .edit_face(f, |rec| {
                    for l in &mut rec.loops {
                        l.uses.retain(|u| u.edge != middle);
                    }
                })
                .ok_or(InsertError::Loop { face: f })?;
        }
        self.draft.remove_edge(middle);
        Ok(())
    }

    /// The round's rails on the face it runs on whole, one ring `news` closed at a vertex on
    /// the face's seam at the edge's vertex `v`, in place of `edge`'s use; the seam re-ended
    /// at the ring's vertex ([`Self::creased_ring`]).
    fn ring_on(
        &mut self,
        face: FaceId,
        edge: EdgeId,
        v: VertexId,
        news: &[EdgeUse],
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let bad = InsertError::Loop { face };
        let all: Vec<EdgeId> = self.draft.face(face).map_or_default(|f| {
            f.record()
                .loops
                .iter()
                .flat_map(|l| l.uses.iter().map(|u| u.edge))
                .collect()
        });
        let seam = all
            .iter()
            .copied()
            .find(|e| *e != edge && all.iter().filter(|x| *x == e).count() == 2)
            .ok_or_else(|| bad.clone())?;
        // the ring's vertices, each use's start
        let starts: Vec<VertexId> = news
            .iter()
            .map(|u| {
                let [a, b] = self.draft.edge(u.edge).map(scx_brep::Edge::ends)?;
                Some(if u.sense == Sense::Forward { a } else { b })
            })
            .collect::<Option<_>>()
            .ok_or_else(|| bad.clone())?;
        let ends = self
            .draft
            .edge(seam)
            .map(scx_brep::Edge::ends)
            .ok_or_else(|| bad.clone())?;
        // the ring from where it crosses the seam: the seam's end the rails' crossings cut
        // it at (a ring vertex), else the edge's vertex, the seam re-ended at the ring's
        // vertex nearest its curve
        let at = match ends.iter().find_map(|u| starts.iter().position(|s| s == u)) {
            Some(k) => k,
            None if ends.contains(&v) => {
                self.reend(seam, v, v, budget)?;
                let ends = self
                    .draft
                    .edge(seam)
                    .map(scx_brep::Edge::ends)
                    .ok_or_else(|| bad.clone())?;
                ends.iter()
                    .find_map(|u| starts.iter().position(|s| s == u))
                    .ok_or_else(|| bad.clone())?
            }
            None => return Err(bad),
        };
        let mut news = news.to_vec();
        news.rotate_left(at);
        let n = self.draft.edit_face(face, |rec| {
            let mut n = 0;
            for l in &mut rec.loops {
                let Some(k) = l.uses.iter().position(|u| u.edge == edge) else {
                    continue;
                };
                let sense = l.uses.get(k).map_or(Sense::Forward, |u| u.sense);
                let mut put: Vec<EdgeUse> = news.clone();
                if sense == Sense::Reversed {
                    turned_uses(&mut put);
                }
                l.uses.splice(k..=k, put);
                n += 1;
            }
            n
        });
        if n == Some(1) { Ok(()) } else { Err(bad) }
    }

    /// The face the round's rails cross off and back onto ([`Self::creased_ring`]): `edge`'s
    /// use leaves it (its loop with it), and its uses left and the rails' `pieces` are
    /// chained end to end into loops. Every loop outer: the first stays `face`, each other a
    /// new face on its surface, a piece of it.
    fn reloop(
        &mut self,
        face: FaceId,
        edge: EdgeId,
        pieces: Vec<FacePiece>,
    ) -> Result<(), InsertError> {
        let bad = InsertError::Loop { face };
        let rec = self
            .draft
            .face(face)
            .ok_or_else(|| bad.clone())?
            .record()
            .clone();
        let ends_of = |u: &EdgeUse| {
            let [a, b] = self.draft.edge(u.edge).map(scx_brep::Edge::ends)?;
            Some(if u.sense == Sense::Forward {
                [a, b]
            } else {
                [b, a]
            })
        };
        let mut pool: Vec<(EdgeUse, [VertexId; 2])> = Vec::new();
        for u in rec.loops.iter().flat_map(|l| &l.uses) {
            if u.edge == edge {
                continue;
            }
            pool.push((u.clone(), ends_of(u).ok_or_else(|| bad.clone())?));
        }
        let mut free = pieces;
        let mut loops: Vec<LoopRecord> = Vec::new();
        while !pool.is_empty() {
            let (first, [start, mut at]) = pool.remove(0);
            let mut lp = vec![first];
            while at != start {
                if let Some(k) = pool.iter().position(|(_, e)| e[0] == at) {
                    let (u, e) = pool.remove(k);
                    lp.push(u);
                    at = e[1];
                    continue;
                }
                let k = free
                    .iter()
                    .position(|(_, e)| e.contains(&at))
                    .ok_or_else(|| bad.clone())?;
                let (mut uses, e) = free.remove(k);
                at = if e[0] == at {
                    e[1]
                } else {
                    turned_uses(&mut uses);
                    e[0]
                };
                lp.extend(uses);
            }
            loops.push(LoopRecord::new(lp));
        }
        if !free.is_empty() {
            return Err(bad);
        }
        if loops.iter().any(|l| l.is_outer(&rec.surface) != Some(true)) {
            return Err(bad);
        }
        let mut loops = loops.into_iter();
        let kept = loops.next().ok_or_else(|| bad.clone())?;
        self.draft
            .edit_face(face, |r| r.loops = vec![kept])
            .ok_or_else(|| bad.clone())?;
        for lp in loops {
            let mut r = rec.clone();
            r.loops = vec![lp];
            let id = self.draft.add_face(r)?;
            self.draft.derive(id, Origin::Face(face))?;
        }
        Ok(())
    }

    /// Row `PF2402`: the uses `news` of a rail's part past its crossing of the split `seam`
    /// at the spine's `t` (the rail's 3-D `curve`), moved by whole periods into the window
    /// the split's own use on `onto` lies in: the two faces hold one surface, but each its
    /// own turn of a periodic one.
    fn in_split_window(
        &self,
        onto: FaceId,
        seam: EdgeId,
        curve: &Curve,
        t: f64,
        mut news: Vec<EdgeUse>,
    ) -> Result<Vec<EdgeUse>, InsertError> {
        let bad = || InsertError::Loop { face: onto };
        let face = self.draft.face(onto).ok_or_else(bad)?;
        let domain = face.surface().domain();
        let periods = [domain.u.period(), domain.v.period()];
        if periods == [None, None] {
            return Ok(news);
        }
        let Some((pc, over)) =
            face.record()
                .loops
                .iter()
                .flat_map(|l| &l.uses)
                .find_map(|u| match (&u.geom, u.edge == seam) {
                    (UseGeom::Pcurve { curve, interval }, true) => Some((curve.clone(), *interval)),
                    _ => None,
                })
        else {
            return Err(bad());
        };
        // the split's use near the crossing, and the rail's first use there
        let Some(EdgeShape::Curve {
            curve: seam_curve, ..
        }) = self.draft.edge(seam).map(|e| e.geometry().shape.clone())
        else {
            return Err(bad());
        };
        let at = curve.point(t);
        let s = match seam_curve.invert(at, Some(&over)) {
            Ok(Inversion::Inside(f)) => f.at,
            _ => return Err(bad()),
        };
        let theirs = pc.point(s);
        let Some(UseGeom::Pcurve {
            curve: ours,
            interval,
        }) = news.first().map(|u| &u.geom)
        else {
            return Err(bad());
        };
        let near = if (interval.min() - t).abs() <= (interval.max() - t).abs() {
            interval.min()
        } else {
            interval.max()
        };
        let gap = theirs - ours.point(near);
        let w = |g: f64, p: Option<f64>| p.map_or(0.0, |p| (g / p).round());
        let m = [w(gap.x, periods[0]), w(gap.y, periods[1])];
        if m == [0.0, 0.0] {
            return Ok(news);
        }
        for u in &mut news {
            if let UseGeom::Pcurve { curve, .. } = &mut u.geom {
                *curve = scx_brep::pcurve::shifted(curve, m, periods).ok_or_else(bad)?;
            }
        }
        Ok(news)
    }

    /// A roll-on piece's rail (row `BL47b`) put in its support's loop: between the two uses
    /// that end at its end vertices `ends` (or at the old join `join`, whose other edge is
    /// re-ended to the piece's end later). Its support's other rails are in place by then
    /// (the piece follows its chain's runs), so the loop has exactly one such gap.
    fn splice_piece(
        &mut self,
        face: FaceId,
        news: &[EdgeUse],
        ends: [VertexId; 2],
        join: VertexId,
    ) -> Result<(), InsertError> {
        let bad = InsertError::Loop { face };
        let rec = self
            .draft
            .face(face)
            .ok_or_else(|| bad.clone())?
            .record()
            .clone();
        let span = |u: &EdgeUse| {
            let [a, b] = self.draft.edge(u.edge).map(scx_brep::Edge::ends)?;
            Some(if u.sense == Sense::Forward {
                [a, b]
            } else {
                [b, a]
            })
        };
        let [p0, p1] = ends;
        let mut at = None;
        for (li, l) in rec.loops.iter().enumerate() {
            let n = l.uses.len();
            for k in 0..n {
                let (Some(u), Some(w)) = (l.uses.get(k), l.uses.get((k + 1) % n)) else {
                    continue;
                };
                let (Some([_, from]), Some([to, _])) = (span(u), span(w)) else {
                    return Err(bad);
                };
                let sense = match (from, to) {
                    (a, b) if a == b => continue,
                    (a, b) if (a == p0 || a == join) && b == p1 => Sense::Forward,
                    (a, b) if a == p0 && b == join => Sense::Forward,
                    (a, b) if (a == p1 || a == join) && b == p0 => Sense::Reversed,
                    (a, b) if a == p1 && b == join => Sense::Reversed,
                    _ => continue,
                };
                if at.replace((li, k + 1, sense)).is_some() {
                    return Err(bad);
                }
            }
        }
        let (li, k, sense) = at.ok_or_else(|| bad.clone())?;
        let mut put: Vec<EdgeUse> = news
            .iter()
            .cloned()
            // a use turned in `news` stays turned against the rest (`joined_on`)
            .map(|mut x| {
                x.sense = if x.sense == Sense::Forward {
                    sense
                } else {
                    sense.reversed()
                };
                x
            })
            .collect();
        if sense == Sense::Reversed {
            put.reverse();
        }
        self.draft
            .edit_face(face, |rec| {
                if let Some(l) = rec.loops.get_mut(li) {
                    l.uses.splice(k..k, put);
                }
            })
            .ok_or(bad)
    }

    /// A pole's rail (row `BL31b`): one vertex at its point, made at both old ends of the
    /// edge, and the collapsed edge the round's face goes round it by. The support lets go
    /// of the old edge with nothing in its place: the rails beside it on the support end at
    /// the vertex. A support left with no edge (a face the round takes whole, a dome's top)
    /// is removed.
    fn pole(
        &mut self,
        f: &BlendFace,
        r: &FaceRail,
        ends: [VertexId; 2],
    ) -> Result<Piece, InsertError> {
        let over = r.over();
        let p = r.curve().point(over.mid());
        let v = self.vertex_at(ends[0], p, Some(r.face()))?;
        if ends[1] != ends[0] {
            let there = self
                .verts
                .iter()
                .filter(|n| n.at == ends[1] && (n.point - p).length() <= self.reach)
                .map(|n| n.id)
                .next();
            match there {
                Some(id) if id != v => return Err(InsertError::Rib { vertex: ends[1] }),
                Some(_) => {}
                None => self.verts.push(NewVertex {
                    at: ends[1],
                    id: v,
                    point: p,
                    faces: vec![r.face()],
                    local: None,
                }),
            }
        }
        let id = self
            .draft
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))?;
        // the pole rail lies on its support (row PF1702)
        self.draft.derive(id, Origin::Face(r.face()))?;
        let (old, against) = self.rolls.replaced(r.face(), f.edge(), &self.cleared);
        let against = against != f.against;
        self.replace_use(r.face(), old, &[], against)?;
        let face = r.face();
        let empty = self
            .draft
            .edit_face(face, |rec| {
                rec.loops.retain(|l| !l.uses.is_empty());
                rec.loops.is_empty()
            })
            .ok_or(InsertError::Loop { face })?;
        if empty {
            self.draft
                .remove_face(face)
                .ok_or(InsertError::Loop { face })?;
            self.gone.push(face);
        }
        Ok((id, [v, v], over))
    }

    /// Takes out each seam that lies inside a closed round's band, with its pole's collapsed
    /// edges and the pole, before the rails are written (row `PF1`, the pin's
    /// `seams_short_of_rails`, [`crate::short_seam`]): the round's rail on the sphere is then
    /// its support's whole loop there.
    fn drop_short_seams(&mut self) -> Result<(), InsertError> {
        for c in self.plan.corners() {
            for s in c.short_seams() {
                let gone: Vec<EdgeId> = core::iter::once(s.seam)
                    .chain(s.more.iter().copied())
                    .chain(s.collapsed.iter().copied())
                    .collect();
                self.draft
                    .edit_face(s.face, |rec| {
                        for l in &mut rec.loops {
                            l.uses.retain(|u| !gone.contains(&u.edge));
                        }
                    })
                    .ok_or(InsertError::Loop { face: s.face })?;
                for x in gone {
                    self.draft.remove_edge(x);
                }
                self.draft.remove_vertex(s.pole);
                // where the seam's pieces met with no touch recorded, nothing stays
                for &w in &s.joints {
                    self.draft.remove_vertex(w);
                }
                // over the top (row PF1100): each touch stays, a loop of the other face's
                // collapsed edge there
                let mut lone = Vec::with_capacity(s.touches.len());
                for &(w, touch) in &s.touches {
                    let (Some(at), Some(Surface::Sphere(sphere))) = (
                        self.draft.vertex(w),
                        self.draft.face(s.face).map(scx_brep::Face::surface),
                    ) else {
                        return Err(InsertError::Loop { face: s.face });
                    };
                    let uv = sphere.invert(at.point(), None).foot().at;
                    lone.push(LoopRecord::new(vec![EdgeUse::new(
                        touch,
                        Sense::Reversed,
                        UseGeom::Point(uv),
                    )]));
                }
                if !lone.is_empty() {
                    self.draft
                        .edit_face(s.face, |rec| rec.loops.extend(lone))
                        .ok_or(InsertError::Loop { face: s.face })?;
                }
                // through a hole (row PF2896): the hole's edges, left in the face's loop
                // with the rim's, become the hole's own loop
                if !s.mouths.is_empty()
                    && !crate::short_seam::split_holes(self.draft, s.face, &s.mouths)
                {
                    return Err(InsertError::Loop { face: s.face });
                }
            }
        }
        Ok(())
    }

    /// Each hole's loop split off by [`Self::drop_short_seams`] placed against the face's
    /// first loop, the rail's, once the rails are written (row `PF2896`).
    fn place_short_seam_holes(&mut self) -> Result<(), InsertError> {
        for c in self.plan.corners() {
            for s in c.short_seams() {
                if !s.mouths.is_empty()
                    && !crate::short_seam::place_holes(self.draft, s.face, &s.mouths)
                {
                    return Err(InsertError::Loop { face: s.face });
                }
            }
        }
        Ok(())
    }

    /// The spine parameters, in increasing order, where a closed edge's rail `r` crosses
    /// each other edge of its support at the edge's one vertex `v` that the rail's own end
    /// misses (a seam running down the face from the rim, where the round's section through
    /// the vertex is not the seam's: a rim on a tilted plane). With `closed` false, `r` is
    /// the rail of one edge of a chain that runs on smoothly through `v`
    /// ([`JoinKind::Plain`]): the other edge there may cross this rail or the next edge's,
    /// so a rail that it does not cross gives no parameter, not a refusal; the edge that no
    /// rail crosses is refused when it is re-ended (row BL33). Each is the root of the
    /// rail's signed offset across the other edge, `(R(t) - C(s)) . (C'(s) x N)` with `C(s)`
    /// the rail point's foot on the edge and `N` the support's normal there, bracketed on a
    /// grid of the run and bisected; of the roots, the one whose foot lies on the edge
    /// within the reach is kept. An open rail said to have none is proved apart from the edge,
    /// or answered as unproved. Nothing is solved where the rail's end already meets the
    /// edge (a rim square to its seam), so those rails are one edge as before.
    fn crossings(
        &self,
        v: VertexId,
        r: &FaceRail,
        closed: bool,
        budget: &mut Budget,
    ) -> Result<Crossings, InsertError> {
        let mut found = Crossings::default();
        if !closed {
            found.cuts = self.seam_crossings(v, r, budget)?;
        }
        let Some(corner) = self.plan.corner(v) else {
            return Ok(found);
        };
        if !closed && corner.kind() != CornerKind::Join(JoinKind::Plain) {
            return Ok(found);
        }
        // a closed rail at a cliff (row SE1g) leaves the cliff at both its ends
        let both = !closed || corner.kind() == CornerKind::Join(JoinKind::Cliff);
        let others = corner.others().to_vec();
        for x in others {
            let Some(e) = self.draft.edge(x) else {
                continue;
            };
            if !e.fins().any(|fin| fin.face == r.face()) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = e.geometry().shape.clone() else {
                continue;
            };
            let over = r.over();
            let stop = self.stop;
            // the rail's end meets the edge within reach of the edge itself: a foot past the
            // edge's end is the nearer end's (an end on the seam's vertex read an ulp past it
            // is on the seam, row PF2471)
            let mut meets = |t: f64| -> Result<bool, InsertError> {
                let p = r.curve().point(t);
                let inv = invert_on(&curve, &interval, p, budget, stop)?;
                Ok(inv
                    .is_some_and(|inv| curve.foot_within(&interval, p, inv).distance <= self.reach))
            };
            if meets(over.min())? || (both && meets(over.max())?) {
                continue;
            }
            let support = self
                .draft
                .face(r.face())
                .ok_or_else(|| InsertError::Loop { face: r.face() })?
                .record()
                .surface
                .clone();
            budget.charge(1)?;
            let seam = e.fins().filter(|fin| fin.face == r.face()).count() == 2;
            // the edge's end at the corner, where it is cut first (both ends at a closed one)
            let ends = e.geometry().ends;
            let from = (ends[0] != ends[1]).then(|| {
                if ends[0] == v {
                    interval.min()
                } else {
                    interval.max()
                }
            });
            let t = crossing(
                &curve, &interval, r, &support, self.reach, from, budget, self.stop,
            )?
            .filter(|(t, _)| over.min() < *t && *t < over.max());
            match t {
                Some((t, gap)) => {
                    let places = r
                        .curve()
                        .proved_places(over, &curve, interval, self.reach, self.stop)?;
                    // the two meet at most once in each place, so a root in one is that
                    // place's crossing (an edge crossing the rail twice has two places)
                    let proved = places
                        .as_deref()
                        .is_some_and(|ps| ps.iter().any(|p| p.at[0].contains_value(t, 0.0)));
                    found.cuts.push(Cut { t, gap, proved });
                }
                None if closed && seam => {
                    return Err(InsertError::AtSeam {
                        seam: x,
                        face: r.face(),
                    });
                }
                None if closed => return Err(InsertError::Trim { edge: x, vertex: v }),
                None => {
                    let places = r
                        .curve()
                        .proved_places(over, &curve, interval, self.reach, self.stop)?;
                    found.unproved |= !places.is_some_and(|p| p.is_empty());
                }
            }
        }
        Ok(found)
    }

    /// Records on vertex `id` that a place on a rail there rests on samples (row `PF853`):
    /// `gap` is what was measured, not a bound. An accuracy already recorded is kept, with
    /// the proof it owes.
    fn owe(&mut self, id: VertexId, gap: f64, owed: Owed) {
        if owe_vertex(self.draft, id, gap, owed) && owed == Owed::RailEnd {
            self.rail_ends.push(id);
        }
    }

    /// Passes what vertex `from` owes to `to`, which takes its place: a vertex made at it by a
    /// later pass, or one it is merged into (row `PF853`). A Deferred record (a proof skipped
    /// under `Proofs::Defer`, row PF2482) is passed on as a Sampled one is, joined into
    /// `to`'s by [`Basis::join`], so a vertex merged into a Certified one keeps its mark.
    fn pass_on(&mut self, from: VertexId, to: VertexId) {
        let rec = self.draft.vertex(from).and_then(scx_brep::Vertex::accuracy);
        let Some(r) = rec else {
            return;
        };
        let gap = r.acc.length().mm();
        if let Some(owed) = r.basis.owed() {
            self.owe(to, gap, owed);
        } else if r.basis.deferred().is_some() {
            mark_vertex(self.draft, to, gap, r.basis);
        }
    }

    /// The rib edge `key` names at `vertex`, made from `rib` the first time.
    fn shared(
        &mut self,
        vertex: VertexId,
        slot: Option<usize>,
        rib: &Rib,
    ) -> Result<EdgeId, InsertError> {
        let key = (vertex, slot);
        if let Some(&(_, id)) = self.ribs.iter().find(|(k, _)| *k == key) {
            return Ok(id);
        }
        let id = self.rib(vertex, rib.curve(), rib.over())?;
        self.sampled(id, rib);
        self.ribs.push((key, id));
        Ok(id)
    }

    /// A roll-on's seam rib at its join `vertex` (row `BL47b`), shared as [`Insert::shared`]
    /// shares it under [`SEAM_RIB`] by the run and its piece, but by the rib's ends too: a
    /// roll-on across both seams at a join (row `PF1929`) has two seam ribs there, one at
    /// each crossing, and each is shared only by the faces that end on it (its end points
    /// within the reach of the made rib's end vertices).
    fn seam_shared(&mut self, vertex: VertexId, rib: &Rib) -> Result<EdgeId, InsertError> {
        let key = (vertex, SEAM_RIB);
        let over = rib.over();
        let ends = [rib.curve().point(over.min()), rib.curve().point(over.max())];
        let at = |v: VertexId| self.verts.iter().find(|n| n.id == v).map(|n| n.point);
        let made = self
            .ribs
            .iter()
            .filter(|(k, _)| *k == key)
            .find_map(|&(_, id)| {
                // a rib whose end vertices are not new ones here is taken as before
                let [Some(a), Some(b)] = self.draft.edge(id)?.ends().map(at) else {
                    return Some(id);
                };
                let near = |p: Point3, q: Point3| (p - q).length() <= self.reach;
                let [p, q] = ends;
                ((near(a, p) && near(b, q)) || (near(a, q) && near(b, p))).then_some(id)
            });
        if let Some(id) = made {
            return Ok(id);
        }
        let id = self.rib(vertex, rib.curve(), over)?;
        self.sampled(id, rib);
        self.ribs.push((key, id));
        Ok(id)
    }

    /// A mitred corner's ridge `slot` at `vertex` (row `BL22`), shared as [`Insert::shared`]
    /// but free to make its end vertices off every support (a chain's inner points).
    fn shared_free(
        &mut self,
        vertex: VertexId,
        slot: usize,
        rib: &Rib,
    ) -> Result<EdgeId, InsertError> {
        let key = (vertex, Some(slot));
        if let Some(&(_, id)) = self.ribs.iter().find(|(k, _)| *k == key) {
            return Ok(id);
        }
        let id = self.free_rib(vertex, rib.curve(), rib.over())?;
        self.ribs.push((key, id));
        Ok(id)
    }

    /// A rib at `vertex` on `curve` over `over` whose ends may be off every support (a
    /// mitred chain's inner points, a chamfer corner patch's centre, row `PF1298`): each end
    /// the vertex already there, else a new one.
    fn free_rib(
        &mut self,
        vertex: VertexId,
        curve: &Curve,
        over: Extent1d,
    ) -> Result<EdgeId, InsertError> {
        let mut ends = [vertex; 2];
        for (end, t) in ends.iter_mut().zip([over.min(), over.max()]) {
            let p = curve.point(t);
            *end = if let Ok(id) = self.vertex_at(vertex, p, None) {
                id
            } else {
                let id = self.draft.add_vertex(VertexRecord::new(p))?;
                self.draft.derive(id, Origin::Vertex(vertex))?;
                self.verts.push(NewVertex {
                    at: vertex,
                    id,
                    point: p,
                    faces: Vec::new(),
                    local: None,
                });
                id
            };
        }
        let [a, b] = ends;
        if a == b {
            return Err(InsertError::Rib { vertex });
        }
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: over,
            },
            [a, b],
        ))?;
        self.draft.derive(id, Origin::Vertex(vertex))?;
        Ok(id)
    }

    /// Adds a corner's face on its ribs and `contacts`, counter-clockwise in its uv, on the
    /// sides of the blend face it takes them from where their normals agree across the rib.
    fn add_corner_face(
        &mut self,
        cf: &CornerFace,
        contacts: &[(EdgeId, Curve2)],
        all: &[Vec<BlendFace>],
        ids: &[Vec<FaceId>],
    ) -> Result<FaceId, InsertError> {
        let v = cf.vertex;
        let bad = InsertError::Rib { vertex: v };
        let mut pieces = Vec::with_capacity(cf.ribs.len() + contacts.len());
        for (id, pc) in contacts {
            let edge = self.draft.edge(*id).ok_or_else(|| bad.clone())?;
            let EdgeShape::Curve { interval, .. } = edge.geometry().shape else {
                return Err(bad);
            };
            pieces.push((*id, edge.ends(), pc.clone(), interval));
        }
        for (slot, pc) in &cf.ribs {
            let id = self
                .ribs
                .iter()
                .find(|(k, _)| *k == (v, Some(*slot)))
                .map(|(_, id)| *id)
                .ok_or_else(|| bad.clone())?;
            let edge = self.draft.edge(id).ok_or_else(|| bad.clone())?;
            let EdgeShape::Curve { interval, .. } = edge.geometry().shape else {
                return Err(bad);
            };
            pieces.push((id, edge.ends(), pc.clone(), interval));
        }
        // chain the ribs end to start
        let mut uses = Vec::with_capacity(pieces.len());
        let mut at = None;
        while !pieces.is_empty() {
            let k = match at {
                None => 0,
                Some(p) => pieces
                    .iter()
                    .position(|(_, ends, ..)| ends.contains(&p))
                    .ok_or_else(|| bad.clone())?,
            };
            let (id, [s, e], pc, interval) = pieces.swap_remove(k);
            let sense = if at.is_none_or(|p| p == s) {
                at = Some(e);
                Sense::Forward
            } else {
                at = Some(s);
                Sense::Reversed
            };
            uses.push(EdgeUse::new(
                id,
                sense,
                UseGeom::Pcurve {
                    curve: pc,
                    interval,
                },
            ));
        }
        let first = uses.first().map(|u| u.edge);
        let closed = match (first, at) {
            (Some(id), Some(p)) => self.draft.edge(id).is_some_and(|e| e.ends().contains(&p)),
            _ => false,
        };
        if !closed {
            return Err(bad);
        }
        let surface = &cf.surface;
        let (lc, lr, lk) = cf.like;
        let face_bad = |face| InsertError::Loop { face };
        let like = all
            .get(lc)
            .and_then(|f| f.get(lr))
            .ok_or_else(|| bad.clone())?;
        let like_id = ids
            .get(lc)
            .and_then(|f| f.get(lr))
            .copied()
            .ok_or_else(|| bad.clone())?;
        if !fit_loop(&mut uses, 0, &surface.domain()) {
            return Err(face_bad(like_id));
        }
        if cf.pole {
            self.add_pole(&mut uses, v)?;
        }
        turn_outer(&mut uses, surface, like_id)?;
        let side = InsertError::Side { edge: like.edge() };
        // the sides: the neighbour's, where the normals agree at the middle of the edge
        // between them (the blend face's rib, or the first contact's support)
        let (rec, here, there) = match cf.sides {
            SidesFrom::Rib => {
                // the blend face's rib this face shares: its one rib, or the one of its mitred
                // chain this face names (a chamfer corner patch's quadrilateral, row PF1298)
                let shared = match like.ends().get(lk) {
                    Some(FaceEnd::Rounded { slot, rib, .. }) => cf
                        .ribs
                        .iter()
                        .find(|(s, _)| s == slot)
                        .map(|(_, on)| (rib, on)),
                    Some(FaceEnd::Mitred { ribs, .. }) => ribs.iter().find_map(|(slot, rib)| {
                        cf.ribs
                            .iter()
                            .find(|(s, _)| s == slot)
                            .map(|(_, on)| (rib, on))
                    }),
                    _ => None,
                };
                let Some((rib, on_corner)) = shared else {
                    return Err(bad);
                };
                let t = rib.over().mid();
                let rec = self
                    .draft
                    .face(like_id)
                    .ok_or_else(|| side.clone())?
                    .record();
                let here = surface.normal(on_corner.point(t), ABOVE);
                let there = rec.surface.normal(rib.on_blend().point(t), ABOVE);
                (rec, here, there)
            }
            SidesFrom::Contact => {
                let c = cf.contacts.first().ok_or_else(|| bad.clone())?;
                let t = c.over.mid();
                let rec = self
                    .draft
                    .face(c.face)
                    .ok_or_else(|| side.clone())?
                    .record();
                let here = surface.normal(c.on_corner.point(t), ABOVE);
                let there = rec.surface.normal(c.on_face.point(t), ABOVE);
                (rec, here, there)
            }
        };
        let (Some(here), Some(there)) = (here, there) else {
            return Err(side);
        };
        let [front, back] = rec.sides;
        let sides = if Vec3::from(here).dot(Vec3::from(there)) >= 0.0 {
            [front, back]
        } else {
            [back, front]
        };
        let id = self.draft.add_face(FaceRecord::new(
            surface.clone(),
            sides,
            vec![LoopRecord::new(uses)],
        ))?;
        self.draft.derive(id, Origin::Vertex(v))?;
        Ok(id)
    }

    /// Puts a collapsed edge into a corner face's loop `uses` (fitted in uv) where two of its
    /// edges meet at the surface's pole (a swept turn's horn torus, row `PT8b`, between its two
    /// ribs; a 3x2 corner's point side, between a rib and the contact): between the two
    /// consecutive uses whose ends lie apart in uv, the one pair that does, its pcurve the
    /// segment from the one's end to the other's start, the pole's run in uv.
    fn add_pole(&mut self, uses: &mut Vec<EdgeUse>, v: VertexId) -> Result<(), InsertError> {
        let bad = InsertError::Rib { vertex: v };
        let n = uses.len();
        let ends = |u: &EdgeUse| match &u.geom {
            UseGeom::Pcurve { curve, interval } => {
                let [a, b] = [curve.point(interval.min()), curve.point(interval.max())];
                Some(match u.sense {
                    Sense::Forward => [a, b],
                    Sense::Reversed => [b, a],
                })
            }
            UseGeom::Point(_) => None,
        };
        let gap = |k: usize| {
            let (here, next) = (uses.get(k)?, uses.get((k + 1) % n)?);
            let ([_, start], [end, _]) = (ends(here)?, ends(next)?);
            Some((end - start).length())
        };
        let gaps: Vec<(usize, f64)> = (0..n).filter_map(|k| gap(k).map(|g| (k, g))).collect();
        let widest = gaps.iter().map(|&(_, g)| g).fold(0.0, f64::max);
        let apart: Vec<usize> = gaps
            .iter()
            .filter(|&&(_, g)| g > 1e-6 * widest.max(f64::MIN_POSITIVE) && g > 1e-12)
            .map(|&(k, _)| k)
            .collect();
        let &[k] = apart.as_slice() else {
            return Err(bad);
        };
        let (Some(here), Some(next)) = (uses.get(k), uses.get((k + 1) % n)) else {
            return Err(bad);
        };
        let (Some([_, start]), Some([end, _])) = (ends(here), ends(next)) else {
            return Err(bad);
        };
        let [s, e] = self
            .draft
            .edge(here.edge)
            .ok_or_else(|| bad.clone())?
            .ends();
        let pole = match here.sense {
            Sense::Forward => e,
            Sense::Reversed => s,
        };
        let line = Line2::new(start, end - start).map_err(|_| bad.clone())?;
        let interval = Extent1d::new(0.0, 1.0).ok_or_else(|| bad.clone())?;
        let id = self
            .draft
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [pole, pole]))?;
        self.draft.derive(id, Origin::Vertex(v))?;
        uses.insert(
            k + 1,
            EdgeUse::new(
                id,
                Sense::Forward,
                UseGeom::Pcurve {
                    curve: Curve2::Line(line),
                    interval,
                },
            ),
        );
        Ok(())
    }

    /// Where the use of `spoke` in `face` meets `v` beside a collapsed edge's (a sphere's
    /// pole, row `PF974`), that edge's use made the segment along the pole line from where
    /// the loop now arrives at `v` to where it leaves ([`pole_loop`]): the spoke arrives on
    /// its own meridian, not the blended edge's. Nothing where no collapsed edge is beside it.
    fn mend_pole(&mut self, face: FaceId, spoke: EdgeId, v: VertexId) -> Result<(), InsertError> {
        let bad = InsertError::Loop { face };
        let rec = self
            .draft
            .face(face)
            .ok_or_else(|| bad.clone())?
            .record()
            .clone();
        let ends = self.use_ends(&rec);
        let pole = |x: EdgeId| {
            self.draft.edge(x).is_some_and(|e| {
                matches!(e.geometry().shape, EdgeShape::Collapsed) && e.geometry().ends == [v, v]
            })
        };
        let mut at = None;
        for (li, l) in rec.loops.iter().enumerate() {
            let n = l.uses.len();
            for (k, u) in l.uses.iter().enumerate() {
                if u.edge != spoke {
                    continue;
                }
                // the use beside the spoke's end at `v`, after it or before it
                let side = match ends.get(li).and_then(|e| e.get(k)).copied().flatten() {
                    Some([_, b]) if b == v => (k + 1) % n,
                    Some([a, _]) if a == v => (k + n - 1) % n,
                    _ => continue,
                };
                if l.uses.get(side).is_some_and(|w| pole(w.edge)) {
                    at = Some((li, side));
                }
            }
        }
        let Some((li, k)) = at else {
            return Ok(());
        };
        let domain = rec.surface.domain();
        let gone = rec
            .loops
            .get(li)
            .and_then(|l| l.uses.get(k))
            .map(|u| u.edge)
            .ok_or_else(|| bad.clone())?;
        let mended = self
            .draft
            .edit_face(face, |r| {
                r.loops
                    .get_mut(li)
                    .and_then(|l| pole_mend(&mut l.uses, k, &domain))
            })
            .flatten()
            .ok_or_else(|| bad.clone())?;
        // the spoke arrives where the loop leaves the pole (on the pole's other meridian,
        // a seam's): the pole's use has no width and goes, with its edge where no other
        // face uses it
        if mended == PoleMend::Dropped
            && self
                .draft
                .edge(gone)
                .is_some_and(|e| e.fins().next().is_none())
        {
            self.draft.remove_edge(gone);
        }
        Ok(())
    }

    /// `cap`'s spoke `s` from its rail's end `at` to the vertex, and its interval
    /// ([`corner::spoke_curve`]).
    /// The piece of edge `next` from `from` to `to`, both on it within the approximation
    /// tolerance, and how it runs against `next` (so that `next`'s pcurves serve it, as they
    /// are or reversed). Where it runs from `to` to `from`, it is reversed, on the negated parameter (a
    /// line, or a curved edge in the cap's plane, [`SpokeKind::Split`]). `None` where either
    /// point is off it.
    fn piece_of_next(
        &self,
        next: EdgeId,
        from: Point3,
        to: Point3,
    ) -> Result<Option<(Curve, Extent1d, PieceRun)>, InsertError> {
        let Some(EdgeShape::Curve { curve, interval }) =
            self.draft.edge(next).map(|e| &e.geometry().shape)
        else {
            return Ok(None);
        };
        let Curve::Line(l) = curve else {
            // a curved next edge in the cap's plane (the pin's `side_edge_in_cap`)
            return curved_piece(
                curve,
                interval,
                [from, to],
                self.res.approx().mm(),
                self.stop,
            );
        };
        let d = l.direction();
        let tol = self.res.approx().mm();
        // a point at an end of the edge is at that end's own parameter (the pin's
        // `side_edge_in_cap` reads the vertex's as the interval's end), not the rounded
        // projection's a hair past it (row `PF1600`)
        let at = |p: Point3| {
            let end = [interval.min(), interval.max()]
                .into_iter()
                .find(|&t| (l.point(t) - p).length() <= tol);
            match end {
                Some(t) => t,
                None => (p - l.origin()).dot(d) / d.dot(d),
            }
        };
        let (a, b) = (at(from), at(to));
        if !((l.point(a) - from).length() <= tol && (l.point(b) - to).length() <= tol) {
            return Ok(None);
        }
        Ok(piece_run(curve, a, b))
    }

    /// The pcurve the edge `e` has on `face`: a piece of `e` at `e`'s own parameter reads the
    /// same pcurve over its own interval.
    fn pcurve_on(&self, e: EdgeId, face: FaceId) -> Option<Curve2> {
        self.draft
            .edge(e)?
            .uses()
            .flatten()
            .find_map(|u| match u.geom() {
                UseGeom::Pcurve { curve, .. } if u.face().id() == face => Some(curve.clone()),
                _ => None,
            })
    }

    fn spoke(&self, cap: &Cap, s: &Spoke, at: Point3) -> Result<corner::SpokePiece, InsertError> {
        let support = self.draft.face(s.face).map(|f| &f.record().surface);
        support
            .and_then(|f| corner::spoke_curve(&cap.plane, cap.point, s.kind, f, at, self.res))
            .ok_or(InsertError::Rib { vertex: cap.vertex })
    }

    /// The curve, interval and ends of the spoke from `p` (at `at`) to the vertex `v` shared by
    /// two caps that are both built into their walls (row `PF1018`), on the line of the edge
    /// the two walls meet along at `v` and running on from it, so that the spoke and that edge
    /// are one line with the vertex between ([`join_walled_pairs`]). `None` where the caps at
    /// `v` are not two with two walls, the walls share no line edge at `v`, or `at` is off its
    /// line by more than the approximation tolerance: the spoke is then its own line.
    fn walls_run_on(
        &self,
        v: VertexId,
        p: VertexId,
        at: Point3,
    ) -> Option<(Curve, Extent1d, [VertexId; 2])> {
        let mut here = self.caps.iter().filter(|c| c.vertex == v);
        let (Some(a), Some(b), None) = (here.next(), here.next(), here.next()) else {
            return None;
        };
        let (Some(wa), Some(wb)) = (a.wall, b.wall) else {
            return None;
        };
        let mut walls = [wa, wb];
        walls.sort_unstable();
        let edge = self.draft.edges().find(|e| {
            e.ends().contains(&v) && {
                let mut f: Vec<FaceId> = e.fins().map(|f| f.face).collect();
                f.sort_unstable();
                f == walls
            }
        })?;
        let ends = edge.ends();
        let EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        } = &edge.geometry().shape
        else {
            return None;
        };
        let d = l.direction();
        let t = (at - l.origin()).dot(d) / d.dot(d);
        if !((l.point(t) - at).length() <= self.res.approx().mm()) {
            return None;
        }
        // the spoke runs into v where the edge runs out of it, and out of v where it runs in
        let (over, ends) = match ends {
            [x, y] if x == v && y != v => (Extent1d::new(t, interval.min())?, [p, v]),
            [x, y] if y == v && x != v => (Extent1d::new(interval.max(), t)?, [v, p]),
            _ => return None,
        };
        Some((Curve::Line(*l), over, ends))
    }

    /// Adds `cap`'s face on its rib `rib` (over `over`) and its two spokes (row `BL10`): each
    /// spoke ([`Self::spoke`]) from its rail's end to the vertex, put in the gap its support
    /// leaves, or where the support's next edge runs through the rail's end, that edge cut
    /// back to it and the spoke put in the gap its other face leaves. The spokes go to `edges` and the
    /// faces they enter to `faces`.
    ///
    /// A cap put on the plane of the face `wall` ([`FaceEnd::Capped`], row `PF934`) is built
    /// as a piece of that face, as the pin's is: the wall meets the support beside it along
    /// that support's next edge, which lies in the cap's plane and so on the spoke's line,
    /// so that spoke is a split one whose other face is the wall. No edge is made for that
    /// spoke: the gap it would close in the wall (its rail's end to the vertex) is closed by
    /// the cap's rib and other spoke, written on the wall's own surface. A wall beside no
    /// such spoke (none is known) leaves the cap a face of its own on the wall's plane. Where
    /// that spoke is the whole edge ([`SpokeKind::Whole`], row `PF993`), the edge lies between
    /// the support and the wall and goes: the wall's gap from its far vertex to the vertex is
    /// closed the same way.
    #[allow(clippy::too_many_arguments)]
    fn add_cap(
        &mut self,
        cap: &Cap,
        rib: EdgeId,
        over: Extent1d,
        wall: Option<FaceId>,
        shared: &mut Vec<(VertexId, EdgeId, EdgeId, VertexId)>,
        edges: &mut Vec<EdgeId>,
        faces: &mut Vec<FaceId>,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let v = cap.vertex;
        // a spoke on an edge another cap at the vertex splits too (row BL38b): one edge
        // between the two caps, made once, in no other face
        let all_caps = self.caps;
        let twin = |next: EdgeId| {
            all_caps.iter().any(|c| {
                c.vertex == v && c.edge != cap.edge && c.spokes.iter().any(|t| t.next == next)
            })
        };
        let bad = InsertError::Rib { vertex: v };
        let (plane, sides) = match wall {
            None => (cap.plane.clone(), cap.sides),
            Some(w) => {
                let on = &self
                    .draft
                    .face(w)
                    .ok_or(InsertError::Loop { face: w })?
                    .record()
                    .surface;
                let (Surface::Plane(p), Surface::Plane(q)) = (on, &cap.plane) else {
                    return Err(InsertError::Loop { face: w });
                };
                let at = Point2::new(0.0, 0.0);
                let same = Vec3::from(p.normal(at)).dot(Vec3::from(q.normal(at))) > 0.0;
                let [a, b] = cap.sides;
                (on.clone(), if same { [a, b] } else { [b, a] })
            }
        };
        let plane = &plane;
        let rib_geom = self
            .draft
            .edge(rib)
            .ok_or_else(|| bad.clone())?
            .geometry()
            .clone();
        let EdgeShape::Curve { curve, .. } = &rib_geom.shape else {
            return Err(bad);
        };
        let on_cap = pcurve_of(curve, plane, over, self.res).map_err(|_| InsertError::Loop {
            face: cap.spokes[0].face,
        })?;
        let mut pieces = vec![(rib, rib_geom.ends, on_cap, over)];
        // the wall the cap is built into, once its spoke there is found
        let mut into = None;
        // the step face a spoke's edge bounds, cut by the rib ([`Self::step_wall`]): the
        // spoke's foot, the face and the crossing
        let mut stepped: Option<(VertexId, FaceId, StepCross)> = None;
        for s in &cap.spokes {
            spend(budget, self.stop)?;
            // the whole edge is the spoke (row BL38c): it leaves its support's loop, where
            // the rail now ends on its far vertex, and bounds the cap beside its other face
            if s.kind == SpokeKind::Whole {
                let next = s.next;
                // the whole edge beside the wall (row PF993): it leaves both faces and goes,
                // the cap a piece of the wall, which its rib and other spoke close below
                let across = self
                    .draft
                    .edge(next)
                    .ok_or_else(|| bad.clone())?
                    .fins()
                    .map(|f| f.face)
                    .find(|f| *f != s.face);
                if let (Some(w), Some(x)) = (wall, across)
                    && w == x
                {
                    for face in [s.face, w] {
                        let left = self.draft.edit_face(face, |rec| {
                            let before: usize = rec.loops.iter().map(|l| l.uses.len()).sum();
                            for l in &mut rec.loops {
                                l.uses.retain(|u| u.edge != next);
                            }
                            before - rec.loops.iter().map(|l| l.uses.len()).sum::<usize>()
                        });
                        if left != Some(1) {
                            return Err(InsertError::Loop { face });
                        }
                    }
                    self.draft.remove_edge(next);
                    faces.push(s.face);
                    into = Some(w);
                    continue;
                }
                let geom = self
                    .draft
                    .edge(s.next)
                    .ok_or_else(|| bad.clone())?
                    .geometry()
                    .clone();
                let EdgeShape::Curve { curve, interval } = &geom.shape else {
                    return Err(bad);
                };
                let on_cap = pcurve_of(curve, plane, *interval, self.res)
                    .map_err(|_| InsertError::Loop { face: s.face })?;
                let left = self.draft.edit_face(s.face, |rec| {
                    let before: usize = rec.loops.iter().map(|l| l.uses.len()).sum();
                    for l in &mut rec.loops {
                        l.uses.retain(|u| u.edge != next);
                    }
                    before - rec.loops.iter().map(|l| l.uses.len()).sum::<usize>()
                });
                if left != Some(1) {
                    return Err(InsertError::Loop { face: s.face });
                }
                self.bared.push(s.face);
                pieces.push((s.next, geom.ends, on_cap, *interval));
                faces.push(s.face);
                continue;
            }
            let two = s.kind == SpokeKind::Split && twin(s.next);
            if two && let Some(&(.., id, _)) = shared.iter().find(|m| (m.0, m.1) == (v, s.next)) {
                // the edge the other cap made, on its own curve
                let geom = self
                    .draft
                    .edge(id)
                    .ok_or_else(|| bad.clone())?
                    .geometry()
                    .clone();
                let EdgeShape::Curve { curve, interval } = &geom.shape else {
                    return Err(bad);
                };
                let on_cap = pcurve_of(curve, plane, *interval, self.res)
                    .map_err(|_| InsertError::Loop { face: s.face })?;
                pieces.push((id, geom.ends, on_cap, *interval));
                continue;
            }
            let p = self.vertex_at(v, s.foot, Some(s.face))?;
            let at = self
                .verts
                .iter()
                .find(|n| n.id == p)
                .map(|n| n.point)
                .ok_or_else(|| bad.clone())?;
            // a split spoke is a piece of the next edge's line, at its parameter or its
            // negation, so that the next edge's pcurve on the face past it (run the other way
            // where the piece is) is the spoke's too (an extruded NURBS wall's ruling has a
            // closed form only at the wall's own parameter; a loft side's floor edge run away
            // from the vertex, row `PF1600`)
            let piece = match s.kind {
                SpokeKind::Split => self.piece_of_next(s.next, at, cap.point)?,
                _ => None,
            };
            let of_next = piece.as_ref().map(|p| p.2);
            // a spoke traced on its support keeps the branch's pcurve there (row `PF1250`)
            let (line, unit, traced_on) = if let Some((c, over, _)) = piece {
                (c, over, None)
            } else {
                let sp = self.spoke(cap, s, at)?;
                self.retried.extend(sp.owed);
                (sp.curve, sp.over, sp.traced)
            };
            let make = |me: &mut Self| -> Result<EdgeId, InsertError> {
                let id = me.draft.add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: line.clone(),
                        interval: unit,
                    },
                    [p, v],
                ))?;
                me.draft.derive(id, Origin::Vertex(v))?;
                Ok(id)
            };
            if two {
                // both caps in their walls (row PF1018): the spoke runs on the line of the
                // walls' edge below the vertex, so that the two join ([`join_walled_pairs`])
                let (id, ends, curve, over) = match self.walls_run_on(v, p, at) {
                    Some((curve, over, ends)) => {
                        let id = self.draft.add_edge(EdgeGeom::new(
                            EdgeShape::Curve {
                                curve: curve.clone(),
                                interval: over,
                            },
                            ends,
                        ))?;
                        self.draft.derive(id, Origin::Vertex(v))?;
                        (id, ends, curve, over)
                    }
                    None => (make(self)?, [p, v], line.clone(), unit),
                };
                self.reend(s.next, v, v, budget)?;
                shared.push((v, s.next, id, p));
                let on_cap = pcurve_of(&curve, plane, over, self.res)
                    .map_err(|_| InsertError::Loop { face: s.face })?;
                pieces.push((id, ends, on_cap, over));
                edges.push(id);
                continue;
            }
            let host = if s.kind == SpokeKind::Split {
                self.reend(s.next, v, v, budget)?;
                let other = self
                    .draft
                    .edge(s.next)
                    .ok_or_else(|| bad.clone())?
                    .fins()
                    .map(|f| f.face)
                    .find(|f| *f != s.face);
                other.ok_or_else(|| bad.clone())?
            } else {
                s.face
            };
            // the split spoke beside the wall (row PF934): no edge, the cap is a piece of the
            // wall, which its rib and other spoke close below
            if s.kind == SpokeKind::Split && wall == Some(host) {
                into = Some(host);
                continue;
            }
            // a step face in the cap's plane whose wall the rib crosses (the pin's
            // `split_smooth_end_at_step_face`, #25498): no spoke, the step face is cut by the
            // rib instead and the cap ends on the wall ([`Self::step_wall`])
            if s.kind == SpokeKind::Split
                && wall.is_none()
                && stepped.is_none()
                && let Some(cross) = self.step_wall(v, host, rib, plane, budget)?
            {
                stepped = Some((p, host, cross));
                continue;
            }
            let id = make(self)?;
            let surface = self
                .draft
                .face(host)
                .ok_or(InsertError::Loop { face: host })?
                .record()
                .surface
                .clone();
            let on_next = of_next.and_then(|run| {
                let pc = self.pcurve_on(s.next, host)?;
                Some(match run {
                    PieceRun::Along => pc,
                    PieceRun::Against => pc.reversed(),
                })
            });
            let on_host = match on_next {
                Some(pc) => pc,
                None => match traced_on.filter(|_| host == s.face) {
                    Some(pc) => pc,
                    None => pcurve_of(&line, &surface, unit, self.res)
                        .map_err(|_| InsertError::Loop { face: host })?,
                },
            };
            self.close_gap(host, id, on_host, unit)?;
            self.mend_pole(host, id, v)?;
            let on_cap = pcurve_of(&line, plane, unit, self.res)
                .map_err(|_| InsertError::Loop { face: host })?;
            pieces.push((id, [p, v], on_cap, unit));
            edges.push(id);
            faces.push(host);
        }
        let mut rib_ends = rib_geom.ends;
        if let Some((foot, host, cross)) = stepped {
            let (cap_piece, ends, on_wall) = self.cut_step(v, rib, foot, host, &cross, budget)?;
            let on_cap = pcurve_of(curve, plane, cap_piece, self.res)
                .map_err(|_| InsertError::Loop { face: host })?;
            if let Some(first) = pieces.first_mut() {
                *first = (rib, ends, on_cap, cap_piece);
            }
            rib_ends = ends;
            let (id, line, over) = on_wall;
            let on_cap = pcurve_of(&line, plane, over, self.res)
                .map_err(|_| InsertError::Loop { face: host })?;
            let wall_ends = self.draft.edge(id).ok_or_else(|| bad.clone())?.ends();
            pieces.push((id, wall_ends, on_cap, over));
            edges.push(id);
            faces.push(host);
            faces.push(cross.wall_face);
        }
        if let Some(w) = into {
            let on: Vec<(EdgeId, Curve2, Extent1d)> = pieces
                .into_iter()
                .map(|(id, _, pc, interval)| (id, pc, interval))
                .collect();
            self.close_gap_with(w, &on)?;
            faces.push(w);
            return Ok(());
        }
        // the rib, then the spoke from its end to the vertex, then the other spoke back
        let mut uses = Vec::with_capacity(3);
        let mut at = None;
        while !pieces.is_empty() {
            let k = match at {
                None => 0,
                Some(p) => pieces
                    .iter()
                    .position(|(_, ends, ..)| ends.contains(&p))
                    .ok_or_else(|| bad.clone())?,
            };
            let (id, [a, b], pc, interval) = pieces.swap_remove(k);
            let sense = if at.is_none_or(|p| p == a) {
                at = Some(b);
                Sense::Forward
            } else {
                at = Some(a);
                Sense::Reversed
            };
            uses.push(EdgeUse::new(
                id,
                sense,
                UseGeom::Pcurve {
                    curve: pc,
                    interval,
                },
            ));
        }
        if at != Some(rib_ends[0]) {
            return Err(bad);
        }
        turn_outer(&mut uses, plane, cap.spokes[0].face)?;
        let id = self.draft.add_face(FaceRecord::new(
            plane.clone(),
            sides,
            vec![LoopRecord::new(uses)],
        ))?;
        self.draft.derive(id, Origin::Vertex(v))?;
        Ok(())
    }

    /// The pin's `find_step_wall_crossing` (#25498): where a smooth End's cap at `v` has a
    /// spoke along the edge between its support and `host`, a plane face flush with the cap's
    /// `plane` (a step face), the first point where the cap's rib `rib` crosses another edge
    /// of `host` at `v` (its wall), away from the rib's ends and from `v` by more than the
    /// reach. The two faces doubly cover the cap past the wall otherwise (row `PF2525`): the
    /// step face runs on to the spoke on one side, the cap on the other. `None` where `host`
    /// is no plane flush with the cap, or the rib crosses no such edge.
    ///
    /// The pin asks its general curve intersection within its 3D tolerance; here
    /// [`Curve::meetings`] within the reach, the one meeting search. An overlap is no crossing.
    fn step_wall(
        &self,
        v: VertexId,
        host: FaceId,
        rib: EdgeId,
        plane: &Surface,
        budget: &mut Budget,
    ) -> Result<Option<StepCross>, InsertError> {
        let bad = InsertError::Rib { vertex: v };
        let Surface::Plane(cap) = plane else {
            return Ok(None);
        };
        let n = Vec3::from(cap.normal(Point2::new(0.0, 0.0)));
        if !corner::flush_with(self.body, host, n) {
            return Ok(None);
        }
        let Some(origin) = self.draft.vertex(v).map(scx_brep::Vertex::point) else {
            return Err(bad);
        };
        let rib_geom = self
            .draft
            .edge(rib)
            .ok_or_else(|| bad.clone())?
            .geometry()
            .clone();
        let EdgeShape::Curve {
            curve: rib_curve,
            interval: rib_over,
        } = &rib_geom.shape
        else {
            return Ok(None);
        };
        let rib_ends = [rib_over.min(), rib_over.max()].map(|t| rib_curve.point(t));
        let face = self
            .draft
            .face(host)
            .ok_or(InsertError::Loop { face: host })?;
        let mut walls: Vec<EdgeId> = Vec::new();
        for u in face.record().loops.iter().flat_map(|l| &l.uses) {
            let at_v = self
                .draft
                .edge(u.edge)
                .is_some_and(|g| g.ends().contains(&v));
            if at_v && !walls.contains(&u.edge) {
                walls.push(u.edge);
            }
        }
        for wall in walls {
            let Some(g) = self.draft.edge(wall) else {
                continue;
            };
            let fins: Vec<FaceId> = g.fins().map(|f| f.face).collect();
            let wall_face = match fins.as_slice() {
                [a, b] if *a == host && *b != host => *b,
                [a, b] if *b == host && *a != host => *a,
                _ => continue,
            };
            let EdgeShape::Curve { curve, interval } = &g.geometry().shape else {
                continue;
            };
            let met = match rib_curve
                .meetings(*rib_over, curve, *interval, self.reach, budget, self.stop)
            {
                Ok(met) => met,
                Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => return Err(bad),
            };
            for m in met.meets {
                let scx_curve::Meeting::Point { t: [t_rib, _], .. } = m else {
                    continue;
                };
                let point = rib_curve.point(t_rib);
                let near = |q: Point3| (point - q).length() <= self.reach;
                if near(rib_ends[0]) || near(rib_ends[1]) || near(origin) {
                    continue;
                }
                return Ok(Some(StepCross {
                    wall,
                    wall_face,
                    point,
                    t_rib,
                }));
            }
        }
        Ok(None)
    }

    /// The pin's `split_smooth_end_at_step_face` (#25498): the cap at `v` whose rib `rib`
    /// crosses the wall of step face `host` ([`Self::step_wall`]) is split there. The wall
    /// re-ends at the crossing, and its piece from there to `v` is a new edge between the
    /// wall's other face and the cap. The rib's edge keeps its piece outside the step face,
    /// and its piece from the spoke's foot `foot` to the crossing is a new edge that closes
    /// the step face's gap in place of the spoke ([`Insert::stepped`], the round takes both).
    /// Returns the rib's piece left to the cap, its ends, and the wall's new edge with its
    /// curve and interval.
    fn cut_step(
        &mut self,
        v: VertexId,
        rib: EdgeId,
        foot: VertexId,
        host: FaceId,
        cross: &StepCross,
        budget: &mut Budget,
    ) -> Result<StepCut, InsertError> {
        let bad = InsertError::Rib { vertex: v };
        let x = self.vertex_at(v, cross.point, Some(host))?;
        self.vertex_at(v, cross.point, Some(cross.wall_face))?;
        // the wall, re-ended at the crossing; its piece from there to `v` is the cap's edge
        let wall_geom = self
            .draft
            .edge(cross.wall)
            .ok_or_else(|| bad.clone())?
            .geometry()
            .clone();
        let EdgeShape::Curve {
            curve: wall_curve,
            interval: wall_over,
        } = &wall_geom.shape
        else {
            return Err(bad);
        };
        let k = match wall_geom.ends {
            [a, _] if a == v => 0,
            [_, b] if b == v => 1,
            _ => return Err(bad),
        };
        self.reend(cross.wall, v, v, budget)?;
        let re = self
            .draft
            .edge(cross.wall)
            .ok_or_else(|| bad.clone())?
            .geometry()
            .clone();
        let EdgeShape::Curve { interval: cut, .. } = &re.shape else {
            return Err(bad);
        };
        if re.ends.get(k) != Some(&x) {
            return Err(bad);
        }
        let (piece, ends) = if k == 0 {
            (Extent1d::new(wall_over.min(), cut.min()), [v, x])
        } else {
            (Extent1d::new(cut.max(), wall_over.max()), [x, v])
        };
        let piece = piece
            .filter(|p| p.length() > 0.0)
            .ok_or_else(|| bad.clone())?;
        let mut on_wall = EdgeGeom::new(
            EdgeShape::Curve {
                curve: wall_curve.clone(),
                interval: piece,
            },
            ends,
        );
        on_wall.accuracy.clone_from(&wall_geom.accuracy);
        let id = self.draft.add_edge(on_wall)?;
        self.draft.derive(id, Origin::Vertex(v))?;
        let wall_surface = self
            .draft
            .face(cross.wall_face)
            .ok_or(InsertError::Loop {
                face: cross.wall_face,
            })?
            .record()
            .surface
            .clone();
        let on_face = pcurve_of(wall_curve, &wall_surface, piece, self.res).map_err(|_| {
            InsertError::Loop {
                face: cross.wall_face,
            }
        })?;
        self.close_gap(cross.wall_face, id, on_face, piece)?;
        // the rib, split at the crossing: its edge keeps the piece outside the step face
        let rib_geom = self
            .draft
            .edge(rib)
            .ok_or_else(|| bad.clone())?
            .geometry()
            .clone();
        let EdgeShape::Curve {
            curve: rib_curve,
            interval: rib_over,
        } = &rib_geom.shape
        else {
            return Err(bad);
        };
        let (Some(lo), Some(hi)) = (
            Extent1d::new(rib_over.min(), cross.t_rib).filter(|p| p.length() > 0.0),
            Extent1d::new(cross.t_rib, rib_over.max()).filter(|p| p.length() > 0.0),
        ) else {
            return Err(bad);
        };
        let [a, b] = rib_geom.ends;
        let (step_piece, step_ends, cap_piece, cap_ends) = if a == foot {
            (lo, [a, x], hi, [x, b])
        } else if b == foot {
            (hi, [x, b], lo, [a, x])
        } else {
            return Err(bad);
        };
        {
            let g = self.draft.edge_mut(rib).ok_or_else(|| bad.clone())?;
            g.ends = cap_ends;
            if let EdgeShape::Curve { interval, .. } = &mut g.shape {
                *interval = cap_piece;
            }
        }
        let mut on_step = EdgeGeom::new(
            EdgeShape::Curve {
                curve: rib_curve.clone(),
                interval: step_piece,
            },
            step_ends,
        );
        on_step.accuracy.clone_from(&rib_geom.accuracy);
        let step = self.draft.add_edge(on_step)?;
        self.draft.derive(step, Origin::Vertex(v))?;
        if let Some(&(_, off)) = self.stood.iter().find(|s| s.0 == rib) {
            self.stood.push((step, off));
        }
        if let Some((_, rec)) = self.held.iter().find(|h| h.0 == rib).cloned() {
            self.held.push((step, rec));
        }
        self.stepped.push((rib, step));
        // the step face takes the rib's piece in the gap the spoke would have closed
        let host_surface = self
            .draft
            .face(host)
            .ok_or(InsertError::Loop { face: host })?
            .record()
            .surface
            .clone();
        let on_host = pcurve_of(rib_curve, &host_surface, step_piece, self.res)
            .map_err(|_| InsertError::Loop { face: host })?;
        self.close_gap(host, step, on_host, step_piece)?;
        Ok((cap_piece, cap_ends, (id, wall_curve.clone(), piece)))
    }

    /// Builds a crest end's cap (row `NG4`, [`FaceEnd::Crest`]): the line from the run-out
    /// rail's end `T` to `Q` closes the support's gap, the end face's crossing of the plane
    /// from `Q` to `D` (the cut's and the section's shared end, [`crate::Crest`]'s `side`)
    /// with the cut closes the end face's, and the cap face on the plane is bounded by the
    /// section, the line and the crossing. The two new edges go to `edges` and the faces
    /// they enter, with the cap, to `faces`.
    fn add_crest(
        &mut self,
        c: &CrestEnd,
        faces: &mut Vec<FaceId>,
        edges: &mut Vec<EdgeId>,
    ) -> Result<(), InsertError> {
        let bad = InsertError::Rib { vertex: c.vertex };
        let ends = |me: &Self, id: EdgeId| me.draft.edge(id).map(scx_brep::Edge::ends);
        let (sec, sec_over) = c.section;
        let [s0, s1] = ends(self, sec).ok_or_else(|| bad.clone())?;
        let cut_ends = ends(self, c.cut.0).ok_or_else(|| bad.clone())?;
        // T, the section's end away from the cut (D, the other, is the cut's)
        let t = if cut_ends.contains(&s0) {
            s1
        } else if cut_ends.contains(&s1) {
            s0
        } else {
            return Err(bad);
        };
        let point = |me: &Self, v: VertexId| me.draft.vertex(v).map(scx_brep::Vertex::point);
        let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| bad.clone())?;
        let plane = c.crest.plane.clone();
        let sec_curve = match &self
            .draft
            .edge(sec)
            .ok_or_else(|| bad.clone())?
            .geometry()
            .shape
        {
            EdgeShape::Curve { curve, .. } => curve.clone(),
            EdgeShape::Collapsed => return Err(bad),
        };
        let on_cap = pcurve_of(&sec_curve, &plane, sec_over, self.res)
            .map_err(|_| InsertError::Loop { face: c.face })?;
        let mut pieces = vec![(sec, [s0, s1], on_cap, sec_over)];
        // T to Q, the plane's line along the support
        let (a, b) = (
            point(self, t).ok_or_else(|| bad.clone())?,
            point(self, c.q).ok_or_else(|| bad.clone())?,
        );
        let line = Curve::Line(Line::through(a, b).map_err(|_| bad.clone())?);
        let tq = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: line.clone(),
                interval: unit,
            },
            [t, c.q],
        ))?;
        self.draft.derive(tq, Origin::Vertex(c.vertex))?;
        let host = c.crest.support;
        let surface = self
            .draft
            .face(host)
            .ok_or(InsertError::Loop { face: host })?
            .record()
            .surface
            .clone();
        let on_host = pcurve_of(&line, &surface, unit, self.res)
            .map_err(|_| InsertError::Loop { face: host })?;
        self.close_gap(host, tq, on_host, unit)?;
        let on_cap = pcurve_of(&line, &plane, unit, self.res)
            .map_err(|_| InsertError::Loop { face: host })?;
        pieces.push((tq, [t, c.q], on_cap, unit));
        edges.push(tq);
        faces.push(host);
        // Q to D, the end face's crossing of the plane
        let side = &c.crest.side;
        let qd = self.rib(c.vertex, side.curve(), side.over())?;
        self.sampled(qd, side);
        let qd_ends = ends(self, qd).ok_or_else(|| bad.clone())?;
        let on_face = side
            .on_face()
            .ok_or(InsertError::Loop { face: c.face })?
            .clone();
        self.close_gap_with(c.face, &[c.cut.clone(), (qd, on_face, side.over())])?;
        pieces.push((qd, qd_ends, side.on_blend().clone(), side.over()));
        edges.push(qd);
        faces.push(c.face);
        // the section, then the lines on from its end back to its start
        let mut uses = Vec::with_capacity(3);
        let mut here = None;
        while !pieces.is_empty() {
            let k = match here {
                None => 0,
                Some(p) => pieces
                    .iter()
                    .position(|(_, ends, ..)| ends.contains(&p))
                    .ok_or_else(|| bad.clone())?,
            };
            let (id, [a, b], pc, interval) = pieces.swap_remove(k);
            let sense = if here.is_none_or(|p| p == a) {
                here = Some(b);
                Sense::Forward
            } else {
                here = Some(a);
                Sense::Reversed
            };
            uses.push(EdgeUse::new(
                id,
                sense,
                UseGeom::Pcurve {
                    curve: pc,
                    interval,
                },
            ));
        }
        if here != Some(s0) {
            return Err(bad);
        }
        turn_outer(&mut uses, &plane, c.face)?;
        let id = self.draft.add_face(FaceRecord::new(
            plane,
            c.crest.sides,
            vec![LoopRecord::new(uses)],
        ))?;
        self.draft.derive(id, Origin::Vertex(c.vertex))?;
        faces.push(id);
        Ok(())
    }

    /// Builds a lens past a chain's end (row `PF997`, [`FaceEnd::Lens`]): a face on the end
    /// link's round bounded by the join's section (its pcurve on the lens fitted on the
    /// lens's net, as a join's second face takes a shared section) and the end face's cut
    /// round the tip. Its sides are those of the face before it (`before`), whose net agrees
    /// with support 0's normal as the lens's does.
    fn add_lens(
        &mut self,
        l: &LensEnd,
        before: FaceId,
        tol: f64,
        budget: &mut Budget,
    ) -> Result<FaceId, InsertError> {
        let bad = InsertError::Rib { vertex: l.vertex };
        let surface = l.lens.surface.clone();
        let (sec, sec_over) = l.section;
        let sec_curve = match &self
            .draft
            .edge(sec)
            .ok_or_else(|| bad.clone())?
            .geometry()
            .shape
        {
            EdgeShape::Curve { curve, .. } => curve.clone(),
            EdgeShape::Collapsed => return Err(bad),
        };
        let Surface::Procedural(p) = &surface else {
            return Err(bad);
        };
        let net = Surface::Nurbs(Arc::clone(p.exact_shared_net().ok_or_else(|| bad.clone())?));
        let (on_lens, bound) = on_net(&net, &sec_curve, sec_over, self.res, tol, budget, self.stop)
            .ok_or_else(|| bad.clone())??;
        let ends = |me: &Self, id: EdgeId| me.draft.edge(id).map(scx_brep::Edge::ends);
        let [s0, s1] = ends(self, sec).ok_or_else(|| bad.clone())?;
        let [t0, t1] = ends(self, l.tip).ok_or_else(|| bad.clone())?;
        let tip_over = l.lens.cut.over();
        // the section from s0 to s1, then the tip's cut back from s1 to s0
        let tip_sense = if [t0, t1] == [s1, s0] {
            Sense::Forward
        } else if [t0, t1] == [s0, s1] {
            Sense::Reversed
        } else {
            return Err(bad);
        };
        let mut first = EdgeUse::new(sec, Sense::Forward, on_lens);
        first.bound = bound;
        let mut uses = vec![
            first,
            EdgeUse::new(
                l.tip,
                tip_sense,
                UseGeom::Pcurve {
                    curve: l.lens.cut.on_blend().clone(),
                    interval: tip_over,
                },
            ),
        ];
        if !fit_loop(&mut uses, 0, &surface.domain()) {
            return Err(InsertError::Loop { face: l.face });
        }
        turn_outer(&mut uses, &surface, l.face)?;
        let sides = self
            .draft
            .face(before)
            .ok_or(InsertError::Loop { face: before })?
            .record()
            .sides;
        let id =
            self.draft
                .add_face(FaceRecord::new(surface, sides, vec![LoopRecord::new(uses)]))?;
        self.draft.derive(id, Origin::Edge(l.lens.edge))?;
        Ok(id)
    }

    /// Builds a spoke end (row `BL35s`, research 80): the support's edge `e_k` on the end
    /// face `F` goes; `F`'s edge `N` at its far vertex `W` re-ends where the cut crosses it,
    /// `Q`; `N` from `W` to `Q` closes the face beyond's gap and the spoke line from the
    /// run-out rail's end `R` to `W` the support's; and the new face on `F`'s surface, its
    /// sides swapped, is bounded by the cut from `Q` to `R`, the spoke and `N`'s piece,
    /// counter-clockwise in its uv.
    fn add_spoke(
        &mut self,
        (v, f, s, cut, on_f): &SpokeEnd,
        faces: &mut Vec<FaceId>,
        edges: &mut Vec<EdgeId>,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let (v, f, at) = (*v, *f, s.0);
        let bad = InsertError::Rib { vertex: v };
        let sk = self
            .draft
            .edge(at.edge)
            .ok_or_else(|| bad.clone())?
            .fins()
            .map(|g| g.face)
            .find(|g| *g != f)
            .ok_or_else(|| bad.clone())?;
        for g in [sk, f] {
            self.draft
                .edit_face(g, |rec| {
                    for l in &mut rec.loops {
                        l.uses.retain(|u| u.edge != at.edge);
                    }
                })
                .ok_or(InsertError::Loop { face: g })?;
        }
        self.draft.remove_edge(at.edge);
        self.reend(at.across, at.far, v, budget)?;
        let cut_geom = self
            .draft
            .edge(*cut)
            .ok_or_else(|| bad.clone())?
            .geometry()
            .clone();
        let EdgeShape::Curve {
            interval: cut_over, ..
        } = cut_geom.shape
        else {
            return Err(bad);
        };
        let point = |id: VertexId| self.draft.vertex(id).map(scx_brep::Vertex::point);
        let [a, b] = cut_geom.ends;
        let (pa, pb) = (
            point(a).ok_or_else(|| bad.clone())?,
            point(b).ok_or_else(|| bad.clone())?,
        );
        let (r, q) = if (pa - at.end).length() <= (pb - at.end).length() {
            (a, b)
        } else {
            (b, a)
        };
        let n_ends = self.draft.edge(at.across).map(scx_brep::Edge::ends);
        if !n_ends.is_some_and(|e| e.contains(&q)) {
            return Err(bad);
        }
        let w = at.far;
        let rec = self
            .draft
            .face(f)
            .ok_or(InsertError::Loop { face: f })?
            .record()
            .clone();
        let plane = rec.surface.clone();
        let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| bad.clone())?;
        let mut pieces = vec![(*cut, [a, b], on_f.clone(), cut_over)];
        // N's piece from W to Q in the face beyond, then the spoke from R to W in the support
        let pw = point(w).ok_or_else(|| bad.clone())?;
        let (pq, pr) = if r == a { (pb, pa) } else { (pa, pb) };
        for (from, to, ends, host) in [(w, q, (pw, pq), at.beyond), (r, w, (pr, pw), sk)] {
            let line = Line::through(ends.0, ends.1)
                .map(Curve::Line)
                .map_err(|_| bad.clone())?;
            let id = self.draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: line.clone(),
                    interval: unit,
                },
                [from, to],
            ))?;
            self.draft.derive(id, Origin::Vertex(v))?;
            let surface = self
                .draft
                .face(host)
                .ok_or(InsertError::Loop { face: host })?
                .record()
                .surface
                .clone();
            let on_host = pcurve_of(&line, &surface, unit, self.res)
                .map_err(|_| InsertError::Loop { face: host })?;
            self.close_gap(host, id, on_host, unit)?;
            let on_new = pcurve_of(&line, &plane, unit, self.res)
                .map_err(|_| InsertError::Loop { face: f })?;
            pieces.push((id, [from, to], on_new, unit));
            edges.push(id);
            faces.push(host);
        }
        // the cut, then the edges on from its end back to its start
        let mut uses = Vec::with_capacity(3);
        let mut here = None;
        while !pieces.is_empty() {
            let k = match here {
                None => 0,
                Some(p) => pieces
                    .iter()
                    .position(|(_, ends, ..)| ends.contains(&p))
                    .ok_or_else(|| bad.clone())?,
            };
            let (id, [s0, s1], pc, interval) = pieces.swap_remove(k);
            let sense = if here.is_none_or(|p| p == s0) {
                here = Some(s1);
                Sense::Forward
            } else {
                here = Some(s0);
                Sense::Reversed
            };
            uses.push(EdgeUse::new(
                id,
                sense,
                UseGeom::Pcurve {
                    curve: pc,
                    interval,
                },
            ));
        }
        if here != Some(a) {
            return Err(bad);
        }
        turn_outer(&mut uses, &plane, f)?;
        let [front, back] = rec.sides;
        let id = self.draft.add_face(FaceRecord::new(
            plane,
            [back, front],
            vec![LoopRecord::new(uses)],
        ))?;
        self.draft.derive(id, Origin::Vertex(v))?;
        faces.extend([id, f]);
        Ok(())
    }

    /// Each cap's whole-edge spoke's far vertex (row `BL38c`) as a vertex made at the cap's
    /// corner on its support, before any rail is made: the rail on that support ends there
    /// ([`Insert::vertex_at`]), and so does the cap's rib.
    fn whole_spokes(&mut self) -> Result<(), InsertError> {
        for cap in self.caps {
            for s in cap.spokes.iter().filter(|s| s.kind == SpokeKind::Whole) {
                let bad = InsertError::Rib { vertex: cap.vertex };
                let [a, b] = self
                    .draft
                    .edge(s.next)
                    .map(scx_brep::Edge::ends)
                    .ok_or_else(|| bad.clone())?;
                let far = if a == cap.vertex { b } else { a };
                let point = self
                    .draft
                    .vertex(far)
                    .map(scx_brep::Vertex::point)
                    .ok_or_else(|| bad.clone())?;
                if far == cap.vertex || !((point - s.foot).length() <= self.reach) {
                    return Err(bad);
                }
                match self.verts.iter_mut().find(|n| n.id == far) {
                    Some(n) if !n.faces.contains(&s.face) => n.faces.push(s.face),
                    Some(_) => {}
                    None => self.verts.push(NewVertex {
                        at: cap.vertex,
                        id: far,
                        point,
                        faces: vec![s.face],
                        local: None,
                    }),
                }
            }
        }
        Ok(())
    }

    /// The vertex at `p` made for `at` already, as [`Insert::vertex_at`] finds it, else a new
    /// one there on `face`. Unlike [`Insert::vertex_at`], a vertex found is left as it is.
    fn vertex_or_new(
        &mut self,
        at: VertexId,
        p: Point3,
        face: FaceId,
    ) -> Result<VertexId, InsertError> {
        let near = self
            .verts
            .iter()
            .any(|n| n.at == at && (n.point - p).length() <= self.reach);
        self.vertex_at(at, p, (!near).then_some(face))
    }

    /// The new vertex at old vertex `at`'s corner within the reach of `p`, else a new one;
    /// `face` is the support of the rail that ends there.
    fn vertex_at(
        &mut self,
        at: VertexId,
        p: Point3,
        face: Option<FaceId>,
    ) -> Result<VertexId, InsertError> {
        self.vertex_within(at, p, face, Reach::Wide(self.reach))
    }

    /// [`Self::vertex_at`] telling points apart within `reach`.
    fn vertex_within(
        &mut self,
        at: VertexId,
        p: Point3,
        face: Option<FaceId>,
        reach: Reach,
    ) -> Result<VertexId, InsertError> {
        let whole = self.reach;
        let within = |n: &NewVertex, d: f64| reach.holds(d, n.local, whole);
        let local = match reach {
            Reach::Local(a) => Some(a),
            Reach::Wide(_) => None,
        };
        // a bridge's two vertices share its pole and its arc's ends (row PF102)
        let across = self
            .plan
            .bridges()
            .iter()
            .find_map(|b| match b.vertices {
                [x, y] if x == at => Some(y),
                [x, y] if y == at => Some(x),
                _ => None,
            })
            .unwrap_or(at);
        let near = self
            .verts
            .iter_mut()
            .filter(|n| n.at == at || n.at == across)
            .map(|n| ((n.point - p).length(), n))
            .filter(|(d, n)| within(n, *d))
            .min_by(|a, b| a.0.total_cmp(&b.0));
        if let Some((_, n)) = near {
            if let Some(f) = face
                && !n.faces.contains(&f)
            {
                n.faces.push(f);
            }
            let (id, of) = (n.id, n.at);
            if of != at {
                self.pass_on(at, id);
            }
            return Ok(id);
        }
        // row PF2120: a new vertex made for another old vertex within `reach` of `p` is the
        // same point (04's merged-points rule), as where both ends of a rail touch one side
        // edge at a tangency (the drum's rim round whose rail meets the boss's rim there): the
        // point is held once, and `at` reaches it as its own
        let other = self
            .verts
            .iter()
            .filter(|n| n.at != at && n.at != across)
            .map(|n| ((n.point - p).length(), n))
            .filter(|(d, n)| within(n, *d))
            .map(|(d, n)| (d, n.id, n.point))
            .min_by(|a, b| a.0.total_cmp(&b.0));
        if let Some((_, id, point)) = other {
            self.pass_on(at, id);
            self.verts.push(NewVertex {
                at,
                id,
                point,
                faces: face.into_iter().collect(),
                local,
            });
            return Ok(id);
        }
        let Some(face) = face else {
            return Err(InsertError::Rib { vertex: at });
        };
        let id = self.draft.add_vertex(VertexRecord::new(p))?;
        self.draft.derive(id, Origin::Vertex(at))?;
        self.pass_on(at, id);
        self.verts.push(NewVertex {
            at,
            id,
            point: p,
            faces: vec![face],
            local,
        });
        Ok(id)
    }

    /// Notes that rib `id`'s new vertices lie on cliff `face` too, so the cliff's edges at
    /// the old vertex re-end at them ([`Insert::reend`]).
    fn on_cliff(&mut self, id: EdgeId, face: FaceId) {
        let Some(ends) = self.draft.edge(id).map(scx_brep::Edge::ends) else {
            return;
        };
        for n in self.verts.iter_mut().filter(|n| ends.contains(&n.id)) {
            if !n.faces.contains(&face) {
                n.faces.push(face);
            }
        }
    }

    /// A rib edge at old vertex `at`, between two rails' ends there.
    fn rib(&mut self, at: VertexId, curve: &Curve, over: Extent1d) -> Result<EdgeId, InsertError> {
        let a = self.vertex_at(at, curve.point(over.min()), None)?;
        let b = self.vertex_at(at, curve.point(over.max()), None)?;
        if a == b {
            return Err(InsertError::Rib { vertex: at });
        }
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: over,
            },
            [a, b],
        ))?;
        self.draft.derive(id, Origin::Vertex(at))?;
        Ok(id)
    }

    /// Records a rib's edge `id`: a marched rib's sampled accuracy (row `BL7r`), owed the rib's
    /// certificate, a tangent end's rib's certified record (row `PF1001`), or a traced cut
    /// rib's certificate (row `PF1568`); a closed form's cut rib's edge is left as made.
    fn sampled(&mut self, id: EdgeId, rib: &Rib) {
        if let (Some(rec), Some(g)) = (rib.sampled.as_ref(), self.draft.edge_mut(id)) {
            g.accuracy = Some(Arc::clone(rec));
        }
        if let Some(s) = rib.stands {
            self.stood.push((id, s.mm()));
        }
        if let (Some(_), Some(rec)) = (rib.standoff, rib.sampled.as_ref()) {
            self.held.push((id, Arc::clone(rec)));
        }
    }

    /// Records on every use of edge `id` that it is at most `off` from the edge (row
    /// `PF1562`, a traced cut's [`Rib::stands`]): each pcurve within its own certified
    /// residual, both at the larger, the bound the volume closes the edge at (01 §2.1).
    fn stands_off_all(&mut self, id: EdgeId, off: f64) -> Result<(), InsertError> {
        let Some(e) = self.draft.edge(id) else {
            // an edge a later step replaced or removed has no uses to bound
            return Ok(());
        };
        let mut faces: Vec<FaceId> = e.uses().flatten().map(|u| u.face().id()).collect();
        faces.sort_unstable();
        faces.dedup();
        for face in faces {
            self.stands_off(face, id, off)?;
        }
        Ok(())
    }

    /// Records that `face`'s use of edge `id` is at most `off` from it, at any size: a use
    /// with no bound is read as exact.
    fn stands_off(&mut self, face: FaceId, id: EdgeId, off: f64) -> Result<(), InsertError> {
        let bound = certified(off).map_err(|Uncertified| InsertError::Loop { face })?;
        self.bound_use(face, id, &bound)
    }

    /// Records `rec` as the bound of every use of edge `id` (a standoff rib's sampled
    /// record, [`Rib::standoff`]).
    fn bound_all(&mut self, id: EdgeId, rec: &Arc<Recorded>) -> Result<(), InsertError> {
        let Some(e) = self.draft.edge(id) else {
            // an edge a later step replaced or removed has no uses to bound
            return Ok(());
        };
        let mut faces: Vec<FaceId> = e.uses().flatten().map(|u| u.face().id()).collect();
        faces.sort_unstable();
        faces.dedup();
        for face in faces {
            self.bound_use(face, id, rec)?;
        }
        Ok(())
    }

    /// Records `bound` on `face`'s use of edge `id`.
    fn bound_use(
        &mut self,
        face: FaceId,
        id: EdgeId,
        bound: &Arc<Recorded>,
    ) -> Result<(), InsertError> {
        let bad = InsertError::Loop { face };
        self.draft
            .edit_face(face, |rec| {
                for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    if u.edge == id {
                        u.bound = Some(Arc::clone(bound));
                    }
                }
            })
            .ok_or(bad)
    }

    /// Checks between the samples each new spline edge the body calls exact on its face
    /// ([`between_samples`]): one proved past the zone is refused, and one not decided owes
    /// [`Owed::CurveOnSurface`] on that use. Only [`pcurve_of`]'s forms are looked at: a traced
    /// or a fitted pcurve came with its own proof, not recorded inside the tolerance, or with
    /// its own tag.
    ///
    /// A plain Join's shared section ([`Insert::joined`], row `PF115`) is the first face's
    /// rib; the second face ends on its own rib's iso. The pin's Join holds the two within the
    /// B-rep's intersection tolerance ([`Resolution::xsect`], `XSectTol3d`: the bound of
    /// `blend_corner::join_within_xsect_tolerance_deg`, as [`crate::join_gap`] reads it), so
    /// there the gap is searched to that reach and, where proved, recorded on the use: walls
    /// tangent at the vertex but kinked below it (a drafted wall's fit, G0 across its knots)
    /// put the two balls' wall feet apart by the radius times the kink. A line or conic
    /// section is searched so too where its use on the second face shows a gap
    /// ([`stands_apart`]): unrecorded, its gap leaked the volume (row `PF2725`, fourth review).
    fn owe_between(&mut self, new: &[EdgeId]) -> Result<(), InsertError> {
        let zone = self.res.zone();
        let mut owed = Vec::new();
        let mut stands = Vec::new();
        for &edge in new {
            // an edge an earlier step removed has nothing to check
            let Some(e) = self.draft.edge(edge) else {
                continue;
            };
            let Some(EdgeShape::Curve { curve, interval }) = e.shape() else {
                continue;
            };
            let spline = matches!(curve, Curve::Nurbs(_));
            let joined = self.joined.contains(&edge);
            if e.accuracy().is_some() || !(spline || joined) {
                continue;
            }
            for u in e.uses().flatten() {
                let (None, UseGeom::Pcurve { curve: pc, .. }) = (u.bound(), u.geom()) else {
                    continue;
                };
                let face = u.face();
                // a Join's line or conic section on a plane need not be the plane's projection
                // of it: the second face's own section line is not
                let own = match (face.surface(), pc) {
                    (Surface::Plane(p), _) if spline => is_projection(curve, pc, p),
                    (_, pc) => !matches!(pc, Curve2::Nurbs(_)),
                };
                if !own {
                    continue;
                }
                let reach = if joined { self.res.xsect() } else { zone };
                // an edge that is not joined reads only whether it is within the reach
                let between = if !spline {
                    // a Join's line or conic section, the first face's: on that face it is
                    // its own form, exact where made, but the second face ends on its own
                    // section, which meets it only within the reach where the two rounds'
                    // sections differ (row PF2725: a round run on over a crease it does not
                    // resolve). Its gap is searched where the ends or the middle show one
                    // past the fine width of an exact use (a thousandth of the zone)
                    if !stands_apart(face.surface(), pc, curve, *interval, zone) {
                        continue;
                    }
                    between_sections(face.surface(), pc, curve, *interval, zone, reach)
                } else if joined {
                    between_samples(face.surface(), pc, curve, *interval, zone, reach)
                } else {
                    within_reach(face.surface(), pc, curve, *interval, zone, reach)
                };
                match between {
                    Between::Within(gap) if joined => stands.push((face.id(), edge, gap.mm())),
                    // an edge not joined, read only against the zone
                    Between::Exact | Between::Within(_) | Between::NotHere => {}
                    Between::Off(_) => {
                        let face = face.id();
                        return Err(InsertError::Unbounded { edge, face });
                    }
                    // recorded to the reach the search ran to (row PF2878: a Join's section,
                    // searched to the intersection tolerance, was recorded to the zone alone)
                    Between::Undecided => owed.push((face.id(), edge, reach)),
                }
            }
        }
        for (face, edge, reach) in owed {
            let bound = undecided(reach);
            self.draft
                .edit_face(face, |rec| {
                    for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                        if u.edge == edge {
                            u.bound.clone_from(&bound);
                        }
                    }
                })
                .ok_or(InsertError::Loop { face })?;
        }
        for (face, edge, gap) in stands {
            self.stands_off(face, edge, gap)?;
        }
        Ok(())
    }

    /// Continues end face `face`'s surface over the box `rib`'s cut ran on to past its
    /// domain (row `PT10c`, [`Rib::grown`]): the same surface on its old domain, so the
    /// face's pcurves hold, as the pin's end face takes its extended surface.
    fn grow(&mut self, face: FaceId, rib: &Rib) -> Result<(), InsertError> {
        let Some(b) = rib.grown else {
            return Ok(());
        };
        if !self.past.contains(&face) {
            self.past.push(face);
        }
        let bad = InsertError::Loop { face };
        let rec = self.draft.face(face).ok_or_else(|| bad.clone())?.record();
        if !matches!(rec.surface, Surface::Nurbs(_) | Surface::Procedural(_)) {
            // an analytic surface is its own continuation
            return Ok(());
        }
        let wide = scx_surface::extend(&rec.surface, b)
            .map_err(|_| bad.clone())?
            .surface;
        self.draft.edit_face(face, |r| r.surface = wide).ok_or(bad)
    }

    /// One of the end faces' ribs at `at` (row `BL14h`): its end at a rail's end is that
    /// rail's vertex, its other end the vertex where the end `faces` meet the round, made by
    /// the first rib and found by the next.
    fn cut_rib(
        &mut self,
        at: VertexId,
        rib: &Rib,
        faces: &[FaceId],
    ) -> Result<EdgeId, InsertError> {
        let (curve, over) = (rib.curve(), rib.over());
        let f0 = *faces.first().ok_or(InsertError::Rib { vertex: at })?;
        let mut ends = [at; 2];
        for (end, t) in ends.iter_mut().zip([over.min(), over.max()]) {
            let p = curve.point(t);
            let id = match self.vertex_at(at, p, None) {
                Ok(id) => id,
                Err(_) => self.vertex_at(at, p, Some(f0))?,
            };
            // the end faces' shared edge ends here where it crosses at a rail's end (row
            // BL14j), so a found end lies on the end faces too
            if let Some(n) = self.verts.iter_mut().find(|n| n.id == id) {
                for &f in faces {
                    if !n.faces.contains(&f) {
                        n.faces.push(f);
                    }
                }
            }
            *end = id;
        }
        let [a, b] = ends;
        if a == b {
            return Err(InsertError::Rib { vertex: at });
        }
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: over,
            },
            [a, b],
        ))?;
        self.draft.derive(id, Origin::Vertex(at))?;
        self.sampled(id, rib);
        Ok(id)
    }

    /// Puts `news` (in their own order, forward) in place of `face`'s one use of `old`,
    /// keeping that use's sense (turned where they run `against` it): a reversed use takes
    /// them last to first.
    fn replace_use(
        &mut self,
        face: FaceId,
        old: EdgeId,
        news: &[EdgeUse],
        against: bool,
    ) -> Result<(), InsertError> {
        let n = self.draft.edit_face(face, |rec| {
            let mut n = 0;
            for l in &mut rec.loops {
                let mut k = 0;
                while k < l.uses.len() {
                    let Some(u) = l.uses.get(k) else { break };
                    if u.edge != old {
                        k += 1;
                        continue;
                    }
                    let sense = if against { u.sense.reversed() } else { u.sense };
                    let mut put: Vec<EdgeUse> = news
                        .iter()
                        .cloned()
                        .map(|mut x| {
                            x.sense = sense;
                            x
                        })
                        .collect();
                    if sense == Sense::Reversed {
                        put.reverse();
                    }
                    let m = put.len();
                    l.uses.splice(k..=k, put);
                    k += m;
                    n += 1;
                }
            }
            n
        });
        if n == Some(1) {
            Ok(())
        } else {
            Err(InsertError::Loop { face })
        }
    }

    /// An edge `gone` at the corner `v` that lies inside the round, to a far vertex `W` that
    /// ends an edge `shared` of the end faces' chain away from the corner: `gone` goes, with
    /// `W`, and every other edge at `W` re-ends at the new vertex there nearest it. A rail
    /// run past its end face onto the face beyond (row `BL7n-b`): `gone` is the end face's
    /// edge with that rail's support, and `W`'s two other edges (`shared` and the support's
    /// edge with the face beyond) re-end at the cuts' common end and the rail's end. Cuts
    /// that meet past an end faces' shared edge's far vertex (row `PF1003`): `gone` is that
    /// edge, and the edges round `W` re-end at the cuts' crossings. `false` (nothing done)
    /// where `gone`'s far vertex does not end `shared`.
    fn run_past(
        &mut self,
        v: VertexId,
        gone: EdgeId,
        shared: EdgeId,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        let trim = InsertError::Trim {
            edge: gone,
            vertex: v,
        };
        let edge = self.draft.edge(gone).ok_or_else(|| trim.clone())?;
        let w = match edge.ends() {
            [a, b] if a == v && b != v => b,
            [a, b] if b == v && a != v => a,
            _ => return Err(trim),
        };
        let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        if !self
            .draft
            .edge(shared)
            .is_some_and(|e| e.ends().contains(&w))
        {
            return Ok(false);
        }
        // the other edges at `W`, `shared` among them
        let mut round: Vec<EdgeId> = self
            .draft
            .vertex(w)
            .ok_or_else(|| trim.clone())?
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&x| x != gone)
            .collect();
        round.sort_unstable();
        round.dedup();
        if round.len() < 2 {
            return Err(trim);
        }
        for &g in &faces {
            self.draft
                .edit_face(g, |rec| {
                    for l in &mut rec.loops {
                        l.uses.retain(|u| u.edge != gone);
                    }
                })
                .ok_or(InsertError::Loop { face: g })?;
        }
        self.draft.remove_edge(gone);
        for x in round {
            self.reend(x, w, v, budget)?;
        }
        self.pass_on(w, v);
        self.draft.remove_vertex(w);
        Ok(true)
    }

    /// Re-ends edge `x` at its vertex `v` at the new vertex made at old vertex `key` of a
    /// rail on one of its faces, nearest its curve, and trims its interval (and its uses')
    /// there (a roll re-ends the face across's edges at its far vertices, `key` the rounded
    /// edge's).
    fn reend(
        &mut self,
        x: EdgeId,
        v: VertexId,
        key: VertexId,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        if self.reend_across_seams(x, v, key, budget)? {
            return Ok(());
        }
        let edge = self
            .draft
            .edge(x)
            .ok_or(InsertError::Trim { edge: x, vertex: v })?;
        let geom = edge.geometry().clone();
        // a new vertex holds the edge within the reach, or within the edge's own recorded
        // accuracy of its curve: an end faces' shared edge re-ended at the cuts' meeting on
        // the three faces' common point (#3062, [`crate::geom`]) stands that far from its fit
        let reach = edge
            .accuracy()
            .map_or(self.reach, |r| r.acc.length().mm().max(self.reach));
        let mut on: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        on.sort_unstable();
        on.dedup();
        // an edge of a face whose rib lies past it runs on along the face's continued
        // surface where a corner's side edge can ([`Self::extend_past`]); elsewhere refused
        // by name, before any smaller size is tried
        let trim = match on.iter().find(|f| self.past.contains(f)) {
            Some(&face) => InsertError::PastFace { edge: x, face },
            None => InsertError::Trim { edge: x, vertex: v },
        };
        let EdgeShape::Curve { curve, interval } = &geom.shape else {
            return Err(trim);
        };
        let k = match geom.ends {
            [a, b] if a == v && b == v => return Err(trim),
            [a, _] if a == v => 0,
            [_, b] if b == v => 1,
            _ => return Err(trim),
        };
        // of the new vertices within the reach of the edge's curve, one whose foot lies on
        // the edge (a trim back) before one past it (a run on): two collinear rims of one
        // cliff each take their own rail's end (row SE1g), not the nearer of the two
        let mut best: Option<(bool, f64, f64, VertexId)> = None;
        // where the rails vanish at `v` every edge there ends at their one point, an edge of
        // neither support with them
        let one = self.vanishes(v);
        for n in self.verts.iter().filter(|n| n.at == key) {
            if !one && !n.faces.iter().any(|f| on.contains(f)) {
                continue;
            }
            // a NURBS edge's foot by the certified search (row `BL14h`); the analytic kinds
            // answer in closed form and charge nothing
            let inv = match curve.invert_within(n.point, None, budget, self.stop) {
                Ok(inv) => inv,
                Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => continue,
            };
            let foot = inv.foot();
            // a closed curve's foot on the turn of the edge's interval (a conic's angle comes
            // back in its principal turn, which an edge's interval need not be)
            let at = curve.domain().period().map_or_else(
                || closed_wrap(curve, interval, foot.at, reach),
                |period| {
                    let mid = 0.5 * (interval.min() + interval.max());
                    foot.at + period * ((mid - foot.at) / period).round()
                },
            );
            let past = !(foot.distance <= reach && interval.contains_value(at, 0.0));
            if best.is_none_or(|b| (past, foot.distance) < (b.0, b.1)) {
                best = Some((past, foot.distance, at, n.id));
            }
        }
        let Some((_, d, mut s, id)) = best else {
            return Err(trim);
        };
        if !(d <= reach) {
            return Err(trim);
        }
        // the edge's other end at the same point: the edge collapses, and the face it
        // crossed between a rail and the edge across is consumed (row BL33)
        let other = geom
            .ends
            .get(1 - k)
            .and_then(|&o| self.draft.vertex(o))
            .map(scx_brep::Vertex::point);
        let here = self.draft.vertex(id).map(scx_brep::Vertex::point);
        if let (Some(o), Some(h)) = (other, here)
            && (o - h).length() <= self.reach
        {
            let g = self.draft.edge_mut(x).ok_or_else(|| trim.clone())?;
            *g.ends.get_mut(k).ok_or(trim)? = id;
            self.collapsed.push(x);
            return Ok(());
        }
        let old = if k == 0 {
            interval.min()
        } else {
            interval.max()
        };
        if let Some(p) = curve.domain().period() {
            s += p * ((old - s) / p).round();
        }
        let new = if k == 0 {
            Extent1d::new(s, interval.max())
        } else {
            Extent1d::new(interval.min(), s)
        }
        .filter(|n| n.length() > 0.0)
        .ok_or_else(|| trim.clone())?;
        let g = self.draft.edge_mut(x).ok_or_else(|| trim.clone())?;
        *g.ends.get_mut(k).ok_or(trim)? = id;
        if let EdgeShape::Curve { interval, .. } = &mut g.shape {
            *interval = new;
        }
        for f in on {
            self.draft.edit_face(f, |rec| {
                for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    if u.edge == x
                        && let UseGeom::Pcurve { interval, .. } = &mut u.geom
                    {
                        *interval = new;
                    }
                }
            });
        }
        Ok(())
    }

    /// The steps of side edge `x` at corner `v` continued across seams' vertices
    /// ([`crate::chain::side_chain`]) up to the edge that holds rail end `q` (its foot on it
    /// within the reach): the pin's `calc_rail_int_edgeuse` looking for the rail's end on
    /// the next edge past the side edge's far end (`side_edgeuse_across_seam_vertex`, the
    /// fork's 63c7962). Empty where `q`'s foot lies on `x`, or on none of the steps.
    fn seam_steps_to(
        &self,
        x: EdgeId,
        v: VertexId,
        q: Point3,
        budget: &mut Budget,
    ) -> Result<Vec<crate::chain::SeamStep>, InsertError> {
        let on = |me: &Self, e: EdgeId, budget: &mut Budget| -> Result<bool, InsertError> {
            let Some(EdgeShape::Curve { curve, interval }) =
                me.draft.edge(e).map(|g| g.geometry().shape.clone())
            else {
                return Ok(false);
            };
            let d = piece_distance(&curve, &interval, q, budget, me.stop)?;
            Ok(d.is_some_and(|d| d <= me.reach))
        };
        let Ok(steps) = crate::chain::side_chain(self.body, x, v) else {
            return Ok(Vec::new());
        };
        if steps.is_empty() || on(self, x, budget)? {
            return Ok(Vec::new());
        }
        for (i, s) in steps.iter().enumerate() {
            if on(self, s.next, budget)? {
                return Ok(steps.get(..=i).map_or_default(<[_]>::to_vec));
            }
        }
        Ok(Vec::new())
    }

    /// Where open rail `r`, ending at corner `v` past the far end of a side edge on its
    /// support, crosses the support's seams at the seams' vertices the side edge is continued
    /// across to the rail's end ([`Self::seam_steps_to`]): each seam is carried across the
    /// rail there, re-ended at the cut ([`Self::reend_across_seams`]). The rail's end at `v`
    /// is the nearer of its two.
    ///
    /// # Errors
    ///
    /// [`InsertError::Trim`] where the rail does not cross such a seam; those of the feet.
    fn seam_crossings(
        &self,
        v: VertexId,
        r: &FaceRail,
        budget: &mut Budget,
    ) -> Result<Vec<Cut>, InsertError> {
        let mut cuts = Vec::new();
        let (Some(corner), Some(at)) = (
            self.plan.corner(v),
            self.draft.vertex(v).map(scx_brep::Vertex::point),
        ) else {
            return Ok(cuts);
        };
        let over = r.over();
        let [a, b] = [over.min(), over.max()].map(|t| r.curve().point(t));
        let q = if a.distance(at) <= b.distance(at) {
            a
        } else {
            b
        };
        for &x in corner.others() {
            if !self
                .draft
                .edge(x)
                .is_some_and(|e| e.fins().any(|fin| fin.face == r.face()))
            {
                continue;
            }
            for s in self.seam_steps_to(x, v, q, budget)? {
                // a bare vertex has no seam for the rail to cross
                let Some(seam) = s.seam.and_then(|e| self.draft.edge(e)) else {
                    continue;
                };
                if !seam.fins().all(|fin| fin.face == r.face()) {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = seam.geometry().shape.clone() else {
                    continue;
                };
                let support = self
                    .draft
                    .face(r.face())
                    .ok_or_else(|| InsertError::Loop { face: r.face() })?
                    .record()
                    .surface
                    .clone();
                budget.charge(1)?;
                let (t, gap) = crossing(
                    &curve, &interval, r, &support, self.reach, None, budget, self.stop,
                )?
                .filter(|(t, _)| over.min() < *t && *t < over.max())
                .ok_or_else(|| InsertError::Trim {
                    edge: seam.id(),
                    vertex: s.at,
                })?;
                let places = r
                    .curve()
                    .proved_places(over, &curve, interval, self.reach, self.stop)?;
                let proved =
                    matches!(places.as_deref(), Some([p]) if p.at[0].contains_value(t, 0.0));
                cuts.push(Cut { t, gap, proved });
            }
        }
        Ok(cuts)
    }

    /// Side edge `x` at its vertex `v` whose rail end, a new vertex made at old vertex `key`,
    /// lies past its far end on an edge that continues it across seams' vertices
    /// ([`Self::seam_steps_to`]; the pin's 63c7962): `x` and the pieces before that edge go,
    /// that edge re-ends at the rail's end, and each seam passed re-ends where the rail
    /// crosses it ([`Self::seam_crossings`]), its face's loop taking the seam's run across
    /// the rail ([`Self::carry_seam`]); the seams' vertices go. `key` is `v` at a corner, the
    /// rounded edge's vertex where a roll re-ends the face across's edge at the rolled-over
    /// edge's far vertex `v` (#15767: a boss seam inside the strip the roll takes, the foot
    /// arc's rail end past the seam's vertex). `false` (nothing done) where a new vertex at
    /// `key` lies on `x`, or none on such an edge.
    fn reend_across_seams(
        &mut self,
        x: EdgeId,
        v: VertexId,
        key: VertexId,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        // topology first: no seam's vertex past `x`'s far end, no feet read
        if !crate::chain::side_chain(self.body, x, v).is_ok_and(|s| !s.is_empty()) {
            return Ok(false);
        }
        let Some(edge) = self.draft.edge(x) else {
            return Ok(false);
        };
        let on: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let near: Vec<Point3> = self
            .verts
            .iter()
            .filter(|n| n.at == key && n.faces.iter().any(|f| on.contains(f)))
            .map(|n| n.point)
            .collect();
        let mut steps = Vec::new();
        for q in near {
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                return Ok(false);
            };
            if piece_distance(curve, interval, q, budget, self.stop)?
                .is_some_and(|d| d <= self.reach)
            {
                return Ok(false);
            }
            let found = self.seam_steps_to(x, v, q, budget)?;
            if found.len() > steps.len() {
                steps = found;
            }
        }
        let Some(last) = steps.last().copied() else {
            return Ok(false);
        };
        let gone: Vec<EdgeId> = core::iter::once(x)
            .chain(steps.iter().map(|s| s.next).filter(|&n| n != last.next))
            .collect();
        for g in gone {
            let faces: Vec<FaceId> = self
                .draft
                .edge(g)
                .map_or_default(|e| e.fins().map(|f| f.face).collect());
            for f in faces {
                self.draft
                    .edit_face(f, |rec| {
                        for l in &mut rec.loops {
                            l.uses.retain(|u| u.edge != g);
                        }
                    })
                    .ok_or(InsertError::Loop { face: f })?;
            }
            self.draft.remove_edge(g);
        }
        // a roll's seam the rail does not cross (its foot inside the strip the roll takes)
        // waits for the turned-back cap, which crosses it
        let mut capped = Vec::new();
        for s in &steps {
            if let Some(seam) = s.seam
                && key != v
                && !self.crossed_at(seam, key, budget)?
            {
                capped.push((seam, s.at));
            }
        }
        // each seam the rail crosses re-ends there; a bare vertex (no seam) has none
        for (seam, at) in steps.iter().filter_map(|s| Some((s.seam?, s.at))) {
            if capped.contains(&(seam, at)) {
                continue;
            }
            let trim = InsertError::Trim {
                edge: seam,
                vertex: at,
            };
            let k = self
                .draft
                .edge(seam)
                .and_then(|e| e.ends().iter().position(|&w| w == at))
                .ok_or_else(|| trim.clone())?;
            self.reend(seam, at, key, budget)?;
            let q = self
                .draft
                .edge(seam)
                .and_then(|e| e.ends().get(k).copied())
                .ok_or(trim)?;
            self.carry_seam(seam, q)?;
        }
        self.reend(last.next, last.at, key, budget)?;
        for s in &steps {
            if s.seam.is_some_and(|seam| capped.contains(&(seam, s.at))) {
                continue;
            }
            self.pass_on(s.at, v);
            self.draft.remove_vertex(s.at);
        }
        self.capped.extend(capped);
        Ok(true)
    }

    /// Whether a new vertex made at old vertex `key` lies on `seam` (its foot on it within
    /// the reach): where a rail crosses the seam.
    fn crossed_at(
        &self,
        seam: EdgeId,
        key: VertexId,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        let Some(EdgeShape::Curve { curve, interval }) =
            self.draft.edge(seam).map(|e| e.geometry().shape.clone())
        else {
            return Ok(false);
        };
        for n in self.verts.iter().filter(|n| n.at == key) {
            if piece_distance(&curve, &interval, n.point, budget, self.stop)?
                .is_some_and(|d| d <= self.reach)
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Seam `seam`, re-ended at `q` where a rail crosses it ([`Self::reend_across_seams`]):
    /// in its face's loop, the run from the seam's use that leaves `q` to the use that comes
    /// back to it is moved to follow the rail piece that ends at `q`, so the loop crosses the
    /// rail along the seam and back (the pin carries the seam across the rail).
    fn carry_seam(&mut self, seam: EdgeId, q: VertexId) -> Result<(), InsertError> {
        let Some(face) = self
            .draft
            .edge(seam)
            .and_then(|e| e.fins().next().map(|f| f.face))
        else {
            return Ok(());
        };
        let bad = InsertError::Loop { face };
        let rec = self
            .draft
            .face(face)
            .ok_or_else(|| bad.clone())?
            .record()
            .clone();
        let ends = self.use_ends(&rec);
        let mut loops = rec.loops.clone();
        for (l, l_ends) in loops.iter_mut().zip(&ends) {
            let n = l.uses.len();
            let span = |k: usize| l_ends.get(k % n).copied().flatten();
            let Some(s0) = (0..n).find(|&k| {
                l.uses.get(k).is_some_and(|u| u.edge == seam)
                    && span(k).is_some_and(|[a, _]| a == q)
            }) else {
                continue;
            };
            // the run from the seam's use leaving `q` to the first use back at `q`. Its joins
            // are not read: another rail crossing the seam at its far end may not have
            // re-ended it yet, so the seam's far end can still be the old vertex there while
            // the use after it starts on that rail (PF3064, a notched half torus's rims)
            let Some(len) = (0..n).find(|&k| span(s0 + k).is_none_or(|[_, b]| b == q)) else {
                return Err(bad);
            };
            let len = len + 1;
            let run: Vec<usize> = (s0..s0 + len).map(|k| k % n).collect();
            let Some(p) =
                (0..n).find(|k| !run.contains(k) && span(*k).is_some_and(|[_, b]| b == q))
            else {
                return Err(bad);
            };
            if (p + 1) % n == s0 {
                continue;
            }
            let moved: Vec<EdgeUse> = run
                .iter()
                .map(|&k| l.uses.get(k).cloned().ok_or_else(|| bad.clone()))
                .collect::<Result<_, _>>()?;
            let rest: Vec<(usize, EdgeUse)> = (0..n)
                .filter(|k| !run.contains(k))
                .map(|k| {
                    l.uses
                        .get(k)
                        .cloned()
                        .map(|u| (k, u))
                        .ok_or_else(|| bad.clone())
                })
                .collect::<Result<_, _>>()?;
            let mut uses = Vec::with_capacity(n);
            for (k, u) in rest {
                uses.push(u);
                if k == p {
                    uses.extend(moved.iter().cloned());
                }
            }
            l.uses = uses;
        }
        self.draft
            .edit_face(face, |rec| {
                for (l, n) in rec.loops.iter_mut().zip(loops) {
                    l.uses = n.uses;
                }
            })
            .ok_or(bad)
    }

    /// A rail that ends past its side edge's far end at corner `v` (the pin's #15767,
    /// [`crate::turned_back`]): the side edge `E` leaves its support's and its end face's
    /// loops and goes, and the cap edge from the rail's end `R` to `E`'s far vertex `W`,
    /// along `E`'s line, takes its place in both: the support's gap closes with it, the end
    /// face's with it and the cut `cut` to `R`. The cap's ids (its pieces, where it is split
    /// at seams, [`Self::cap_rolled_back`]).
    fn cap_turned_back(
        &mut self,
        v: VertexId,
        tb: &TurnedBack,
        cut: &OnFace,
    ) -> Result<Vec<EdgeId>, InsertError> {
        if let Some(n) = tb.along {
            return self.cap_rolled_back(v, tb, n, cut);
        }
        let bad = InsertError::Rib { vertex: v };
        let [a, b] = self.draft.edge(cut.0).ok_or_else(|| bad.clone())?.ends();
        let point = |b: &Draft, id: VertexId| b.vertex(id).map(scx_brep::Vertex::point);
        let (pa, pb, pw) = (
            point(&*self.draft, a).ok_or_else(|| bad.clone())?,
            point(&*self.draft, b).ok_or_else(|| bad.clone())?,
            point(&*self.draft, tb.far).ok_or_else(|| bad.clone())?,
        );
        let (r, pr) = if (pa - tb.point).length() <= (pb - tb.point).length() {
            (a, pa)
        } else {
            (b, pb)
        };
        if (pr - tb.point).length() > self.reach {
            return Err(bad);
        }
        for g in [tb.support, tb.end_face] {
            self.draft
                .edit_face(g, |rec| {
                    for l in &mut rec.loops {
                        l.uses.retain(|u| u.edge != tb.side);
                    }
                })
                .ok_or(InsertError::Loop { face: g })?;
        }
        self.draft.remove_edge(tb.side);
        let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| bad.clone())?;
        let line = Line::through(pr, pw)
            .map(Curve::Line)
            .map_err(|_| bad.clone())?;
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: line.clone(),
                interval: unit,
            },
            [r, tb.far],
        ))?;
        self.draft.derive(id, Origin::Edge(tb.side))?;
        let mut on = Vec::with_capacity(2);
        for g in [tb.support, tb.end_face] {
            let surface = self
                .draft
                .face(g)
                .ok_or(InsertError::Loop { face: g })?
                .record()
                .surface
                .clone();
            on.push(
                pcurve_of(&line, &surface, unit, self.res)
                    .map_err(|_| InsertError::Loop { face: g })?,
            );
        }
        let [on_s, on_p]: [Curve2; 2] = on.try_into().map_err(|_| bad.clone())?;
        self.close_gap_with(tb.support, &[(id, on_s, unit)])?;
        self.close_gap_with(tb.end_face, &[cut.clone(), (id, on_p, unit)])?;
        Ok(vec![id])
    }

    /// A rail rolled onto the face `X` beyond its support that ends inside it at corner `v`
    /// (the pin's `rolled_rail_turns_back`, #15767 case 1, [`crate::turned_back::RolledBack`]):
    /// the roll has let go of the side edge `E` and the face rolled off, and kept `W` and the
    /// end face's edge `n` (`N`) between `X` and the end face `P`. The cap edge runs from the
    /// rail's end `R` along `N`'s curve continued back past `W` (the pin's `turned_back_arc`:
    /// it leaves `W` against `N`'s own tangent there, whatever angle it sweeps), and closes
    /// `X`'s gap alone and `P`'s with the cut `cut` to `R`. A line, circle or other analytic
    /// curve continues as itself (a closed one the way round that leaves `W` away from `N`); a
    /// NURBS curve as its end piece ([`Self::continued`]). A seam of `X` the roll's strip
    /// took the foot of ([`Self::reend_across_seams`]) re-ends where the cap crosses it, the
    /// cap split there ([`Self::cap_across_seams`]; the pin's cap runs on through the
    /// circle's closure, #15767 case 1 with the boss's seam inside the strip). The cap's ids.
    fn cap_rolled_back(
        &mut self,
        v: VertexId,
        tb: &TurnedBack,
        n: EdgeId,
        cut: &OnFace,
    ) -> Result<Vec<EdgeId>, InsertError> {
        let bad = InsertError::Rib { vertex: v };
        let [a, b] = self.draft.edge(cut.0).ok_or_else(|| bad.clone())?.ends();
        let point = |d: &Draft, id: VertexId| d.vertex(id).map(scx_brep::Vertex::point);
        let (pa, pb) = (
            point(&*self.draft, a).ok_or_else(|| bad.clone())?,
            point(&*self.draft, b).ok_or_else(|| bad.clone())?,
        );
        let (r, pr) = if (pa - tb.point).length() <= (pb - tb.point).length() {
            (a, pa)
        } else {
            (b, pb)
        };
        if (pr - tb.point).length() > self.reach {
            return Err(bad);
        }
        let geom = self
            .draft
            .edge(n)
            .ok_or_else(|| bad.clone())?
            .geometry()
            .clone();
        let EdgeShape::Curve { curve, interval } = &geom.shape else {
            return Err(bad);
        };
        // W at N's start or end
        let at_start = match geom.ends {
            [s, e] if s == tb.far && e != tb.far => true,
            [s, e] if e == tb.far && s != tb.far => false,
            _ => return Err(bad),
        };
        let end = if at_start {
            interval.min()
        } else {
            interval.max()
        };
        let surface = |d: &Draft, g: FaceId| {
            d.face(g)
                .map(|x| x.record().surface.clone())
                .ok_or(InsertError::Loop { face: g })
        };
        let (sx, sp) = (
            surface(&*self.draft, tb.support)?,
            surface(&*self.draft, tb.end_face)?,
        );
        let mut budget = Budget::new(self.limit);
        let seams: Vec<(EdgeId, VertexId)> = self
            .capped
            .iter()
            .copied()
            .filter(|&(e, _)| {
                self.draft
                    .edge(e)
                    .is_some_and(|x| x.fins().all(|f| f.face == tb.support))
            })
            .collect();
        let (id, [on_x, on_p], over) = if matches!(curve, Curve::Nurbs(_)) {
            if !seams.is_empty() {
                // a continued NURBS cap across a seam: not built
                return Err(bad);
            }
            self.continued(
                n,
                tb.far,
                r,
                curve,
                interval,
                end,
                pr,
                [&sx, &sp],
                &mut budget,
            )?
            .ok_or_else(|| bad.clone())?
        } else {
            let foot = match curve.invert_within(pr, None, &mut budget, self.stop) {
                Ok(Inversion::Inside(f) | Inversion::Outside(f)) => f,
                Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => return Err(bad),
            };
            if !(foot.distance <= self.reach) {
                return Err(bad);
            }
            // away from N: below its start, or above its end, within one turn of a closed
            // curve
            let mut at = foot.at;
            if let ParamDomain::Periodic { period, .. } = curve.domain() {
                at = if at_start {
                    end - (end - at).rem_euclid(period)
                } else {
                    end + (at - end).rem_euclid(period)
                };
            }
            let (over, ends) = if at_start {
                (Extent1d::new(at, end), [r, tb.far])
            } else {
                (Extent1d::new(end, at), [tb.far, r])
            };
            let over = over
                .filter(|o| o.length() > 0.0)
                .ok_or_else(|| bad.clone())?;
            let mut on = Vec::with_capacity(2);
            for (g, s) in [(tb.support, &sx), (tb.end_face, &sp)] {
                on.push(
                    pcurve_of(curve, s, over, self.res)
                        .map_err(|_| InsertError::Loop { face: g })?,
                );
            }
            let on: [Curve2; 2] = on.try_into().map_err(|_| bad.clone())?;
            if !seams.is_empty() {
                let cap = TurnedCap {
                    n,
                    curve,
                    over,
                    ends,
                    on,
                };
                return self.cap_across_seams(v, tb, cut, &cap, &seams, &mut budget);
            }
            let id = self.draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: curve.clone(),
                    interval: over,
                },
                ends,
            ))?;
            self.draft.derive(id, Origin::Edge(n))?;
            (id, on, over)
        };
        self.close_gap_with(tb.support, &[(id, on_x, over)])?;
        self.close_gap_with(tb.end_face, &[cut.clone(), (id, on_p, over)])?;
        Ok(vec![id])
    }

    /// [`Self::cap_rolled_back`]'s cap `cap` across `seams` of the face rolled onto `X`, each
    /// with its vertex inside the strip the roll took: each seam re-ends where the cap
    /// crosses it (the one common normal of the two curves inside the cap that meets within
    /// the reach, proved, the crossing a new vertex `C`), its run in `X`'s loop (from its
    /// use leaving `C` to the use back at `C`) lifted out while the cap's pieces, split at
    /// each `C`, close `X`'s gap, then put back after the piece that ends at `C`; the end
    /// face's gap closes with the cut and the pieces. Each piece's pcurve on `X` lies
    /// between the seam's two pcurves ([`homed`]). [`InsertError::Rib`] where a seam is not
    /// crossed so.
    fn cap_across_seams(
        &mut self,
        v: VertexId,
        tb: &TurnedBack,
        cut: &OnFace,
        cap: &TurnedCap<'_>,
        seams: &[(EdgeId, VertexId)],
        budget: &mut Budget,
    ) -> Result<Vec<EdgeId>, InsertError> {
        use scx_curve::{PairEquations, PropertyError, Seen};
        let bad = InsertError::Rib { vertex: v };
        let TurnedCap {
            n,
            curve,
            over,
            ends,
            on: [on_x, on_p],
        } = cap;
        let mut cuts: Vec<(f64, VertexId)> = Vec::with_capacity(seams.len());
        let mut runs: Vec<(VertexId, usize, Vec<EdgeUse>)> = Vec::with_capacity(seams.len());
        let mut strip: Option<(Point2, Point2)> = None;
        for &(seam, at) in seams {
            let geom = self
                .draft
                .edge(seam)
                .ok_or_else(|| bad.clone())?
                .geometry()
                .clone();
            let EdgeShape::Curve {
                curve: sc,
                interval: si,
            } = &geom.shape
            else {
                return Err(bad);
            };
            let zeros = match curve.pair_zeros(
                *over,
                sc,
                *si,
                PairEquations::Normal(Seen::Whole),
                self.res.approx().mm(),
                budget,
                self.stop,
            ) {
                Ok(z) => z,
                Err(PropertyError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(PropertyError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => return Err(bad),
            };
            let hits: Vec<[f64; 2]> = zeros
                .iter()
                .filter(|z| {
                    z.to.is_none()
                        && z.proved
                        && over.min() < z.at[0]
                        && z.at[0] < over.max()
                        && curve.point(z.at[0]).distance(sc.point(z.at[1])) <= self.reach
                })
                .map(|z| z.at)
                .collect();
            let [[t, ts]] = hits[..] else {
                return Err(bad);
            };
            let k = geom
                .ends
                .iter()
                .position(|&w| w == at)
                .ok_or_else(|| bad.clone())?;
            let new = if k == 0 {
                Extent1d::new(ts, si.max())
            } else {
                Extent1d::new(si.min(), ts)
            }
            .filter(|x| x.length() > 0.0)
            .ok_or_else(|| bad.clone())?;
            let c = self.draft.add_vertex(VertexRecord::new(curve.point(t)))?;
            let (li, mut run) = self.lift_run(tb.support, seam, at)?;
            for u in &mut run {
                if u.edge == seam
                    && let UseGeom::Pcurve { interval, .. } = &mut u.geom
                {
                    *interval = new;
                }
            }
            // the seam's two pcurves at `C`: the strip the cap's pieces lie in
            let at_c = |u: Option<&EdgeUse>| match u.map(|u| &u.geom) {
                Some(UseGeom::Pcurve { curve, .. }) => Some(curve.point(ts)),
                _ => None,
            };
            let (Some(q0), Some(q1)) = (at_c(run.first()), at_c(run.last())) else {
                return Err(bad);
            };
            strip = Some((q0, q1));
            let g = self.draft.edge_mut(seam).ok_or_else(|| bad.clone())?;
            *g.ends.get_mut(k).ok_or_else(|| bad.clone())? = c;
            if let EdgeShape::Curve { interval, .. } = &mut g.shape {
                *interval = new;
            }
            self.pass_on(at, c);
            self.draft.remove_vertex(at);
            self.capped.retain(|&(e, _)| e != seam);
            cuts.push((t, c));
            runs.push((c, li, run));
        }
        let strip = strip.ok_or_else(|| bad.clone())?;
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut ts = vec![over.min()];
        ts.extend(cuts.iter().map(|c| c.0));
        ts.push(over.max());
        let mut vs = vec![ends[0]];
        vs.extend(cuts.iter().map(|c| c.1));
        vs.push(ends[1]);
        let mut on_xs = Vec::with_capacity(ts.len());
        let mut on_ps = vec![cut.clone()];
        let mut ids = Vec::with_capacity(ts.len());
        for (w, e) in ts.windows(2).zip(vs.windows(2)) {
            let (&[a, b], &[va, vb]) = (w, e) else {
                return Err(bad);
            };
            let piece = Extent1d::new(a, b)
                .filter(|x| x.length() > 0.0)
                .ok_or_else(|| bad.clone())?;
            let id = self.draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: (*curve).clone(),
                    interval: piece,
                },
                [va, vb],
            ))?;
            self.draft.derive(id, Origin::Edge(*n))?;
            let x = homed(on_x, piece, strip).ok_or_else(|| bad.clone())?;
            on_xs.push((id, x, piece));
            on_ps.push((id, on_p.clone(), piece));
            ids.push(id);
        }
        self.close_gap_with(tb.support, &on_xs)?;
        self.close_gap_with(tb.end_face, &on_ps)?;
        for (c, li, run) in runs {
            self.put_run(tb.support, li, c, run)?;
        }
        Ok(ids)
    }

    /// The run of `face`'s loop from the use of `seam` that leaves `q` to the use that comes
    /// back to `q`, taken out of the loop, with the loop's index.
    fn lift_run(
        &mut self,
        face: FaceId,
        seam: EdgeId,
        q: VertexId,
    ) -> Result<(usize, Vec<EdgeUse>), InsertError> {
        let bad = InsertError::Loop { face };
        let rec = self
            .draft
            .face(face)
            .ok_or_else(|| bad.clone())?
            .record()
            .clone();
        let ends = self.use_ends(&rec);
        for (li, (l, l_ends)) in rec.loops.iter().zip(&ends).enumerate() {
            let n = l.uses.len();
            let span = |k: usize| l_ends.get(k % n).copied().flatten();
            let Some(s0) = (0..n).find(|&k| {
                l.uses.get(k).is_some_and(|u| u.edge == seam)
                    && span(k).is_some_and(|[a, _]| a == q)
            }) else {
                continue;
            };
            let mut len = 1;
            while span(s0 + len - 1).is_some_and(|[_, b]| b != q) {
                if len >= n {
                    return Err(bad);
                }
                len += 1;
            }
            let run: Vec<usize> = (s0..s0 + len).map(|k| k % n).collect();
            let lifted: Vec<EdgeUse> = run
                .iter()
                .map(|&k| l.uses.get(k).cloned().ok_or_else(|| bad.clone()))
                .collect::<Result<_, _>>()?;
            self.draft
                .edit_face(face, |rec| {
                    if let Some(l) = rec.loops.get_mut(li) {
                        let mut k = 0;
                        l.uses.retain(|_| {
                            k += 1;
                            !run.contains(&(k - 1))
                        });
                    }
                })
                .ok_or_else(|| bad.clone())?;
            return Ok((li, lifted));
        }
        Err(bad)
    }

    /// `run` (a seam's run from `q` back to `q`, [`Self::lift_run`]) put back into loop `li`
    /// of `face` after the use that ends at `q`.
    fn put_run(
        &mut self,
        face: FaceId,
        li: usize,
        q: VertexId,
        run: Vec<EdgeUse>,
    ) -> Result<(), InsertError> {
        let bad = InsertError::Loop { face };
        let rec = self
            .draft
            .face(face)
            .ok_or_else(|| bad.clone())?
            .record()
            .clone();
        let ends = self.use_ends(&rec);
        let l_ends = ends.get(li).ok_or_else(|| bad.clone())?;
        let mut hits = l_ends
            .iter()
            .enumerate()
            .filter(|(_, e)| e.is_some_and(|[_, b]| b == q));
        let (Some((k, _)), None) = (hits.next(), hits.next()) else {
            return Err(bad);
        };
        self.draft
            .edit_face(face, |rec| {
                if let Some(l) = rec.loops.get_mut(li) {
                    let at = k + 1;
                    l.uses.splice(at..at, run);
                }
            })
            .ok_or(bad)
    }

    /// The side edge `x` at corner `v` continued past `v` to the rail's end beyond it (row
    /// `TB16`; the pin's `OnExtendEdge`, `fillet_corner/topology/nx1_end.rs`, its curve the
    /// intersection of the side face and the extended end face,
    /// `fillet_geom/p5.rs` `calc_edge_on_extended_edge_with_surfaces`). Where a rail ran past
    /// a bounded (NURBS) side edge's end at `v` onto the end face's surface beyond it
    /// (`runout::crossing`), `x` keeps ending at `v` and a new edge from `v` to the rail's
    /// vertex runs where the support and the end face's surface meet, marched as a rib is
    /// and Sampled with the rib's owed proof ([`Owed::RibTrace`]). `None` (nothing done)
    /// where no new vertex at `v` lies off `x`'s end on one of its faces, or the march
    /// finds no edge.
    fn extend_past(
        &mut self,
        x: EdgeId,
        v: VertexId,
        budget: &mut Budget,
    ) -> Result<Option<Extension>, InsertError> {
        let Some(edge) = self.draft.edge(x) else {
            return Ok(None);
        };
        let geom = edge.geometry().clone();
        let EdgeShape::Curve { curve, interval } = &geom.shape else {
            return Ok(None);
        };
        if !matches!(curve, Curve::Nurbs(_)) {
            return Ok(None);
        }
        let end = match geom.ends {
            [a, b] if a == v && b != v => interval.min(),
            [a, b] if b == v && a != v => interval.max(),
            _ => return Ok(None),
        };
        let mut on: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        on.sort_unstable();
        on.dedup();
        let [fa, fb] = on[..] else {
            return Ok(None);
        };
        let Some(at) = self.draft.vertex(v).map(scx_brep::Vertex::point) else {
            return Ok(None);
        };
        // the rail vertices past `x`'s end at `v`: on a face of `x`, its foot on `x` the
        // vertex end, off the curve past the reach; one on both faces is a rail's end where
        // `x` runs on to the round (row `PT11h`)
        let mut found = Vec::new();
        for n in self.verts.iter().filter(|n| n.at == v) {
            let (support, both) = match (n.faces.contains(&fa), n.faces.contains(&fb)) {
                (true, both) => (fa, both),
                (false, true) => (fb, false),
                _ => continue,
            };
            let foot = match curve.invert_within(n.point, Some(interval), budget, self.stop) {
                Ok(Inversion::Inside(f) | Inversion::Outside(f)) => f,
                Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => continue,
            };
            if foot.at != end || foot.distance <= self.reach {
                continue;
            }
            let across = if support == fa { fb } else { fa };
            found.push((n.id, n.point, support, across, both));
        }
        let surface = |b: &Draft, f: FaceId| b.face(f).map(|x| x.record().surface.clone());
        // `x` itself continued, to the vertex it runs on to
        for &(id, to, support, across, both) in &found {
            let (Some(ss), Some(fs)) = (
                surface(&*self.draft, support),
                surface(&*self.draft, across),
            ) else {
                continue;
            };
            if let Some((edge, [on_support, on_across], over)) =
                self.continued(x, v, id, curve, interval, end, to, [&ss, &fs], budget)?
            {
                return Ok(Some(Extension {
                    edge,
                    vertex: v,
                    over,
                    support: (support, on_support),
                    across: (across, on_across),
                    both,
                }));
            }
        }
        // else where the support and the end face's surface meet, marched, to the one
        // vertex on the support only
        let mut single = found.iter().filter(|c| !c.4);
        let (Some(&(id, to, support, across, _)), None) = (single.next(), single.next()) else {
            return Ok(None);
        };
        self.continuation(
            (v, at),
            (id, to),
            [support, across],
            Origin::Edge(x),
            budget,
        )
    }

    /// Row `PT15g`: at a crowded run-out end `v` ([`crate::runout::end_shape`]), the new edge
    /// from `v` to the run-out rail's vertex on `support`, where `support` and the end face
    /// `across`'s surface continued past its face meet (the pin's cliff overflow continues
    /// the end face's surface there). `None` where no one new vertex at `v` lies on
    /// `support` off `v`, or the march finds no edge.
    fn extend_crowded(
        &mut self,
        v: VertexId,
        support: FaceId,
        across: FaceId,
        budget: &mut Budget,
    ) -> Result<Option<Extension>, InsertError> {
        let Some(at) = self.draft.vertex(v).map(scx_brep::Vertex::point) else {
            return Ok(None);
        };
        let mut found = None;
        for n in self.verts.iter().filter(|n| n.at == v) {
            if !n.faces.contains(&support) || (n.point - at).length() <= self.reach {
                continue;
            }
            if found.replace((n.id, n.point)).is_some() {
                return Ok(None);
            }
        }
        let Some(to) = found else {
            return Ok(None);
        };
        self.continuation((v, at), to, [support, across], Origin::Vertex(v), budget)
    }

    /// Row `PF1871` (the pin's `split_rolled_cap`, `fillet_corner/topology/nx1_end.rs`,
    /// #25320): an open end's new edge from the cut on the far edge to the rail's end on the
    /// face rolled onto, where that face and the end face meet (the cap edge's piece on the
    /// rolled support; the end face's edge on the face rolled off, re-ended at the cut, is
    /// the other). Its route is decided from the surfaces' kinds: a cylinder and a plane
    /// square to its axis meet on a circle, in closed form; any other pair as
    /// [`Self::continuation`] makes a side edge's continuation.
    fn open_cap(&mut self, c: &OpenCut, budget: &mut Budget) -> Result<Extension, InsertError> {
        let bad = InsertError::Rib { vertex: c.key };
        let mut rail = self
            .verts
            .iter()
            .filter(|n| n.at == c.key && n.id != c.vertex && n.faces.contains(&c.onto));
        let (Some(r), None) = (rail.next(), rail.next()) else {
            return Err(bad);
        };
        let (id, to) = (r.id, r.point);
        let surface = |f: FaceId| self.draft.face(f).map(|x| x.record().surface.clone());
        let (Some(ss), Some(fs)) = (surface(c.onto), surface(c.end_face)) else {
            return Err(bad);
        };
        let approx = self.res.approx().mm();
        match (&ss, &fs) {
            (Surface::Cylinder(cy), Surface::Plane(pl)) if square_to_axis(cy, pl, approx) => {
                let z: Vec3 = cy.frame().z().into();
                let o = cy.frame().origin();
                let centre = o + z * z.dot(pl.frame().origin() - o);
                let frame = scx_num::frame::Frame::new(centre, z, cy.frame().x().into())
                    .ok_or_else(|| bad.clone())?;
                let circle = scx_curve::Circle::new(frame, cy.radius(), Sense::Forward)
                    .map_err(|_| bad.clone())?;
                let rr = cy.radius().mm();
                let angle = |q: Point3| {
                    let d = q - centre;
                    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
                    let off = (d.length() - rr).abs().max(z.dot(d).abs());
                    (scx_num::fmath::atan2(d.dot(y), d.dot(x)), off)
                };
                let ((ta, da), (mut tb, db)) = (angle(c.point), angle(to));
                if !(da <= self.reach && db <= self.reach) {
                    return Err(bad);
                }
                while tb - ta > 0.5 * TAU {
                    tb -= TAU;
                }
                while ta - tb > 0.5 * TAU {
                    tb += TAU;
                }
                let (over, ends) = if ta < tb {
                    (Extent1d::new(ta, tb), [c.vertex, id])
                } else {
                    (Extent1d::new(tb, ta), [id, c.vertex])
                };
                let over = over
                    .filter(|x| x.length() > 0.0)
                    .ok_or_else(|| bad.clone())?;
                let curve = Curve::Circle(circle);
                let (Ok(on_support), Ok(on_across)) = (
                    pcurve_of(&curve, &ss, over, self.res),
                    pcurve_of(&curve, &fs, over, self.res),
                ) else {
                    return Err(bad);
                };
                let edge = self.draft.add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve,
                        interval: over,
                    },
                    ends,
                ))?;
                self.draft.derive(edge, Origin::Edge(c.far))?;
                Ok(Extension {
                    edge,
                    vertex: c.vertex,
                    over,
                    support: (c.onto, on_support),
                    across: (c.end_face, on_across),
                    both: false,
                })
            }
            _ => self
                .continuation(
                    (c.vertex, c.point),
                    (id, to),
                    [c.onto, c.end_face],
                    Origin::Edge(c.far),
                    budget,
                )?
                .ok_or(bad),
        }
    }

    /// The edge from the kept vertex `v` (at `at`) to the rail's vertex `id` (at `to`) where
    /// `support` and `across`'s surface meet ([`Insert::extend_past`],
    /// [`Insert::extend_crowded`]): the line of two planes, else marched, Sampled with the
    /// rib's owed proof.
    fn continuation(
        &mut self,
        (v, at): (VertexId, Point3),
        (id, to): (VertexId, Point3),
        [support, across]: [FaceId; 2],
        origin: Origin,
        budget: &mut Budget,
    ) -> Result<Option<Extension>, InsertError> {
        let surface = |f: FaceId| self.draft.face(f).map(|x| x.record().surface.clone());
        let (Some(ss), Some(fs)) = (surface(support), surface(across)) else {
            return Ok(None);
        };
        // two planes meet along the line itself (row `PF820`), and so does a plane, cylinder
        // or cone holding the segment as a ruling (row `PF966`): its closed form, not a march
        let approx = self.res.approx().mm();
        if ruled_through(&ss, at, to, approx)
            && ruled_through(&fs, at, to, approx)
            && let (Ok(line), Some(over)) = (Line::through(at, to), Extent1d::new(0.0, 1.0))
        {
            let curve = Curve::Line(line);
            if let (Ok(on_support), Ok(on_across)) = (
                pcurve_of(&curve, &ss, over, self.res),
                pcurve_of(&curve, &fs, over, self.res),
            ) {
                let edge = self.draft.add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve,
                        interval: over,
                    },
                    [v, id],
                ))?;
                self.draft.derive(edge, origin)?;
                return Ok(Some(Extension {
                    edge,
                    vertex: v,
                    over,
                    support: (support, on_support),
                    across: (across, on_across),
                    both: false,
                }));
            }
        }
        let bounded = |s: &Surface| match s {
            Surface::Nurbs(n) => Some(n.domain()),
            _ => None,
        };
        let dom = [bounded(&ss), bounded(&fs)];
        let mut ends = [(at, [Point2::new(0.0, 0.0); 2]); 2];
        for (e, q) in ends.iter_mut().zip([at, to]) {
            e.0 = q;
            for (k, s) in [&ss, &fs].into_iter().enumerate() {
                // an undecided foot is none, any other failure the step's refusal (row `PF1555`)
                let inverted = s.invert(
                    q,
                    None,
                    dom.get(k).copied().flatten().as_ref(),
                    budget,
                    self.stop,
                );
                let Some(i) = crate::foot::on_surface(inverted)? else {
                    return Ok(None);
                };
                let foot = i.into_foot();
                if let Some(slot) = e.1.get_mut(k) {
                    *slot = foot.at;
                }
            }
        }
        let tol = self.res.approx().mm();
        let m = match crate::rib_march::between(
            &ss,
            &fs,
            dom,
            ends,
            tol,
            self.reach.max(tol),
            budget,
            self.stop,
        ) {
            Ok(m) => m,
            Err(crate::rib_march::Miss::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(crate::rib_march::Miss::Stopped) => return Err(InsertError::Stopped),
            Err(crate::rib_march::Miss::Declined) => return Ok(None),
        };
        let ext = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: m.curve,
                interval: m.over,
            },
            [v, id],
        ))?;
        self.draft.derive(ext, origin)?;
        if let (Some(acc), Some(g)) = (
            Accuracy::new(Length::from_mm(m.gap.max(f64::EPSILON))),
            self.draft.edge_mut(ext),
        ) {
            g.accuracy = Some(Arc::new(Recorded {
                acc,
                basis: Basis::Sampled {
                    owed: m.owed.unwrap_or(Owed::RibTrace),
                },
            }));
        }
        let [on_support, on_across] = m.on;
        Ok(Some(Extension {
            edge: ext,
            vertex: v,
            over: m.over,
            support: (support, on_support),
            across: (across, on_across),
            both: false,
        }))
    }

    /// `x`'s own curve continued as itself from its end `end` at `v` to the rail's vertex
    /// `id` at `to`, where the continuation lies on both its faces' `surfaces` (row
    /// `PT11h`): the pin's cap edge on a tangent seam (`fillet_geom/p5.rs`
    /// `calc_edge_on_tangent_seam`, the seam's curve continued `SM_CT_CINFINITY` by twice
    /// the vertex's distance from its end). A NURBS curve continues as its end piece; both
    /// pcurves are closed forms ([`scx_surface::pcurve_of`]), which also check that the
    /// continuation lies on each surface. The new edge, its pcurves and its interval;
    /// `None` where `to` is off the continuation or a pcurve has no closed form.
    #[allow(clippy::too_many_arguments)]
    fn continued(
        &mut self,
        x: EdgeId,
        v: VertexId,
        id: VertexId,
        curve: &Curve,
        interval: &Extent1d,
        end: f64,
        to: Point3,
        surfaces: [&Surface; 2],
        budget: &mut Budget,
    ) -> Result<Option<(EdgeId, [Curve2; 2], Extent1d)>, InsertError> {
        let Curve::Nurbs(n) = curve else {
            return Ok(None);
        };
        let at = curve.point(end);
        let chord = (curve.point(interval.min()) - curve.point(interval.max())).length();
        if !(chord > 0.0) {
            return Ok(None);
        }
        let span = interval.length() * 2.0 * (to - at).length() / chord;
        let wide = if end == interval.max() {
            Extent1d::new(interval.min(), end + span)
        } else {
            Extent1d::new(end - span, interval.max())
        };
        let Some(wide) = wide else {
            return Ok(None);
        };
        let Ok(longer) = n.extended(wide) else {
            return Ok(None);
        };
        let longer = Curve::Nurbs(Arc::new(longer));
        // a failed inversion is the step's refusal, not no foot (row `PF1555`)
        let (Inversion::Inside(f) | Inversion::Outside(f)) =
            crate::foot::on_curve(longer.invert_within(to, Some(&wide), budget, self.stop))?;
        let foot = f;
        if !(foot.distance <= self.reach) {
            return Ok(None);
        }
        let (over, ends) = if foot.at > end {
            (Extent1d::new(end, foot.at), [v, id])
        } else {
            (Extent1d::new(foot.at, end), [id, v])
        };
        let Some(over) = over.filter(|o| o.length() > 0.0) else {
            return Ok(None);
        };
        let mut on = Vec::with_capacity(2);
        for s in surfaces {
            match pcurve_of(&longer, s, over, self.res) {
                Ok(pc) => on.push(pc),
                Err(_) => return Ok(None),
            }
        }
        let Ok(on) = <[Curve2; 2]>::try_from(on) else {
            return Ok(None);
        };
        let ext = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: longer,
                interval: over,
            },
            ends,
        ))?;
        self.draft.derive(ext, Origin::Edge(x))?;
        Ok(Some((ext, on, over)))
    }

    /// Orders `face`'s loops once the seams are re-ended, where `pieces` (the rails split
    /// at the seams that cross them: one closed rail, or a closed chain's rails, row BL33)
    /// run as one cycle ([`loop_order`]).
    fn connect(&mut self, face: FaceId, pieces: &[EdgeId]) -> Result<(), InsertError> {
        let bad = InsertError::Loop { face };
        let rec = self
            .draft
            .face(face)
            .ok_or_else(|| bad.clone())?
            .record()
            .clone();
        let ends = self.use_ends(&rec);
        let mut loops = rec.loops.clone();
        for (l, l_ends) in loops.iter_mut().zip(&ends) {
            let on = |k: usize| l.uses.get(k).is_some_and(|u| pieces.contains(&u.edge));
            let span = |k: usize| l_ends.get(k).copied().flatten();
            let Some(order) = loop_order(l.uses.len(), on, span).map_err(|()| bad.clone())? else {
                continue;
            };
            let old = l.uses.clone();
            l.uses = order
                .iter()
                .map(|&i| old.get(i).cloned().ok_or_else(|| bad.clone()))
                .collect::<Result<_, _>>()?;
        }
        self.draft
            .edit_face(face, |rec| {
                for (l, n) in rec.loops.iter_mut().zip(loops) {
                    l.uses = n.uses;
                }
            })
            .ok_or(bad)
    }

    /// The start and end vertex of each use of `face`'s loops, as the draft holds them now.
    fn use_ends(&self, rec: &FaceRecord) -> Vec<Vec<Option<[VertexId; 2]>>> {
        rec.loops
            .iter()
            .map(|l| {
                l.uses
                    .iter()
                    .map(|u| {
                        self.draft.edge(u.edge).map(|e| {
                            let g = e.geometry();
                            [g.start(u.sense), g.end(u.sense)]
                        })
                    })
                    .collect()
            })
            .collect()
    }

    /// Puts rib `id` into end face `face`'s loop where one use ends at one of its vertices
    /// and the next starts at the other.
    fn close_gap(
        &mut self,
        face: FaceId,
        id: EdgeId,
        on_face: Curve2,
        over: Extent1d,
    ) -> Result<(), InsertError> {
        self.close_gap_with(face, &[(id, on_face, over)])
    }

    /// The pcurve of `curve` over `over` on procedural round `surface` (a Gⁿ round, row
    /// `PT12`), fitted on its net, whose points the round's are exactly, within the
    /// approximation tolerance; `None` where the surface has no net or the fit is refused.
    fn on_net_within(
        &self,
        curve: &Curve,
        surface: &Surface,
        over: Extent1d,
        budget: &mut Budget,
    ) -> Result<Option<Curve2>, InsertError> {
        let Surface::Procedural(p) = surface else {
            return Ok(None);
        };
        let Some(net) = p.exact_net() else {
            return Ok(None);
        };
        let net = Surface::Nurbs(Arc::new(net.clone()));
        let aim = PcurveAim::within(self.res.approx().mm());
        match spline_pcurve(curve, &net, over, aim, self.res, budget, self.stop) {
            Ok(fit) => Ok(Some(PcurveFit::Fitted(fit).curve())),
            Err(PcurveFitError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
            Err(PcurveFitError::Stopped) => Err(InsertError::Stopped),
            Err(_) => Ok(None),
        }
    }

    /// Puts `pieces` (edges with their pcurves on `face`) into `face`'s loop where one use
    /// ends at a vertex and the next starts at another that the pieces chain between, in
    /// either direction.
    fn close_gap_with(
        &mut self,
        face: FaceId,
        pieces: &[(EdgeId, Curve2, Extent1d)],
    ) -> Result<(), InsertError> {
        let bad = InsertError::Loop { face };
        let rec = self
            .draft
            .face(face)
            .ok_or_else(|| bad.clone())?
            .record()
            .clone();
        let ends = self.use_ends(&rec);
        let mut with = Vec::with_capacity(pieces.len());
        for (id, _, _) in pieces {
            with.push((*id, self.draft.edge(*id).ok_or_else(|| bad.clone())?.ends()));
        }
        let mut at = None;
        for (li, l) in ends.iter().enumerate() {
            let n = l.len();
            for k in 0..n {
                let (Some(Some(a)), Some(Some(b))) = (l.get(k), l.get((k + 1) % n)) else {
                    return Err(bad);
                };
                if a[1] == b[0] {
                    continue;
                }
                let Some(run) = chain_between(&with, a[1], b[0]) else {
                    continue;
                };
                if at.is_some() {
                    return Err(bad);
                }
                at = Some((li, k + 1, run));
            }
        }
        let (li, k, run) = at.ok_or_else(|| bad.clone())?;
        let mut news = Vec::with_capacity(run.len());
        for (i, sense) in run {
            let (id, on_face, over) = pieces.get(i).ok_or_else(|| bad.clone())?;
            news.push(EdgeUse::new(
                *id,
                sense,
                UseGeom::Pcurve {
                    curve: on_face.clone(),
                    interval: *over,
                },
            ));
        }
        self.draft
            .edit_face(face, |rec| {
                if let Some(l) = rec.loops.get_mut(li) {
                    l.uses.splice(k..k, news);
                }
            })
            .ok_or(bad)
    }

    /// Adds a setback corner's fill (row `BL14d`): the sheet's vertices (its corners at the
    /// rails' ends), its edges and faces copied into the draft, each section's edges in place
    /// of its round's rib and each spring's in its face's gap. A fill face takes the sides of
    /// the face across its outer side, where their normals agree.
    fn add_fill(
        &mut self,
        sc: &SetbackCorner,
        ids: &[Vec<FaceId>],
        budget: &mut Budget,
        touched: &mut Vec<FaceId>,
        new_edges: &mut Vec<EdgeId>,
    ) -> Result<MadeFill, InsertError> {
        let v = sc.vertex;
        let sheet = &sc.fill.sheet;
        let hole = &sc.fill.hole;
        let bad_rib = InsertError::Rib { vertex: v };
        // the sheet's vertices: its corners are the rails' ends
        let mut vmap = Vec::with_capacity(sheet.vertices().len());
        for x in sheet.vertices() {
            let p = x.point();
            let near = self
                .verts
                .iter()
                .filter(|n| n.at == v)
                .map(|n| ((n.point - p).length(), n.id))
                .filter(|(d, _)| *d <= self.reach)
                .min_by(|a, b| a.0.total_cmp(&b.0));
            let id = if let Some((_, id)) = near {
                id
            } else {
                let mut rec = VertexRecord::new(p);
                rec.accuracy.clone_from(&x.record().accuracy);
                let id = self.draft.add_vertex(rec)?;
                self.draft.derive(id, Origin::Vertex(v))?;
                id
            };
            vmap.push((x.id(), id));
        }
        // the edges not asked at a join (its seams, row BL14e) end at the sheet's vertices
        // on them, the springs' middles
        let others = self
            .plan
            .corner(v)
            .map_or_else(Vec::new, |c| c.others().to_vec());
        if !others.is_empty() {
            let mut on: Vec<FaceId> = hole.springs.iter().flat_map(|s| s.faces).collect();
            on.sort_unstable();
            on.dedup();
            for (x, (_, id)) in sheet.vertices().zip(&vmap) {
                if !self.verts.iter().any(|n| n.id == *id) {
                    self.verts.push(NewVertex {
                        at: v,
                        id: *id,
                        point: x.point(),
                        faces: on.clone(),
                        local: None,
                    });
                }
            }
            for x in others {
                self.reend(x, v, v, budget)?;
            }
        }
        let vertex = |id: VertexId| vmap.iter().find(|m| m.0 == id).map(|m| m.1);
        // its edges
        let mut emap = Vec::with_capacity(sheet.edges().len());
        for e in sheet.edges() {
            let g = e.geometry();
            let (Some(a), Some(b)) = (vertex(g.ends[0]), vertex(g.ends[1])) else {
                return Err(bad_rib);
            };
            let mut geom = EdgeGeom::new(g.shape.clone(), [a, b]);
            geom.accuracy.clone_from(&g.accuracy);
            let id = self.draft.add_edge(geom)?;
            self.draft.derive(id, Origin::Vertex(v))?;
            emap.push((e.id(), id));
            new_edges.push(id);
        }
        let edge = |id: EdgeId| emap.iter().find(|m| m.0 == id).map(|m| m.1);
        // each side's edges, with their pcurves on the face across
        let mut across: Vec<(EdgeId, FaceId, Curve2)> = Vec::with_capacity(sheet.edges().len());
        for (k, rim) in sc.fill.rims.iter().enumerate() {
            let rim: Option<Vec<EdgeId>> = rim.iter().map(|&e| edge(e)).collect();
            let rim = rim.ok_or_else(|| bad_rib.clone())?;
            let i = k / 2;
            // a section's face is its round's; a spring's is its face's, or at a seam (row
            // BL14e) each half's own
            let spring = if k % 2 == 0 {
                None
            } else {
                Some(hole.springs.get(i).ok_or_else(|| bad_rib.clone())?)
            };
            let round = if spring.is_none() {
                let &(chain, run, _) = sc.ends.get(i).ok_or_else(|| bad_rib.clone())?;
                Some(
                    *ids.get(chain)
                        .and_then(|c| c.get(run))
                        .ok_or_else(|| bad_rib.clone())?,
                )
            } else {
                None
            };
            let mut by_face: Vec<(FaceId, Vec<OnFace>)> = Vec::with_capacity(2);
            for &h in &rim {
                let shape = self.draft.edge(h).map(|x| x.geometry().shape.clone());
                let Some(EdgeShape::Curve { curve, interval }) = shape else {
                    return Err(bad_rib);
                };
                let face = match (round, spring) {
                    (Some(f), _) => f,
                    (None, Some(sp)) => {
                        let near = |t: f64| (curve.point(t) - sp.ends[0]).length() <= self.reach;
                        if near(interval.min()) || near(interval.max()) {
                            sp.faces[0]
                        } else {
                            sp.faces[1]
                        }
                    }
                    (None, None) => return Err(bad_rib),
                };
                let bad = InsertError::Loop { face };
                let surface = self
                    .draft
                    .face(face)
                    .ok_or_else(|| bad.clone())?
                    .record()
                    .surface
                    .clone();
                let pc = match pcurve_of(&curve, &surface, interval, self.res) {
                    Ok(pc) => pc,
                    // a Gⁿ round's (row PT12): fitted on its net within the tolerance
                    Err(PcurveError::NoClosedForm { .. }) => self
                        .on_net_within(&curve, &surface, interval, budget)?
                        .ok_or_else(|| bad.clone())?,
                    Err(_) => return Err(bad),
                };
                across.push((h, face, pc.clone()));
                match by_face.iter_mut().find(|b| b.0 == face) {
                    Some(b) => b.1.push((h, pc, interval)),
                    None => by_face.push((face, vec![(h, pc, interval)])),
                }
            }
            if let Some(face) = round {
                let pieces = by_face
                    .into_iter()
                    .next()
                    .map(|b| b.1)
                    .ok_or_else(|| bad_rib.clone())?;
                let rib = self
                    .ribs
                    .iter()
                    .find(|(key, _)| *key == (v, Some(i)))
                    .map(|r| r.1)
                    .ok_or_else(|| bad_rib.clone())?;
                self.splice_rib(face, rib, &pieces)?;
                self.draft.remove_edge(rib);
                self.fit_face(face, &rim)?;
            } else {
                for (face, pieces) in by_face {
                    self.close_gap_with(face, &pieces)?;
                    touched.push(face);
                }
            }
        }
        // its faces, on the sides of the face across where the normals agree
        let mut made = Vec::with_capacity(sc.fill.faces.len());
        let mut before = None;
        for &f in &sc.fill.faces {
            budget.charge(1)?;
            let bad = InsertError::Loop { face: f };
            let rec = sheet.face(f).ok_or_else(|| bad.clone())?.record();
            let mut loops = Vec::with_capacity(rec.loops.len());
            for l in &rec.loops {
                let mut uses = Vec::with_capacity(l.uses.len());
                for u in &l.uses {
                    let mut nu = u.clone();
                    nu.edge = edge(u.edge).ok_or_else(|| bad.clone())?;
                    uses.push(nu);
                }
                loops.push(LoopRecord::new(uses));
            }
            let mut sides = None;
            for u in loops.iter().flat_map(|l| &l.uses) {
                let Some((_, nb, pc)) = across.iter().find(|a| a.0 == u.edge) else {
                    continue;
                };
                let UseGeom::Pcurve { curve, interval } = &u.geom else {
                    continue;
                };
                let t = interval.mid();
                let nrec = self.draft.face(*nb).ok_or_else(|| bad.clone())?.record();
                let here = rec.surface.normal(curve.point(t), ABOVE);
                let there = nrec.surface.normal(pc.point(t), ABOVE);
                let (Some(here), Some(there)) = (here, there) else {
                    continue;
                };
                let [front, back] = nrec.sides;
                sides = Some(if Vec3::from(here).dot(Vec3::from(there)) >= 0.0 {
                    [front, back]
                } else {
                    [back, front]
                });
                break;
            }
            // one inside the fill faces as those before it
            let sides = sides.or(before).ok_or(bad)?;
            before = Some(sides);
            let id = self
                .draft
                .add_face(FaceRecord::new(rec.surface.clone(), sides, loops))?;
            self.draft.derive(id, Origin::Vertex(v))?;
            made.push(id);
        }
        Ok(MadeFill {
            vertex: v,
            faces: made,
            sides: sc.fill.sides.clone(),
        })
    }

    /// Puts `pieces` (edges with their pcurves on `face`) in place of `face`'s one use of
    /// rib `old`, chained from that use's start to its end.
    fn splice_rib(
        &mut self,
        face: FaceId,
        old: EdgeId,
        pieces: &[(EdgeId, Curve2, Extent1d)],
    ) -> Result<(), InsertError> {
        let bad = InsertError::Loop { face };
        let rec = self.draft.face(face).ok_or_else(|| bad.clone())?.record();
        let ends = self.use_ends(rec);
        let mut at = None;
        for (li, l) in rec.loops.iter().enumerate() {
            for (k, u) in l.uses.iter().enumerate() {
                if u.edge == old {
                    if at.is_some() {
                        return Err(bad);
                    }
                    let se = ends.get(li).and_then(|e| e.get(k)).copied().flatten();
                    at = Some((li, k, se.ok_or_else(|| bad.clone())?));
                }
            }
        }
        let (li, k, [from, to]) = at.ok_or_else(|| bad.clone())?;
        let mut with = Vec::with_capacity(pieces.len());
        for (id, _, _) in pieces {
            with.push((*id, self.draft.edge(*id).ok_or_else(|| bad.clone())?.ends()));
        }
        let run = chain_between(&with, from, to).ok_or_else(|| bad.clone())?;
        let mut news = Vec::with_capacity(run.len());
        for (i, sense) in run {
            let (id, on_face, over) = pieces.get(i).ok_or_else(|| bad.clone())?;
            news.push(EdgeUse::new(
                *id,
                sense,
                UseGeom::Pcurve {
                    curve: on_face.clone(),
                    interval: *over,
                },
            ));
        }
        self.draft
            .edit_face(face, |rec| {
                if let Some(l) = rec.loops.get_mut(li) {
                    l.uses.splice(k..=k, news);
                }
            })
            .ok_or(bad)
    }

    /// The collapsed rib at end `k` of `f`, vanishing at `at` (research 80 `BL52d`): an edge
    /// that stands at the vertex both rails end at.
    fn vanished(&mut self, f: &BlendFace, k: usize, at: VertexId) -> Result<EdgeId, InsertError> {
        let [r0, _] = f.rails();
        let over = r0.over();
        let p = r0
            .curve()
            .point(if k == 0 { over.min() } else { over.max() });
        let v = self.vertex_at(at, p, None)?;
        let id = self
            .draft
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))?;
        // made at the vertex, as every rib there is: no piece of the edge (row PF1702)
        self.draft.derive(id, Origin::Vertex(at))?;
        Ok(id)
    }

    /// Whether the rounds at `v` vanish there ([`EndKind::Vanishes`]).
    fn vanishes(&self, v: VertexId) -> bool {
        self.plan.corner(v).map(crate::Corner::kind) == Some(CornerKind::End(EndKind::Vanishes))
    }

    /// Adds `f`'s face on its rails and ribs: rail 0, the end rib, rail 1 back, the start
    /// rib back, counter-clockwise in its uv, on support 0's sides. A mitred end (row `BL22`)
    /// takes its chain of ribs, `chains` at that end, in place of the one rib; a vanishing
    /// end (research 80 `BL52d`) none.
    #[allow(clippy::too_many_arguments)]
    fn add_face(
        &mut self,
        f: &BlendFace,
        rails: &[Vec<Piece>; 2],
        ribs: [EdgeId; 2],
        chains: [&[EdgeId]; 2],
        tol: f64,
        budget: &mut Budget,
    ) -> Result<FaceId, InsertError> {
        let e = f.edge();
        let ends = |pieces: &[Piece]| match (pieces.first(), pieces.last()) {
            (Some(a), Some(b)) => Some([a.1[0], b.1[1]]),
            _ => None,
        };
        let (Some([s0, e0]), Some([s1, e1])) = (ends(&rails[0]), ends(&rails[1])) else {
            return Err(InsertError::Side { edge: e });
        };
        let pc = |curve: &Curve2, interval: Extent1d| UseGeom::Pcurve {
            curve: curve.clone(),
            interval,
        };
        let interval = |id: EdgeId| match self.draft.edge(id).map(|x| x.geometry().shape.clone()) {
            Some(EdgeShape::Curve { interval, .. }) => Some(interval),
            _ => None,
        };
        let edge_curve = |id: EdgeId| match self.draft.edge(id).map(|x| &x.geometry().shape) {
            Some(EdgeShape::Curve { curve, interval }) => Some((curve, *interval)),
            _ => None,
        };
        let res = self.res;
        let stepped = self.stepped.clone();
        // end `k`'s uses, from `from` to `to`: its one rib, or its mitred chain walked
        let mut end_uses = |k: usize,
                            from: VertexId,
                            to: VertexId|
         -> Result<Vec<EdgeUse>, InsertError> {
            let bad = InsertError::Rib { vertex: from };
            let edge_ends = |id: EdgeId| self.draft.edge(id).map(scx_brep::Edge::ends);
            let walked: Option<Vec<&Rib>> = match f.ends().get(k) {
                Some(FaceEnd::Mitred { ribs, .. }) => Some(ribs.iter().map(|r| &r.1).collect()),
                Some(FaceEnd::Cuts { cuts: two, .. }) => Some(two.iter().map(|c| &c.1).collect()),
                Some(FaceEnd::SideCut {
                    ribs: two,
                    cut_first,
                    ..
                }) => {
                    let [mitre, cut] = &**two;
                    Some(if *cut_first {
                        vec![cut, mitre]
                    } else {
                        vec![mitre, cut]
                    })
                }
                Some(FaceEnd::Crest {
                    ribs: two,
                    cut_first,
                    ..
                }) => {
                    let [cut, section] = &**two;
                    Some(if *cut_first {
                        vec![cut, section]
                    } else {
                        vec![section, cut]
                    })
                }
                Some(FaceEnd::Lens { ribs: three, .. } | FaceEnd::SideCuts { ribs: three, .. }) => {
                    Some(three.iter().collect())
                }
                _ => None,
            };
            match (f.ends().get(k), walked) {
                (_, Some(chain_ribs)) => {
                    let ids = chains.get(k).copied().unwrap_or(&[]);
                    if ids.len() != chain_ribs.len() {
                        return Err(bad);
                    }
                    // the chain runs from rail 0's end to rail 1's: the start walks it back
                    let mut steps: Vec<(EdgeId, &Rib)> =
                        ids.iter().copied().zip(chain_ribs).collect();
                    if k == 0 {
                        steps.reverse();
                    }
                    let mut out = Vec::with_capacity(steps.len());
                    let mut at = from;
                    for (id, rib) in steps {
                        let [a, b] = edge_ends(id).ok_or_else(|| bad.clone())?;
                        let (sense, next) = if a == at {
                            (Sense::Forward, b)
                        } else if b == at {
                            (Sense::Reversed, a)
                        } else {
                            return Err(bad);
                        };
                        let over = interval(id).ok_or_else(|| bad.clone())?;
                        out.push(EdgeUse::new(id, sense, pc(rib.on_blend(), over)));
                        at = next;
                    }
                    if at == to { Ok(out) } else { Err(bad) }
                }
                (
                    Some(
                        FaceEnd::Join { rib, .. }
                        | FaceEnd::Cut { rib, .. }
                        | FaceEnd::Rounded { rib, .. }
                        | FaceEnd::Seam { rib, .. }
                        | FaceEnd::Capped { rib, .. }
                        | FaceEnd::Open { rib, .. },
                    ),
                    None,
                ) => {
                    let id = ribs.get(k).copied().ok_or_else(|| bad.clone())?;
                    // a smooth End's rib split at a step face's wall ([`Insert::stepped`]):
                    // its two pieces, walked from `from`, each the rib's own trim
                    if let Some(&(_, step)) = stepped.iter().find(|s| s.0 == id) {
                        let mut out = Vec::with_capacity(2);
                        let mut at = from;
                        let first = if edge_ends(id).is_some_and(|e| e.contains(&from)) {
                            [id, step]
                        } else {
                            [step, id]
                        };
                        for piece in first {
                            let [a, b] = edge_ends(piece).ok_or_else(|| bad.clone())?;
                            let (sense, next) = if a == at {
                                (Sense::Forward, b)
                            } else if b == at {
                                (Sense::Reversed, a)
                            } else {
                                return Err(bad);
                            };
                            let over = interval(piece).ok_or_else(|| bad.clone())?;
                            out.push(EdgeUse::new(piece, sense, pc(rib.on_blend(), over)));
                            at = next;
                        }
                        return if at == to { Ok(out) } else { Err(bad) };
                    }
                    let ends = edge_ends(id).ok_or_else(|| bad.clone())?;
                    let sense = if ends == [from, to] {
                        Sense::Forward
                    } else if ends == [to, from] {
                        Sense::Reversed
                    } else {
                        return Err(bad);
                    };
                    let over = interval(id).ok_or(bad)?;
                    let stop = self.stop;
                    if let Some(got) = against_rib(f, rib, edge_curve(id), res, tol, budget, stop) {
                        let (geom, bound) = got?;
                        let mut u = EdgeUse::new(id, sense, geom);
                        u.bound = bound;
                        return Ok(vec![u]);
                    }
                    Ok(vec![EdgeUse::new(id, sense, pc(rib.on_blend(), over))])
                }
                // a vanishing end (research 80 `BL52d`): the rails meet at one vertex, the
                // rib collapsed there, its pcurve the net's section from rail to rail, or the
                // line at the apex of a cone (a rolling ball's law that runs to zero)
                (Some(FaceEnd::Corner { .. }), None) if from == to => {
                    let id = ribs.get(k).copied().ok_or_else(|| bad.clone())?;
                    if edge_ends(id) != Some([from, to]) {
                        return Err(bad);
                    }
                    let [r0, r1] = f.rails();
                    let u = if k == 0 {
                        r0.over().min()
                    } else {
                        r0.over().max()
                    };
                    let at_apex = f.exact().is_some();
                    let [a0, a1] = [r0, r1].map(|r| {
                        let p = r.on_blend().point(if at_apex { u } else { 0.0 });
                        if at_apex { p.x } else { p.y }
                    });
                    let (va, vb) = if k == 0 { (a1, a0) } else { (a0, a1) };
                    let dir = if vb >= va { 1.0 } else { -1.0 };
                    let (o, d) = if at_apex {
                        let v = r0.on_blend().point(u).y;
                        (Point2::new(0.0, v), Vec2::new(dir, 0.0))
                    } else {
                        (Point2::new(u, 0.0), Vec2::new(0.0, dir))
                    };
                    let line = Line2::new(o, d).map_err(|_| bad.clone())?;
                    let over = Extent1d::new(dir * va, dir * vb).ok_or(bad)?;
                    Ok(vec![EdgeUse::new(
                        id,
                        Sense::Forward,
                        pc(&Curve2::Line(line), over),
                    )])
                }
                _ => Err(bad),
            }
        };
        let rib_err = |vertex: VertexId| {
            move |e: InsertError| match e {
                InsertError::Exhausted(_) | InsertError::Stopped => e,
                _ => InsertError::Rib { vertex },
            }
        };
        let end_rib = end_uses(1, e0, e1).map_err(rib_err(e0))?;
        let start_rib = end_uses(0, s1, s0).map_err(rib_err(s0))?;
        let [rail0, rail1] = f.rails();
        let mut uses =
            Vec::with_capacity(rails[0].len() + rails[1].len() + end_rib.len() + start_rib.len());
        for (id, _, over) in &rails[0] {
            uses.push(EdgeUse::new(
                *id,
                Sense::Forward,
                pc(rail0.on_blend(), *over),
            ));
        }
        uses.extend(end_rib);
        for (id, _, over) in rails[1].iter().rev() {
            uses.push(EdgeUse::new(
                *id,
                Sense::Reversed,
                pc(rail1.on_blend(), *over),
            ));
        }
        let n_start = start_rib.len();
        uses.extend(start_rib);
        let surface = f.surface();
        let pole = f.rails().iter().position(FaceRail::is_pole);
        let fitted = match pole {
            // the pole's use joins the uses beside it along the pole line: the loop from
            // the use after it is fitted round, then the pole's segment closes it
            Some(k) => {
                let at = if k == 0 { 0 } else { uses.len() - 1 - n_start };
                pole_loop(&mut uses, at, &surface.domain())
            }
            None => fit_loop(&mut uses, 0, &surface.domain()),
        };
        if !fitted {
            return Err(InsertError::Loop { face: rail0.face() });
        }
        turn_outer(&mut uses, surface, rail0.face())?;
        // the sides: a support's, where the normals agree at the rail's middle. A round
        // meets its supports tangent, so either rail tells; a chord meets them at the cut
        // triangle's angles, whose sum is less than a half turn, so at most one foot meets
        // its support across an acute dihedral, where the normals point apart though the
        // sides agree (a signed offset, row `PF1864`). That foot's normals are always
        // nearer square than the other's (`cos b > cos (w + b)` for the wedge `w`), so the
        // rail whose normals are nearer parallel or opposite tells; a pole's rail never does.
        // perf: two more normals per face where neither rail is a pole (row PF1864)
        let mut told: Option<([scx_brep::ShellId; 2], f64)> = None;
        let both_poles = rail0.is_pole() && rail1.is_pole();
        let telling = [(rail0, false), (rail1, both_poles)];
        for rail in telling
            .into_iter()
            .filter_map(|(r, any)| (any || !r.is_pole()).then_some(r))
        {
            let t = rail.over().mid();
            let support = self
                .draft
                .face(rail.face())
                .ok_or(InsertError::Side { edge: e })?
                .record();
            let here = surface.normal(rail.on_blend().point(t), ABOVE);
            let there = support.surface.normal(rail.on_support().point(t), ABOVE);
            let (Some(here), Some(there)) = (here, there) else {
                return Err(InsertError::Side { edge: e });
            };
            let dot = Vec3::from(here).dot(Vec3::from(there));
            let [front, back] = support.sides;
            let sides = if dot >= 0.0 {
                [front, back]
            } else {
                [back, front]
            };
            if told.is_none_or(|(_, d)| dot.abs() > d) {
                told = Some((sides, dot.abs()));
            }
        }
        let Some((sides, _)) = told else {
            return Err(InsertError::Side { edge: e });
        };
        let id = self.draft.add_face(FaceRecord::new(
            surface.clone(),
            sides,
            vec![LoopRecord::new(uses)],
        ))?;
        self.draft.derive(id, Origin::Edge(e))?;
        Ok(id)
    }

    /// The faces a blend consumes (row `BL33`): each collapsed edge (both its ends re-ended
    /// at one point, [`Insert::reend`]) leaves its faces' loops and is removed, its two ends
    /// one vertex; a face left with one loop of two uses on coincident edges (two rails that
    /// meet tangent, or a rail on the edge across) is removed and its two edges merged into
    /// one, which takes the other's uses in the faces beside. Where the two rails run together
    /// only part of the way, the face keeps the rest and loses the fold ([`Insert::unfold`]).
    /// A support a cap's whole spoke bared is looked at the same way (row `PF1855`). Nothing
    /// runs where no edge collapsed and no support was bared. `new_edges` gains each kept
    /// edge and `touched` the faces beside it, so their pcurves are fitted.
    fn consume(
        &mut self,
        corners: &[VertexId],
        touched: &mut Vec<FaceId>,
        new_edges: &mut Vec<EdgeId>,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        if self.collapsed.is_empty() && self.bared.is_empty() {
            return Ok(());
        }
        let mut collapsed = core::mem::take(&mut self.collapsed);
        collapsed.sort_unstable();
        collapsed.dedup();
        // a support a cap's whole spoke bared is looked at as a collapse's face is
        let mut hit: Vec<FaceId> = core::mem::take(&mut self.bared);
        let mut turns: Vec<VertexId> = Vec::new();
        for x in collapsed {
            budget.charge(1)?;
            let Some(e) = self.draft.edge(x) else {
                continue;
            };
            let [a, b] = e.ends();
            let mut on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            on.sort_unstable();
            on.dedup();
            for f in on {
                self.draft.edit_face(f, |rec| {
                    for l in &mut rec.loops {
                        l.uses.retain(|u| u.edge != x);
                    }
                    rec.loops.retain(|l| !l.uses.is_empty());
                });
                hit.push(f);
            }
            // row PF3151: a collapsed edge's ends are one point only where they still stand
            // within the reach; an end re-ended since (a rib's end past the edge's other end)
            // is not one vertex with the other, and merging them would leave a vertex as wide
            // as the gap
            if a != b {
                let at = |v: VertexId| self.draft.vertex(v).map(scx_brep::Vertex::point);
                if !at(a)
                    .zip(at(b))
                    .is_some_and(|(pa, pb)| (pa - pb).length() <= self.reach)
                {
                    return Err(InsertError::Trim { edge: x, vertex: a });
                }
            }
            self.draft.remove_edge(x);
            turns.push(a);
            if a != b {
                // an old vertex outlives a new one, a new one a corner (removed at the end)
                let rank = |v: VertexId| {
                    if corners.contains(&v) {
                        2
                    } else {
                        u8::from(self.verts.iter().any(|n| n.id == v))
                    }
                };
                let (keep, gone) = if (rank(b), b) < (rank(a), a) {
                    (b, a)
                } else {
                    (a, b)
                };
                self.merge_vertex(gone, keep)?;
                for v in turns.iter_mut().filter(|v| **v == gone) {
                    *v = keep;
                }
            }
        }
        hit.sort_unstable();
        hit.dedup();
        for face in hit {
            budget.charge(1)?;
            self.unfold(face, &mut turns, touched, new_edges, budget)?;
            let Some(rec) = self.draft.face(face).map(|f| f.record().clone()) else {
                continue;
            };
            let pair = match rec.loops.as_slice() {
                [l] => match l.uses.as_slice() {
                    [u, w] if u.edge != w.edge => Some([u.edge, w.edge]),
                    _ => None,
                },
                _ => None,
            };
            let one = || InsertError::OneCurve { face };
            let pair = match pair {
                Some(p) if self.coincident(p, budget)?.ok_or_else(one)? => Some(p),
                _ => None,
            };
            let Some(pair) = pair else {
                // a face that kept its width: a refusal only where it is a strip with more
                // loops in it
                let mut strip = false;
                for l in &rec.loops {
                    if let [u, w] = l.uses.as_slice()
                        && u.edge != w.edge
                        && self.coincident([u.edge, w.edge], budget)?.ok_or_else(one)?
                    {
                        strip = true;
                        break;
                    }
                }
                // row PF3177: a face whose collapse left it one loop of one edge closed on one
                // vertex within the reach (a strip's short side, its two ends made one) has no
                // width, but that edge still bounds the faces beside it (the upright's round,
                // as narrow): the front face of a 50 x 50 x 20 block a zone or two above its
                // floor round's rail, beside the upright's round. Main left the face a loop of
                // no area (`LoopOrientation` at check); the pin refuses the band (`NoRoom`).
                // Owed: the band's corner, the narrow pieces consumed together.
                if let [l] = rec.loops.as_slice()
                    && let [u] = l.uses.as_slice()
                    && self.closed_within_reach(u.edge)
                {
                    strip = true;
                }
                if strip {
                    return Err(InsertError::Consumed {
                        face,
                        loops: rec.loops.len(),
                    });
                }
                continue;
            };
            self.draft
                .remove_face(face)
                .ok_or(InsertError::Loop { face })?;
            self.gone.push(face);
            self.one_edge(face, pair, touched, new_edges, budget)?;
        }
        // each vertex a collapse made one covers the ends of its edges: two rails that met
        // tangent, a sliver's width apart, with no ridge to drop to, end that far from it
        turns.sort_unstable();
        turns.dedup();
        for v in turns {
            budget.charge(1)?;
            self.cover_ends(v);
        }
        Ok(())
    }

    /// Whether edge `x` starts and ends at one vertex and its curve, over its interval, lies
    /// in a box whose diagonal is no longer than the reach: a collapsed side, not a whole
    /// circle.
    fn closed_within_reach(&self, x: EdgeId) -> bool {
        let Some(e) = self.draft.edge(x) else {
            return false;
        };
        let [a, b] = e.ends();
        let Some(EdgeShape::Curve { curve, interval }) = e.shape() else {
            return false;
        };
        let bx = curve.enclose_over(interval.min(), interval.max());
        let w = |i: scx_num::interval::Ivl| i.hi - i.lo;
        let (dx, dy, dz) = (w(bx.x), w(bx.y), w(bx.z));
        a == b && (dx * dx + dy * dy + dz * dz).sqrt() <= self.reach
    }

    /// Raises vertex `v`'s recorded accuracy to the widest certified gap between it and an
    /// end of an edge there ([`cover_ends`]): a collapse ([`Insert::consume`]) makes the
    /// ends of a face narrower than the reach one vertex, as a stitch raises a vertex's
    /// tolerance to the ends it joins.
    fn cover_ends(&mut self, v: VertexId) {
        cover_ends(self.draft, self.res.zone().mm(), v);
    }

    /// The edges of `pair`, on one curve with the same ends and no longer `face`'s, made one:
    /// the input body's edge outlives a new one, else the first made.
    fn one_edge(
        &mut self,
        face: FaceId,
        [p, q]: [EdgeId; 2],
        touched: &mut Vec<FaceId>,
        new_edges: &mut Vec<EdgeId>,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        let started = |e: EdgeId| new_edges.contains(&e);
        let (keep, gone) = if (started(q), q) < (started(p), p) {
            (q, p)
        } else {
            (p, q)
        };
        self.ridge(keep, gone, budget)?;
        let beside = self.merge_edge(face, gone, keep, budget)?;
        touched.extend(beside);
        new_edges.push(keep);
        Ok(())
    }

    /// The folds of `face`'s loops (row `PF833`): two neighbouring uses that turn back at a
    /// vertex of `turns`, where an edge collapsed, with the same ends and proved on one curve
    /// ([`Insert::coincident`]), leave their loop and their edges become one. The fold may go on
    /// from their other vertex, so that joins `turns`. A loop of two uses is a whole face's
    /// ([`Insert::consume`]).
    fn unfold(
        &mut self,
        face: FaceId,
        turns: &mut Vec<VertexId>,
        touched: &mut Vec<FaceId>,
        new_edges: &mut Vec<EdgeId>,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        while let Some(fold) = self.fold(face, turns, budget)? {
            budget.charge(1)?;
            self.draft
                .edit_face(face, |rec| {
                    if let Some(l) = rec.loops.get_mut(fold.in_loop) {
                        l.uses.rotate_left(fold.first);
                        l.uses.drain(..2);
                    }
                })
                .ok_or(InsertError::Loop { face })?;
            turns.push(fold.far);
            self.one_edge(face, fold.pair, touched, new_edges, budget)?;
        }
        Ok(())
    }

    /// The first fold of `face` ([`Insert::unfold`]).
    fn fold(
        &self,
        face: FaceId,
        turns: &[VertexId],
        budget: &mut Budget,
    ) -> Result<Option<Fold>, InsertError> {
        let Some(rec) = self.draft.face(face).map(scx_brep::Face::record) else {
            return Ok(None);
        };
        for (l, (uses, ends)) in rec.loops.iter().zip(self.use_ends(rec)).enumerate() {
            let n = uses.uses.len();
            if n < 3 {
                continue;
            }
            for k in 0..n {
                let j = (k + 1) % n;
                let (Some(u), Some(w), Some(Some([far, v])), Some(Some([at, back]))) =
                    (uses.uses.get(k), uses.uses.get(j), ends.get(k), ends.get(j))
                else {
                    continue;
                };
                if v == at
                    && far == back
                    && far != v
                    && u.edge != w.edge
                    && turns.contains(v)
                    && self.coincident([u.edge, w.edge], budget)? == Some(true)
                {
                    return Ok(Some(Fold {
                        in_loop: l,
                        first: k,
                        pair: [u.edge, w.edge],
                        far: *far,
                    }));
                }
            }
        }
        Ok(None)
    }

    /// Parts `face` on each bridge of its loop where two rails run together in the middle of
    /// it (row `PF972`): the two uses leave the loop, which falls into the run before them and
    /// the run between, and their edges become one, between the two blends. Two loops that each
    /// bound a region from outside are two faces on the one surface, the new one a piece of
    /// `face`; an outer loop and a hole stay one face. Each loop's turn is proved
    /// ([`LoopRecord::is_outer`]); where it does not show, or the face has other loops to share
    /// out between two pieces, the face is left as it is and refused
    /// ([`Insert::lies_on_itself`]). The pin cuts the body with the fillet B-rep
    /// (`merge_fillet`), whose regions part the face the same way.
    fn part(
        &mut self,
        face: FaceId,
        beside: &mut Vec<FaceId>,
        new_edges: &mut Vec<EdgeId>,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        while let Some(bridge) = self.bridge(face, budget)? {
            budget.charge(1)?;
            let bad = InsertError::Loop { face };
            let rec = self
                .draft
                .face(face)
                .ok_or_else(|| bad.clone())?
                .record()
                .clone();
            let uses = &rec
                .loops
                .get(bridge.in_loop)
                .ok_or_else(|| bad.clone())?
                .uses;
            let before = uses
                .iter()
                .skip(bridge.second + 1)
                .chain(uses.iter().take(bridge.first));
            let between = uses
                .iter()
                .skip(bridge.first + 1)
                .take(bridge.second - bridge.first - 1);
            let pieces = [
                LoopRecord::new(before.cloned().collect()),
                LoopRecord::new(between.cloned().collect()),
            ];
            let turns = pieces.each_ref().map(|l| l.is_outer(&rec.surface));
            let mut loops = rec.loops.clone();
            let [a, b] = pieces;
            match turns {
                [Some(true), Some(true)] if loops.len() == 1 => {
                    let id = self.draft.add_face(FaceRecord::new(
                        rec.surface.clone(),
                        rec.sides,
                        vec![b],
                    ))?;
                    self.draft.derive(id, Origin::Face(face))?;
                    loops = vec![a];
                }
                [Some(o), Some(h)] if o != h && bridge.in_loop == 0 => {
                    let (outer, hole) = if o { (a, b) } else { (b, a) };
                    let first = loops.first_mut().ok_or_else(|| bad.clone())?;
                    *first = outer;
                    loops.push(hole);
                }
                _ => return Ok(()),
            }
            self.draft
                .edit_face(face, |rec| rec.loops = loops)
                .ok_or(bad)?;
            self.one_edge(face, bridge.pair, beside, new_edges, budget)?;
        }
        Ok(())
    }

    /// The first bridge of `face`'s loops ([`Insert::part`]).
    fn bridge(&self, face: FaceId, budget: &mut Budget) -> Result<Option<Bridge>, InsertError> {
        let Some(rec) = self.draft.face(face).map(scx_brep::Face::record) else {
            return Ok(None);
        };
        for (l, (uses, ends)) in rec.loops.iter().zip(self.use_ends(rec)).enumerate() {
            let n = uses.uses.len();
            for k in 0..n {
                for m in k + 2..n {
                    if k == 0 && m + 1 == n {
                        continue;
                    }
                    let (Some(u), Some(w), Some(Some([s, t])), Some(Some([from, to]))) =
                        (uses.uses.get(k), uses.uses.get(m), ends.get(k), ends.get(m))
                    else {
                        continue;
                    };
                    if s == to
                        && t == from
                        && s != t
                        && u.edge != w.edge
                        && self.coincident([u.edge, w.edge], budget)? == Some(true)
                    {
                        return Ok(Some(Bridge {
                            in_loop: l,
                            first: k,
                            second: m,
                            pair: [u.edge, w.edge],
                        }));
                    }
                }
            }
        }
        Ok(None)
    }

    /// Refuses ([`InsertError::Strip`]) a support two of whose edges still lie on each other
    /// where rails run together (`along` in `knots`, row `PF833`): its two sides of the stretch
    /// have nothing between them. What is left after the folds ([`Insert::unfold`]) and the
    /// partings ([`Insert::part`]): two neighbours that turn back where no edge collapsed, a
    /// pair in two loops, or a parting whose loops' turns do not show.
    fn lies_on_itself(&self, knots: &[Knot], budget: &mut Budget) -> Result<(), InsertError> {
        for face in along(knots) {
            let Some(rec) = self.draft.face(face).map(scx_brep::Face::record) else {
                continue;
            };
            let edges: Vec<EdgeId> = rec
                .loops
                .iter()
                .flat_map(|l| l.uses.iter().map(|u| u.edge))
                .collect();
            for (k, &p) in edges.iter().enumerate() {
                for &q in edges.iter().skip(k + 1) {
                    budget.charge(1)?;
                    if p != q && self.coincident([p, q], budget)? != Some(false) {
                        return Err(InsertError::Strip { face });
                    }
                }
            }
        }
        Ok(())
    }

    /// The supports a whole-circle rail leaves a ring of no width (row `BL57`): two loops,
    /// each one closed edge, the two on one curve ([`Insert::on_one_curve`]), as a tube's
    /// top is when its rim is rounded by the wall's width. The ring is removed and its two
    /// edges are one, as [`Insert::consume`] does for a strip: the two vertices merge (an
    /// input vertex outlives a new one) and the input edge outlives a rail (else the first
    /// made), taking the other's uses in the faces beside. Where the two vertices are farther
    /// apart than the reach, the ring is refused ([`InsertError::Ring`]). Nothing runs where
    /// no rail is a whole circle.
    fn rings(
        &mut self,
        corners: &[VertexId],
        touched: &mut Vec<FaceId>,
        new_edges: &mut Vec<EdgeId>,
        budget: &mut Budget,
    ) -> Result<(), InsertError> {
        if self.rings.is_empty() {
            return Ok(());
        }
        let mut rings = core::mem::take(&mut self.rings);
        rings.sort_unstable();
        rings.dedup();
        for face in rings {
            budget.charge(1)?;
            if self.gone.contains(&face) {
                continue;
            }
            let Some(pair) = self.ring_pair(face) else {
                continue;
            };
            if !self
                .on_one_curve(pair, budget)?
                .ok_or(InsertError::OneCurve { face })?
            {
                continue;
            }
            let ring = InsertError::Ring { face };
            let [a, b] = pair.map(|e| self.draft.edge(e).map(|x| x.ends()[0]));
            let (Some(a), Some(b)) = (a, b) else {
                return Err(ring);
            };
            if a != b {
                let at = |v: VertexId| self.draft.vertex(v).map(scx_brep::Vertex::point);
                let (Some(pa), Some(pb)) = (at(a), at(b)) else {
                    return Err(ring);
                };
                if !((pa - pb).length() <= self.reach) {
                    return Err(ring);
                }
                let rank = |v: VertexId| {
                    if corners.contains(&v) {
                        2
                    } else {
                        u8::from(self.verts.iter().any(|n| n.id == v))
                    }
                };
                let (keep, gone) = if (rank(b), b) < (rank(a), a) {
                    (b, a)
                } else {
                    (a, b)
                };
                self.merge_vertex(gone, keep)?;
            }
            let started = |e: EdgeId| new_edges.contains(&e);
            let [p, q] = pair;
            let (keep, gone) = if (started(q), q) < (started(p), p) {
                (q, p)
            } else {
                (p, q)
            };
            self.draft
                .remove_face(face)
                .ok_or(InsertError::Loop { face })?;
            self.gone.push(face);
            let beside = self.merge_edge(face, gone, keep, budget)?;
            touched.extend(beside);
            new_edges.push(keep);
        }
        Ok(())
    }

    /// The two closed edges of `face` where it has exactly two loops of one use each.
    fn ring_pair(&self, face: FaceId) -> Option<[EdgeId; 2]> {
        let rec = self.draft.face(face)?.record();
        let [l, m] = rec.loops.as_slice() else {
            return None;
        };
        let ([u], [w]) = (l.uses.as_slice(), m.uses.as_slice()) else {
            return None;
        };
        let closed = |e: EdgeId| {
            self.draft
                .edge(e)
                .is_some_and(|x| matches!(x.ends(), [a, b] if a == b))
        };
        (u.edge != w.edge && closed(u.edge) && closed(w.edge)).then_some([u.edge, w.edge])
    }

    /// Whether edges `p` and `q` have the same ends and lie on one curve
    /// ([`Insert::on_one_curve`]); `None` where that is not decided.
    fn coincident(
        &self,
        [p, q]: [EdgeId; 2],
        budget: &mut Budget,
    ) -> Result<Option<bool>, InsertError> {
        let (Some(a), Some(b)) = (self.draft.edge(p), self.draft.edge(q)) else {
            return Ok(Some(false));
        };
        let mut ea = a.ends();
        let mut eb = b.ends();
        ea.sort_unstable();
        eb.sort_unstable();
        if ea != eb {
            return Ok(Some(false));
        }
        self.on_one_curve([p, q], budget)
    }

    /// Whether edge `q` lies on edge `p`'s curve: every point of `q` within the reach of
    /// `p`, by the certified one-sided distance [`curve_curve_gap`] (`EC2b`; three sampled
    /// feet before). `None` where the distance straddles the reach.
    fn on_one_curve(
        &self,
        [p, q]: [EdgeId; 2],
        budget: &mut Budget,
    ) -> Result<Option<bool>, InsertError> {
        let (Some(a), Some(b)) = (self.draft.edge(p), self.draft.edge(q)) else {
            return Ok(Some(false));
        };
        let (
            EdgeShape::Curve {
                curve: ca,
                interval: ia,
            },
            EdgeShape::Curve {
                curve: cb,
                interval: ib,
            },
        ) = (&a.geometry().shape, &b.geometry().shape)
        else {
            return Ok(Some(false));
        };
        // a straddle within [`scx_surface::NEAR`] of the reach is `None` (PF1895)
        match curve_curve_gap(cb, ib, ca, ia, Aim::near(self.reach), budget, self.stop) {
            Ok(g) => Ok(g.exceeds(self.reach).map(|over| !over)),
            Err(GapError::Undecided {
                why: Short::Exhausted(e),
                ..
            }) => Err(InsertError::Exhausted(e)),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => Err(InsertError::Stopped),
            Err(_) => Ok(None),
        }
    }

    /// Row `BL59`: edge `keep`, about to take `gone`'s place where [`Insert::consume`] removed
    /// a face narrower than the reach, put on the common line of the two planes beside the
    /// pair (two chamfers meeting at
    /// their fit, or a chamfer's rail within the reach of the edge across), each end where
    /// that line meets a third plane at its vertex, else the line's foot, and every other edge
    /// there re-ended at it. The sliver drops symmetrically to the ridge the planes make:
    /// each face stays on its own plane, where keeping one of the two edges left the other
    /// plane's face a sliver's width off its edge (the volume off by about the sliver's width
    /// times the face's moment, against `w²/4` per length here). `false`, nothing changed,
    /// where the faces beside are not two planes that meet, an end would move past the reach,
    /// or an edge at an end does not pass within the tolerance of its new place.
    fn ridge(
        &mut self,
        keep: EdgeId,
        gone: EdgeId,
        budget: &mut Budget,
    ) -> Result<bool, InsertError> {
        use scx_algo::geom::plane::{
            Plane as Flat, PlanesIntersection, intersect_three_planes, intersect_two_planes,
        };
        let flat = |draft: &Draft, f: FaceId| match &draft.face(f)?.record().surface {
            Surface::Plane(p) => Some(Flat::new(p.frame().origin(), p.frame().z())),
            _ => None,
        };
        let Some(e) = self.draft.edge(keep) else {
            return Ok(false);
        };
        let ends = e.ends();
        if ends[0] == ends[1] {
            return Ok(false);
        }
        let mut beside: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        if let Some(g) = self.draft.edge(gone) {
            beside.extend(g.fins().map(|f| f.face));
        }
        beside.sort_unstable();
        beside.dedup();
        let &[fa, fb] = beside.as_slice() else {
            return Ok(false);
        };
        let (Some(pa), Some(pb)) = (flat(self.draft, fa), flat(self.draft, fb)) else {
            return Ok(false);
        };
        let Some(PlanesIntersection::Line { point, direction }) = intersect_two_planes(&pa, &pb)
        else {
            return Ok(false);
        };
        let on = self.res.approx().mm();
        // each end's new place, and each other edge there with its new end parameter
        let mut moves: Vec<RidgeEnd> = Vec::with_capacity(2);
        for v in ends {
            budget.charge(1)?;
            let Some(p) = self.draft.vertex(v).map(scx_brep::Vertex::point) else {
                return Ok(false);
            };
            let others: Vec<EdgeId> = self
                .draft
                .vertex(v)
                .map_or_else(Vec::new, |x| x.edges().map(scx_brep::Edge::id).collect());
            let others: Vec<EdgeId> = others
                .into_iter()
                .filter(|&x| x != keep && x != gone)
                .collect();
            let mut thirds: Vec<FaceId> = others
                .iter()
                .filter_map(|&x| self.draft.edge(x))
                .flat_map(|x| x.fins().map(|f| f.face).collect::<Vec<_>>())
                .filter(|f| *f != fa && *f != fb)
                .collect();
            thirds.sort_unstable();
            thirds.dedup();
            let planes: Vec<Flat> = thirds.iter().filter_map(|&f| flat(self.draft, f)).collect();
            let q = if planes.is_empty() {
                point + *direction * (p - point).dot(*direction)
            } else {
                let Some(q) = planes
                    .iter()
                    .filter_map(|c| intersect_three_planes(&pa, &pb, c))
                    .find(|q| (*q - p).length() <= self.reach)
                else {
                    return Ok(false);
                };
                q
            };
            if !((q - p).length() <= self.reach) {
                return Ok(false);
            }
            let mut trims = Vec::with_capacity(others.len());
            for x in others {
                let Some(edge) = self.draft.edge(x) else {
                    return Ok(false);
                };
                let geom = edge.geometry();
                let EdgeShape::Curve { curve, interval } = &geom.shape else {
                    return Ok(false);
                };
                let k = match geom.ends {
                    [a, b] if a == v && b == v => return Ok(false),
                    [a, _] if a == v => 0,
                    _ => 1,
                };
                let inv = match curve.invert_within(q, None, budget, self.stop) {
                    Ok(inv) => inv,
                    Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                    Err(CurveError::Stopped) => return Err(InsertError::Stopped),
                    Err(_) => return Ok(false),
                };
                let foot = inv.foot();
                if !(foot.distance <= on) {
                    return Ok(false);
                }
                let old = if k == 0 {
                    interval.min()
                } else {
                    interval.max()
                };
                let mut s = foot.at;
                if let Some(period) = curve.domain().period() {
                    s += period * ((old - s) / period).round();
                }
                let kept = if k == 0 {
                    interval.max()
                } else {
                    interval.min()
                };
                if !((s - kept) * (old - kept) > 0.0) {
                    return Ok(false);
                }
                trims.push((x, k, s));
            }
            moves.push((v, q, trims));
        }
        let (Some(q0), Some(q1)) = (moves.first().map(|m| m.1), moves.get(1).map(|m| m.1)) else {
            return Ok(false);
        };
        let Ok(line) = Line::through(q0, q1) else {
            return Ok(false);
        };
        let curve = Curve::Line(line);
        let Some(over) = Extent1d::new(0.0, 1.0) else {
            return Ok(false);
        };
        let mut pcs = Vec::with_capacity(2);
        for f in [fa, fb] {
            let Some(surface) = self.draft.face(f).map(|x| x.record().surface.clone()) else {
                return Ok(false);
            };
            let Ok(pc) = pcurve_of(&curve, &surface, over, self.res) else {
                return Ok(false);
            };
            pcs.push((f, pc));
        }
        // every check passed: write
        for (v, q, trims) in moves {
            if let Some(rec) = self.draft.vertex_mut(v) {
                rec.point = q;
            }
            for n in &mut self.verts {
                if n.id == v {
                    n.point = q;
                }
            }
            for (x, k, s) in trims {
                let Some(g) = self.draft.edge_mut(x) else {
                    continue;
                };
                let EdgeShape::Curve { interval, .. } = &mut g.shape else {
                    continue;
                };
                let Some(new) = (if k == 0 {
                    Extent1d::new(s, interval.max())
                } else {
                    Extent1d::new(interval.min(), s)
                }) else {
                    continue;
                };
                *interval = new;
                let mut on_faces: Vec<FaceId> = self
                    .draft
                    .edge(x)
                    .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect());
                on_faces.sort_unstable();
                on_faces.dedup();
                for f in on_faces {
                    self.draft.edit_face(f, |rec| {
                        for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                            if u.edge == x
                                && let UseGeom::Pcurve { interval, .. } = &mut u.geom
                            {
                                *interval = new;
                            }
                        }
                    });
                }
            }
        }
        if let Some(g) = self.draft.edge_mut(keep) {
            g.shape = EdgeShape::Curve {
                curve,
                interval: over,
            };
        }
        for (f, pc) in pcs {
            self.draft.edit_face(f, |rec| {
                for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    if u.edge == keep {
                        let sense = u.sense;
                        *u = EdgeUse::new(
                            keep,
                            sense,
                            UseGeom::Pcurve {
                                curve: pc.clone(),
                                interval: over,
                            },
                        );
                    }
                }
            });
        }
        Ok(true)
    }

    /// Merges vertex `gone` into `keep`: every edge ending at `gone` ends at `keep`.
    fn merge_vertex(&mut self, gone: VertexId, keep: VertexId) -> Result<(), InsertError> {
        let edges: Vec<EdgeId> = self
            .draft
            .vertex(gone)
            .map_or_else(Vec::new, |v| v.edges().map(scx_brep::Edge::id).collect());
        for e in edges {
            if let Some(g) = self.draft.edge_mut(e) {
                for end in &mut g.ends {
                    if *end == gone {
                        *end = keep;
                    }
                }
            }
        }
        for n in &mut self.verts {
            if n.id == gone {
                n.id = keep;
            }
        }
        self.pass_on(gone, keep);
        self.draft
            .merge_vertex(gone, keep)
            .ok_or(InsertError::Rib { vertex: gone })?;
        Ok(())
    }

    /// Merges edge `gone` into `keep` (one curve, the same ends): each use of `gone` becomes
    /// one of `keep` in the same direction, its pcurve `keep`'s on that face moved by whole
    /// periods to start where the old one did. Gives the faces changed. The direction is
    /// found by the foot of `gone`'s middle on `keep` within its interval, a B-spline's too
    /// (row `PF959`).
    fn merge_edge(
        &mut self,
        consumed: FaceId,
        gone: EdgeId,
        keep: EdgeId,
        budget: &mut Budget,
    ) -> Result<Vec<FaceId>, InsertError> {
        let bad = InsertError::Loop { face: consumed };
        let Some(EdgeShape::Curve { curve, interval }) =
            self.draft.edge(keep).map(|e| e.geometry().shape.clone())
        else {
            return Err(bad);
        };
        let Some(EdgeShape::Curve {
            curve: gone_curve,
            interval: gone_interval,
        }) = self.draft.edge(gone).map(|e| e.geometry().shape.clone())
        else {
            return Err(bad);
        };
        let mut faces: Vec<FaceId> = self
            .draft
            .edge(gone)
            .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect());
        faces.sort_unstable();
        faces.dedup();
        // the direction `gone` runs against `keep`'s, at `gone`'s middle
        let t = gone_interval.mid();
        let p = gone_curve.point(t);
        let along = match invert_on(&curve, &interval, p, budget, self.stop)? {
            Some(Inversion::Inside(foot)) => foot.at,
            _ => return Err(bad),
        };
        let (Some(dg), Some(dk)) = (
            gone_curve.tangent_dir(t, Approach::Above),
            curve.tangent_dir(along, Approach::Above),
        ) else {
            return Err(bad);
        };
        let same = Vec3::from(dg).dot(Vec3::from(dk)) >= 0.0;
        for &face in &faces {
            let lost = InsertError::Loop { face };
            let surface = self
                .draft
                .face(face)
                .ok_or_else(|| lost.clone())?
                .record()
                .surface
                .clone();
            // a B-spline rail on a procedural round: fitted on the round's net (row PF959);
            // no closed form is an answer from the surface kind, any other refusal stands
            // (as in `add_fill`; PF1218)
            let pc = match pcurve_of(&curve, &surface, interval, self.res) {
                Ok(pc) => pc,
                Err(PcurveError::NoClosedForm { .. }) => self
                    .on_net_within(&curve, &surface, interval, budget)?
                    .ok_or_else(|| lost.clone())?,
                Err(_) => return Err(lost),
            };
            let domain = surface.domain();
            let periods = [domain.u.period(), domain.v.period()];
            let ok = self
                .draft
                .edit_face(face, |rec| {
                    for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                        if u.edge != gone {
                            continue;
                        }
                        let sense = if same { u.sense } else { u.sense.reversed() };
                        let mut put = EdgeUse::new(
                            keep,
                            sense,
                            UseGeom::Pcurve {
                                curve: pc.clone(),
                                interval,
                            },
                        );
                        // start where the old use started, by whole periods
                        if let (Some([want, _]), Some([start, _])) = (uv_ends(u), uv_ends(&put)) {
                            let turns = |period: Option<f64>, d: f64| {
                                period.map_or(0.0, |p| (d / p).round())
                            };
                            let m = [
                                turns(periods[0], want.x - start.x),
                                turns(periods[1], want.y - start.y),
                            ];
                            if m != [0.0, 0.0] {
                                let Some(moved) = scx_brep::pcurve::shifted(&pc, m, periods) else {
                                    return false;
                                };
                                put.geom = UseGeom::Pcurve {
                                    curve: moved,
                                    interval,
                                };
                            }
                        }
                        *u = put;
                    }
                    true
                })
                .ok_or_else(|| lost.clone())?;
            if !ok {
                return Err(lost);
            }
        }
        self.draft.merge_edge(gone, keep).ok_or(bad)?;
        Ok(faces)
    }

    /// Moves each use of `face` on one of `new` by the period it starts away from the end
    /// of the use before it, walking each loop from a use not on `new`, or from its first
    /// where every use is on `new` (row `PF1138`: a support whose old edges and seam the
    /// blend all took, its loop the rails alone, each read on its own turn of the face).
    fn fit_face(&mut self, face: FaceId, new: &[EdgeId]) -> Result<(), InsertError> {
        let bad = InsertError::Loop { face };
        let rec = self.draft.face(face).ok_or_else(|| bad.clone())?.record();
        let domain = rec.surface.domain();
        if domain.u.period().is_none() && domain.v.period().is_none() {
            return Ok(());
        }
        let mut loops = rec.loops.clone();
        for l in &mut loops {
            let anchor = l
                .uses
                .iter()
                .position(|u| !new.contains(&u.edge))
                .unwrap_or(0);
            let n = l.uses.len();
            let mut order: Vec<EdgeUse> = (0..n)
                .filter_map(|k| l.uses.get((anchor + k) % n).cloned())
                .collect();
            if !fit_loop_on(&mut order, &domain, |u| new.contains(&u.edge)) {
                return Err(bad);
            }
            order.rotate_right(anchor);
            l.uses = order;
        }
        self.draft
            .edit_face(face, |rec| {
                for (l, n) in rec.loops.iter_mut().zip(loops) {
                    l.uses = n.uses;
                }
            })
            .ok_or(bad)
    }
}

/// The order and senses in which `pieces` (edges by their ends) run from `from` to `to`,
/// each once; `None` where they do not.
fn chain_between(
    pieces: &[(EdgeId, [VertexId; 2])],
    from: VertexId,
    to: VertexId,
) -> Option<Vec<(usize, Sense)>> {
    let mut run = Vec::with_capacity(pieces.len());
    let mut at = from;
    while run.len() < pieces.len() {
        let next = pieces.iter().enumerate().find_map(|(i, (_, [a, b]))| {
            if run.iter().any(|(j, _)| *j == i) {
                None
            } else if *a == at {
                Some((i, Sense::Forward, *b))
            } else if *b == at {
                Some((i, Sense::Reversed, *a))
            } else {
                None
            }
        })?;
        run.push((next.0, next.1));
        at = next.2;
    }
    (at == to).then_some(run)
}

/// The recorded bound of a use within `bound`: `None` only for a use exact on its surface (a
/// bound of `0`, a closed form); refused where the bound is not certified.
///
/// Row `PF1582`: a use with no bound reads as exact up to rounding (01 §2.1), and the
/// volume closes only recorded edges (`scx_mass::face::closing`), so a certified bound
/// inside the tolerance is recorded too, as a traced cut's is (`Rib::stands`, `PF1562`).
pub(crate) fn use_bound(bound: Option<f64>) -> Result<Option<Arc<Recorded>>, Uncertified> {
    let b = bound.ok_or(Uncertified)?;
    if b == 0.0 {
        return Ok(None);
    }
    certified(b).map(Some)
}

/// The record of a use proved to be within `b` of its edge.
pub(crate) fn certified(b: f64) -> Result<Arc<Recorded>, Uncertified> {
    let length = Length::from_mm(b);
    let acc = Accuracy::new(length).ok_or(Uncertified)?;
    Ok(Arc::new(Recorded {
        acc,
        basis: Basis::Certified(Cert {
            claim: Claim::PcurveOnSurface,
            bound: length,
            method: Method::Krawczyk,
            reads: Reads::NONE,
        }),
    }))
}

/// The recorded accuracy of a use on a sampled net: far out, its certificate stopped at the
/// bisection floor (row `MR1z`, `Owed::FarNetSpan`), or across its face's seam, built by the
/// pin's sampled fit (research 80 `SE1j`, `Owed::TraceAtSeam`). `sampled` is what the
/// net's samples and the trace measured, not a bound, so the record is `basis` (the face's
/// [`Basis::Sampled`]), kept even within the tolerance so the body says what it owes.
fn sampled_bound(sampled: Option<f64>, basis: Basis) -> Result<Option<Arc<Recorded>>, Uncertified> {
    let s = sampled.ok_or(Uncertified)?;
    let acc = Accuracy::new(Length::from_mm(s.max(f64::EPSILON))).ok_or(Uncertified)?;
    Ok(Some(Arc::new(Recorded { acc, basis })))
}

/// How far in space the ends of `pc` over `over` may lie off `surface`'s domain: each
/// end's overrun in parameter times the surface's larger partial there, the larger end's;
/// `0` inside.
fn off_domain(surface: &Surface, pc: &Curve2, over: Extent1d) -> f64 {
    let dom = surface.domain();
    let past = |d: &ParamDomain, x: f64| match *d {
        ParamDomain::Bounded(e) => (e.min() - x).max(x - e.max()).max(0.0),
        ParamDomain::AtLeast { from, .. } => (from - x).max(0.0),
        ParamDomain::AtMost { to, .. } => (x - to).max(0.0),
        _ => 0.0,
    };
    let len = |d: Option<Vec3>| d.map_or(0.0, Vec3::length);
    [over.min(), over.max()]
        .into_iter()
        .map(|t| {
            let uv = pc.point(t);
            let by = past(&dom.u, uv.x).max(past(&dom.v, uv.y));
            if by > 0.0 {
                let jet = surface.jet::<1>(uv, [Approach::Above; 2]);
                by * len(jet.get(1, 0)).max(len(jet.get(0, 1)))
            } else {
                0.0
            }
        })
        .fold(0.0, f64::max)
}

/// A use whose bound is not certified, or not a length.
pub(crate) struct Uncertified;

/// Where `f` runs on over closing pieces at a tangent end ([`TraceEnd::Vanishes`]), their
/// backward bound ([`scx_surface::blend::BlendNet::backward`]).
///
/// [`TraceEnd::Vanishes`]: crate::trace::TraceEnd::Vanishes
fn backward_of(f: &BlendFace) -> Option<f64> {
    match f.surface() {
        Surface::Procedural(p) => match p.definition() {
            scx_surface::Definition::Blend(b) => b.base().backward(),
            _ => None,
        },
        _ => None,
    }
}

/// The recorded bound of a rail's use that runs on over closing pieces (research 80
/// `BL52d`): `forward` certified over the spans, `back` backward over the pieces, so the
/// whole is unproven, its certificate saying it is a backward bound
/// ([`Claim::BackwardTangent`]), its accuracy the larger. Refused where `forward` is not
/// certified.
fn backward_bound(forward: Option<f64>, back: f64) -> Result<Option<Arc<Recorded>>, Uncertified> {
    let b = forward.ok_or(Uncertified)?;
    let acc = Accuracy::new(Length::from_mm(b.max(back))).ok_or(Uncertified)?;
    Ok(Some(Arc::new(Recorded {
        acc,
        basis: Basis::Unproven(Cert {
            claim: Claim::BackwardTangent,
            bound: Length::from_mm(back),
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    })))
}

/// Whether the image of pcurve `pc` on `surface` stands farther from `curve` than the fine
/// width of an exact use (a thousandth of the zone, [`Between::Exact`]'s) at either end of
/// `over` or its middle: a Join's line or conic section the second face ends on its own
/// section of ([`Insert::owe_between`]). Where none does, the use is the section's own form,
/// as before row `PF2725`.
fn stands_apart(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    over: Extent1d,
    zone: Length,
) -> bool {
    let fine = zone.mm() / 1024.0;
    let mid = 0.5 * (over.min() + over.max());
    [over.min(), mid, over.max()]
        .iter()
        .any(|&t| !((surface.point(pc.point(t)) - curve.point(t)).length() <= fine))
}

/// A use's image and its recorded bound (`None` within the tolerance).
type Placed = (UseGeom, Option<Arc<Recorded>>);

/// A join's rib where the shared edge runs against this face's rib (row `BL31b`): the edge
/// was made first by the link across the join, whose rails are in the other order (a pole's
/// run beside a link whose supports swap sides), so the rib's pcurve would run the wrong way
/// along it. The pcurve is then the edge's own on the round, over the edge's interval. `None`
/// where the edge runs with the rib, as every join did before.
///
/// A round that is a net (a spindle torus has no exact kind here, row `BL55`) has no closed
/// form for an edge an exact neighbour made (its circle): the pcurve is then fitted on the
/// net, whose points the face's are exactly, within `tol`, and its certified bound is
/// recorded with the use.
fn against_rib(
    f: &BlendFace,
    rib: &Rib,
    edge: Option<(&Curve, Extent1d)>,
    res: Resolution,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Result<Placed, InsertError>> {
    let (curve, over) = edge?;
    let start = curve.point(over.min());
    let span = rib.over();
    let [p0, p1] = [rib.curve().point(span.min()), rib.curve().point(span.max())];
    if (start - p1).length() >= (start - p0).length() {
        return with_rib(f, rib, curve, over, res, tol, budget, stop);
    }
    // the edge's pcurve is taken as the reversed edge's (which runs from this face's rib's
    // start, as its own pcurve does: from a pole it is the meridian leaving it) run back
    // the edge's pcurve is taken as the reversed edge's (which runs from this face's rib's
    // start, as its own pcurve does: from a pole it is the meridian leaving it) run back. An
    // edge made across the join may overrun the pole by its rounding: the meridian is then
    // taken from the pole, where the overrun is within the resolution
    let back = Extent1d::new(-over.max(), -over.min())?;
    let reversed = curve.reversed();
    let pc = match pcurve_of(&reversed, f.surface(), back, res) {
        Err(PcurveError::CrossesPole { at })
            if (reversed.point(at) - reversed.point(back.min())).length() <= res.approx().mm() =>
        {
            Extent1d::new(at, back.max())
                .ok_or(PcurveError::EmptyInterval { at })
                .and_then(|from| pcurve_of(&reversed, f.surface(), from, res))
        }
        // a round with no closed form (a procedural round between quadrics): the join's one
        // section is this face's own rib run back, where it spans the reversed edge's
        // interval and its ends are the edge's (row BL33)
        Err(PcurveError::NoClosedForm { .. })
            if span == back
                && (start - p1).length() <= res.approx().mm()
                && (curve.point(over.max()) - p0).length() <= res.approx().mm() =>
        {
            Ok(rib.on_blend().clone())
        }
        got => got,
    };
    let side = InsertError::Side { edge: f.edge() };
    Some(match (pc, f.surface()) {
        (Ok(pc), _) => Ok((
            UseGeom::Pcurve {
                curve: pc.reversed(),
                interval: over,
            },
            None,
        )),
        (Err(PcurveError::NoClosedForm { .. }), Surface::Procedural(p)) => p
            .exact_net()
            .and_then(|n| {
                on_net(
                    &Surface::Nurbs(Arc::new(n.clone())),
                    curve,
                    over,
                    res,
                    tol,
                    budget,
                    stop,
                )
            })
            .unwrap_or(Err(side)),
        (Err(_), _) => Err(side),
    })
}

/// A seam's rib where the shared edge runs with this face's rib but over another
/// interval (row `PT11d`): the edge was made first by the face across a roll-on's seam
/// (row `BL47b`), an exact round whose section is its circle over its angle, and this
/// face is the piece's net, whose section runs over the net's own `v`. The rib's pcurve
/// over the edge's interval would leave the section, so the pcurve is the edge's own on
/// this face, fitted on the net within `tol` where it has no closed form, as
/// [`against_rib`] does for an edge that runs against the rib. `None` where the edge is
/// the rib's own: its interval, or one the rib's curve meets the edge over at its ends and
/// middle within the resolution (an interval off the rib's by rounding), and the rib does
/// not slip along the edge ([`slips`]).
///
/// A join's two ribs over one interval are one section only where they put the same point
/// at each parameter (the pin's `section_trim_on_other_round`, #27081, T-4812): a round
/// built exactly beside one kept as its definition parametrises the same arc otherwise
/// (two rational spans against one), meeting at the ends and the middle but up to 0.15 mm
/// apart between. There the rib's pcurve is no trim of the edge, so the pcurve is the
/// edge's own on this face, as for an interval that is not the rib's. That route is chosen
/// from the slip test up front; the pin's keeping of the slipped line where no lifted trim
/// is proved, and its second fit at the slip reach, are not ported: a fit refused here is
/// refused by name ([`InsertError::Side`]).
#[allow(clippy::too_many_arguments)]
fn with_rib(
    f: &BlendFace,
    rib: &Rib,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Result<Placed, InsertError>> {
    // the rib's own parameters where the rib's curve meets the edge at its interval's ends
    // and middle within the resolution: an interval the rib's equal to rounding is its own
    let near = res.approx().mm();
    let own = [over.min(), 0.5 * (over.min() + over.max()), over.max()]
        .iter()
        .all(|&t| (rib.curve().point(t) - curve.point(t)).length() <= near);
    if (over == rib.over() || own) && !slips(rib.curve(), curve, over, SLIP_REACH * tol) {
        return None;
    }
    let side = InsertError::Side { edge: f.edge() };
    Some(
        match (pcurve_of(curve, f.surface(), over, res), f.surface()) {
            (Ok(pc), _) => Ok((
                UseGeom::Pcurve {
                    curve: pc,
                    interval: over,
                },
                None,
            )),
            (Err(PcurveError::NoClosedForm { .. }), Surface::Procedural(p)) => p
                .exact_net()
                .and_then(|n| {
                    on_net(
                        &Surface::Nurbs(Arc::new(n.clone())),
                        curve,
                        over,
                        res,
                        tol,
                        budget,
                        stop,
                    )
                })
                .unwrap_or(Err(side)),
            (Err(_), _) => Err(side),
        },
    )
}

/// The steps a join's rib is read against its edge in, over the edge's interval (the pin's
/// `SLIP_SAMPLES`, `fillet_geom/p5.rs`): the rib is read at the parameters between them.
const SLIP_SAMPLES: u32 = 16;

/// How far from the edge, in tolerances, a rib's point shows it slipping (the pin's `50 tol`
/// in `section_trim_on_other_round`, the drop's own tolerance, as `p4::create_uv_curve` drops
/// a section's ends).
const SLIP_REACH: f64 = 50.0;

/// Whether `rib`, a join's section over the interval `over` of the edge `curve`, puts a point
/// farther than `reach` from the edge's at the same parameter, at any of the [`SLIP_SAMPLES`]
/// parameters inside `over` (the pin's slip test in `section_trim_on_other_round`, #27081).
/// The rib's curve is read for its pcurve's image on the face: the pcurve is its section.
/// A point that does not evaluate (NaN) shows no slip, as the pin's comparison reads it.
///
/// perf: `SLIP_SAMPLES - 1` points of each curve for each rib use over its own interval (the
/// first face's too, whose rib is the edge's own curve: its points agree, at the same cost).
fn slips(rib: &Curve, curve: &Curve, over: Extent1d, reach: f64) -> bool {
    (1..SLIP_SAMPLES).any(|i| {
        let t = over.min() + (over.max() - over.min()) * (f64::from(i) / f64::from(SLIP_SAMPLES));
        (rib.point(t) - curve.point(t)).length() > reach
    })
}

/// The pcurve of `curve` over `over` on `net` fitted within `tol`, with its recorded bound;
/// `None` where the fit is refused.
fn on_net(
    net: &Surface,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Result<Placed, InsertError>> {
    let fit = match spline_pcurve(curve, net, over, PcurveAim::within(tol), res, budget, stop) {
        Ok(fit) => fit,
        Err(PcurveFitError::Exhausted(x)) => return Some(Err(InsertError::Exhausted(x))),
        Err(PcurveFitError::Stopped) => return Some(Err(InsertError::Stopped)),
        Err(_) => return None,
    };
    let bound = use_bound(Some(fit.bound)).ok()?;
    Some(Ok((
        UseGeom::Pcurve {
            curve: PcurveFit::Fitted(fit).curve(),
            interval: over,
        },
        bound,
    )))
}

/// The uv points a use starts and ends at.
fn uv_ends(u: &EdgeUse) -> Option<[Point2; 2]> {
    let UseGeom::Pcurve { curve, interval } = &u.geom else {
        return None;
    };
    let [a, b] = [curve.point(interval.min()), curve.point(interval.max())];
    Some(match u.sense {
        Sense::Forward => [a, b],
        Sense::Reversed => [b, a],
    })
}

/// Fits the loop round from the use after `at` (a pole's, row `BL31b`), then makes the
/// pole's use the segment along the pole line from where the loop arrives to where it
/// leaves, over `[0, 1]`; `false` where the two meet (no width) or a use cannot be moved.
fn pole_loop(uses: &mut [EdgeUse], at: usize, domain: &UvDomain) -> bool {
    let n = uses.len();
    if at >= n {
        return false;
    }
    uses.rotate_left(at + 1);
    let mut ok = fit_loop_on(uses, domain, |_| true);
    let arrive = n
        .checked_sub(2)
        .and_then(|k| uses.get(k))
        .and_then(uv_ends)
        .map(|[_, b]| b);
    let leave = uses.first().and_then(uv_ends).map(|[a, _]| a);
    match (arrive, leave, uses.last_mut()) {
        (Some(a), Some(b), Some(u)) if (b - a).length() > 0.0 => {
            let line = Line2::new(a, b - a).ok();
            let unit = Extent1d::new(0.0, 1.0);
            match (line, unit) {
                (Some(line), Some(interval)) => {
                    u.sense = Sense::Forward;
                    u.geom = UseGeom::Pcurve {
                        curve: Curve2::Line(line),
                        interval,
                    };
                }
                _ => ok = false,
            }
        }
        _ => ok = false,
    }
    uses.rotate_right(at + 1);
    ok
}

/// How [`pole_mend`] mended a pole's use.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PoleMend {
    /// The use is the segment along the pole line from where the loop arrives to where it
    /// leaves ([`pole_loop`]).
    Segment,
    /// The loop arrives where it leaves: the use, of no width, is taken out of the loop.
    Dropped,
}

/// The pole's use at `at` of a support's loop mended after a spoke is put in beside it (row
/// `PF974`): the loop fitted round from the use after it, then the use made the segment from
/// where the loop arrives to where it leaves, or taken out where the two meet. `None` where
/// a use cannot be moved.
fn pole_mend(uses: &mut Vec<EdgeUse>, at: usize, domain: &UvDomain) -> Option<PoleMend> {
    let n = uses.len();
    if at >= n || n < 3 {
        return None;
    }
    uses.rotate_left(at + 1);
    let fitted = fit_loop_on(uses, domain, |_| true);
    let arrive = uses.get(n - 2).and_then(uv_ends).map(|[_, b]| b);
    let leave = uses.first().and_then(uv_ends).map(|[a, _]| a);
    let out = match (fitted, arrive, leave) {
        (true, Some(a), Some(b)) if (b - a).length() > 0.0 => {
            let line = Line2::new(a, b - a).ok()?;
            let interval = Extent1d::new(0.0, 1.0)?;
            let u = uses.last_mut()?;
            u.sense = Sense::Forward;
            u.geom = UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval,
            };
            uses.rotate_right(at + 1);
            PoleMend::Segment
        }
        (true, Some(_), Some(_)) => {
            uses.pop();
            let k = at.min(uses.len());
            uses.rotate_right(k);
            PoleMend::Dropped
        }
        _ => return None,
    };
    Some(out)
}

/// Fits every use after `anchor` (a loop's first) to the end of the one before it.
pub(crate) fn fit_loop(uses: &mut [EdgeUse], anchor: usize, domain: &UvDomain) -> bool {
    uses.rotate_left(anchor);
    let ok = fit_loop_on(uses, domain, |_| true);
    uses.rotate_right(anchor);
    ok
}

/// Moves each use after the first that `movable` allows by whole periods, so it starts
/// nearest the end of the use before it.
fn fit_loop_on(
    uses: &mut [EdgeUse],
    domain: &UvDomain,
    movable: impl Fn(&EdgeUse) -> bool,
) -> bool {
    for k in 1..uses.len() {
        let Some(want) = uses.get(k - 1).and_then(uv_ends).map(|[_, b]| b) else {
            continue;
        };
        let Some(u) = uses.get_mut(k) else { continue };
        if !movable(u) {
            continue;
        }
        let Some([start, _]) = uv_ends(u) else {
            continue;
        };
        let periods = [domain.u.period(), domain.v.period()];
        let turns = |period: Option<f64>, d: f64| period.map_or(0.0, |p| (d / p).round());
        let m = [
            turns(periods[0], want.x - start.x),
            turns(periods[1], want.y - start.y),
        ];
        if m == [0.0, 0.0] {
            continue;
        }
        let UseGeom::Pcurve { curve, .. } = &mut u.geom else {
            continue;
        };
        let Some(moved) = scx_brep::pcurve::shifted(curve, m, periods) else {
            return false;
        };
        *curve = moved;
    }
    true
}

/// Runs `uses`, a new face's one loop on `surface`, counter-clockwise in uv (the region
/// inside it), turning it where its certified signed area is proved negative; refused as
/// [`InsertError::LoopSense`] (naming `face`) where the sign does not show.
pub(crate) fn turn_outer(
    uses: &mut Vec<EdgeUse>,
    surface: &Surface,
    face: FaceId,
) -> Result<(), InsertError> {
    let lp = LoopRecord::new(core::mem::take(uses));
    let outer = lp.is_outer(surface);
    *uses = lp.uses;
    match outer {
        Some(true) => Ok(()),
        Some(false) => {
            uses.reverse();
            for u in uses.iter_mut() {
                u.sense = u.sense.reversed();
            }
            Ok(())
        }
        None => Err(InsertError::LoopSense { face }),
    }
}

/// Records on vertex `id` that a place there rests on samples (row `PF853`), as
/// [`Insert::owe`] says; true where the vertex had no accuracy recorded before.
pub(crate) fn owe_vertex(draft: &mut Draft, id: VertexId, gap: f64, owed: Owed) -> bool {
    mark_vertex(draft, id, gap, Basis::Sampled { owed })
}

/// [`owe_vertex`] for any basis that is not a bound (Sampled, or Deferred passed on by
/// `Insert::pass_on`): joined into the vertex's record ([`Basis::join`]), or the vertex's
/// record at `gap` where it has none. Whether it had none.
fn mark_vertex(draft: &mut Draft, id: VertexId, gap: f64, basis: Basis) -> bool {
    let Some(rec) = draft.vertex_mut(id) else {
        return false;
    };
    let first = rec.accuracy.is_none();
    let (acc, basis) = match rec.accuracy.as_deref() {
        Some(r) => (Some(r.acc), r.basis.join(basis)),
        None => (Accuracy::new(Length::from_mm(gap.max(f64::EPSILON))), basis),
    };
    if let Some(acc) = acc {
        rec.accuracy = Some(Arc::new(Recorded { acc, basis }));
    }
    first
}

/// The seam edge of `face`: an edge with both of its fins on the face.
fn seam_of(draft: &Draft, face: FaceId) -> Option<EdgeId> {
    let f = draft.face(face)?;
    f.loops().find_map(|lp| {
        lp.uses().find_map(|u| {
            let e = u.record().edge;
            (lp.uses().filter(|x| x.record().edge == e).count() == 2).then_some(e)
        })
    })
}

/// The foot of `p` on `curve` within `interval`, a NURBS curve's by the budgeted search
/// ([`Curve::invert_within`]); `None` where the curve cannot be inverted.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
fn invert_on(
    curve: &Curve,
    interval: &Extent1d,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Inversion>, InsertError> {
    // a failed inversion is the step's refusal, not no foot (row `PF1555`)
    Ok(Some(crate::foot::on_curve(curve.invert_within(
        p,
        Some(interval),
        budget,
        stop,
    ))?))
}

/// A foot `at` on a closed curve whose domain is bounded (a closed B-spline's, not
/// periodic): at one end of the domain it is the same point as at the other, so where its
/// point lies within `reach` of the curve's wrap and only the other end lies on the edge's
/// `interval`, it is that end (row PF1789: a rim's edge `[3, 4]` of its curve over `[0, 4]`
/// re-ended at the wrap, where the rails of a chamfer vanish, its foot found at `0`).
fn closed_wrap(curve: &Curve, interval: &Extent1d, at: f64, reach: f64) -> f64 {
    let ParamDomain::Bounded(d) = curve.domain() else {
        return at;
    };
    let (lo, hi) = (d.min(), d.max());
    if interval.contains_value(at, 0.0) || (curve.point(lo) - curve.point(hi)).length() > reach {
        return at;
    }
    let other = if (at - lo).abs() <= (hi - at).abs() {
        hi
    } else {
        lo
    };
    let near = (curve.point(at) - curve.point(other)).length() <= reach;
    if near && interval.contains_value(other, 0.0) {
        other
    } else {
        at
    }
}

/// The distance from `p` to the piece of `curve` over `interval`: its foot there, or past
/// either end the nearer end ([`Curve::foot_within`], row `PF1492`), so a point at an end
/// of the piece is on it whichever way the foot's parameter rounds (row PF3145: on a closed
/// conic a foot at the interval's start, its angle a rounding short of it, is wrapped a
/// whole turn round and reads as outside; a mitred elbow's joint joined across a tube's
/// seam over `[3 pi / 2, 5 pi / 2]`, its corner vertex at the start). A point past an end
/// and beyond the reach of it stays off the piece. `None` where the curve cannot be
/// inverted.
///
/// # Errors
///
/// [`invert_on`]'s.
fn piece_distance(
    curve: &Curve,
    interval: &Extent1d,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    Ok(invert_on(curve, interval, p, budget, stop)?
        .map(|inv| curve.foot_within(interval, p, inv).distance))
}

/// The distance from `p` to its foot on `curve` within `interval`, `None` where the foot
/// lies outside it (or the curve cannot be inverted).
///
/// # Errors
///
/// [`invert_on`]'s.
fn foot_on(
    curve: &Curve,
    interval: &Extent1d,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    Ok(match invert_on(curve, interval, p, budget, stop)? {
        Some(Inversion::Inside(foot)) => Some(foot.distance),
        Some(Inversion::Outside(_)) | None => None,
    })
}

/// The samples of a closed rail's run its crossing of a seam is bracketed on.
const CROSS_GRID: u32 = 32;

/// The bisection steps that close a crossing's bracket below an ulp of the run.
const CROSS_STEPS: u32 = 64;

/// Where rail `r` crosses `curve` (over `interval`) on `support`: the root of the rail's
/// signed offset across the curve whose foot lies on it within `reach`, and its distance
/// from it. Of several, `from` (the curve's parameter at the corner it is asked for) keeps
/// the one whose foot is nearest that end along the curve: an edge from a corner is cut
/// where it first meets the rail, and a rail an edge crosses twice (a sphere's meridian
/// between two poles on its rim, row PF1369) is cut at each corner by its own crossing.
/// Without `from`, the one nearest the curve.
/// A NURBS curve's feet are found by the budgeted search ([`Curve::invert_within`]): a
/// lofted wall's seam is cubic (row `PT9`).
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn crossing(
    curve: &Curve,
    interval: &Extent1d,
    r: &FaceRail,
    support: &Surface,
    reach: f64,
    from: Option<f64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, InsertError> {
    let side = |t: f64, budget: &mut Budget| -> Result<Option<f64>, InsertError> {
        let q = r.curve().point(t);
        let Some(Inversion::Inside(foot) | Inversion::Outside(foot)) =
            invert_on(curve, interval, q, budget, stop)?
        else {
            return Ok(None);
        };
        let jet = curve.jet::<1>(foot.at, Approach::Above);
        let (uv, _) = crate::unroll::home(support, r.on_support().point(t));
        let Some(n) = support.normal(uv, ABOVE) else {
            return Ok(None);
        };
        let across = jet.d[0].cross(Vec3::from(n));
        Ok(Some((q - foot.point).dot(across)))
    };
    let over = r.over();
    let at = |k: u32| over.min() + over.length() * f64::from(k) / f64::from(CROSS_GRID);
    // the kept root, its distance from the curve and its rank (the distance, or how far its
    // foot lies from `from` along the curve)
    let mut best: Option<(f64, f64, f64)> = None;
    let Some(first) = side(at(0), budget)? else {
        return Ok(None);
    };
    let mut prev = (at(0), first);
    for k in 1..=CROSS_GRID {
        let t = at(k);
        let Some(here) = side(t, budget)? else {
            return Ok(None);
        };
        let here = (t, here);
        if prev.1 == 0.0 || prev.1.signum() != here.1.signum() {
            let (mut lo, mut hi) = (prev, here);
            for _ in 0..CROSS_STEPS {
                let mid = 0.5 * (lo.0 + hi.0);
                if !(lo.0 < mid && mid < hi.0) {
                    break;
                }
                let Some(m) = side(mid, budget)? else {
                    return Ok(None);
                };
                if m == 0.0 {
                    (lo, hi) = ((mid, m), (mid, m));
                    break;
                }
                if m.signum() == lo.1.signum() {
                    lo = (mid, m);
                } else {
                    hi = (mid, m);
                }
            }
            let t = if lo.1.abs() <= hi.1.abs() { lo.0 } else { hi.0 };
            if let Some(Inversion::Inside(foot)) =
                invert_on(curve, interval, r.curve().point(t), budget, stop)?
                && foot.distance <= reach
            {
                let rank = from.map_or(foot.distance, |a| (foot.at - a).abs());
                if best.is_none_or(|b| rank < b.2) {
                    best = Some((t, foot.distance, rank));
                }
            }
        }
        prev = here;
    }
    Ok(best.map(|b| (b.0, b.1)))
}

/// Where both caps at a vertex are built into their walls (row `PF1018`), the edge the two
/// caps share ([`Insert::add_cap`]'s `shared` spoke) lies between the two walls, and so does
/// the edge the walls met along below the vertex: where the two are one line, the vertex
/// goes and they are one edge, as the pin's are (its triangular opening: 14 faces, 36
/// edges, 23 vertices). Where they are not one curve, the vertex is a corner and stays.
///
/// # Errors
///
/// [`InsertError::Rib`] at the vertex where the join is a candidate and refused.
fn join_walled_pairs(
    draft: &mut Draft,
    caps: &[Cap],
    doc: scx_brep::Document,
) -> Result<(), InsertError> {
    let mut at: Vec<VertexId> = caps.iter().map(|c| c.vertex).collect();
    at.sort_unstable();
    at.dedup();
    for v in at {
        let mut here = caps.iter().filter(|c| c.vertex == v);
        let (Some(a), Some(b), None) = (here.next(), here.next(), here.next()) else {
            continue;
        };
        if a.wall.is_none() || b.wall.is_none() {
            continue;
        }
        match draft.join_edges_at_anew(v, &doc) {
            Ok(_) | Err(Refusal::NotACandidate) => {}
            Err(_) => return Err(InsertError::Rib { vertex: v }),
        }
    }
    Ok(())
}

/// The piece of a curved next edge `curve` over `interval` (one in the cap's plane, the pin's
/// `side_edge_in_cap`) from `from` to `to`, both on it within `tol` ([`Insert::piece_of_next`]):
/// at the edge's own parameter where it runs that way, else reversed ([`piece_run`]). `None` where either point is off it. Each point's foot is on the edge itself
/// ([`Curve::foot_within`], row `PF1492`): a point on the circle past the arc's end is off
/// the edge, not on the circle's run on past it.
fn curved_piece(
    curve: &Curve,
    interval: &Extent1d,
    ends: [Point3; 2],
    tol: f64,
    stop: &Stop,
) -> Result<Option<(Curve, Extent1d, PieceRun)>, InsertError> {
    let mut budget = Budget::new(PIECE_WORK);
    let mut at = [0.0; 2];
    for (slot, p) in at.iter_mut().zip(ends) {
        // the piece's own work cap spent is no piece; a set stop ends the insert (PF1489)
        let i = match curve.invert_within(p, Some(interval), &mut budget, stop) {
            Ok(i) => i,
            Err(CurveError::Stopped) => return Err(InsertError::Stopped),
            Err(CurveError::Exhausted(_)) => return Ok(None),
            // any other failure is the step's refusal, not no piece (row `PF1555`)
            Err(e) => return Err(InsertError::Foot(crate::Unread::Curve(e))),
        };
        let f = curve.foot_within(interval, p, i);
        if f.distance > tol {
            return Ok(None);
        }
        *slot = f.at;
    }
    let [a, b] = at;
    Ok(piece_run(curve, a, b))
}

/// How a piece of a next edge ([`Insert::piece_of_next`]) runs against that edge: the next
/// edge's pcurves serve it as they are, or run the other way.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PieceRun {
    /// At the edge's own parameter.
    Along,
    /// On the negated parameter ([`Curve::reversed`]).
    Against,
}

/// The piece of `curve` from its parameter `a` to `b`: at its own parameter where `a < b`,
/// else the curve reversed, on the negated parameter (row `PF1600`: a split loft side's floor
/// edge run away from the vertex). `None` for no span.
fn piece_run(curve: &Curve, a: f64, b: f64) -> Option<(Curve, Extent1d, PieceRun)> {
    if a < b {
        Extent1d::new(a, b).map(|over| (curve.clone(), over, PieceRun::Along))
    } else {
        Extent1d::new(-a, -b).map(|over| (curve.reversed(), over, PieceRun::Against))
    }
}

/// A turned-back cap before it is put in ([`Insert::cap_across_seams`]): the edge `N` it
/// continues, its curve over `over` between `ends`, and its pcurves on the face rolled onto
/// and the end face.
struct TurnedCap<'a> {
    n: EdgeId,
    curve: &'a Curve,
    over: Extent1d,
    ends: [VertexId; 2],
    on: [Curve2; 2],
}

/// `pc` over `piece` moved by whole periods so that its middle lies between a seam's two
/// pcurves at a point, `strip` (their points there, a period apart along the axis the
/// face closes on): a cap piece on one side of the seam ([`Insert::cap_across_seams`]).
/// `None` where the two points are not apart along one axis, or `pc` has no exact move.
fn homed(pc: &Curve2, piece: Extent1d, strip: (Point2, Point2)) -> Option<Curve2> {
    let (q0, q1) = strip;
    let d = q1 - q0;
    let m = pc.point(piece.mid());
    let (lo, l, x, axis) = if d.x.abs() >= d.y.abs() {
        (q0.x.min(q1.x), d.x.abs(), m.x, 0)
    } else {
        (q0.y.min(q1.y), d.y.abs(), m.y, 1)
    };
    if !(l > 0.0 && l.is_finite()) {
        return None;
    }
    let k = ((lo - x) / l).ceil();
    if k == 0.0 {
        return Some(pc.clone());
    }
    let mut moves = [0.0; 2];
    let mut periods = [None; 2];
    *moves.get_mut(axis)? = k;
    *periods.get_mut(axis)? = Some(l);
    scx_brep::pcurve::shifted(pc, moves, periods)
}

/// Raises vertex `v`'s recorded accuracy to the widest certified gap between it and an end
/// of an edge there ([`vertex_curve_gap`]), where that is past `zone` and past what it
/// records.
pub(crate) fn cover_ends(draft: &mut Draft, zone: f64, v: VertexId) {
    use scx_num::cert::EdgeEnd;
    let Some(vx) = draft.vertex(v) else {
        return;
    };
    let p = vx.point();
    let mut worst: Option<(f64, EdgeEnd)> = None;
    for e in vx.edges() {
        let Some(EdgeShape::Curve { curve, interval }) = e.shape() else {
            continue;
        };
        let [a, z] = e.ends();
        for (at, end, t) in [
            (a, EdgeEnd::Start, interval.min()),
            (z, EdgeEnd::End, interval.max()),
        ] {
            if at != v {
                continue;
            }
            let Ok(g) = vertex_curve_gap(p, curve, t) else {
                continue;
            };
            if g.upper() > zone && worst.is_none_or(|(w, _)| g.upper() > w) {
                worst = Some((g.upper(), end));
            }
        }
    }
    let Some((upper, end)) = worst else {
        return;
    };
    let bound = Length::from_mm(upper);
    let Some(acc) = Accuracy::new(bound) else {
        return;
    };
    let cert = Basis::Certified(Cert {
        claim: Claim::EndsAtVertex(end),
        bound,
        method: Method::Interval,
        reads: Reads::NONE,
    });
    let had = vx.accuracy().copied();
    if had.as_ref().is_some_and(|r| r.acc.length().mm() >= upper) {
        return;
    }
    let basis = had.map_or(cert, |r| r.basis.join(cert));
    if let Some(rec) = draft.vertex_mut(v) {
        rec.accuracy = Some(Arc::new(Recorded { acc, basis }));
    }
}

/// The order of one loop's `n` uses once a split closed rail's pieces run as one cycle
/// ([`Insert::connect`]): `on(k)` says whether use `k` is a piece, `span(k)` gives its start
/// and end vertex as the draft holds them. `Ok(None)` where the loop holds no run of pieces;
/// `Err(())` where the uses cannot be ordered.
///
/// The loop's other uses come in blocks, each from a vertex on the cycle back to one (a seam
/// down to an end of the face and back): from the end of each block the cycle's pieces are
/// walked until a vertex where the next block starts. The first block keeps its place in the
/// loop, so a loop with one block only turns its run of pieces.
///
/// A piece that runs out at a vertex no other use starts at, or in from one no other use ends
/// at, is a tail (a rail's piece past its crossing with another, split there by the touch
/// knots, row PF2742): it is not walked, but put back right after the use before it in the
/// loop. Without the tails the order is the walk, which closes: it ends where the first block
/// starts, with every block placed, and each step joins a use's end to the next one's start
/// (inside a block the uses keep their order, so a gap the loop held there for a rib stays).
/// So a tail trimmed away later leaves the walk as it was, with no gap the walk did not
/// have. A tail left in place dangles beside a use that does not meet it (that is what makes
/// it a tail), and the draft's finish refuses that loop (`LoopNotConnected`): no body is made
/// with such a gap.
fn loop_order(
    n: usize,
    on: impl Fn(usize) -> bool,
    span: impl Fn(usize) -> Option<[VertexId; 2]>,
) -> Result<Option<Vec<usize>>, ()> {
    let Some(first) = (0..n).find(|&k| !on(k) && on((k + n - 1) % n)) else {
        return Ok(None);
    };
    // the blocks of other uses, each `(first use, its length, start, end, placed)`
    let mut blocks = Vec::new();
    let mut cycle = Vec::new();
    let mut k = first;
    while k < first + n {
        let i = k % n;
        if on(i) {
            cycle.push(i);
            k += 1;
            continue;
        }
        let mut len = 0;
        while len < n && !on((i + len) % n) {
            len += 1;
        }
        let [start, _] = span(i).ok_or(())?;
        let [_, end] = span((i + len - 1) % n).ok_or(())?;
        blocks.push((i, len, start, end, false));
        k += len;
    }
    let dangles = |c: usize| {
        span(c).is_some_and(|[s, e]| {
            let others = || (0..n).filter(|&j| j != c).filter_map(&span);
            !others().any(|[_, x]| x == s) || !others().any(|[x, _]| x == e)
        })
    };
    let tails: Vec<usize> = cycle.iter().copied().filter(|&c| dangles(c)).collect();
    cycle.retain(|c| !tails.contains(c));
    let mut order = Vec::with_capacity(n);
    let mut used = vec![false; n];
    let mut b = 0;
    loop {
        let (i, len, _, end, placed) = blocks.get_mut(b).ok_or(())?;
        if *placed {
            return Err(());
        }
        *placed = true;
        order.extend((0..*len).map(|j| (*i + j) % n));
        let mut at = *end;
        let next = loop {
            if let Some(nb) = blocks.iter().position(|x| !x.4 && x.2 == at) {
                break Some(nb);
            }
            let Some(&c) = cycle
                .iter()
                .find(|&&c| used.get(c) == Some(&false) && span(c).is_some_and(|[s, _]| s == at))
            else {
                break None;
            };
            *used.get_mut(c).ok_or(())? = true;
            order.push(c);
            at = span(c).ok_or(())?[1];
        };
        match next {
            Some(nb) => b = nb,
            None if blocks.first().is_some_and(|x| x.2 == at) => break,
            None => return Err(()),
        }
    }
    for &c in &tails {
        let before = (c + n - 1) % n;
        let at = order.iter().position(|&j| j == before).ok_or(())?;
        order.insert(at + 1, c);
    }
    if order.len() != n || blocks.iter().any(|x| !x.4) {
        return Err(());
    }
    order.rotate_right(first);
    Ok(Some(order))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use core::f64::consts::PI;

    /// pickwarn-review-2 FIX 1 (row PF3132): an ask left out renumbers the asks kept, and a
    /// refusal carried inside another (an end-faces pass's cause, a corner's Roll-over
    /// refusal) names the ask as given too, however deep.
    #[test]
    fn a_carried_refusal_names_the_ask_as_given() {
        use super::{InsertError, OnePickEach, PlanError};
        use scx_brep::{EdgeId, VertexId};
        let once = OnePickEach {
            asks: Vec::new(),
            given: vec![0, 2],
        };
        let (vertex, edges) = (
            VertexId::from_raw(0),
            [EdgeId::from_raw(1), EdgeId::from_raw(2)],
        );
        let no_edges = |ask| Box::new(InsertError::Plan(PlanError::NoEdges { ask }));
        let rolled = InsertError::RailsCross {
            vertex,
            edges,
            rolled: Some(Box::new(InsertError::EndFaces {
                vertex,
                cause: no_edges(1),
            })),
        };
        let InsertError::RailsCross {
            rolled: Some(rolled),
            ..
        } = once.error_as_given(rolled)
        else {
            panic!("not RailsCross");
        };
        let InsertError::EndFaces { cause, .. } = *rolled else {
            panic!("{rolled:?}");
        };
        assert_eq!(*cause, InsertError::Plan(PlanError::NoEdges { ask: 2 }));
        for e in [
            InsertError::MixedRounds {
                vertex,
                edges,
                rolled: Some(no_edges(1)),
            },
            InsertError::MixedOfFourEdges {
                vertex,
                edges,
                rolled: Some(no_edges(1)),
            },
        ] {
            let (InsertError::MixedRounds { rolled, .. }
            | InsertError::MixedOfFourEdges { rolled, .. }) = once.error_as_given(e)
            else {
                unreachable!()
            };
            assert_eq!(rolled, Some(no_edges(2)));
        }
    }

    /// Row PF2639 (SolidCraft's sliver rim, face 24): a roll-on piece's crossing end and
    /// join end, 1.70 mm apart, each with its run's bound there (1e-6 and 1e-11), stay two
    /// vertices though the insert's whole reach (from the worst span of any run, 1.803) is
    /// wider. A rail end still meets a vertex made by any other use within the whole reach,
    /// and a wide reach (every other caller) holds against every vertex as before.
    #[test]
    fn a_rail_end_is_told_apart_by_its_own_reach() {
        use super::Reach;
        let (whole, d) = (1.803, 1.70);
        let near = |b: f64| super::vertex_reach(1e-5, b);
        assert!(!Reach::Local(near(1e-6)).holds(d, Some(near(1e-11)), whole));
        assert!(!Reach::Local(near(1e-11)).holds(d, Some(near(1e-6)), whole));
        assert!(Reach::Local(near(1e-6)).holds(d, None, whole));
        assert!(Reach::Wide(whole).holds(d, Some(near(1e-11)), whole));
        // the larger of the two local reaches holds between them
        assert!(Reach::Local(near(1e-11)).holds(0.5 * near(1.0), Some(near(1.0)), whole));
    }

    /// Row PF2742: a split closed rail's piece past its crossing with another (a tail: no
    /// other use starts at its end) is left out of [`super::loop_order`]'s walk and put back
    /// right after the use before it in the loop. The walk alone would take it from the
    /// vertex it shares with the rail's next piece and stop at its dangling end. Without the
    /// tail the order closes, every use ending where the next starts, so trimming the tail
    /// away later leaves no gap; with it in place the loop is open beside the tail, which
    /// the draft's finish refuses.
    #[test]
    fn a_rail_tail_past_its_crossing_is_put_back_beside_its_loop_predecessor() {
        use scx_brep::VertexId;
        let [a, b, c, d, x] = [0, 1, 2, 3, 4].map(VertexId::from_raw);
        // the loop as stored: blocks d -> a and c -> d, the rail's pieces a -> b and b -> c
        // out of order, and the tail a -> x where the rail runs on past its crossing
        let uses = [[d, a], [b, c], [a, x], [a, b], [c, d]];
        let piece = [false, true, true, true, false];
        let n = uses.len();
        let order = super::loop_order(n, |k| piece[k], |k| uses.get(k).copied())
            .unwrap()
            .unwrap();
        let mut sorted = order.clone();
        sorted.sort_unstable();
        assert_eq!(sorted, (0..n).collect::<Vec<_>>());
        // the tail follows the use before it in the stored loop
        let t = order.iter().position(|&k| k == 2).unwrap();
        assert_eq!(order[(t + n - 1) % n], 1);
        // trimmed away, the rest closes
        let rest: Vec<usize> = order.iter().copied().filter(|&k| k != 2).collect();
        for (i, &k) in rest.iter().enumerate() {
            let next = rest[(i + 1) % rest.len()];
            assert_eq!(uses[k][1], uses[next][0], "{rest:?}");
        }
        // left in place, the loop is open only beside the tail
        let open: Vec<usize> = (0..n)
            .filter(|&i| uses[order[i]][1] != uses[order[(i + 1) % n]][0])
            .map(|i| order[i])
            .collect();
        assert!(open.contains(&2), "{open:?}");
        assert!(open.iter().all(|&k| k == 2 || k == 1), "{open:?}");
        // a loop with no tail orders as one closed walk, and one that cannot close refuses
        let whole = [[d, a], [b, c], [a, b], [c, d]];
        let on = [false, true, true, false];
        let order = super::loop_order(4, |k| on[k], |k| whole.get(k).copied())
            .unwrap()
            .unwrap();
        for i in 0..4 {
            assert_eq!(whole[order[i]][1], whole[order[(i + 1) % 4]][0]);
        }
        let broken = [[d, a], [b, c], [a, b], [x, d]];
        assert!(super::loop_order(4, |k| on[k], |k| broken.get(k).copied()).is_err());
    }

    use super::{Budget, Curve, Extent1d, PieceRun, Point3, Stop, Vec3, carried, continued};
    use crate::{BlendAsk, Chamfer, Size};
    use scx_brep::{Brep, Changes, Split};
    use scx_curve::{Circle, Line};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::blend::Section;

    /// Row PF2482 (research 99 §9.3): a vertex's Deferred record is passed on as a Sampled one
    /// is (`Insert::pass_on`): onto a vertex with none it is the record, at the gap given;
    /// onto a Certified one it is joined, so the vertex keeps the certified accuracy and is
    /// read Deferred (a vertex merged into a Certified one keeps its mark); onto a Sampled one
    /// the parity debt stays.
    #[test]
    fn a_deferred_vertex_record_is_passed_on() {
        use scx_brep::Document;
        use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
        use scx_num::units::Accuracy;
        use std::sync::Arc;
        let doc = Document::default();
        let cube =
            scx_testkit::bodies::made::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
                .unwrap()
                .body;
        let v = cube.vertices().next().unwrap().id();
        let deferred = Basis::Deferred {
            owed: Owed::BlendNet,
        };
        let acc = |x: f64| Accuracy::new(Length::from_mm(x)).unwrap();
        let after = |before: Option<Basis>| {
            let mut d = cube.edit();
            d.vertex_mut(v).unwrap().accuracy = before.map(|basis| {
                Arc::new(Recorded {
                    acc: acc(1e-6),
                    basis,
                })
            });
            let first = super::mark_vertex(&mut d, v, 2e-6, deferred);
            let rec = d.vertex(v).unwrap().accuracy().unwrap();
            (first, rec.acc, rec.basis)
        };
        assert_eq!(after(None), (true, acc(2e-6), deferred));
        let cert = Basis::Certified(Cert {
            claim: Claim::Outward,
            bound: Length::from_mm(1e-6),
            method: Method::Interval,
            reads: Reads::NONE,
        });
        assert_eq!(after(Some(cert)), (false, acc(1e-6), deferred));
        let sampled = Basis::Sampled {
            owed: Owed::RailEnd,
        };
        assert_eq!(after(Some(sampled)), (false, acc(1e-6), sampled));
    }

    /// Row PF2279 (the pin's blend edge accuracy, `fillet_executive/p2.rs:821-830`): an edge
    /// of the exact cube of 10 lies on its faces. With nothing recorded it is within the zone;
    /// with a loose accuracy taken from a file (1e-3, `Basis::Stated`, a record's stored
    /// tolerance) its gap from its faces is measured, so it is the zone again, as the pin's
    /// measured gap, at least the B-rep's tolerance, is; an accuracy scx measured itself
    /// (`Basis::Measured`) is kept.
    #[test]
    fn a_stated_edge_accuracy_is_measured_for_the_band_test() {
        use scx_brep::Document;
        use scx_num::cert::{Basis, Recorded};
        use scx_num::units::Accuracy;
        use std::sync::Arc;
        let doc = Document::default();
        let cube =
            scx_testkit::bodies::made::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
                .unwrap()
                .body;
        let zone = cube.resolution().zone().mm();
        let e = cube.edges().next().unwrap().id();
        let with = |basis: Basis| {
            let mut d = cube.edit();
            d.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
                basis,
            }));
            d.finish(&doc).unwrap().0
        };
        let read = |b: &Brep| {
            let edge = b.edge(e).unwrap();
            super::band_accuracy(b, edge, 0.0, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        assert_eq!(read(&cube), zone);
        let stated = with(Basis::Stated);
        assert_eq!(
            crate::chain::accuracy(&stated, stated.edge(e).unwrap()),
            1e-3
        );
        assert_eq!(read(&stated), zone);
        assert_eq!(read(&with(Basis::Measured)), 1e-3);
        // row PF2325: an accuracy the caller already holds is not measured past (the band
        // test reads only the largest): at or over the stated one, nothing is searched and
        // the stated one is answered; under it, the answer is at most the held one
        let held = |h: f64| {
            let mut budget = Budget::unlimited();
            let a = super::band_accuracy(
                &stated,
                stated.edge(e).unwrap(),
                h,
                &mut budget,
                &Stop::new(),
            )
            .unwrap();
            (a, budget.used())
        };
        assert_eq!(held(1e-3), (1e-3, 0));
        let (a, used) = held(5e-4);
        assert!(a <= 5e-4 && used > 0, "{a} {used}");
    }

    /// The pin's slip test (`section_trim_on_other_round`, #27081, T-4812, row `PF2197`): a
    /// quarter circle of radius 10 as one rational quadratic span and as two, both over
    /// `[0, 1]`, meet at the ends and the middle (the 45 degree point is the one span's middle
    /// by symmetry and the two spans' knot), which [`super::with_rib`]'s end and middle test
    /// reads as one rib; but at `t = 1/4` the two spans are at 22.5 degrees and the one span at
    /// `atan2(y, x)` of its rational point, about 0.9 degrees short, a chord of 0.157 mm (the
    /// pin's "up to 0.15 mm"). That slips at the pin's reach (50 tolerances); the same curve
    /// read against itself does not.
    #[test]
    fn a_join_rib_parametrised_otherwise_slips_along_its_edge() {
        use super::{SLIP_REACH, slips};
        use scx_nurbs::NurbsCurve;
        use std::sync::Arc;
        let r = 10.0;
        let c = fmath::cos(PI / 8.0);
        let h = r * fmath::tan(PI / 8.0);
        let s2 = core::f64::consts::FRAC_1_SQRT_2;
        let one = NurbsCurve::new(
            scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[r, 0.0, 0.0], [r, r, 0.0], [0.0, r, 0.0]],
            Some(vec![1.0, s2, 1.0]),
        )
        .unwrap();
        let two = NurbsCurve::new(
            scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
            vec![
                [r, 0.0, 0.0],
                [r, h, 0.0],
                [r * s2, r * s2, 0.0],
                [h, r, 0.0],
                [0.0, r, 0.0],
            ],
            Some(vec![1.0, c, 1.0, c, 1.0]),
        )
        .unwrap();
        let [one, two] = [one, two].map(|n| Curve::Nurbs(Arc::new(n)));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        // the end and middle test of `with_rib` reads them as one rib
        for t in [0.0, 0.5, 1.0] {
            assert!((one.point(t) - two.point(t)).length() < 1e-12, "{t}");
        }
        // the truth at t = 1/4: the two spans' point is at 22.5 degrees, the one span's at
        // its rational point's angle
        let w = [0.5625, 2.0 * 0.25 * 0.75 * s2, 0.0625];
        let d = w[0] + w[1] + w[2];
        let angle = fmath::atan2((w[1] + w[2]) / d, (w[0] + w[1]) / d);
        let chord = 2.0 * r * fmath::sin(0.5 * (PI / 8.0 - angle));
        assert!(
            (two.point(0.25) - Point3::new(r * c, r * fmath::sin(PI / 8.0), 0.0)).length() < 1e-12
        );
        assert!((one.point(0.25) - two.point(0.25)).length() - chord < 1e-12);
        assert!(chord > 0.15 && chord < 0.16, "{chord}");
        let tol = scx_num::units::Resolution::default().approx().mm();
        assert!(SLIP_REACH * tol < chord);
        assert!(slips(&one, &two, over, SLIP_REACH * tol));
        assert!(slips(&two, &one, over, SLIP_REACH * tol));
        assert!(!slips(&one, &one, over, SLIP_REACH * tol));
        // the arcs are nowhere a millimetre apart
        assert!(!slips(&one, &two, over, 1.0));
    }

    /// The pin's `mitre_first_reports_the_larger_fit_of_two_size_refusals` (#27140, row
    /// `PF2086`): where both the mitre and Auto's turns are refused, `MitreFirst` reports the
    /// size refusal whose largest fit is larger, and the mitre's refusal otherwise.
    #[test]
    fn mitre_first_reports_the_larger_fit_of_two_size_refusals() {
        use super::{InsertError, larger_fit};
        use scx_brep::EdgeId;
        let e = EdgeId::from_raw(0);
        let too_large = |fits: f64| InsertError::too_large(e, fits);
        let no_room = || InsertError::OtherDocument;
        assert_eq!(larger_fit(too_large(1.5), too_large(2.5)), too_large(2.5));
        assert_eq!(larger_fit(too_large(2.5), too_large(1.5)), too_large(2.5));
        assert_eq!(larger_fit(too_large(2.0), no_room()), too_large(2.0));
        assert_eq!(larger_fit(no_room(), too_large(2.0)), no_room());
    }

    /// RD47 (coordinator 12-06): the pin's run-out is tried after every refusal or case not
    /// supported, as the pin tries it after its `NoRoom`, `TooLarge`, `Status` and
    /// `BlendFailed` (its groove of collinear chamfers, #12316, is refused by an undecided
    /// crossing before any overflow is read), and never after the caller's own argument, a
    /// defect, the budget or the stop.
    #[test]
    fn the_run_out_is_tried_after_the_pins_refusals_only() {
        use crate::{PlanError, TraceError};
        use scx_brep::{EdgeId, VertexId};
        use scx_num::budget::Exhausted;
        let (edge, boundary) = (EdgeId::from_raw(1), EdgeId::from_raw(2));
        let undecided = super::InsertError::Plan(PlanError::Trace {
            ask: 0,
            cause: TraceError::Undecided { edge, boundary },
        });
        assert!(super::carries_on(&undecided));
        assert!(super::carries_on(&super::InsertError::TooLarge {
            edge,
            fits: 1.0,
            site: None,
        }));
        for no in [
            super::InsertError::OtherDocument,
            super::InsertError::Plan(PlanError::NoEdges { ask: 0 }),
            super::InsertError::Trim {
                edge,
                vertex: VertexId::from_raw(3),
            },
            super::InsertError::Exhausted(Exhausted { limit: 1 }),
            super::InsertError::Stopped,
        ] {
            assert!(!super::carries_on(&no), "{no:?}");
        }
    }

    /// Row `PF1582`: a certified bound inside the tolerance is recorded, not dropped; only an
    /// exact use (`0`) reads as unbounded, and a missing bound is refused.
    #[test]
    fn a_use_bound_inside_the_tolerance_is_recorded() {
        let Ok(Some(got)) = super::use_bound(Some(5e-6)) else {
            panic!("refused")
        };
        assert!((got.acc.length().mm() - 5e-6).abs() < 1e-18);
        assert!(matches!(super::use_bound(Some(0.0)), Ok(None)));
        assert!(super::use_bound(None).is_err());
    }

    /// The stretch from `[lo, hi]` on past `end` to the foot of `p`, no further than `far`.
    fn on(c: &Curve, [lo, hi]: [f64; 2], end: usize, p: Point3, far: f64) -> [f64; 2] {
        let over = Extent1d::new(lo, hi).unwrap();
        let budget = &mut Budget::unlimited();
        let got = continued(c, over, end, p, far, budget, &Stop::new()).unwrap();
        [got.min(), got.max()]
    }

    /// Row `PF853`: past the vertex only, and no further than the rail was traced.
    #[test]
    fn a_side_edge_runs_on_past_its_vertex_as_far_as_the_trace_went() {
        let l = Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let l = Curve::Line(l);
        let p = |x: f64| Point3::new(x, 0.0, 0.0);
        let ten = [0.0, 10.0];
        assert_eq!(on(&l, ten, 1, p(12.0), 2.001), [0.0, 12.5]);
        assert_eq!(on(&l, ten, 0, p(-2.0), 2.001), [-2.5, 10.0]);
        // further than the trace went, past the other end, and inside
        assert_eq!(on(&l, ten, 1, p(12.0), 1.999), ten);
        assert_eq!(on(&l, ten, 0, p(12.0), 99.0), ten);
        assert_eq!(on(&l, ten, 1, p(-2.0), 99.0), ten);
        assert_eq!(on(&l, ten, 1, p(9.0), 99.0), ten);
    }

    #[test]
    fn a_side_circle_runs_on_past_its_vertex_at_most_half_the_way_round() {
        let r = Length::from_mm(10.0);
        let c = Curve::Circle(Circle::new(Frame::WORLD, r, Sense::Forward).unwrap());
        let p = |t: f64| Point3::new(10.0 * fmath::cos(t), 10.0 * fmath::sin(t), 0.0);
        let close = |a: [f64; 2], b: [f64; 2]| {
            assert!(
                (a[0] - b[0]).abs() + (a[1] - b[1]).abs() < 1e-12,
                "{a:?} {b:?}"
            );
        };
        // three quarters of a turn are left, so it goes three eighths past either end
        let quarter = [0.0, 0.5 * PI];
        let half = 0.75 * PI;
        for past in [0.1, 1.0, half - 0.01] {
            let wide = 1.25 * past;
            let end = 0.5 * PI + past;
            close(on(&c, quarter, 1, p(end), 99.0), [0.0, 0.5 * PI + wide]);
            close(on(&c, quarter, 0, p(-past), 99.0), [-wide, 0.5 * PI]);
            // the same place is past the other end
            close(on(&c, quarter, 0, p(end), 99.0), quarter);
        }
        close(on(&c, quarter, 1, p(0.5 * PI + half + 0.01), 99.0), quarter);
        // the chord to the foot is further than the trace went
        let chord = 20.0 * fmath::sin(0.5);
        let end = p(0.5 * PI + 1.0);
        close(on(&c, quarter, 1, end, chord - 1e-9), quarter);
        close(
            on(&c, quarter, 1, end, chord + 1e-9),
            [0.0, 0.5 * PI + 1.25],
        );
    }

    /// An edge an earlier turn cut in two is asked as its pieces, each with the piece of the
    /// first face it bounds; an edge and a first face left alone, or gone, as they were.
    #[test]
    fn an_ask_s_first_face_is_carried_to_the_piece_each_edge_bounds() {
        let at = scx_testkit::bodies::made::block(
            &Frame::WORLD,
            [Length::from_mm(1.0); 3],
            &scx_brep::Document::default(),
        )
        .unwrap()
        .body;
        let faces = |e| -> Vec<_> {
            let e = Brep::edge(&at, e).unwrap();
            e.fins().map(|f| f.face).collect()
        };
        // two edges with no face in common, and an edge of neither's faces
        let all: Vec<_> = at.edges().map(scx_brep::Edge::id).collect();
        let first = all[0];
        let apart = |a, b| faces(a).iter().all(|f| !faces(b).contains(f));
        let second = *all.iter().find(|&&e| apart(first, e)).unwrap();
        let (one, two) = (faces(first)[0], faces(second)[0]);
        let ask = |edges, along| BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Distances {
                first: Length::from_mm(0.2),
                second: Length::from_mm(0.1),
                along,
            }),
            section: Section::Chord,
        };
        let asked = ask(vec![first], one);
        assert_eq!(
            carried(&asked, &Changes::default(), &at),
            core::slice::from_ref(&asked)
        );

        let mut cut = Changes::default();
        cut.edges.split.push(Split {
            from: first,
            pieces: vec![first, second],
        });
        cut.faces.split.push(Split {
            from: one,
            pieces: vec![one, two],
        });
        assert_eq!(
            carried(&asked, &cut, &at),
            [ask(vec![first], one), ask(vec![second], two)]
        );
        // an equal chamfer names no face: one ask of both pieces
        let equal = |edges| BlendAsk {
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.2))),
            ..ask(edges, one)
        };
        assert_eq!(
            carried(&equal(vec![first]), &cut, &at),
            [equal(vec![first, second])]
        );
    }

    /// Row `PF1492`: a spoke's piece of a curved next edge from the foot back to the vertex
    /// at the arc's start runs back to 0, not on round the circle; a point on the circle past
    /// the arc's end is off the edge (its own foot there is outside the arc).
    #[test]
    fn a_curved_piece_ends_at_the_arc_s_start_not_a_turn_on() {
        use crate::insert::curved_piece;
        let arc =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap());
        let quarter = Extent1d::new(0.0, PI / 2.0).unwrap();
        let foot = Point3::new(fmath::cos(PI / 4.0), fmath::sin(PI / 4.0), 0.0);
        let start = Point3::new(1.0, 0.0, 0.0);
        let (curve, over, own) = curved_piece(&arc, &quarter, [foot, start], 1e-6, &Stop::new())
            .unwrap()
            .unwrap();
        assert_eq!(
            own,
            PieceRun::Against,
            "the piece runs back against the arc"
        );
        assert!(matches!(curve, Curve::Circle(_)));
        assert!((over.length() - PI / 4.0).abs() < 1e-12, "{over:?}");
        assert!((curve.point(over.max()) - start).length() < 1e-12);
        // a point on the circle past the arc's end is off the edge
        let past = Point3::new(-1.0, 0.0, 0.0);
        assert_eq!(
            curved_piece(&arc, &quarter, [foot, past], 1e-6, &Stop::new()).unwrap(),
            None
        );
    }

    /// The arm and boss of `tests/boss_round_fit.rs` (the pin's #16016), swept 5, and its
    /// edge at C = (-36, -65): a square wedge whose side rail rolls over onto the boss.
    fn arm_and_boss() -> (Brep, scx_brep::EdgeId) {
        use scx_planar::Segment;
        use scx_testkit::bodies::made::{self, Region, Span};
        let doc = scx_brep::Document::default();
        let p = |x: f64, y: f64| scx_num::vector2d::Point2::new(x, y);
        let segs = vec![
            Segment::line(p(0.0, -65.0), p(0.0, -40.0)),
            Segment::line(p(0.0, -40.0), p(-72.0, -40.0)),
            Segment::line(p(-72.0, -40.0), p(-72.0, -90.0)),
            Segment::arc(
                p(-54.0, -90.0),
                p(-72.0, -90.0),
                p(-36.0, -90.0),
                Sense::Forward,
            ),
            Segment::line(p(-36.0, -90.0), p(-36.0, -65.0)),
            Segment::line(p(-36.0, -65.0), p(0.0, -65.0)),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let mm = Length::from_mm;
        let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &doc)
            .unwrap()
            .body;
        let q = Point3::new(-36.0, -65.0, 2.5);
        let e = body
            .edges()
            .find(|e| {
                matches!(e.shape(), scx_brep::EdgeShape::Curve { curve, interval }
                    if (curve.point(interval.mid()) - q).length() < 1e-9)
            })
            .unwrap()
            .id();
        (body, e)
    }

    /// Row `PF1897`: a chamfer whose two offsets are one is sized as the ball of that offset
    /// (the pin's `largest_size_on_its_faces`, `FitKind::Radius`), rolled rails included, and
    /// its fit read back through the chamfer (`chamfer_fit`). At the boss the side rail rolls
    /// over and the wedge is square (offset = distance): the equal chamfer's fit is the round's,
    /// the closed form 3217/86 at the far end of y = -65. Unequal offsets are a scale of two,
    /// which the pin does not size on a rolled rail: no fit.
    #[test]
    fn an_equal_chamfer_is_sized_as_its_ball_rolled_rails_included() {
        let (body, e) = arm_and_boss();
        let tolerance = scx_brep::Document::default().resolution().approx();
        let fit = |size: Size, section: Section| {
            let ask = BlendAsk {
                edges: vec![e],
                size,
                section,
            };
            let budget = &mut Budget::unlimited();
            super::edge_fit(
                &body,
                e,
                &ask,
                tolerance,
                super::FitScope::All,
                budget,
                &Stop::new(),
            )
            .unwrap()
        };
        let mm = Length::from_mm;
        let (round, ..) = fit(Size::Radius(mm(38.0)), Section::Circle).unwrap();
        assert!((round - 3217.0 / 86.0).abs() < 1e-9, "{round}");
        let (equal, own, site) = fit(Size::Chamfer(Chamfer::Equal(mm(38.0))), Section::Chord)
            .expect("an equal chamfer's rolled rail is sized");
        assert!(
            (equal - round).abs() < 1e-9,
            "{equal} vs the round's {round}"
        );
        assert!((own - 38.0).abs() < 1e-12);
        let at = site.at.unwrap();
        assert!(at.x.abs() < 1e-6 && (at.y + 65.0).abs() < 1e-6, "{at:?}");
        let face = body.edge(e).unwrap().fins().next().unwrap().face;
        let unequal = Size::Chamfer(Chamfer::Distances {
            first: mm(38.0),
            second: mm(30.0),
            along: face,
        });
        assert!(fit(unequal, Section::Chord).is_none());
    }
}
