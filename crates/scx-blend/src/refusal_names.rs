// Written for solidcorex. Apache-2.0.
//! What a refusal names of the request it answers (#4102): the picked edges, the asks by their index, the
//! sizes, and the refusals it carries.
//!
//! A pass over other asks, or on a body whose picks were cut, puts its refusal in the caller's terms before it
//! goes out: the asks' indices ([`crate::insert::asks_as_given`]), the picks
//! ([`crate::insert::picked_named`]), the sizes ([`crate::by_radius::Read::refused`]). Each reads
//! [`InsertError::names`], the one list of what every variant names. It has no arm for "the rest": a new
//! variant is put in it or the crate does not compile.

use scx_brep::EdgeId;
use scx_num::units::Length;

use crate::insert::{FitSite, InsertError, OverOpeningWhy, SwallowedWhy};
use crate::room::BreaksThrough;
use crate::{
    BesideWhy, CornerError, CreaseError, EndAtWhy, FillError, GeomError, KeepError, Overflow,
    PlanError, RollWhy, SweptRefusal, TouchingError, WedgeWhy,
};

/// One thing a refusal names of the request.
pub(crate) enum Name<'a> {
    /// An edge, which may be a pick.
    Edge(&'a mut EdgeId),
    /// A round that breaks through: its edge and its ask.
    Crossing(&'a mut BreaksThrough),
    /// A plan's cause: edges, an ask and sizes.
    Plan(&'a mut PlanError),
    /// A face's cause: edges and sizes.
    Geom(&'a mut GeomError),
    /// A corner's cause: edges.
    Corner(&'a mut CornerError),
    /// A fill's cause: edges.
    Fill(&'a mut FillError),
    /// A swept turn's cause: edges.
    Turn(&'a mut SweptRefusal),
    /// An overflow: edges.
    Over(&'a mut Overflow),
    /// Why an overflow is not rolled over: edges and a size.
    Roll(&'a mut RollWhy),
    /// What is in a boss's way: edges.
    Boss(&'a mut KeepError),
    /// The size under which the edge's ask fits, and where that is, with a larger one that builds too.
    TooLarge(EdgeId, &'a mut f64, Option<&'a mut FitSite>),
    /// The size over which the edge's ask fits.
    TooSmall(EdgeId, &'a mut f64),
    /// The size of the edge's ask that stays on a wall.
    Beside(EdgeId, &'a mut Length),
    /// A refusal of the same request.
    Carried(&'a mut InsertError),
    /// A refusal of a request of one of its picks alone: its edges and sizes are the request's, its ask index
    /// its own.
    Alone(&'a mut InsertError),
}

impl InsertError {
    /// Gives `see` each thing this refusal names of the request it answers.
    ///
    /// Faces, vertices, points and chains are no picks, and are not given. Nor are the edges in the cause of
    /// another crate's operation (a Boolean, a query, a finish): they are of the body that operation read.
    #[expect(clippy::too_many_lines, reason = "one arm for each kind of refusal")]
    pub(crate) fn names(&mut self, see: &mut dyn FnMut(Name<'_>)) {
        match self {
            Self::NoRoom { edge, .. }
            | Self::FaceUsedUp { edge, .. }
            | Self::EdgeUsedUp { edge, .. }
            | Self::ClosedTurn { edge, .. }
            | Self::RimCone { edge, .. }
            | Self::RimPinch { edge, .. }
            | Self::EndPlaneStays { edge, .. }
            | Self::EndPick { edge, .. }
            | Self::RunOn { edge, .. }
            | Self::PastPartedEdge { edge, .. }
            | Self::CutsStanding { edge, .. }
            | Self::EndFaceCrossed { edge, .. }
            | Self::CrossingPasses { edge, .. }
            | Self::Unbounded { edge, .. }
            | Self::Trim { edge, .. }
            | Self::PastFace { edge, .. }
            | Self::StripLift { edge, .. }
            | Self::Side { edge }
            | Self::FlatPicked { edge, .. }
            | Self::InTheWay { edge }
            // what these two carry may be a refusal of a part of their own, which is not the caller's
            | Self::RunOutDefect { edge, .. }
            | Self::BallEnds { edge, .. }
            | Self::WrapKnot { arc: edge, .. }
            | Self::AtSeam { seam: edge, .. }
            | Self::LeavesFace { across: edge, .. } => see(Name::Edge(edge)),
            Self::SeamUndecided { edge, seam: other, .. }
            | Self::PastSeamEnd { edge, seam: other, .. }
            | Self::PastSeamEndUndecided { edge, seam: other }
            | Self::RunsIntoUnpicked { edge, unpicked: other, .. }
            | Self::IntoMaterial { edge, across: other, .. }
            | Self::Joint { edge, across: other, .. }
            | Self::RestUnsettled { edge, of: other, .. } => {
                see(Name::Edge(edge));
                see(Name::Edge(other));
            }
            Self::WrapOffRound { arc, across, .. } => {
                see(Name::Edge(arc));
                if let Some(across) = across {
                    see(Name::Edge(across));
                }
            }
            Self::FlatTouch { edges, .. } => edges.iter_mut().for_each(|e| see(Name::Edge(e))),
            Self::BandsCross {
                edges,
                past_ends,
                near_ends,
                ..
            } => {
                let ends = past_ends.iter_mut().chain(near_ends).flatten();
                edges.iter_mut().chain(ends).for_each(|e| see(Name::Edge(e)));
            }
            Self::RailsCross { edges, rolled, .. }
            | Self::MixedRounds { edges, rolled, .. }
            | Self::MixedOfFourEdges { edges, rolled, .. } => {
                for e in edges {
                    see(Name::Edge(e));
                }
                if let Some(rolled) = rolled {
                    see(Name::Carried(rolled));
                }
            }
            Self::Wedge { edge, why } => {
                see(Name::Edge(edge));
                if let WedgeWhy::EndsAtAPoint { add, .. } = why {
                    for e in add {
                        see(Name::Edge(e));
                    }
                }
            }
            Self::EndStyle { edge, why, .. } => {
                see(Name::Edge(edge));
                if let EndAtWhy::Unread(cause) = why {
                    see(Name::Plan(cause));
                }
            }
            Self::Swallowed { edge, cause } => {
                see(Name::Edge(edge));
                if let SwallowedWhy::Alone(alone) = &mut **cause {
                    see(Name::Alone(alone));
                }
            }
            Self::OverOpening { cause, .. } => {
                if let OverOpeningWhy::Plan(cause) = &mut **cause {
                    see(Name::Plan(cause));
                }
            }
            Self::BesideOpening { edge, why, .. } => {
                see(Name::Edge(edge));
                if let BesideWhy::WallEnds { fits } = why {
                    see(Name::Beside(*edge, fits));
                }
            }
            Self::Touching { cause, .. } => {
                if let TouchingError::EdgeGone { edge } = cause {
                    see(Name::Edge(edge));
                }
            }
            Self::TooLarge { edge, fits, site } => {
                see(Name::Edge(edge));
                see(Name::TooLarge(*edge, fits, site.as_mut()));
            }
            Self::TooSmall { edge, fits } => {
                see(Name::Edge(edge));
                see(Name::TooSmall(*edge, fits));
            }
            Self::BreaksThrough(through) => see(Name::Crossing(through)),
            // the two rims whose seams stand at the crossing are picks, its cause is the Boolean's
            Self::Crease {
                cause: CreaseError::RidgeSeam { edge, other, .. },
                ..
            } => {
                see(Name::Edge(edge));
                if let Some((rim, _)) = other {
                    see(Name::Edge(rim));
                }
            }
            Self::Plan(cause) => see(Name::Plan(cause)),
            Self::Geom { cause, .. } => see(Name::Geom(cause)),
            Self::CornerSolve { cause, .. } => see(Name::Corner(cause)),
            Self::Fill { cause, .. } => see(Name::Fill(cause)),
            Self::TurnRefused { why, .. } => see(Name::Turn(why)),
            Self::Overflow(over) => see(Name::Over(over)),
            Self::Unrolled { overflow, why } => {
                see(Name::Over(overflow));
                see(Name::Roll(why));
            }
            Self::Kept { cause, .. } | Self::WholeRim { cause, .. } => {
                see(Name::Boss(cause));
                if let Some(why) = cause.carried() {
                    see(Name::Carried(why));
                }
            }
            Self::EndFaces { cause, .. }
            | Self::AtPole { cause, .. }
            | Self::BesidePole { cause, .. }
            | Self::RibUse { cause, .. } => see(Name::Carried(cause)),
            Self::RuleRefusal(cause) => match &mut **cause {
                crate::RuleRefusal::MixedBandOverlap { edges, .. }
                | crate::RuleRefusal::MixedCorner { edges, .. }
                | crate::RuleRefusal::TightCurvatureUnbuildable { edges }
                | crate::RuleRefusal::EndsCrossOnStrip { edges } => {
                    for e in edges {
                        see(Name::Edge(e));
                    }
                }
            },
            Self::UnreadFact(cause) => match &mut **cause {
                crate::rules::UnreadFact::MissingEdge(edge)
                | crate::rules::UnreadFact::NonManifoldEdge { edge, .. }
                | crate::rules::UnreadFact::NoEdgeCurve(edge)
                | crate::rules::UnreadFact::ConvexityUnread(edge)
                | crate::rules::UnreadFact::SupportFaceUnread { edge, .. }
                | crate::rules::UnreadFact::SeamCrossingUnread { edge, .. }
                | crate::rules::UnreadFact::EndUnread { edge, .. } => see(Name::Edge(edge)),
                crate::rules::UnreadFact::CornerBallUnread { .. } => {}
            },
            // (the edge beside a pole, `PoleLink::Over`, is the draft's and not a pick)
            // the cause of a capped foot is of the walls continued, a part of its own
            Self::CappedFoot { .. }
            // no edge, ask or size
            | Self::OtherDocument
            | Self::RimTopology { .. }
            | Self::RimRemoval { .. }
            | Self::Crease { .. }
            | Self::KeptEdge { .. }
            | Self::SplitBack { .. }
            | Self::Flatten { .. }
            | Self::Fans { .. }
            | Self::OneFace { .. }
            | Self::SeamAcross { .. }
            | Self::SeamFeet { .. }
            | Self::RingBetween { .. }
            | Self::StepFace { .. }
            | Self::RollRefused { .. }
            | Self::GrooveTip { .. }
            | Self::Corner { .. }
            | Self::BehindEndFace { .. }
            | Self::FaceClosesToPoint { .. }
            | Self::TouchLine { .. }
            | Self::NoHeight { .. }
            | Self::CliffTouch { .. }
            | Self::CornerPick { .. }
            | Self::MixedSetback { .. }
            | Self::Crowded { .. }
            | Self::ViaSetback { .. }
            | Self::WrapSeam { .. }
            | Self::MixedOrder { .. }
            | Self::Mitre { .. }
            | Self::Pinched { .. }
            | Self::RailEnd { .. }
            | Self::BandSample { .. }
            | Self::BallCorner { .. }
            | Self::BandCrossings { .. }
            | Self::Consumed { .. }
            | Self::Ring { .. }
            | Self::Strip { .. }
            | Self::StripInside { .. }
            | Self::OneCurve { .. }
            | Self::Rib { .. }
            | Self::Loop { .. }
            | Self::LoopSense { .. }
            | Self::EndTurnsRound { .. }
            | Self::EndFaceStops { .. }
            | Self::FlatCorner { .. }
            | Self::CornerFace { .. }
            | Self::FlatCornerNoEdge { .. }
            | Self::BallFilled { .. }
            | Self::Finish(..)
            | Self::Full
            | Self::Lineage(_)
            | Self::Exhausted(_)
            | Self::Stopped
            | Self::ExecutorIncomplete
            | Self::InvalidSpatialSnapshot
            | Self::Foot(_)
            | Self::NearStraight { .. } => {}
        }
    }
}
