// Written for solidcorex. Apache-2.0.
//! [`LocalError`]: why a local operation did not finish, in 01 §5.1's shape (research 78 §2.6).
//!
//! One error for the crate: every operation returns it. Causes every operation can meet
//! (another document, no such face, a full table, a refused curve) are its own variants; an
//! operation's own causes are its nested enum ([`DomeRefusal`], [`ReplaceUnsupported`], ...).
//! A cause's kind is computed from its variant, never stored. No variant carries a solver
//! status number.

use core::fmt;

use scx_bodyq::BodyqError;
use scx_brep::{
    Absent, EdgeId, Entity, FaceId, FinishCause, OpenError, PcurveWriteError, ReverseError,
    TableFull,
};
use scx_curve::CurveError;
use scx_make::{EditableError, MakeError};
use scx_num::error::ErrorKind;
use scx_nurbs_surface::net_edit::NetEditError;
use scx_nurbs_surface::offset_field::FieldError;
use scx_surface::{ApproximateError, OffsetError, ProceduralError, SurfaceError};

use crate::cvs::{NetRefusal, NetUnsupported};
use crate::delete::{DeleteRefusal, DeleteUnsupported};
use crate::dome::{DomeDefect, DomeRefusal, DomeUnsupported};
use crate::draft::{DraftRefusal, DraftUnsupported};
use crate::edge_edit::EdgeEditRefusal;
use crate::extend::{ExtendRefusal, ExtendUnsupported, MeetRefusal, MeetUnsupported};
use crate::fans::{FanRefusal, FanUnsupported};
use crate::motion::{MoveRefusal, MoveUnsupported};
use crate::replace::{GapCause, ReplaceRefusal, ReplaceUnsupported};
use crate::untrim::LoopId;
use scx_boolean::BooleanError;
use scx_stitch::StitchError;

/// Why a local operation did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LocalError {
    /// The input is not one the operation takes; the caller can change it.
    Refused(LocalRefusal),
    /// The input is valid and this build cannot do it yet.
    Unsupported(LocalCause),
    /// A stage of the operation failed its own exact postcondition: a bug.
    Defect(LocalDefect),
    /// A NURBS fillet scan of this face ran out of work while projecting a point onto a
    /// candidate rail or a rib.
    RailProjectionExhausted(FaceId),
    /// The budget ran out while proving how the faces across this edge meet, one of them a
    /// NURBS face. Not an answer: the edge is neither tangent nor sharp.
    SeamProofExhausted(EdgeId),
    /// The caller's stop flag was set.
    Stopped,
    /// A Boolean the operation runs did not finish, its own cause as it is (a cancelled one
    /// is [`LocalError::Stopped`]).
    Boolean(BooleanError),
    /// A gather or sew the operation runs did not finish, its own cause as it is (a cancelled
    /// one is [`LocalError::Stopped`]).
    Stitch(StitchError),
}

/// Why the input was refused. Each is checkable before the call.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LocalRefusal {
    /// The body was finished under another resolution than the operation's document.
    OtherDocument,
    /// No face was named.
    NoFaces,
    /// Every face of the body was named: nothing would be left.
    EveryFace,
    /// The body has no such face.
    NoFace(FaceId),
    /// The body has no such edge.
    NoEdge(EdgeId),
    /// The loop is not an inner loop of the face (the outer loop, or past the last).
    NotAHole {
        /// The face.
        face: FaceId,
        /// The loop.
        hole: LoopId,
    },
    /// The face has no outer loop that bounds its region, so there is nothing to put back.
    NoOuterLoop(FaceId),
    /// The angle by which rounds carry on into one another
    /// ([`smooth_run`](crate::blend::smooth_run)) is not strictly between 0 and a right angle.
    JoinAngle,
    /// The holes named leave the face as it is and no outer boundary was asked for.
    NothingToUntrim(FaceId),
    /// A face or height the dome cannot take.
    Dome(DomeRefusal),
    /// New surfaces the body cannot be closed around.
    Replace(ReplaceRefusal),
    /// Faces whose gap the neighbours cannot close.
    Delete(DeleteRefusal),
    /// Edges, a distance or a shape a sheet cannot be grown by.
    Extend(ExtendRefusal),
    /// Two faces that cannot be extended at each other ([`crate::extend_each_other`]).
    Meet(MeetRefusal),
    /// Faces or a draft the face draft cannot take.
    Draft(DraftRefusal),
    /// A motion or faces a move cannot take.
    Move(MoveRefusal),
    /// A control-net edit's ([`crate::move_face_net`]).
    Net(NetRefusal),
    /// A vertex the fan split or join cannot take ([`crate::split_vertex_fans`]).
    Fans(FanRefusal),
    /// An edge the split cannot take ([`crate::split_edge`]).
    EdgeEdit(EdgeEditRefusal),
    /// A pick of a [`crate::defeature`] feature that an earlier feature of the same call took
    /// away (a loop edge) or joined to a face this feature is not named by: nothing the
    /// feature names takes its place alone, so it is neither dropped nor taken off past what
    /// was asked (docs/07 §12, PF2799).
    PickTaken {
        /// The feature, by its index in the call's list.
        feature: usize,
        /// The pick, by its id in the body the call was given.
        pick: Entity,
    },
}

/// Valid input this build cannot do.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LocalCause {
    /// The body has a wire edge or a lone vertex, which a sheet made of the remaining faces
    /// would have to keep in a shell of its own.
    WireOrVertex,
    /// The face's natural boundary cannot be made (its surface's own box is past what a
    /// face constructor takes: a period, a seam, a collapsed side).
    Boundary(MakeError),
    /// No box of the face's uv could be found to put the outer loop back on.
    NoUvBox(FaceId),
    /// The whole of a torus whose tube touches its own axis ([`crate::Untrim::Whole`]): the face would run through that
    /// one point, the surface's pole, which has to be a vertex.
    WholeThroughPole(FaceId),
    /// The face is a sheet's and its outer boundary is shared with another face, so
    /// replacing it would tear the sheet.
    SharedBoundary {
        /// The face.
        face: FaceId,
        /// An edge of its outer loop that another face uses.
        edge: EdgeId,
    },
    /// A dome this build does not make.
    Dome(DomeUnsupported),
    /// A replacement this build does not make.
    Replace(ReplaceUnsupported),
    /// A deletion this build does not heal.
    Delete(DeleteUnsupported),
    /// An extension this build does not make.
    Extend(ExtendUnsupported),
    /// Two faces extended at each other this build does not make
    /// ([`crate::extend_each_other`]).
    Meet(MeetUnsupported),
    /// Faces the face draft does not handle yet.
    Draft(DraftUnsupported),
    /// A move this build does not make.
    Move(MoveUnsupported),
    /// A control-net edit's ([`crate::move_face_net`]).
    Net(NetUnsupported),
    /// A fan split this build does not make ([`crate::split_vertex_fans`]).
    Fans(FanUnsupported),
}

/// A fault of the operation itself, detected.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LocalDefect {
    /// A table ran out of ids.
    Full(TableFull),
    /// The draft holds no entity the operation just read from the body.
    Absent(Absent),
    /// The natural boundary's constructor failed on a surface and box it was given.
    Make(MakeError),
    /// The made boundary is not one face of one loop.
    Boundary,
    /// `Draft::finish` refused the result.
    Finish(FinishCause),
    /// A curve was refused.
    Curve(CurveError),
    /// A surface query was refused.
    Surface(SurfaceError),
    /// A face's pcurves could not be written.
    Pcurves(PcurveWriteError),
    /// A sphere face taken to be run on over the flats that cut it off, whose cap could not be
    /// written ([`crate::ball_run_on`]).
    Cap {
        /// The sphere face.
        face: FaceId,
        /// The stage that failed.
        cause: Box<LocalDefect>,
    },
    /// A face's surface could not be continued past its sides ([`scx_surface::extend_sides`]).
    Extension {
        /// The face.
        face: FaceId,
        /// The surface's refusal.
        cause: SurfaceError,
    },
    /// The body has no box.
    NoBox,
    /// A part of the dome failed.
    Dome(DomeDefect),
    /// A tangency proof failed on a valid body.
    Tangency(BodyqError),
    /// A query of a valid body failed.
    Query(BodyqError),
    /// An offset of an analytic surface failed in a way its distance cannot cause.
    Offset(OffsetError),
    /// A control-net edit the net refused for its own reason.
    NetEdit(NetEditError),
    /// A region closed inside out could not be turned the right way out.
    Reverse(ReverseError),
    /// An analytic face's exact form was not made for a face it takes (PF2961).
    Editable(EditableError),
    /// A face's exact NURBS image was refused by its own surface ([`crate::convert_faces`]).
    Image(Box<scx_bodyq::TwinError>),
    /// A side's corner could not be read on a valid body ([`scx_bodyq::past_corner`]).
    Corner(BodyqError),
    /// An offset field's sum the surface refused for its own reason ([`crate::field_face`]).
    Field(FieldError),
    /// A later round taken off and put back about a deletion failed inside, by this cause's stable
    /// name (`scx_blend::delete_faces_past_later_round`).
    LaterRound(&'static str),
}

impl LocalError {
    /// The kind: [`ErrorKind::Refused`], [`ErrorKind::Unsupported`], [`ErrorKind::Defect`]
    /// or [`ErrorKind::Cancelled`]; [`ErrorKind::Exhausted`] where a stage's budget ran out
    /// (a curve's or surface's [`Exhausted`](scx_num::budget::Exhausted), as a section's
    /// short charge is carried, row PF6291; a body query's, row PF6248, whose stop is
    /// [`ErrorKind::Cancelled`] too; a maker's of either, row PF9764; the clip of a prism's end,
    /// row PF10840; the turn of parallel ends and the tangency of a moved face's edge, which keeps
    /// the edge, row PF13173; a face's exact form's or image's, row PF11032). [`LocalError::Boolean`]
    /// keeps the Boolean's own kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(LocalCause::Move(
                MoveUnsupported::ClipBudget { .. }
                | MoveUnsupported::CarryExhausted
                | MoveUnsupported::TangencyUndecided { .. },
            ))
            | Self::Defect(
                LocalDefect::Curve(CurveError::Exhausted(_))
                | LocalDefect::Surface(SurfaceError::Exhausted(_)),
            )
            | Self::RailProjectionExhausted(_)
            | Self::SeamProofExhausted(_) => ErrorKind::Exhausted,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Defect(LocalDefect::Pcurves(e)) => match e.kind() {
                spent @ (ErrorKind::Exhausted | ErrorKind::Cancelled) => spent,
                _ => ErrorKind::Defect,
            },
            Self::Defect(
                LocalDefect::Tangency(e) | LocalDefect::Query(e) | LocalDefect::Corner(e),
            ) => match e.kind() {
                spent @ (ErrorKind::Exhausted | ErrorKind::Cancelled) => spent,
                _ => ErrorKind::Defect,
            },
            Self::Defect(LocalDefect::Make(e)) => match e.kind() {
                spent @ (ErrorKind::Exhausted | ErrorKind::Cancelled) => spent,
                _ => ErrorKind::Defect,
            },
            Self::Defect(LocalDefect::Editable(e)) => match e.kind() {
                spent @ (ErrorKind::Exhausted | ErrorKind::Cancelled) => spent,
                _ => ErrorKind::Defect,
            },
            Self::Defect(LocalDefect::Image(e)) => match e.kind() {
                spent @ (ErrorKind::Exhausted | ErrorKind::Cancelled) => spent,
                _ => ErrorKind::Defect,
            },
            Self::Defect(_) => ErrorKind::Defect,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Boolean(e) => e.kind(),
            Self::Stitch(e) => e.kind(),
        }
    }
}

impl LocalError {
    /// Whether the operation ran out of budget or was stopped ([`ErrorKind::Exhausted`],
    /// [`ErrorKind::Cancelled`]): an answer no retry may stand in for, as a second try would
    /// run on a fresh budget and a refusal kept from the first would hide it (row PF6291).
    #[must_use]
    pub const fn spent(&self) -> bool {
        matches!(self.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled)
    }

    /// Whether the operation refused, or does not support, what was asked: another way of making
    /// the result, or of closing the same gap, may be asked past it. A stop, a spent budget and a
    /// defect are the answer (rows PF9764, PF9491).
    #[must_use]
    pub(crate) const fn refused(&self) -> bool {
        matches!(self.kind(), ErrorKind::Refused | ErrorKind::Unsupported)
    }
}

impl LocalError {
    /// `cause`, of continuing `face`'s surface past its sides for a deletion, naming the face. A
    /// surface that declines the distance is the deletion's refusal
    /// ([`DeleteRefusal::NotContinued`]); a request it can't take, or a failure inside it, is the
    /// kernel's own ([`LocalDefect::Extension`]); a spent budget or a stop is itself.
    pub(crate) fn extension(face: FaceId, cause: SurfaceError) -> Self {
        let cause = halt_of_fit(cause);
        match cause {
            SurfaceError::Stopped | SurfaceError::Exhausted(_) => cause.into(),
            SurfaceError::NotExact { .. }
            | SurfaceError::NotReached { .. }
            | SurfaceError::WeightVanishes { .. }
            | SurfaceError::OverATurn { .. } => DeleteRefusal::NotContinued { face, cause }.into(),
            cause => Self::Defect(LocalDefect::Extension { face, cause }),
        }
    }
}

impl From<LocalRefusal> for LocalError {
    fn from(r: LocalRefusal) -> Self {
        Self::Refused(r)
    }
}

impl From<LocalCause> for LocalError {
    fn from(c: LocalCause) -> Self {
        Self::Unsupported(c)
    }
}

impl From<LocalDefect> for LocalError {
    fn from(d: LocalDefect) -> Self {
        Self::Defect(d)
    }
}

impl From<DomeRefusal> for LocalError {
    fn from(r: DomeRefusal) -> Self {
        Self::Refused(LocalRefusal::Dome(r))
    }
}

impl From<DomeUnsupported> for LocalError {
    fn from(u: DomeUnsupported) -> Self {
        Self::Unsupported(LocalCause::Dome(u))
    }
}

impl From<DomeDefect> for LocalError {
    fn from(d: DomeDefect) -> Self {
        Self::Defect(LocalDefect::Dome(d))
    }
}

impl From<ReplaceRefusal> for LocalError {
    fn from(r: ReplaceRefusal) -> Self {
        Self::Refused(LocalRefusal::Replace(r))
    }
}

impl From<ReplaceUnsupported> for LocalError {
    fn from(u: ReplaceUnsupported) -> Self {
        Self::Unsupported(LocalCause::Replace(u))
    }
}

impl From<DeleteRefusal> for LocalError {
    fn from(r: DeleteRefusal) -> Self {
        Self::Refused(LocalRefusal::Delete(r))
    }
}

impl From<DeleteUnsupported> for LocalError {
    fn from(u: DeleteUnsupported) -> Self {
        Self::Unsupported(LocalCause::Delete(u))
    }
}

impl From<MoveRefusal> for LocalError {
    fn from(r: MoveRefusal) -> Self {
        Self::Refused(LocalRefusal::Move(r))
    }
}

impl From<MoveUnsupported> for LocalError {
    fn from(u: MoveUnsupported) -> Self {
        Self::Unsupported(LocalCause::Move(u))
    }
}

impl From<FanRefusal> for LocalError {
    fn from(r: FanRefusal) -> Self {
        Self::Refused(LocalRefusal::Fans(r))
    }
}

impl From<EdgeEditRefusal> for LocalError {
    fn from(r: EdgeEditRefusal) -> Self {
        Self::Refused(LocalRefusal::EdgeEdit(r))
    }
}

impl From<FanUnsupported> for LocalError {
    fn from(u: FanUnsupported) -> Self {
        Self::Unsupported(LocalCause::Fans(u))
    }
}

impl From<NetUnsupported> for LocalError {
    fn from(u: NetUnsupported) -> Self {
        Self::Unsupported(LocalCause::Net(u))
    }
}

impl From<ExtendRefusal> for LocalError {
    fn from(r: ExtendRefusal) -> Self {
        Self::Refused(LocalRefusal::Extend(r))
    }
}

impl From<MeetRefusal> for LocalError {
    fn from(r: MeetRefusal) -> Self {
        Self::Refused(LocalRefusal::Meet(r))
    }
}

impl From<MeetUnsupported> for LocalError {
    fn from(u: MeetUnsupported) -> Self {
        Self::Unsupported(LocalCause::Meet(u))
    }
}

impl From<ExtendUnsupported> for LocalError {
    fn from(u: ExtendUnsupported) -> Self {
        Self::Unsupported(LocalCause::Extend(u))
    }
}

impl From<CurveError> for LocalError {
    fn from(e: CurveError) -> Self {
        match e {
            CurveError::Stopped => Self::Stopped,
            e => Self::Defect(LocalDefect::Curve(e)),
        }
    }
}

/// `e`, with the stop or the spent budget of a procedural surface's fit as the surface's own: both are the
/// caller's, not a fault of the fit.
fn halt_of_fit(e: SurfaceError) -> SurfaceError {
    match e {
        SurfaceError::Procedural(ProceduralError::Fit(ApproximateError::Stopped(_))) => {
            SurfaceError::Stopped
        }
        SurfaceError::Procedural(ProceduralError::Fit(ApproximateError::Exhausted(spent))) => {
            SurfaceError::Exhausted(spent)
        }
        e => e,
    }
}

impl From<SurfaceError> for LocalError {
    fn from(e: SurfaceError) -> Self {
        match halt_of_fit(e) {
            SurfaceError::Stopped => Self::Stopped,
            e => Self::Defect(LocalDefect::Surface(e)),
        }
    }
}

impl From<scx_surface::one_to_one::Halted> for LocalError {
    fn from(e: scx_surface::one_to_one::Halted) -> Self {
        match e {
            scx_surface::one_to_one::Halted::Exhausted(x) => SurfaceError::Exhausted(x).into(),
            scx_surface::one_to_one::Halted::Stopped => Self::Stopped,
        }
    }
}

impl From<TableFull> for LocalError {
    fn from(e: TableFull) -> Self {
        Self::Defect(LocalDefect::Full(e))
    }
}

impl From<OpenError> for LocalError {
    fn from(e: OpenError) -> Self {
        match e {
            OpenError::Full(e) => e.into(),
            OpenError::Absent(e) => e.into(),
        }
    }
}

impl From<Absent> for LocalError {
    fn from(e: Absent) -> Self {
        Self::Defect(LocalDefect::Absent(e))
    }
}

impl fmt::Display for LocalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(LocalRefusal::OtherDocument) => {
                f.write_str("the body was finished under another document's resolution")
            }
            Self::Refused(LocalRefusal::NoFaces) => f.write_str("no face named"),
            Self::Refused(LocalRefusal::JoinAngle) => {
                f.write_str("the join angle is not above 0 and under a quarter turn")
            }
            Self::Refused(LocalRefusal::EveryFace) => {
                f.write_str("every face of the body named: nothing would be left")
            }
            Self::Refused(LocalRefusal::NoFace(face)) => {
                write!(f, "{face}: not a face of the body")
            }
            Self::Refused(LocalRefusal::PickTaken { feature, pick }) => write!(
                f,
                "feature {feature}: {pick} was taken by an earlier feature of the same call"
            ),
            Self::Refused(LocalRefusal::NoEdge(_)) => {
                f.write_str("an edge named is not the body's")
            }
            Self::Refused(LocalRefusal::NotAHole { face, hole }) => {
                write!(f, "{face}: loop {} is not an inner loop", hole.index())
            }
            Self::Refused(LocalRefusal::NoOuterLoop(face)) => {
                write!(f, "{face}: no outer loop bounds its region")
            }
            Self::Refused(LocalRefusal::NothingToUntrim(face)) => {
                write!(
                    f,
                    "{face}: the holes named change nothing and no outer boundary was asked for"
                )
            }
            Self::RailProjectionExhausted(face) => write!(
                f,
                "{face}: the budget ran out while identifying the fillet rails"
            ),
            Self::SeamProofExhausted(edge) => write!(
                f,
                "{edge}: the budget ran out while proving whether the faces across it are tangent"
            ),
            Self::Unsupported(LocalCause::WireOrVertex) => {
                f.write_str("the body has a wire edge or a lone vertex")
            }
            Self::Unsupported(LocalCause::Boundary(e)) => {
                write!(f, "the face's natural boundary is not made: {}", e.name())
            }
            Self::Unsupported(LocalCause::NoUvBox(face)) => write!(f, "{face}: no box of its uv"),
            Self::Unsupported(LocalCause::WholeThroughPole(face)) => write!(
                f,
                "face {face} is on a ring whose tube touches its own axis at one point, and all of such a \
                 ring can't be made as one face yet; untrim it to its own outline's span instead"
            ),
            Self::Unsupported(LocalCause::SharedBoundary { face, edge }) => {
                write!(
                    f,
                    "{face}: its outer boundary edge {edge} is shared with another face"
                )
            }
            Self::Refused(LocalRefusal::Dome(r)) => write!(f, "dome refused: {r}"),
            Self::Refused(LocalRefusal::Replace(r)) => write!(f, "replace refused: {r}"),
            Self::Refused(LocalRefusal::Delete(r)) => write!(f, "delete refused: {r}"),
            Self::Refused(LocalRefusal::Extend(r)) => write!(f, "extend refused: {r}"),
            Self::Refused(LocalRefusal::Meet(r)) => write!(f, "extend at each other refused: {r}"),
            Self::Refused(LocalRefusal::Draft(r)) => write!(f, "draft refused: {r}"),
            Self::Refused(LocalRefusal::Move(MoveRefusal::TouchesBlend { .. })) => f.write_str(
                "the move would tear faces tangent to the curved faces: remove the \
                     fillets first, or move with reblend",
            ),
            Self::Refused(LocalRefusal::Move(r)) => write!(f, "move refused: {r}"),
            Self::Refused(LocalRefusal::Fans(r)) => write!(f, "vertex fans refused: {r}"),
            Self::Refused(LocalRefusal::EdgeEdit(r)) => write!(f, "split an edge refused: {r}"),
            Self::Refused(LocalRefusal::Net(NetRefusal::Edit(e))) => {
                write!(f, "net edit refused: {e}")
            }
            Self::Refused(LocalRefusal::Net(NetRefusal::Rebuild)) => f.write_str(
                "rebuild refused: a degree of 0, no spans, a tolerance not finite or \
                 negative, or too many samples",
            ),
            Self::Refused(LocalRefusal::Net(NetRefusal::TooLarge { count, max })) => {
                write!(f, "net read refused: {count} points, past the {max} asked")
            }
            Self::Refused(LocalRefusal::Net(NetRefusal::PastTolerance { face, bound, tol })) => {
                write!(
                    f,
                    "rebuild refused: the refit of {face} is up to {bound} from its surface, past {tol}"
                )
            }
            Self::Refused(LocalRefusal::Net(NetRefusal::SpansDiffer { edge, faces })) => write!(
                f,
                "rebuild refused: edge {edge} has other degrees, spans or held knots along it on {} and {}",
                faces[0], faces[1]
            ),
            Self::Refused(LocalRefusal::Net(NetRefusal::TooManySamples { samples, max })) => {
                write!(
                    f,
                    "rebuild refused: {samples} samples, past the {max} taken"
                )
            }
            Self::Refused(LocalRefusal::Net(NetRefusal::HeldEdge { edge, neighbour })) => write!(
                f,
                "rebuild refused: edge {edge} can neither be held nor stay on {neighbour}, \
                 which was not given"
            ),
            Self::Refused(LocalRefusal::Net(NetRefusal::ContinuityLost {
                edge,
                before,
                after,
                angle_before_deg,
                angle_after_deg,
            })) => write!(
                f,
                "rebuild refused: edge {edge} was {} and is {} after \
                 (normals up to {angle_before_deg} then {angle_after_deg} degrees apart)",
                order_name(Some(*before)),
                order_name(*after)
            ),
            Self::Refused(LocalRefusal::Net(NetRefusal::Field(e))) => {
                write!(f, "edit face refused: {e}")
            }
            Self::Refused(LocalRefusal::Net(NetRefusal::InsideOut { volume })) => write!(
                f,
                "edit refused: the body would be inside out (its shell encloses {volume} cubic mm \
                 on the wrong side)"
            ),
            Self::Refused(LocalRefusal::Net(NetRefusal::VerticesMeet { vertex, other })) => write!(
                f,
                "edit refused: it moves vertex {vertex} onto vertex {other}"
            ),
            Self::Refused(LocalRefusal::Net(NetRefusal::LoopsCross { face })) => write!(
                f,
                "edit refused: the edges it moves cross on face {face}, which would bound no region"
            ),
            Self::Refused(LocalRefusal::Net(NetRefusal::FacesCross { face, other })) => write!(
                f,
                "edit refused: face {face} would pass through face {other}"
            ),
            Self::Refused(LocalRefusal::Net(NetRefusal::EdgeCrossed { edge })) => write!(
                f,
                "edit refused: the faces at edge {edge} would pass through each other"
            ),
            Self::Refused(LocalRefusal::Net(NetRefusal::FaceFolds { face })) => {
                write!(f, "edit refused: face {face} would fold over itself")
            }
            Self::Refused(LocalRefusal::Net(NetRefusal::RangeChanged { face, .. })) => write!(
                f,
                "edit refused: it moves a side of {face}, whose parameter range changed since it was made"
            ),
            Self::Refused(LocalRefusal::Net(NetRefusal::Unsound { at })) => {
                write!(f, "edit refused: it would leave no sound body at {at}")
            }
            Self::Unsupported(LocalCause::Dome(DomeUnsupported::Unproven { edge, limit })) => {
                write!(
                    f,
                    "the outline's star shape was not decided on edge {edge} within {limit} subdivisions"
                )
            }
            Self::Unsupported(LocalCause::Dome(u)) => write!(f, "dome not supported: {u}"),
            Self::Unsupported(LocalCause::Replace(u)) => {
                write!(f, "replace not supported: {u}")
            }
            Self::Unsupported(LocalCause::Move(u)) => write!(f, "move not supported: {u}"),
            Self::Unsupported(LocalCause::Net(u)) => write!(f, "net edit not supported: {u}"),
            Self::Unsupported(LocalCause::Fans(u)) => write!(f, "vertex fans not supported: {u}"),
            Self::Unsupported(LocalCause::Draft(u)) => write!(f, "draft not supported: {u}"),
            Self::Unsupported(LocalCause::Delete(u)) => write!(f, "delete not supported: {u}"),
            Self::Unsupported(LocalCause::Extend(u)) => write!(f, "extend not supported: {u}"),
            Self::Unsupported(LocalCause::Meet(u)) => {
                write!(f, "extend at each other not supported: {u}")
            }
            Self::Defect(d) => write!(f, "defect: {d}"),
            Self::Stopped => f.write_str("stopped"),
            Self::Boolean(e) => write!(f, "boolean: {e}"),
            Self::Stitch(e) => write!(f, "stitch: {e}"),
        }
    }
}

impl core::error::Error for LocalError {}

impl fmt::Display for LocalDefect {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Full(e) => write!(f, "{e}"),
            Self::Absent(e) => write!(f, "{e}"),
            Self::Make(e) => write!(f, "the natural boundary could not be made: {e}"),
            Self::Boundary => f.write_str("the made boundary is not one face of one loop"),
            Self::Finish(c) => write!(f, "the result did not finish: {c}"),
            Self::Curve(e) => write!(f, "a curve was refused: {e}"),
            Self::Surface(e) => write!(f, "a surface query was refused: {e}"),
            Self::Pcurves(e) => write!(f, "a face's pcurves could not be written: {e}"),
            Self::Cap { face, cause } => {
                write!(f, "{face}: could not be run on over its flats: {cause}")
            }
            Self::Extension { face, cause } => {
                write!(f, "{face}: could not be continued past its sides: {cause}")
            }
            Self::NoBox => f.write_str("the body has no box"),
            Self::Dome(d) => write!(f, "a part of the dome failed: {d}"),
            Self::Tangency(e) => write!(f, "a tangency proof failed on a valid body: {e}"),
            Self::Query(e) => write!(f, "a query of a valid body failed: {e}"),
            Self::Offset(e) => write!(f, "an offset of an analytic surface failed: {e}"),
            Self::NetEdit(e) => write!(f, "a control-net edit was refused: {e}"),
            Self::Editable(e) => write!(f, "the face's exact form: {e}"),
            Self::Image(e) => write!(f, "the face's NURBS image: {e}"),
            Self::Corner(e) => write!(f, "a side's corner could not be read: {e}"),
            Self::Reverse(e) => write!(f, "a region inside out could not be turned: {e}"),
            Self::Field(e) => write!(f, "an offset field's sum was refused: {e}"),
            Self::LaterRound(why) => write!(f, "the later round put back failed inside: {why}"),
        }
    }
}

impl fmt::Display for DomeUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EdgeCurve { .. } => {
                f.write_str("an outline edge's curve has no exact NURBS form here")
            }
            Self::Unproven { limit, .. } => write!(
                f,
                "the outline's star shape was not decided on an edge within {limit} subdivisions"
            ),
            Self::WeightRange { .. } => f.write_str(
                "the outline's curves have weights too far apart to be written as one curve",
            ),
        }
    }
}

impl fmt::Display for DomeDefect {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Absent => f.write_str("an entity the dome just read or made is not in the draft"),
            Self::Nurbs(e) => write!(f, "the dome's curve failed: {e}"),
            Self::Surface(e) => write!(f, "the dome's surface failed: {e}"),
            Self::Lineage(e) => write!(f, "the dome's lineage was refused: {e}"),
            Self::Orientation => f.write_str("the outline runs clockwise about the outward normal"),
        }
    }
}

impl fmt::Display for MoveRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite => f.write_str("the motion is not finite"),
            Self::NoMaterialSide { .. } => f.write_str("a face has solid on both sides or neither"),
            Self::OffsetCollapses { at, .. } => {
                write!(f, "a face's offset collapses at a distance of {at}")
            }
            Self::OffsetFolds { radius, .. } => {
                write!(f, "a face's offset folds at a radius of {radius}")
            }
            Self::OffsetOverflow { .. } => f.write_str("a face's offset overflows"),
            Self::TouchesBlend { .. } => {
                f.write_str("the move would tear faces tangent to a blend")
            }
            Self::LooseTangentEdge { edge, gap } => write!(
                f,
                "the moved face no longer meets the round it was tangent to along edge {edge}: \
                 it moved {gap:e} mm off, turned, and nothing closes the gap"
            ),
            Self::Separates { .. } => {
                f.write_str("the move would cut the body into separate pieces")
            }
            Self::NoSolid { .. } => f.write_str("the move leaves no solid"),
            Self::Touches { .. } => f.write_str("the move would leave the body touching itself"),
            Self::PastFold { way, cause, .. } => {
                let (chosen, other) = if *way == crate::PastEnd::CutThrough {
                    ("cut through to the next face", "stop there")
                } else {
                    ("stop there", "cut through to the next face")
                };
                write!(
                    f,
                    "the moved face goes past the end of a face beside it, and to {chosen}, as chosen, is not built here; \
                     the other choice, to {other}, was not tried and may be refused too"
                )?;
                match cause {
                    Some(cause) => write!(f, " ({cause})"),
                    None => Ok(()),
                }
            }
            Self::PassesAsNet { .. } => f.write_str(
                "the moved face, or one beside it, is a NURBS surface, the move passes other faces, and a face \
                 of the body it makes can't be put back on the NURBS surface it came from",
            ),
            Self::PassesThrough { .. } => {
                f.write_str("the move would take a face through another face of the body")
            }
            Self::PassesEnd { .. } => f.write_str(
                "the move takes the face past the end of a wall beside it: a hole's floor, a shelf or \
                 a boss's foot or top; move it less far, or remove the hole, step or boss first",
            ),
            Self::PastRim { .. } => f.write_str(
                "the move takes a hollow's floor past the whole of a flat wall beside it and out over the \
                 face behind that wall, and the floor would grow past its outline there; move it less \
                 far, make the hollow with its final depth, or delete its faces to fill it",
            ),
            Self::WebOver { .. } => f.write_str(
                "two walls beside the moved face meet before they reach it, past the face they \
                 end on, and the piece of that face between them is not shown to be more than two \
                 resolutions wide and clear of the faces near it; move it less far, or fill the \
                 openings first",
            ),
            Self::StepLost { .. } => f.write_str(
                "the moved face would end about one resolution off a face beside it, a step too low to be made \
                 here; move it level with that face, or a little farther off it",
            ),
            Self::SweepsOverlap { .. } => f.write_str(
                "one moved face adds material where another cuts it away, past other faces of \
                 the body; move them one at a time",
            ),
        }
    }
}

impl fmt::Display for MoveUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NurbsOffset { .. } => {
                "a NURBS or procedural face with no bounded box has no offset here"
            }
            Self::OffsetFit { .. } => "a curved face's offset could not be fitted",
            Self::OffsetUnproven { .. } => {
                "a curved face's offset is not proved within the tolerance"
            }
            Self::SpindleOffset { .. } => "a face's offset would be a spindle torus",
            Self::ClipSection { .. } => "the tilted section could not be closed",
            Self::StopAtPlate { .. } => {
                "stopping this tilt at the plate is not built yet; cutting into the plate may be"
            }
            Self::HangingFoot { .. } => {
                "the round or chamfer round a post's foot would be left hanging over the edge of its plate"
            }
            Self::ClipBudget { .. } => "the budget ran out before the tilted section closed",
            Self::CarryExhausted => "the budget ran out before the parallel ends could turn",
            Self::TangencyUndecided { .. } => {
                "the budget ran out before a tangent edge was decided"
            }
        })
    }
}

impl fmt::Display for DeleteRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NotContinued { face, cause } => {
                return write!(
                    f,
                    "{face}: can't be continued far enough to close the faces' gap: {cause}"
                );
            }
            Self::PatchIntersectsFace { .. } => {
                "a retained face meets the surface the heal extends"
            }
            Self::PatchEnclosesFace { .. } => {
                "a retained face lies inside the material the heal adds"
            }
            Self::GapDoesNotClose { .. } => "the faces' gap does not close by its neighbours alone",
            Self::NoNeighbours => "the faces share an edge with no face left",
            Self::IncompleteChain { .. } => {
                "the faces are rounds of a tangent chain that runs on into a round left in the body"
            }
            Self::InsufficientReach { .. } => {
                "the reach given a ring's supports does not close its gap"
            }
            Self::BadReach { .. } => "a reach is not a length of zero or more",
            Self::LoopNotPlanar { .. } => "a gap cycle a planar cap is asked for lies in no plane",
            Self::LoopDoesNotSplit { .. } => {
                "a feature's loop edge does not part its faces from the rest of the body"
            }
            Self::Disconnected { .. } => "the faces are not one connected group",
            Self::LoopCount { .. } => {
                "the faces' boundary has other than the loops the removal is for"
            }
            Self::NotALoopEdge { .. } => "a loop's own rebuild names an edge on no gap cycle",
            Self::LoopRebuildsDiffer { .. } => "two loop rebuilds of one gap cycle differ",
            Self::LaterRoundCorner { .. } => {
                "a deleted round ends in the corner of a round made after it, which could not \
                 be rebuilt for a sharp edge; take off the later round first"
            }
            Self::LeavesUnderside { .. } => {
                "the faces hang over the edge of a face and their underside is not among them; \
                 delete the underside too"
            }
            Self::PastOutline { .. } => {
                "the faces beside the deleted ones, run on, reach past the outline of a flat face \
                 they stand on"
            }
        })
    }
}

impl fmt::Display for DeleteUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NeighbourCount { count, .. } => {
                write!(
                    f,
                    "the gap runs over {count} neighbours, which this build does not heal"
                )
            }
            Self::LoopRebuild { .. } => {
                f.write_str("a loop closed by the feature's own faces run on is not built yet")
            }
            Self::MixedLoops { .. } => {
                f.write_str("a piece has several cycles and not all are whole hole loops")
            }
            Self::RepeatedNeighbour { .. } => {
                f.write_str("a neighbour comes twice round one cycle")
            }
            Self::Junction { .. } => {
                f.write_str("a junction of the gap has other than one spoke between its runs")
            }
            Self::Pinched { .. } => {
                f.write_str("two gap uses start at one vertex, or a chain does not close")
            }
            Self::Surface { .. } => {
                f.write_str("a collapsing neighbour is not on a plane, cylinder or cone")
            }
            Self::LoopSense { .. } => f.write_str(
                "a loop's sense does not show, or it needs a seam edge or a split at a seam",
            ),
            Self::UnreadOutline { .. } => f.write_str(
                "a flat face's outline cannot be read, so the new edge on it is not shown clear of it",
            ),
            Self::MeetsOtherFaces { .. } => {
                f.write_str("faces outside the gap meet the closing patch's box")
            }
            Self::Ambiguous { .. } => {
                f.write_str("both pairs of opposite neighbours close the gap")
            }
            Self::Interacting { .. } => {
                f.write_str("two pieces share a junction, a spoke or a loop")
            }
            Self::TangentMeet { .. } => f.write_str("the new edge's surfaces meet tangent"),
            Self::NonManifold { .. } => {
                f.write_str("an edge has a number of fins this build does not handle")
            }
            Self::PlanarCap { .. } => {
                f.write_str("a planar cap's cycle has no control hull to show its plane on")
            }
            Self::BlendSideUnextended { cause, .. } => {
                write!(f, "a blend side does not extend to the cap ({cause})")
            }
            Self::BevelEndStays { .. } => {
                f.write_str("a flat at a bevel's end is not covered by the faces beside it run on")
            }
        }
    }
}

impl fmt::Display for DraftRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::AngleOutOfRange => "the draft angle is not finite or not under a quarter turn",
            Self::NoMaterialSide { .. } => "a face has solid on both sides or neither",
            Self::NotPlaneOrCone { .. } => "a face is not a plane, cylinder or cone",
            Self::PlaneAcrossPull { .. } => "a planar face does not hold the pull",
            Self::PullInNeutralPlane { .. } => "the pull direction lies in the neutral plane",
            Self::PlaneParallelToNeutral { .. } => {
                "a planar face is parallel to the neutral plane, or its hinge is not proved"
            }
            Self::HingeAlongPull { .. } => {
                "the hinge lies along the pull, so the face leans to neither side"
            }
            Self::AngleTooSteep { .. } => "the draft angle is steeper than a face's hinge allows",
            Self::AxisNotAlongPull { .. } => "an axis is not along the pull",
            Self::AxisInNeutralPlane { .. } => "an axis lies in the neutral plane",
            Self::NeutralPlanePastApex { .. } => {
                "the neutral plane meets a cone's axis at or past its apex"
            }
            Self::ConeCloses { .. } => "a drafted cone's half-angle reaches a quarter turn",
            Self::NotSweptAlongPull { .. } => {
                "a NURBS face is not swept straight along the pull from a section across it"
            }
            Self::WallFolds { .. } => "a swept face's drafted wall folds over its heights",
            Self::WallNet { .. } => "a swept face's drafted wall has no net its shape allows",
            Self::BreaksThrough { .. } => {
                "a drafted face's new surface meets another face it shares no vertex with"
            }
            Self::MissesWall { .. } => {
                "a drafted face's new surface passes a kept wall it met at a corner"
            }
        })
    }
}

impl fmt::Display for DraftUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotAnalytic { .. } => f.write_str(
                "a drafted face is not analytic or NURBS, or a face it may cross is procedural",
            ),
            Self::WallUndecided { .. } => {
                f.write_str("the fold check of a swept face's drafted wall did not decide")
            }
            Self::WallNotCertified { .. } => {
                f.write_str("a swept face's drafted wall is not fitted within the tolerance")
            }
            Self::WallNet { cause, .. } => {
                write!(f, "a swept face's drafted wall's net was not made: {cause}")
            }
            Self::Section { cause, .. } => {
                write!(
                    f,
                    "the general section with the other face is not made: {cause}"
                )
            }
            Self::EdgeCut { .. } => f.write_str(
                "the section across an edge is a NURBS curve on a NURBS surface both ways",
            ),
            Self::Coincident { .. } => f.write_str(
                "a drafted face's new surface is the other face's surface where their boxes meet",
            ),
            Self::Roof { .. } => {
                f.write_str("the roof the drafted sides of a prism make failed its check")
            }
            Self::RimRebuilt { .. } => f.write_str(
                "the round bar rebuilt for a flat drafted past its rim failed its check",
            ),
        }
    }
}

impl fmt::Display for MeetRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TwoEdges => f.write_str(
                "extending at each other takes two edges: the end edge of each of two faces at \
                 the corner they share",
            ),
            Self::NotOnFace { edge, face } => {
                write!(f, "edge {edge} is not on face {face}'s outer loop")
            }
            Self::OneFace(_) => f.write_str(
                "the two edges are on one face: pick the end edge of each of two faces at the \
                 corner they share",
            ),
            Self::NoCorner => f.write_str(
                "the two edges don't meet at a corner: pick the end edges of two faces where \
                 they leave one corner",
            ),
            Self::AlreadyMeet(_) => f.write_str("the two faces already meet at that corner"),
            Self::ReEntrant { edge, side } => write!(
                f,
                "extending past edge {edge} would run its side {side} on across a face next to \
                 it, which turns a re-entrant corner there or goes on past it"
            ),
            Self::Behind(_) => f.write_str(
                "the other face's surface cuts into this face itself: the two faces meet behind \
                 their end edges, not past them",
            ),
            Self::Apart { within } => write!(
                f,
                "the two faces don't meet within {within:.6} mm past their end edges"
            ),
            Self::InPart(_) => f.write_str(
                "the other face's surface meets this face's extension only in part: it doesn't \
                 run right across it",
            ),
            Self::Farther { within, farther } => write!(
                f,
                "the two faces don't meet right across each other within {within:.6} mm past \
                 their end edges, and can't be continued farther as the mode says ({farther})"
            ),
            Self::Crosses(face) => {
                write!(
                    f,
                    "the extended face would cross face {face} of the surface"
                )
            }
            Self::MoreFaces => f.write_str(
                "the faces extended at each other come apart into more faces than they were",
            ),
            Self::Parts => {
                f.write_str("the faces extended at each other part from a face they were sewn to")
            }
            Self::SewnTo(face) => write!(
                f,
                "the faces extended at each other would be sewn to face {face} of the surface, \
                 which they didn't meet before"
            ),
            Self::NotClosed { new, from_corner } => write!(
                f,
                "the two faces' extensions don't close the corner: they meet along {new} new \
                 edges, {from_corner} of them from the corner, not one"
            ),
            Self::TooLarge { reach } => write!(
                f,
                "the two faces are too large to extend at each other: they would be continued \
                 {reach:.0} mm, past 1000000 mm"
            ),
        }
    }
}

impl fmt::Display for MeetUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::GrowsWith {
                edge,
                side,
                goes_on,
            } => write!(
                f,
                "extending at each other past edge {edge}, whose side {side} is shared with a \
                 face whose edge {goes_on} goes on past that end: that face would have to grow \
                 with it"
            ),
            Self::Tangent { edge, side } => write!(
                f,
                "extending at each other past edge {edge}, whose face runs on tangent into the \
                 face next to it along edge {side}"
            ),
            Self::Along { edge, side } => write!(
                f,
                "extending past edge {edge}, whose side {side} would run on along an edge of a \
                 face next to it"
            ),
            Self::OnlySide(side) => write!(
                f,
                "extending along edge {side}, the only side of the face next to it"
            ),
            Self::NoRest => {
                f.write_str("extending at each other two faces with no other face joined to them")
            }
        }
    }
}

impl fmt::Display for ExtendRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if let Self::SurfaceEnds { reach, .. } = self {
            return write!(
                f,
                "the face's surface ends that way, as measured {} mm past the edge at the nearest: the edge cannot move that far all along it",
                reach.mm()
            );
        }
        f.write_str(match self {
            Self::NoEdges => "no edge was named",
            Self::NoEdge(_) => "the body has no such edge",
            Self::Repeated(_) => "an edge is named twice",
            Self::NotBoundary(_) => "an edge is not a boundary edge of the sheet",
            Self::NotPositive => "the distance is not positive",
            Self::BelowResolution => "the distance is below the resolution",
            Self::PastCentre(_) => "an arc would shrink to its centre or past it",
            Self::Wraps(_) => "the face would wrap round its surface onto itself",
            Self::NeverMeets(_) => {
                "a neighbour never meets the moved edge's wall within the work box"
            }
            Self::WallsDisagree(_) => {
                "the walls the picked edges move to do not meet on the seam at a vertex"
            }
            Self::Flips(_) => "an edge's moved ends meet or cross",
            Self::Crosses(_) => "a face's grown loops cross or touch",
            Self::Laps(_) => "a grown face would run the whole way round its surface, onto itself",
            Self::RunsBack(_) => {
                "the extension would run back through the face it extends: extend it a shorter distance, or by another continuation"
            }
            Self::Folds(_) => {
                "the edge's offset along its face folds over itself: the distance is past the edge's radius of curvature on the surface"
            }
            Self::NoSection(_) => "the face's surface does not meet the mating surface",
            Self::TwoAsNear(_) => {
                "the face's surface meets the mating surface in two curves as near to the edge"
            }
            Self::OnMating(_) => "the face's surface is the mating surface",
            Self::TooFar(_) => {
                "the face's surface cannot be continued that far past the edge's side"
            }
            Self::SurfaceEnds { .. } => "the face's surface ends before the edge is moved that far",
            Self::SeveralUneven(_) => {
                "two picked edges meet at a corner of a face that does not grow evenly past them: pick one of them at a time, or ask for the distance at the middle of each edge, which can grow several together"
            }
            Self::UnevenInSheet(_) => {
                "a face of the sheet does not grow evenly past its edge, and a sheet of several faces is not grown the distance all along such an edge yet: ask for the distance at the middle of the edge"
            }
            Self::NeighbourEnds { .. } => {
                "the face's surface ends before the edge beside the moved one is carried on to meet it"
            }
            Self::Parts(_) => {
                "the faces grown on either side of a seam part along it: their extensions do not meet again"
            }
            Self::PickAcross(_) => {
                "the grown face lengthens along a crease with the face beside it: pick that face's edge too"
            }
            Self::ReEntrant(_) => {
                "a side running on past a corner would run across a face next to it, which turns a re-entrant corner there or goes on past it"
            }
            Self::CrossesAtCorner(_) => {
                "two faces grow past the corner where a side runs on free: their extensions would cross there (extend them at each other)"
            }
            Self::CrossesFace(_) => "the extended face would cross or touch another face of the sheet",
            Self::UsedUp(_) => {
                "the edge beside it at an inner corner is used up: the moved edge goes past its end, or to within twice the resolution of it: extend it a shorter distance"
            }
            Self::PastEnd(_) => "the extension runs past the end of the face next to it: the lengthened side would run on to the end of that face's edge or past it",
        })
    }
}

impl fmt::Display for ExtendUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Surface(_) => "a face whose surface has no net to grow by, or a NURBS face with holes or several picks, has no distance across it built",
            Self::Curve(_) => "an edge's curves at the distance are not known in closed form on this face",
            Self::Neighbour(_) => "a NURBS neighbour edge would leave a curved surface",
            Self::Kinked(_) => "the picked edge turns at a corner within it: its offsets either side do not meet",
            Self::OffSurface(_) => "a moved edge is proved farther than the body's tolerance from the surface",
            Self::Vertex(_) => "a vertex has an arrangement of edges this build does not follow",
            Self::Continuation(_) => "a NURBS face continues other than naturally only past the end of its net",
            Self::NotSide(_) => "the picked edge is not all of one side of the NURBS face's whole box",
            Self::FlatRunOff(_) => "the surface bends across the picked edge, so a flat run-off is not on it: build the strip from the edge",
            Self::RunBackUndecided(_) => "whether the extension runs back through the face it extends is not proved either way",
            Self::NotExact(_) => "the length across the NURBS face's side is not measured to the stop",
            Self::Offset(_) => "a curved edge on a plane has no offset proved within a tenth of the tolerance",
            Self::Unchecked(_) => "the extended face's outline can't be checked for crossings: it has an edge of a kind the check does not read, or the check does not decide",
            Self::TangentPastCorner(_) => "a side running on past a corner meets the face beside it tangent: that face would grow with it, past an edge between two faces",
            Self::Along(_) => "a side running on past a corner would run along an edge of a face next to it",
            Self::CornerSecondPick(_) => "the extended faces can't meet at their corner: a face with another picked edge would have to move on to meet its neighbour at a corner (it grows once, by one distance, past all its picked edges)",
            Self::CornerShallow(_) => "the extended faces can't meet at their corner: a face would have to move its edge more than four times the distance to meet its neighbour at the corner (they meet the side they share at very different angles)",
            Self::PoleOnRim(_) => "a ball's new rim runs so near a pole of the ball that the pole's side of it is not told, or through one where the ball's seam can't end",
            Self::BallSeam(_) => "a ball's moved edges don't bound a part of it where its seam and poles are: a pole came into the face or left it, or an edge runs over one",
            Self::BallRims(_) => "a ball's new rims are not circles apart from each other, so its seam can't be laid again",
            Self::CornerStill(_) => "the extended faces can't meet at their corner: a face's corner does not move along the side as its edge moves out",
            Self::CornerUnmet(_) => "the extended faces can't be made to meet exactly at their corner: a face's moved edge can't be found to the kernel's tolerance",
        })
    }
}

impl fmt::Display for GapCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EdgeVanishes { edge } => {
                write!(f, "edge {edge}'s new ends meet or pass each other")
            }
            Self::FaceCloses { face } => {
                write!(
                    f,
                    "face {face} closes to nothing between the faces beside it"
                )
            }
            Self::NoCurve { edge } => write!(
                f,
                "the new surfaces of edge {edge}'s two faces have no one curve through its new ends"
            ),
            Self::OtherCrossing { edge } => write!(
                f,
                "the new surfaces of edge {edge}'s faces meet for it only at another of their crossings"
            ),
            Self::MeetingEnded { edge, face } => write!(
                f,
                "edge {edge} no longer meets face {face} near its end, only farther on, past where it turns back"
            ),
            Self::NearTouch { vertex } => write!(
                f,
                "the new surfaces round vertex {vertex} nearly touch, and which of their crossings is its own is not told"
            ),
            Self::NoPoint { vertex } => {
                write!(
                    f,
                    "the new surfaces round vertex {vertex} have no point in common"
                )
            }
            Self::OffSurface { vertex, face } => write!(
                f,
                "vertex {vertex}'s new place is off the new surface of face {face}"
            ),
        }
    }
}

impl fmt::Display for ReplaceRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Repeated { .. } => "a face is named twice",
            Self::ConePastApex { .. } => "a vertex of a face would lie at or past its new cone's apex",
            Self::SeamOpens { .. } => "a face has a seam and its new surface does not close around it",
            Self::ClosesBand { .. } => "a closed edge between two faces would shrink to a point",
            Self::GapDoesNotClose { cause, .. } => {
                return write!(
                    f,
                    "the new surfaces do not meet the faces' neighbours where the edges and vertices can follow: {cause}"
                );
            }
            Self::LoopsCross { .. } => "two loops of a face cross or touch on the new surface",
            Self::LoopCrossesItself { .. } => "a loop of a face crosses or touches itself on the new surface",
            Self::LoopsUnchecked { .. } => "a curved face's loops could not be told apart within the check's budget",
            Self::TurnedOver { .. } => "a flat face's loops run the wrong way round on the new surface, so no loop bounds it from outside",
            Self::SeamPassed { .. } => "a seam's end on a broken rim was passed by the rim's next vertex",
            Self::GapEndsPart { .. } => "two faces in one plane on either side of a closed gap would part; they move together",
            Self::EndsPassed { .. } => "an arc's new ends passed each other, consuming its rim",
        })
    }
}

impl fmt::Display for ReplaceUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Procedural { .. } => f.write_str("a replaced face, its new surface or a neighbour is procedural"),
            Self::Section { cause, .. } => write!(f, "an edge's section is not made: {cause}"),
            Self::Undecided { .. } => f.write_str("no curve at a vertex was found to meet a surface there, and the intersection was not decided"),
            Self::NodeRunPastLimit { .. } => f.write_str("a vertex at a crossing node would need an accuracy past the ratio limit to hold the node run"),
            Self::ClosedTraced { .. } => f.write_str("a closed edge's new curve is a traced section that does not close, or closes together with another edge's"),
            Self::KeptEdgeUnproved { .. } => f.write_str("a recorded edge kept on its curve is not proved within the ratio limit of its faces over its new run"),
            Self::EdgeMoves { .. } => f.write_str("an edge that must stay where it is would leave its curve past the tolerance"),
            Self::Collapsed { .. } => f.write_str("a collapsed edge at a vertex must be met by a curve"),
            Self::NonManifold { .. } => f.write_str("an edge has a number of fins this build does not handle"),
            Self::Seam { .. } => f.write_str("a seam or lone vertex on a new surface has no iso-line rule"),
            Self::Orientation { .. } => f.write_str("the new surface stands square to the old one, or neither has a normal, at the face's vertices and its edges' middles"),
        }
    }
}

/// An order of contact as a word: `G0` to `G4`, or `none` where not even G0 is proved.
const fn order_name(order: Option<scx_bodyq::Order>) -> &'static str {
    match order {
        None => "none",
        Some(scx_bodyq::Order::G0) => "G0",
        Some(scx_bodyq::Order::G1) => "G1",
        Some(scx_bodyq::Order::G2) => "G2",
        Some(scx_bodyq::Order::G3) => "G3",
        Some(scx_bodyq::Order::G4) => "G4",
    }
}

impl scx_brep::Located for LocalCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Boundary(c0) => c0.loci(),
            Self::NoUvBox(c0) | Self::WholeThroughPole(c0) => c0.loci(),
            Self::SharedBoundary { face, edge } => [face.loci(), edge.loci()].concat(),
            Self::Dome(c0) => c0.loci(),
            Self::Replace(c0) => c0.loci(),
            Self::Delete(c0) => c0.loci(),
            Self::Extend(c0) => c0.loci(),
            Self::Meet(c0) => c0.loci(),
            Self::Draft(c0) => c0.loci(),
            Self::Move(c0) => c0.loci(),
            Self::Net(c0) => c0.loci(),
            Self::WireOrVertex | Self::Fans(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for LocalDefect {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Absent(c0) => c0.loci(),
            Self::Make(c0) => c0.loci(),
            Self::Finish(c0) => c0.loci(),
            Self::Pcurves(c0) => c0.loci(),
            Self::Dome(c0) => c0.loci(),
            Self::Tangency(c0) | Self::Query(c0) | Self::Corner(c0) => c0.loci(),
            Self::Reverse(c0) => c0.loci(),
            Self::Editable(c0) => c0.loci(),
            Self::Image(c0) => c0.loci(),
            Self::Cap { face, cause } => [face.loci(), cause.loci()].concat(),
            Self::Extension { face, .. } => face.loci(),
            Self::Full(..)
            | Self::Boundary
            | Self::Curve(..)
            | Self::Surface(..)
            | Self::NoBox
            | Self::Offset(..)
            | Self::NetEdit(..)
            | Self::Field(..)
            | Self::LaterRound(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for LocalError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Refused(c0) => c0.loci(),
            Self::Unsupported(c0) => c0.loci(),
            Self::Defect(c0) => c0.loci(),
            Self::Boolean(c0) => c0.loci(),
            Self::Stitch(c0) => c0.loci(),
            Self::RailProjectionExhausted(face) => face.loci(),
            Self::SeamProofExhausted(edge) => edge.loci(),
            Self::Stopped => Vec::new(),
        }
    }
}

impl scx_brep::Located for LocalRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoFace(c0) | Self::NoOuterLoop(c0) | Self::NothingToUntrim(c0) => c0.loci(),
            Self::NoEdge(c0) => c0.loci(),
            Self::NotAHole { face, .. } => face.loci(),
            Self::Dome(c0) => c0.loci(),
            Self::Replace(c0) => c0.loci(),
            Self::Delete(c0) => c0.loci(),
            Self::Extend(c0) => c0.loci(),
            Self::Meet(c0) => c0.loci(),
            Self::Draft(c0) => c0.loci(),
            Self::Move(c0) => c0.loci(),
            Self::Net(c0) => c0.loci(),
            Self::PickTaken { pick, .. } => pick.loci(),
            Self::OtherDocument
            | Self::NoFaces
            | Self::EveryFace
            | Self::JoinAngle
            | Self::Fans(..)
            | Self::EdgeEdit(..) => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use scx_brep::Located;
    use scx_num::budget::{Exhausted, Stopped};
    use scx_num::error::ErrorKind;

    use super::*;

    /// A surface that cannot be continued names its face; a spent budget and a stop stay what
    /// they are, so no caller takes them for a geometric answer.
    #[test]
    fn a_surface_not_continued_names_its_face_and_a_spent_budget_stays_one() {
        let face = FaceId::from_raw(4);
        let e = LocalError::extension(face, SurfaceError::SideNotAtFormEnd { at: 0.5, end: 1.0 });
        assert_eq!((e.kind(), e.loci()), (ErrorKind::Defect, face.loci()));
        assert!(e.to_string().contains("f4: "), "{e}");
        // one that declines the distance is no fault of the kernel's
        for cause in [
            SurfaceError::NotExact {
                workable: Some(0.5),
            },
            SurfaceError::NotReached { distance: 2.0 },
            SurfaceError::WeightVanishes { workable: None },
        ] {
            let e = LocalError::extension(face, cause);
            assert_eq!((e.kind(), e.loci()), (ErrorKind::Refused, face.loci()));
            assert!(e.to_string().contains("f4: "), "{e}");
        }
        let spent = SurfaceError::Exhausted(Exhausted { limit: 0 });
        let e = LocalError::extension(face, spent);
        assert_eq!(e.kind(), ErrorKind::Exhausted);
        let e = LocalError::extension(face, SurfaceError::Stopped);
        assert_eq!(e, LocalError::Stopped);
    }

    /// The same for a stop and a spent budget inside a procedural surface's fit; a fit that fails for its own
    /// reason is a defect.
    #[test]
    fn a_fits_stop_and_spent_budget_are_the_callers() {
        let fit = |e| SurfaceError::Procedural(ProceduralError::Fit(e));
        let face = FaceId::from_raw(4);
        let both = |e: ApproximateError| {
            [
                LocalError::from(fit(e)),
                LocalError::extension(face, fit(e)),
            ]
        };
        for e in both(ApproximateError::Stopped(Stopped)) {
            assert_eq!(e, LocalError::Stopped);
        }
        let spent = Exhausted { limit: 7 };
        for e in both(ApproximateError::Exhausted(spent)) {
            let own = LocalDefect::Surface(SurfaceError::Exhausted(spent));
            assert_eq!(e, LocalError::Defect(own));
            assert_eq!(e.kind(), ErrorKind::Exhausted);
        }
        for e in both(ApproximateError::RunsIn) {
            assert_eq!(e.kind(), ErrorKind::Defect, "{e:?}");
        }
    }

    /// The refusal of a net that does not go back comes with geometry promotion on too, so it speaks of the
    /// net and not of a setting.
    #[test]
    fn a_net_that_does_not_go_back_is_named_as_the_reason() {
        let faces = vec![FaceId::from_raw(4)];
        let says = MoveRefusal::PassesAsNet { faces }.to_string();
        let of_the_net = says.contains("can't be put back on the NURBS surface it came from");
        assert!(of_the_net && !says.contains("turned off"), "{says}");
    }

    /// A maker's stop and a full table keep their kinds in a local defect; its own fault is one.
    #[test]
    fn a_makers_stop_and_full_table_keep_their_kinds() {
        let kind = |e: MakeError| LocalError::from(LocalDefect::Make(e)).kind();
        let full = TableFull {
            kind: scx_brep::EntityKind::Face,
        };
        assert_eq!(kind(MakeError::Full(full)), ErrorKind::Exhausted);
        let stop = scx_num::budget::Stop::new();
        stop.set();
        let stopped = stop.check().map_err(MakeError::from).unwrap_err();
        assert_eq!(kind(stopped), ErrorKind::Cancelled);
        let fault = MakeError::Defect(scx_make::Defect::PlaneFrame);
        assert_eq!(kind(fault), ErrorKind::Defect);
    }
}
