// Written for solidcorex. Apache-2.0.
//! Why [`crate::blend_full`] gives no body.

use core::fmt;

use scx_brep::{EdgeId, FaceId, Locus};
use scx_curve::CurveError;
use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_num::units::Length;

use crate::insert::InsertError;

/// Why [`crate::blend_full`] gives no body. A face is the asked body's.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FullError {
    /// The body was finished under another resolution than the context's document.
    OtherDocument,
    /// Nothing is asked.
    NoAsks,
    /// A side or the middle names no face.
    NoFaces,
    /// A face id is not in the body.
    NoFace {
        /// The face.
        face: FaceId,
    },
    /// One face is named for two of the three places of an ask.
    Twice {
        /// The face.
        face: FaceId,
    },
    /// Two asks name one face, and one of them replaces it.
    AskedTwice {
        /// The face.
        face: FaceId,
        /// The two asks, by their place in the call.
        asks: [usize; 2],
    },
    /// A face that does not have the body's material on exactly one side.
    NotSolid {
        /// The face.
        face: FaceId,
    },
    /// The three faces bound two solids that do not touch: the round joins faces of one.
    TwoSolids,
    /// The middle face ends, along the round, on another face than the wall named there: a
    /// chamfer or a round between the two, the side of a notch, a second piece of the wall.
    Between {
        /// The face.
        face: FaceId,
    },
    /// A wall does not border the middle face, and no one face lies between the two.
    Apart {
        /// The wall.
        face: FaceId,
    },
    /// A wall runs on from the middle face without an edge the round could take: the two turn
    /// by less than half a degree.
    Smooth {
        /// The wall.
        face: FaceId,
    },
    /// The middle face does not lie between the two walls: it reaches past the edge of one, or
    /// both border it along one line.
    NotBetween {
        /// The middle face.
        face: FaceId,
    },
    /// One wall falls away from the middle face and the other rises from it: no ball touches
    /// all three.
    Step,
    /// The middle face is too narrow: the ball is below the smallest a round builds, eight of
    /// the body's zones.
    TooNarrow {
        /// The radius of the ball.
        radius: Length,
    },
    /// The part stands so far from the origin that the rounding of its numbers is no longer small
    /// beside the resolution, and the two halves of a round between leaning walls need not fit.
    TooFar {
        /// What rounding can make of the middle face's width.
        rounding: Length,
    },
    /// The ball leaves a wall before it touches the middle face: the wall ends too near it.
    TooShort {
        /// The wall. Of a wall split into panels, one whose edge ends it too soon: where several do
        /// within a hundredth of the resolution of each other, the wider first, and `reaches` is
        /// the joined wall's limit, not promised to be this panel's own. Where other rounds asked
        /// leave too little of the wall, the panel at the middle of the line that is lost.
        face: FaceId,
        /// How much wall there is from the middle face on, or how much the other rounds asked
        /// leave of it, at its shortest.
        reaches: Length,
        /// How far from the middle face the ball touches it.
        needed: Length,
        /// The radius of the ball.
        radius: Length,
    },
    /// A part of the middle face is left beside the round: it runs on past the walls' edges.
    MiddleStays {
        /// The middle face.
        face: FaceId,
    },
    /// The walls run together but do not admit the straight, square-ended wedge construction.
    Wedge {
        /// The angle between the middle face's edges with the two walls, radians.
        angle: f64,
    },
    /// The walls of a ring do not bound a complete annulus with enough readable wall.
    Ring,
    /// A curved face outside the ring construction.
    NotFlat {
        /// The face.
        face: FaceId,
    },
    /// Several faces outside the supported cases of a split wall or middle.
    SeveralFaces {
        /// The first face past the one read.
        face: FaceId,
    },
    /// The contacts of a full round could not be followed.
    Trace(crate::full_trace::Failure),
    /// A curve's extent was not read.
    Curve(CurveError),
    /// How deep a curved edge of a wall lies under the round could not be told.
    Unread {
        /// The edge.
        edge: EdgeId,
    },
    /// The rounds along the middle face's edges were not built.
    Blend(Box<InsertError>),
    /// A face the blend made is of none of the edges asked.
    NotPlaced,
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The operation was stopped.
    Stopped,
}

impl FullError {
    /// What kind of failure.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::OtherDocument
            | Self::NoAsks
            | Self::NoFaces
            | Self::NoFace { .. }
            | Self::Twice { .. }
            | Self::AskedTwice { .. }
            | Self::NotSolid { .. }
            | Self::TwoSolids
            | Self::Between { .. }
            | Self::Apart { .. }
            | Self::Smooth { .. }
            | Self::NotBetween { .. }
            | Self::Step
            | Self::TooNarrow { .. }
            | Self::TooFar { .. }
            | Self::TooShort { .. }
            | Self::MiddleStays { .. } => ErrorKind::Refused,
            Self::Wedge { .. }
            | Self::Ring
            | Self::NotFlat { .. }
            | Self::SeveralFaces { .. }
            | Self::Unread { .. } => ErrorKind::Unsupported,
            Self::Trace(e) => e.kind(),
            Self::Curve(e) => e.kind(),
            Self::Blend(e) => e.kind(),
            Self::NotPlaced => ErrorKind::Defect,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// `e` as the refusal it is here: a spent budget and a stop are the operation's own.
    pub(super) const fn curve(e: CurveError) -> Self {
        match e {
            CurveError::Exhausted(x) => Self::Exhausted(x),
            CurveError::Stopped => Self::Stopped,
            e => Self::Curve(e),
        }
    }

    /// As [`Self::curve`], of the rounds along the edges.
    pub(super) fn blend(e: InsertError) -> Self {
        match e {
            InsertError::Exhausted(x) => Self::Exhausted(x),
            e if e.kind() == ErrorKind::Cancelled => Self::Stopped,
            e => Self::Blend(Box::new(e)),
        }
    }
}

impl From<Stopped> for FullError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

impl fmt::Display for FullError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OtherDocument => write!(f, "the body is under another document's resolution"),
            Self::NoAsks => write!(f, "no round is asked"),
            Self::NoFaces => write!(f, "a wall or the middle of the round names no face"),
            Self::NoFace { .. } => write!(f, "a face of the round is not in the body"),
            Self::Twice { .. } => {
                write!(f, "one face is named for two of the round's three places")
            }
            Self::AskedTwice { asks: [a, b], .. } => write!(
                f,
                "asks {a} and {b} name one face, and one of them replaces it"
            ),
            Self::NotSolid { .. } => write!(f, "a face of the round does not bound one solid"),
            Self::TwoSolids => write!(f, "the three faces are on solids that do not touch"),
            Self::Between { .. } => {
                write!(f, "another face lies between the middle face and a wall")
            }
            Self::Apart { .. } => write!(f, "a wall does not border the middle face"),
            Self::Smooth { .. } => write!(f, "a wall runs on smoothly from the middle face"),
            Self::NotBetween { .. } => {
                write!(f, "the middle face does not lie between the two walls")
            }
            Self::Step => write!(
                f,
                "one wall falls away from the middle face and the other rises from it: no ball \
                 touches all three"
            ),
            Self::TooNarrow { radius } => write!(
                f,
                "the middle face is too narrow: its round has a radius of {} mm",
                radius.mm()
            ),
            Self::TooFar { rounding } => write!(
                f,
                "the part is too far from the origin: rounding can change the middle face's width by {} mm",
                rounding.mm()
            ),
            Self::Unread { .. } => write!(
                f,
                "how deep a curved edge of a wall lies under the round is not read"
            ),
            Self::TooShort {
                reaches,
                needed,
                radius,
                ..
            } => write!(
                f,
                "a wall is too short for the ball of radius {} mm: it goes on {} mm from the \
                 middle face and the ball touches it at {} mm",
                radius.mm(),
                reaches.mm(),
                needed.mm()
            ),
            Self::MiddleStays { .. } => {
                write!(f, "a part of the middle face is left beside the round")
            }
            Self::Wedge { angle } => write!(
                f,
                "the walls run together by {} degrees outside the supported wedge construction",
                angle.to_degrees()
            ),
            Self::Ring => write!(f, "this ring does not admit a full circular roll"),
            Self::NotFlat { .. } => {
                write!(f, "this curved face does not admit a full round")
            }
            Self::SeveralFaces { .. } => {
                write!(
                    f,
                    "these faces do not form a supported split wall or middle"
                )
            }
            Self::Trace(e) => write!(f, "the full round could not be traced: {e}"),
            Self::Curve(e) => write!(f, "an edge's extent is not read: {e}"),
            Self::Blend(e) => write!(f, "the middle face's edges are not rounded: {e}"),
            Self::NotPlaced => write!(f, "a face made is of none of the edges asked"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "stopped"),
        }
    }
}

impl std::error::Error for FullError {}

impl scx_brep::Located for FullError {
    fn loci(&self) -> Vec<Locus> {
        match self {
            Self::NoFace { face }
            | Self::Twice { face }
            | Self::AskedTwice { face, .. }
            | Self::NotSolid { face }
            | Self::Between { face }
            | Self::Apart { face }
            | Self::Smooth { face }
            | Self::NotBetween { face }
            | Self::TooShort { face, .. }
            | Self::MiddleStays { face }
            | Self::NotFlat { face }
            | Self::SeveralFaces { face } => face.loci(),
            Self::Unread { edge } => edge.loci(),
            Self::Trace(e) => e.loci(),
            Self::Blend(e) => e.loci(),
            Self::OtherDocument
            | Self::NoAsks
            | Self::NoFaces
            | Self::TwoSolids
            | Self::Step
            | Self::TooNarrow { .. }
            | Self::TooFar { .. }
            | Self::Wedge { .. }
            | Self::Ring
            | Self::Curve(_)
            | Self::NotPlaced
            | Self::Exhausted(_)
            | Self::Stopped => Vec::new(),
        }
    }
}
