// Written for solidcorex. Apache-2.0.
//! Why [`crate::blend_between`] gives no body.

use core::fmt;

use scx_bodyq::{BodyqDefect, BodyqError, ContactError};
use scx_boolean::BooleanError;
use scx_brep::{EdgeId, FaceId, Locus};
use scx_curve::CurveError;
use scx_local::LocalError;
use scx_make::MakeError;
use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::NetError;
use scx_surface::{PcurveFitError, Short};

use crate::InsertError;
use crate::region_writer::RegionError;

/// Why [`crate::blend_between`] gives no body. A face or edge is the asked body's.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BetweenError {
    /// The body was finished under another resolution than the context's document.
    OtherDocument,
    /// Nothing is asked.
    NoAsks,
    /// A side names no face.
    NoFaces,
    /// A face id is not in the body.
    NoFace {
        /// The face.
        face: FaceId,
    },
    /// The same face is on both sides.
    BothSides {
        /// The face.
        face: FaceId,
    },
    /// The two sides cross in an edge they share: [`crate::blend`] rounds it. An edge where they
    /// only touch is no such edge, nor is one beside a strip between two flat walls that stops
    /// before the round does.
    SharedEdge {
        /// The edge.
        edge: EdgeId,
    },
    /// A face that does not have the body's material on exactly one side.
    NotSolid {
        /// The face.
        face: FaceId,
    },
    /// The sides' faces bound two solids that do not touch: the round joins faces of one.
    TwoSolids,
    /// The size is not finite and above zero, or is below the smallest a round builds, eight
    /// of the body's zones.
    Size {
        /// The size.
        size: Length,
    },
    /// The point near the wanted round is not finite.
    Near,
    /// The point near the wanted round does not tell which side of the gap to round: it lies
    /// within the body's zone of the plane through both walls' axes, or through the one axis and
    /// square to the flat wall, or so far out that the stored numbers do not tell its side, or
    /// that the plane passes over it between the walls' ends where the axes lean by the little
    /// that passes for parallel.
    NearBoth {
        /// The point.
        at: Point3,
    },
    /// Two asks want one round at different sizes or with different sections.
    AskedTwice {
        /// The two asks, by their place in the call.
        asks: [usize; 2],
    },
    /// Only one of the two rounds that close the gap is asked, by a point near it: the
    /// filling would have no end on the other side.
    OtherSideOpen {
        /// The ask.
        ask: usize,
    },
    /// No ball touches both sides from outside, whatever its size: one wall stands within the
    /// other's outline, or behind the flat one.
    NoBall,
    /// Two sides of several faces are as near to each other at two places apart as at one, within the
    /// body's zone: which gap to fill the faces do not say.
    TwoGaps {
        /// The middle of each of the two gaps, half way up the first face named.
        at: [Point3; 2],
        /// How far apart the sides are there.
        gap: Length,
    },
    /// The walls stand over no common height, or a face of a flat wall has none across from it.
    Apart,
    /// The ball is too small to reach from one side to the other.
    TooSmall {
        /// The ask.
        ask: usize,
        /// The distance the ball must reach across.
        gap: Length,
        /// A radius for this ask that fills this gap, everything else as asked: it was tried in
        /// this body, after the gaps asked before it. A gap asked after it was not tried and can
        /// still be refused. `None` where none was found: no size stands clear of the other
        /// round, something is in the way, or the budget ran out first.
        fits: Option<Length>,
    },
    /// The ball touches both sides and rolls straight through the gap between them: the round
    /// in front and the one behind cross, and no material stays between them.
    RollsThrough {
        /// The asks of the round in front and of the one behind.
        asks: [usize; 2],
        /// The ask of the smaller ball, or of both.
        ask: usize,
        /// A radius for that ask that fills this gap, everything else as asked, as
        /// [`Self::TooSmall`] names one.
        fits: Option<Length>,
    },
    /// The two rounds of a varying ball stand less than eight of the body's zones apart, or
    /// cross, at this height, even if nowhere else. The least material a round leaves is
    /// missing there; the balls need not touch.
    RollsThroughAt {
        /// The ask.
        ask: usize,
        /// Axial distance of the centre from the start of the overlap.
        height: Length,
    },
    /// The law's starting vertex is missing or lies on neither end of the overlap.
    LawStart {
        /// The ask.
        ask: usize,
    },
    /// The varying ball was not proved to leave two separate, unfolded rounds
    /// through both end planes, including the extension needed to trim them.
    LawExtent,
    /// The ball is too large for these walls at the body's resolution: its round is flat to
    /// the zone, the rounds in front and behind meet again beyond the smaller wall, or
    /// the round of a ball larger than both walls is not fitted within what its proof allows.
    TooLarge {
        /// The ask.
        ask: usize,
    },
    /// The rounds in front and behind cross over the filling, and the ridge they leave there is
    /// not built: its crest does not fall in one line from each side to its lowest point, there is
    /// no room beside a side for the pieces it is made of, it has only just come up and is nearly
    /// flat, or its rounds are not proved.
    Ridge {
        /// The ask of the round in front.
        ask: usize,
        /// The lowest point of the ridge.
        at: Point3,
        /// A radius for this ask that fills the gap without one, everything else as asked, as
        /// [`Self::TooSmall`] names one: a smaller ball's rounds run smoothly into one, a larger
        /// one's stay apart.
        fits: Option<Length>,
    },
    /// The round only just reaches the plane at the filling's upper end, or only just passes it:
    /// what would stay between them is thinner than eight of the body's zones. Or two rounds end on
    /// it right under the place where they would meet, and turn too sharply there to be made.
    Grazes {
        /// The ask.
        ask: usize,
        /// The point of the round there.
        at: Point3,
    },
    /// An edge of a wall reaches into the part of it the filling covers, or parts the walls so
    /// that both stand over more than one stretch of height, as a groove round a boss does:
    /// the edge that ends the first stretch.
    WallCut {
        /// The edge.
        edge: EdgeId,
    },
    /// A wall goes on past an edge onto a face the side does not name.
    RunsOn {
        /// The edge.
        edge: EdgeId,
        /// The face beyond it.
        face: FaceId,
    },
    /// The filling reaches past the end of the flat face it ends on: a plate's end, a hole or a
    /// step under it, a bridge over only a part of it.
    NoFloor {
        /// A face at that end.
        face: FaceId,
    },
    /// Another face of the body reaches into the filling, or a face between two flat walls does
    /// not run along the round, from the one end of it to the other.
    InTheWay {
        /// The face.
        face: FaceId,
    },
    /// The filling reaches into the one of an earlier ask of this call.
    FillsMeet {
        /// The later ask.
        ask: usize,
    },
    /// A side that is neither a boss wall nor a flat wall that goes with one: another surface
    /// than a cylinder, a cone or a plane, a cylinder or cone with the material outside (a bore),
    /// a plane square to the other side's axis, one beside a flat wall whose plane does not cross
    /// its own, or a cone in a side of several faces or beside one.
    Wall {
        /// The face.
        face: FaceId,
    },
    /// The faces of one side neither lie on one cylinder, cone or plane nor run smoothly into each
    /// other along one axis, as those of a side with a sharp corner in it or two parts of it that
    /// do not meet.
    SeveralWalls {
        /// The first face off the surface of the side's first, or one that does not run into the
        /// most of them.
        face: FaceId,
    },
    /// The two walls' axes are not parallel.
    AxesLean {
        /// The angle between them, radians.
        angle: f64,
    },
    /// The walls cross and share no edge there; or they touch, and part from each other so slowly
    /// that at the body's resolution they are one as far as this ball's contacts.
    WallsCross,
    /// A wall ends, across the gap, on a face whose surface does not close the gap: it spreads
    /// from the wall, covers one wall alone, or crosses in the gap the one the other wall ends
    /// on.
    EndNotSquare {
        /// The wall's edge there.
        edge: EdgeId,
        /// The face across it.
        face: FaceId,
    },
    /// A size or combination of sizes these walls do not take: a chamfer's setbacks, which run from
    /// an edge the walls do not have, or a chord's width as a law or between other walls than two
    /// straight bosses or one and a flat wall.
    SizeKind {
        /// The ask.
        ask: usize,
    },
    /// Another section than a circle for a radius law or between other walls than two straight
    /// bosses or one and a flat wall; or, between those, a lead-in, which touches its circle
    /// between flat walls only, or a conic or smooth section that is not found for this ball or is
    /// not told from its chord at the body's resolution.
    Section {
        /// The ask.
        ask: usize,
    },
    /// A curve's extent was not read.
    Curve(CurveError),
    /// The filling was not made.
    Make(MakeError),
    /// The filling was not united with the body.
    Union(Box<BooleanError>),
    /// Where the walls touch, how near another face lies behind one of them is not read.
    Clearance(BodyqError),
    /// The faces between two flat walls were not deleted.
    Sharp(Box<LocalError>),
    /// The edge two flat walls run on to was not rounded.
    Round(Box<InsertError>),
    /// The net of a round between walls was not made.
    Net(Box<NetError>),
    /// An edge of a round between walls was not laid onto one of its faces.
    Edge(Box<PcurveFitError>),
    /// The filling between walls did not close.
    Filling(Box<RegionError>),
    /// Refinement did not prove the contact along the whole spline wall.
    Contact {
        /// The supporting face.
        face: FaceId,
        /// The greatest separation allowed.
        limit: Length,
    },
    /// A round's definition was not made.
    Definition,
    /// The union did not leave each round as one face, or left a wall of the filling.
    NotPlaced,
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The operation was stopped.
    Stopped,
}

impl BetweenError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::OtherDocument
            | Self::NoAsks
            | Self::NoFaces
            | Self::NoFace { .. }
            | Self::BothSides { .. }
            | Self::SharedEdge { .. }
            | Self::NotSolid { .. }
            | Self::TwoSolids
            | Self::Size { .. }
            | Self::Near
            | Self::NearBoth { .. }
            | Self::AskedTwice { .. }
            | Self::OtherSideOpen { .. }
            | Self::NoBall
            | Self::TwoGaps { .. }
            | Self::Apart
            | Self::TooSmall { .. }
            | Self::RollsThrough { .. }
            | Self::RollsThroughAt { .. }
            | Self::LawStart { .. }
            | Self::TooLarge { .. }
            | Self::Grazes { .. }
            | Self::RunsOn { .. }
            | Self::NoFloor { .. }
            | Self::Contact { .. }
            | Self::InTheWay { .. }
            | Self::FillsMeet { .. } => ErrorKind::Refused,
            Self::WallCut { .. }
            | Self::Ridge { .. }
            | Self::Wall { .. }
            | Self::SeveralWalls { .. }
            | Self::AxesLean { .. }
            | Self::WallsCross
            | Self::EndNotSquare { .. }
            | Self::LawExtent
            | Self::SizeKind { .. }
            | Self::Section { .. } => ErrorKind::Unsupported,
            Self::Curve(e) => e.kind(),
            Self::Make(e) => e.kind(),
            Self::Union(e) => e.kind(),
            Self::Clearance(e) => e.kind(),
            Self::Sharp(e) => e.kind(),
            Self::Round(e) => e.kind(),
            Self::Net(e) => e.kind(),
            Self::Edge(e) => e.kind(),
            Self::Filling(e) => e.kind(),
            Self::Definition | Self::NotPlaced => ErrorKind::Defect,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// `e` as the refusal it is here: a spent budget and a stop are the operation's own.
    pub(super) fn curve(e: CurveError) -> Self {
        match e {
            CurveError::Exhausted(x) => Self::Exhausted(x),
            e if e.kind() == ErrorKind::Cancelled => Self::Stopped,
            e => Self::Curve(e),
        }
    }

    /// As [`Self::curve`], for the making of the filling: also a stop met in one of its curves
    /// or surfaces.
    pub(super) fn make(e: MakeError) -> Self {
        if e.kind() == ErrorKind::Cancelled {
            Self::Stopped
        } else {
            Self::Make(e)
        }
    }

    /// Why the search from the wall `face` is of to what lies behind it told no distance.
    pub(super) fn clearance(e: &ContactError, face: FaceId) -> Self {
        Self::contact(e, face)
    }

    /// As [`Self::clearance`], for a search from a curve as well.
    pub(super) fn contact<R>(e: &ContactError<R>, face: FaceId) -> Self {
        match e {
            ContactError::Short { why, .. } => match why {
                Short::Exhausted(x) => Self::Exhausted(*x),
                Short::Stopped => Self::Stopped,
                _ => Self::Clearance(BodyqError::Defect(BodyqDefect::Surface { face })),
            },
            ContactError::Query(e) if e.kind() == ErrorKind::Cancelled => Self::Stopped,
            ContactError::Query(e) => Self::Clearance(*e),
        }
    }

    /// As [`Self::curve`], for the faces between two flat walls.
    pub(super) fn sharp(e: LocalError) -> Self {
        if e.kind() == ErrorKind::Cancelled {
            Self::Stopped
        } else {
            Self::Sharp(Box::new(e))
        }
    }

    /// As [`Self::curve`], for the edge two flat walls run on to.
    pub(super) fn round(e: InsertError) -> Self {
        match e {
            InsertError::Exhausted(x) => Self::Exhausted(x),
            e if e.kind() == ErrorKind::Cancelled => Self::Stopped,
            e => Self::Round(Box::new(e)),
        }
    }

    /// As [`Self::curve`], for the net of a round between walls.
    pub(super) fn net(e: NetError) -> Self {
        if e.kind() == ErrorKind::Cancelled {
            Self::Stopped
        } else {
            Self::Net(Box::new(e))
        }
    }

    /// A refusal that names a radius, with `size` as the one that fits.
    pub(super) fn with_fit(mut self, size: Option<Length>) -> Self {
        if let Self::TooSmall { fits, .. }
        | Self::RollsThrough { fits, .. }
        | Self::Ridge { fits, .. } = &mut self
        {
            *fits = size;
        }
        self
    }
}

impl From<Stopped> for BetweenError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

impl fmt::Display for BetweenError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OtherDocument => write!(f, "the body is under another document's resolution"),
            Self::NoAsks => write!(f, "no round is asked"),
            Self::NoFaces => write!(f, "a side of the round names no face"),
            Self::NoFace { .. } => write!(f, "a face of the round's sides is not in the body"),
            Self::BothSides { .. } => write!(f, "one face is on both sides of the round"),
            Self::SharedEdge { .. } => write!(
                f,
                "the two sides cross in an edge: round that edge instead of the space between them"
            ),
            Self::NotSolid { .. } => {
                write!(f, "a face of the round's sides does not bound one solid")
            }
            Self::TwoSolids => write!(f, "the two sides are on solids that do not touch"),
            Self::Size { size } => write!(
                f,
                "a radius of {} mm is not finite, not above zero or too small to build",
                size.mm()
            ),
            Self::Near => write!(f, "the point near the round is not finite"),
            Self::NearBoth { .. } => {
                write!(f, "the point does not tell which side of the gap to round")
            }
            Self::AskedTwice { asks: [a, b] } => {
                write!(
                    f,
                    "asks {a} and {b} want one round at two sizes or sections"
                )
            }
            Self::OtherSideOpen { .. } => write!(
                f,
                "only the round on one side of the gap is asked: the filling has no end on the \
                 other side"
            ),
            Self::NoBall => write!(f, "no ball of any size touches both sides"),
            Self::TwoGaps { at: [p, q], gap } => write!(
                f,
                "the two sides are {} mm apart at two places, ({}, {}, {}) and ({}, {}, {}): \
                 which gap to fill is not told",
                gap.mm(),
                p.x,
                p.y,
                p.z,
                q.x,
                q.y,
                q.z
            ),
            Self::Apart => write!(f, "the two sides stand over no common height"),
            Self::TooSmall { gap, fits, .. } => {
                let gap = gap.mm();
                write!(f, "the ball does not reach across the gap of {gap} mm")?;
                fits.map_or(Ok(()), |r| {
                    write!(f, "; a radius of {} mm fills this gap", r.mm())
                })
            }
            Self::LawExtent => write!(
                f,
                "the radius law does not give two proved, separate rounds through both ends"
            ),
            Self::LawStart { ask } => write!(
                f,
                "ask {ask} needs a starting vertex at one end of the common height"
            ),
            Self::RollsThroughAt { ask, height } => write!(
                f,
                "the rounds of ask {ask} leave less than the required material between them at \
                 height {} mm",
                height.mm()
            ),
            Self::RollsThrough { asks, ask, fits } => {
                write!(
                    f,
                    "the ball rolls through the gap and leaves no material in it"
                )?;
                match fits {
                    None => Ok(()),
                    Some(r) if asks[0] == asks[1] => {
                        write!(f, "; a radius of {} mm fills this gap", r.mm())
                    }
                    Some(r) => write!(f, "; ask {ask} fills this gap at a radius of {} mm", r.mm()),
                }
            }
            Self::TooLarge { .. } => write!(
                f,
                "the ball is too large for these sides at the body's resolution"
            ),
            Self::Ridge { fits, .. } => {
                write!(
                    f,
                    "the rounds in front and behind cross over the gap, and the ridge they leave \
                     there is not built"
                )?;
                fits.map_or(Ok(()), |r| {
                    write!(f, "; a radius of {} mm fills this gap", r.mm())
                })
            }
            Self::Grazes { .. } => write!(
                f,
                "the round only just reaches the end of the sides: change the radius a little"
            ),
            Self::WallCut { .. } => {
                write!(f, "an edge parts a side where the filling would lie on it")
            }
            Self::RunsOn { .. } => write!(
                f,
                "a side goes on past an edge onto a face that is not named with it"
            ),
            Self::NoFloor { .. } => write!(
                f,
                "the filling reaches past the end of the flat face it ends on"
            ),
            Self::InTheWay { .. } => write!(f, "another face of the body is in the way"),
            Self::FillsMeet { .. } => {
                write!(f, "the filling reaches into the one of an earlier ask")
            }
            Self::Contact { limit, .. } => write!(
                f,
                "refinement did not prove contact on the spline wall within {} mm along the whole round",
                limit.mm()
            ),
            Self::Wall { .. } => write!(
                f,
                "a side is neither the round wall of a boss nor a flat wall beside one, and a side \
                 of several faces goes with straight walls only"
            ),
            Self::SeveralWalls { .. } => {
                write!(
                    f,
                    "the faces of one side neither lie on one cylinder, cone or plane nor run \
                     smoothly into each other"
                )
            }
            Self::AxesLean { angle } => write!(
                f,
                "the axes of the two sides lean {} degrees to each other",
                angle.to_degrees()
            ),
            Self::WallsCross => write!(
                f,
                "the two sides cross, or lie on each other as far as the ball reaches"
            ),
            Self::EndNotSquare { .. } => write!(
                f,
                "a side ends, across the gap, on a face whose surface does not close the gap"
            ),
            Self::SizeKind { .. } => {
                write!(
                    f,
                    "these sides need a radius, a chord's width beside a straight boss, or one rolling \
                     radius law for both rounds between cylindrical bosses"
                )
            }
            Self::Section { .. } => {
                write!(
                    f,
                    "a round between these faces is not built with this section for this ball"
                )
            }
            Self::Curve(_) => write!(f, "an edge's extent is not read"),
            Self::Make(_) => write!(f, "the filling is not made"),
            Self::Union(_) => write!(f, "the filling is not united with the body"),
            Self::Sharp(_) => write!(f, "the faces between two flat walls are not taken out"),
            Self::Round(_) => write!(f, "the edge two flat walls run on to is not rounded"),
            Self::Net(_) => write!(f, "a round between walls is not fitted"),
            Self::Edge(_) => write!(f, "an edge of a round is not laid onto its face"),
            Self::Filling(_) => write!(f, "the filling does not close"),
            Self::Clearance(_) => write!(f, "how thick a side is where the two touch is not read"),
            Self::Definition => write!(f, "a round's definition is not made"),
            Self::NotPlaced => write!(f, "the union does not leave each round as one face"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "stopped"),
        }
    }
}

impl std::error::Error for BetweenError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Curve(e) => Some(e),
            Self::Make(e) => Some(e),
            Self::Union(e) => Some(&**e),
            Self::Clearance(e) => Some(e),
            Self::Sharp(e) => Some(&**e),
            Self::Round(e) => Some(&**e),
            Self::Net(e) => Some(&**e),
            Self::Edge(e) => Some(&**e),
            Self::Filling(e) => Some(&**e),
            _ => None,
        }
    }
}

impl scx_brep::Located for BetweenError {
    fn loci(&self) -> Vec<Locus> {
        match self {
            Self::NoFace { face }
            | Self::BothSides { face }
            | Self::NotSolid { face }
            | Self::NoFloor { face }
            | Self::InTheWay { face }
            | Self::Contact { face, .. }
            | Self::Wall { face }
            | Self::SeveralWalls { face } => face.loci(),
            Self::SharedEdge { edge } | Self::WallCut { edge } => edge.loci(),
            Self::RunsOn { edge, face } | Self::EndNotSquare { edge, face } => {
                [edge.loci(), face.loci()].concat()
            }
            Self::NearBoth { at } | Self::Ridge { at, .. } | Self::Grazes { at, .. } => at.loci(),
            Self::TwoGaps { at: [p, q], .. } => [p.loci(), q.loci()].concat(),
            Self::Filling(e) => e.loci(),
            Self::Make(e) => e.loci(),
            Self::Union(e) => e.loci(),
            Self::Clearance(e) => e.loci(),
            Self::Sharp(e) => e.loci(),
            Self::Round(e) => e.loci(),
            Self::OtherDocument
            | Self::NoAsks
            | Self::NoFaces
            | Self::TwoSolids
            | Self::Size { .. }
            | Self::Near
            | Self::AskedTwice { .. }
            | Self::OtherSideOpen { .. }
            | Self::NoBall
            | Self::Apart
            | Self::TooSmall { .. }
            | Self::RollsThrough { .. }
            | Self::RollsThroughAt { .. }
            | Self::LawStart { .. }
            | Self::TooLarge { .. }
            | Self::FillsMeet { .. }
            | Self::AxesLean { .. }
            | Self::WallsCross
            | Self::LawExtent
            | Self::SizeKind { .. }
            | Self::Section { .. }
            | Self::Curve(_)
            | Self::Net(_)
            | Self::Edge(_)
            | Self::Definition
            | Self::NotPlaced
            | Self::Exhausted(_)
            | Self::Stopped => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A stop stays a stop when a curve of the filling met it, and a spent budget keeps its kind.
    #[test]
    fn a_stop_inside_another_error_is_a_stop() {
        let within = |e| MakeError::Defect(scx_make::Defect::Curve(e));
        assert_eq!(
            BetweenError::make(within(CurveError::Stopped)),
            BetweenError::Stopped
        );
        assert_eq!(
            BetweenError::make(MakeError::Stopped(Stopped)),
            BetweenError::Stopped
        );
        assert_eq!(
            BetweenError::curve(CurveError::Stopped),
            BetweenError::Stopped
        );
        let spent = within(CurveError::Exhausted(Exhausted { limit: 7 }));
        assert_eq!(BetweenError::make(spent).kind(), ErrorKind::Exhausted);
    }
}
