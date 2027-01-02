// Written for solidcorex. Apache-2.0.
//! What a moved face does past the end of a face beside it ([`PastEnd`]), and the options of a move.

use super::AtPlate;

/// What a moved flat face does where it goes past the end of a face beside it (rows `PF12145` and
/// `PF13035`, Brett's D211).
///
/// The face goes the whole way it was asked to go in each of these. They tell how far it reaches sideways: a pocket's wall
/// moved out under a roof that rises past a valley can end at the plane of the flat roof it was in, or go on up to the
/// roof that is there now. A feature saves the choice with it. One saved before there was a choice holds
/// [`PastEnd::AsBefore`].
///
/// This is not the choice "Stop flush" for a lip (Brett's D188). There the moved face goes on past the end of
/// its neighbour in the open, and stopping flush would cut it off level with the next face. [`PastEnd::Stop`] keeps such
/// a lip and says so.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum PastEnd {
    /// The moved face reaches as far as the planes of the faces beside it that it draws back along. What lies past the end
    /// of one stays as it is, and [`WarningKind::StoppedAtEnd`](scx_brep::op::WarningKind::StoppedAtEnd) names it.
    ///
    /// Only such a face has an end here. One that gets longer as the moved face goes has none: a wall that goes out under a
    /// roof takes the roof along, past a fold of it too, and no gap is left under the roof's next part.
    #[default]
    Stop,
    /// The moved face goes on past the end to the next face there, and no further. Refused by name where that is not
    /// built ([`MoveRefusal::PastFold`](super::MoveRefusal::PastFold)): never made as [`PastEnd::Stop`] in its place.
    CutThrough,
    /// What came out before there was a choice, kept for saved work: one or the other, by the kind of the body and
    /// the call. Never offer it for a new feature.
    AsBefore,
}

impl PastEnd {
    /// The choices a user is given.
    pub const OFFERED: [Self; 2] = [Self::Stop, Self::CutThrough];

    /// The stable code, to save with a feature.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::Stop => "stop",
            Self::CutThrough => "cut_through",
            Self::AsBefore => "as_before",
        }
    }

    /// The choice of a saved feature, by its [`Self::code`]; `None` for any other word. One that has no code was saved before there was
    /// a choice: [`PastEnd::AsBefore`], never the default, which is [`PastEnd::Stop`].
    #[must_use]
    pub fn from_code(code: Option<&str>) -> Option<Self> {
        let Some(code) = code else {
            return Some(Self::AsBefore);
        };
        [Self::Stop, Self::CutThrough, Self::AsBefore]
            .into_iter()
            .find(|a| a.code() == code)
    }
}

/// What becomes of a chamfer beside a moved face (row `PF13486`, Brett's D214 and D216).
///
/// A chamfer is known by its shape alone ([`scx_bodyq::chamfer_shape`]): a narrow strip between two faces that would meet
/// in a sharp edge, whoever made it. A face that was drawn with that shape on purpose counts as one. A feature saves
/// the choice with it. One saved before there was a choice holds [`MovedChamfers::KeepPlane`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum MovedChamfers {
    /// The strip goes along and keeps its two setbacks, as a round keeps its radius. One whose shape is unclear stays
    /// in its plane, and [`WarningKind::StripKeptPlane`](scx_brep::op::WarningKind::StripKeptPlane) says so. One that
    /// can't be made again is refused by name ([`MoveRefusal::ChamferSize`](super::MoveRefusal::ChamferSize)):
    /// it is never left in its plane instead.
    #[default]
    KeepSize,
    /// A flat or conical strip stays where it is, and gets wider or narrower, as it did before there was a choice.
    ///
    /// **It has no effect on a chain of chamfers that is stored as blends**, as one round a leaning corner is: Move Face
    /// (`scx_offset::direct`) makes such a chain again at its size whatever is chosen here.
    KeepPlane,
}

impl MovedChamfers {
    /// The choices a user is given.
    pub const OFFERED: [Self; 2] = [Self::KeepSize, Self::KeepPlane];

    /// The stable code, to save with a feature.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::KeepSize => "keep_size",
            Self::KeepPlane => "keep_plane",
        }
    }

    /// The choice of a saved feature, by its [`Self::code`]; `None` for any other word. One that has no code was
    /// saved before there was a choice: [`MovedChamfers::KeepPlane`], never the default.
    #[must_use]
    pub fn from_code(code: Option<&str>) -> Option<Self> {
        let Some(code) = code else {
            return Some(Self::KeepPlane);
        };
        Self::OFFERED.into_iter().find(|a| a.code() == code)
    }
}

/// The choices of a move of faces. Any one alone converts into them (one of the two
/// older ones leaves chamfers in their planes), and [`MoveOptions::default`] is what the plain
/// functions do. More may be added.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub struct MoveOptions {
    /// What the top of a block does that is turned below the plate it stands on.
    pub at_plate: AtPlate,
    /// What a face does past the end of a face beside it.
    pub past_end: PastEnd,
    /// What becomes of a chamfer beside a moved face.
    pub chamfers: MovedChamfers,
}

impl MoveOptions {
    /// What a move saved before there was any choice did. A saved choice goes on top of it.
    #[must_use]
    pub const fn as_saved() -> Self {
        Self {
            at_plate: AtPlate::AsBefore,
            past_end: PastEnd::AsBefore,
            chamfers: MovedChamfers::KeepPlane,
        }
    }

    /// These, with the choice `chamfers`.
    #[must_use]
    pub const fn chamfers(mut self, chamfers: MovedChamfers) -> Self {
        self.chamfers = chamfers;
        self
    }

    /// These, with the choice at a plate `at`.
    #[must_use]
    pub const fn at_plate(mut self, at: AtPlate) -> Self {
        self.at_plate = at;
        self
    }

    /// These, with the choice past an end `past`.
    #[must_use]
    pub const fn past_end(mut self, past: PastEnd) -> Self {
        self.past_end = past;
        self
    }
}

impl Default for MoveOptions {
    /// What [`move_faces`](crate::move_faces) does.
    fn default() -> Self {
        Self {
            at_plate: AtPlate::AsBefore,
            past_end: PastEnd::Stop,
            chamfers: MovedChamfers::KeepSize,
        }
    }
}

impl From<AtPlate> for MoveOptions {
    /// Who names this choice alone has no word on chamfers: they stay in their planes, as before there was one.
    fn from(at_plate: AtPlate) -> Self {
        Self::default()
            .at_plate(at_plate)
            .chamfers(MovedChamfers::KeepPlane)
    }
}

impl From<PastEnd> for MoveOptions {
    /// Who names this choice alone has no word on chamfers: they stay in their planes, as before there was one. For a new
    /// move, put it on top of [`MoveOptions::default`].
    fn from(past_end: PastEnd) -> Self {
        Self::as_saved().past_end(past_end)
    }
}

impl From<MovedChamfers> for MoveOptions {
    fn from(chamfers: MovedChamfers) -> Self {
        Self::default().chamfers(chamfers)
    }
}
