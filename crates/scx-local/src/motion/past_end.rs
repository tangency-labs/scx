// Written for solidcorex. Apache-2.0.
//! What a moved face does past the end of a face beside it ([`PastEnd`]), and the options of a move.

use scx_brep::op::{Cx, WallsOn};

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

/// The choices of a move of faces. Either one alone converts into them, and [`MoveOptions::default`] is what the plain
/// functions do. More may be added.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub struct MoveOptions {
    /// What the top of a block does that is turned below the plate it stands on.
    pub at_plate: AtPlate,
    /// What a face does past the end of a face beside it.
    pub past_end: PastEnd,
    /// How a wall that stays goes on to a flat face moved away from it. It holds for every step of the move, whatever
    /// [`Settings::walls_on`](scx_brep::op::Settings::walls_on) says.
    pub walls_on: WallsOn,
}

impl MoveOptions {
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

    /// These, with walls that go on as `walls` says.
    #[must_use]
    pub const fn walls_on(mut self, walls: WallsOn) -> Self {
        self.walls_on = walls;
        self
    }

    /// Runs `f`, a move with these, with the walls in every step of it as [`Self::walls_on`] says.
    pub fn on_walls<R>(self, cx: &mut Cx<'_>, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
        cx.with_walls_on(self.walls_on, f)
    }
}

impl Default for MoveOptions {
    /// What [`move_faces`](crate::move_faces) does.
    fn default() -> Self {
        Self {
            at_plate: AtPlate::AsBefore,
            past_end: PastEnd::Stop,
            walls_on: WallsOn::AlongConic,
        }
    }
}

impl From<AtPlate> for MoveOptions {
    fn from(at_plate: AtPlate) -> Self {
        Self {
            at_plate,
            ..Self::default()
        }
    }
}

impl From<WallsOn> for MoveOptions {
    fn from(walls_on: WallsOn) -> Self {
        Self {
            walls_on,
            ..Self::default()
        }
    }
}

impl From<PastEnd> for MoveOptions {
    /// [`PastEnd::AsBefore`] alone is a feature saved before there was either choice: its walls go on straight
    /// ([`WallsOn::Straight`]).
    fn from(past_end: PastEnd) -> Self {
        let walls_on = match past_end {
            PastEnd::AsBefore => WallsOn::Straight,
            PastEnd::Stop | PastEnd::CutThrough => WallsOn::AlongConic,
        };
        Self {
            past_end,
            walls_on,
            ..Self::default()
        }
    }
}
