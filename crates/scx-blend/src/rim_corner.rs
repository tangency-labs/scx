// Written for solidcorex. Apache-2.0.
//! What an upright edge picked with the short edge at its top becomes (row `PF13349`, scx#4081).
//!
//! The rounds of a flat face's rim meet at a corner along a short curved edge, the seam, that goes on
//! from the upright edge of the two walls below. A round of both edges has two bodies:
//!
//! - **the ball**: it rolls up the upright between the walls and on along the seam between the two
//!   rounds, and comes out on the flat face at the point where the rim's corner is;
//! - **the rim after**: the upright is rounded as if the rim were sharp, and the rim's round goes about
//!   the new corner.
//!
//! [`RimCorner::Ball`] is the first wherever the ball fits. How large that is follows from the rounds
//! alone. With `r` the rounds' radius, `R` the ball's and `b` the angle of the rim's two edges on the
//! ball's side:
//!
//! - a ball inside the two rounds (a block's upright, a pocket's at its floor) fits up to `R = r`;
//! - a ball outside them (a pocket's upright at its rim, a post's at its foot) has its centre on an
//!   ellipse of half axes `(R + r) / s` along the bisector and `R + r` up, `s = sin(b / 2)`. At the
//!   angle `t` over the level of the rounds' axes the ellipse's radius of curvature is
//!   `(R + r) s (1 + sin^2(t) (1 / s^2 - 1))^(3 / 2)`, least at the lower end, and the ball's face folds
//!   over itself where that is less than `R`. Between upright walls `t` starts at 0, so the ball fits up
//!   to `r s / (1 - s)`: `r (1 + sqrt 2)` at a square corner. Between walls that lean away from the ball
//!   by `a` it starts at `a`, and more fits.

/// What a round of an upright edge and the short edge at its top is, where the rounds of a rim meet
/// there (module docs). One value per blend call.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum RimCorner {
    /// The rule before the choice: the ball or the rim after, by which corners are picked together and
    /// by the sizes. The rule of a design saved without the choice. Not one to offer.
    #[default]
    AsBefore,
    /// The ball rolls on along the short edge wherever it fits. Where it does not, the rim goes about the
    /// new corner after, and a warning names the largest ball that fits
    /// ([`WarningKind::RimBallTooLarge`](scx_brep::op::WarningKind::RimBallTooLarge)).
    Ball,
}

impl RimCorner {
    /// The stable code, to save with a feature.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::AsBefore => "as_before",
            Self::Ball => "ball",
        }
    }

    /// The rule of a saved [`Self::code`]; `None` for any other word.
    #[must_use]
    pub fn from_code(code: &str) -> Option<Self> {
        [Self::AsBefore, Self::Ball]
            .into_iter()
            .find(|s| s.code() == code)
    }
}
