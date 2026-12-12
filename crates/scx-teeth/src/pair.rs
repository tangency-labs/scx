// Derived from solidcore `solidcore/crates/solidcore/src/teeth/pair.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none at the pin; its first module-doc paragraph, verbatim): A shaft and its
// hub as a pair, and the check that they fit.
// Changes: a `Part` holds a `Body` (the outline's exact pieces) where the pin held an outline of
// points; the gap of a placement is the certified [`Gap`] of `mesh::gap` and `through` keeps the
// nearest of them. The `reach`, `MAX_STEPS`, `MAX_LENGTH` and `MOST_TURNING_WORK` caps are gone:
// the aim is the caller's and the work is a `Budget`. `Gaps::most` (the largest of the steps'
// nearest gaps) is dropped: no caller read it.
//! A shaft and its hub as a pair, and the check that they fit.
//!
//! A shaft and its hub end in a [`Pair`]: the two parts, where their axes are, and how the
//! second part moves when the first turns. [`Pair::through`] turns the pair and measures the
//! gap at every step, as a fitter turns a hub on its shaft to feel how it sits.

use core::f64::consts::TAU;

use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;

use crate::error::{Quantity, TeethError, above, within};
use crate::mesh::{Body, Gap, Material, gap};
use crate::outline::Outline;

/// One part of a pair.
#[derive(Clone, Debug)]
pub struct Part {
    /// Its pieces about its own axis.
    pub body: Body,
    /// Where its axis is.
    pub axis: Point2,
}

impl Part {
    /// A part from an outline, its material on the side `material` says, its axis at the
    /// origin.
    #[must_use]
    pub fn new(outline: &Outline, material: Material) -> Self {
        Self {
            body: Body::of_outline(outline, material),
            axis: Point2::new(0.0, 0.0),
        }
    }
}

/// How the second part of a pair moves when the first turns about its axis.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Motion {
    /// It turns about its own axis, `ratio` times as far as the first: 1 for parts that turn as
    /// one (a shaft in its hub), another number for a part that turns at another rate
    /// (negative for the opposite sense).
    Turning {
        /// The second part's turn for one radian of the first.
        ratio: f64,
    },
}

/// A shaft and its hub, or any two parts that turn together.
#[derive(Clone, Debug)]
pub struct Pair {
    /// The part that is turned.
    pub first: Part,
    /// The part that follows.
    pub second: Part,
    /// How the second follows.
    pub motion: Motion,
    /// Where the second part stands when the first has not turned: its angle in radians.
    pub second_start: f64,
    /// The turn of the first part after which the pair looks the same again, in radians (one
    /// pitch; a whole turn for a master spline).
    pub cycle: f64,
}

/// The nearest gap found while a pair was turned.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gaps {
    /// The nearest gap of all steps ([`Gap::nearer`]).
    pub least: Gap,
    /// The turn of the first part at which it was found.
    pub least_at: f64,
}

impl Pair {
    /// A shaft and its hub on one axis, turning as one, the hub at its centred place; a cycle
    /// of one pitch.
    #[must_use]
    pub fn shaft_and_hub(shaft: &Outline, hub: &Outline) -> Self {
        Self {
            first: Part::new(shaft, Material::Inside),
            second: Part::new(hub, Material::Outside),
            motion: Motion::Turning { ratio: 1.0 },
            second_start: 0.0,
            cycle: TAU / f64::from(shaft.teeth()),
        }
    }

    /// The angle and the place of the second part's axis when the first part is turned by
    /// `turn`.
    #[must_use]
    pub fn second_at(&self, turn: f64) -> (f64, Point2) {
        match self.motion {
            Motion::Turning { ratio } => (self.second_start + ratio * turn, self.second.axis),
        }
    }

    /// The certified gap between the two parts when the first is turned by `turn`, to `aim`.
    ///
    /// # Errors
    /// As [`gap`], and an out of range `turn` or a part placed where there is no number.
    pub fn gap_at(
        &self,
        turn: f64,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Gap, TeethError> {
        let turn = within(Quantity::Turn, turn, -1e6, 1e6)?;
        let (angle, axis) = self.second_at(turn);
        gap(
            &self.first.body.placed(turn, self.first.axis)?,
            &self.second.body.placed(angle, axis)?,
            aim,
            budget,
            stop,
        )
    }

    /// The certified gap with the second part turned by `extra` more than it stands (its
    /// start), the first not turned: the hub turned on its shaft.
    ///
    /// # Errors
    /// As [`Pair::gap_at`].
    pub fn gap_with_hub_turned(
        &self,
        extra: f64,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Gap, TeethError> {
        let extra = within(Quantity::Turn, extra, -1e6, 1e6)?;
        gap(
            &self.first.body.placed(0.0, self.first.axis)?,
            &self
                .second
                .body
                .placed(self.second_start + extra, self.second.axis)?,
            aim,
            budget,
            stop,
        )
    }

    /// The nearest gap while the first part is turned from `from` to `to` in `steps` equal
    /// steps (the end itself is not visited), each to `aim`.
    ///
    /// # Errors
    /// As [`Pair::gap_at`]; `steps` of 0.
    pub fn through(
        &self,
        from: f64,
        to: f64,
        steps: u32,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Gaps, TeethError> {
        above(Quantity::Steps, f64::from(steps), 0.0, f64::from(u32::MAX))?;
        let mut least: Option<Gaps> = None;
        for i in 0..steps {
            let turn = from + (to - from) * f64::from(i) / f64::from(steps);
            let found = self.gap_at(turn, aim, budget, stop)?;
            least = Some(match least {
                Some(l) if l.least.nearer(found) == l.least => l,
                _ => Gaps {
                    least: found,
                    least_at: turn,
                },
            });
        }
        least.ok_or_else(|| {
            crate::error::out_of_range(Quantity::Steps, 0.0, 0.0, f64::from(u32::MAX))
        })
    }

    /// The gaps through one cycle of the pair, in `steps` equal steps.
    ///
    /// # Errors
    /// As [`Pair::through`].
    pub fn through_a_cycle(
        &self,
        steps: u32,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Gaps, TeethError> {
        let cycle = if self.cycle.is_finite() && self.cycle != 0.0 {
            self.cycle
        } else {
            TAU
        };
        self.through(0.0, cycle, steps, aim, budget, stop)
    }
}
