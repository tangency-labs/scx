// Written for solidcorex. Apache-2.0.
//! Where a chain of placements ends, how much each number in it moves that end, and the range the
//! end is proved to stay in while the numbers vary: a tolerance chain, in the plane or in space
//! (SolidCraft's `cad_geom::placement_chain`, issue 522).
//!
//! | SolidCraft (`cad_geom::placement_chain`) | here |
//! |---|---|
//! | `Link::Fixed(Rigid3)`, axes as `UnitVec3` | [`Link::Fixed`] of an [`Affine`], refused when it is not rigid; axes of any length but zero |
//! | `Measure::{Along, Distance}` | the same, and [`Measure::Angle`] and [`Measure::AxisOffset`] |
//! | `Search { gap, work }`, at most 1,000,000 steps | a gap, a [`Budget`] and a [`Stop`] |
//! | `Extreme { bound, reached, at }` | [`Extreme`], its [`Reached`] left out where no point was read |
//! | `Verdict::{Within, Outside, Undecided}` | [`Verdict`] |
//!
//! A [`Chain`] is a run of [`Link`]s, each given in the frame the link before it leaves, the first
//! in the chain's start frame. A shift or a turn takes its amount from a numbered input, and
//! several links may share one. Lengths are in mm and angles in radians, so a turn's effect on a
//! length is in mm per radian. A planar chain is one whose shifts lie in a plane and whose turns
//! are about its normal; it needs no code of its own.
//!
//! **What is exact.** The result is one number read at the chain's end ([`Measure`]). It is
//! computed in [`Ivl`], whose every operation rounds outward, so each interval returned holds the
//! exact result for the numbers given. An axis stands for the exact unit vector along the vector
//! given, and a fixed placement for the rigid motion nearest to its rounded entries.
//!
//! **The range** is found by dividing the box of inputs (branch and bound). On each part an input
//! whose effect keeps one sign is set to the end that is extreme. What is left is bounded by the
//! smaller of the result's own enclosure and its mean value form `f(m) + f'(X) (X - m)`, so an
//! extreme inside a tolerance is found as well as one at its ends. A distance, an angle and an
//! offset have no derivative where they are 0 (an angle also at a half turn). Every slope they have
//! round such a point is held there instead, which is all that the mean value form and the test for
//! one sign need.
//!
//! A motion of the start and the end together changes no result, so the result is read in the frame
//! of every link and lies in all it is read to be there. A wide turn far up the chain then does not
//! widen the effects of the links below it, and a turn about the start has no effect on a distance.
//!
//! **Where the search is slow.** An extreme taken along a whole curve of inputs is divided along all
//! of it: two turns about one axis with nothing between them, of which only the difference counts,
//! or two that share an input and undo each other. Such a range may stay open by more than the gap
//! asked for when the budget runs out, or when a search has [`MAX_PARTS`] parts to divide, which it
//! reaches with any budget. It holds the result all the same.
//!
//! **Long chains.** The box that encloses a turned box is wider than it, by up to √2 in the plane
//! and √3 in space. So the widths grow by a factor with every turn that is not a quarter turn about
//! an axis of the frame, also where the inputs do not vary. With 40 turns about slanting axes, each
//! followed by a shift of 10 mm, a result is read to `1e-8` mm and an effect to `1e-4` mm per
//! radian; with 60 to `1e-6` and 1, and with 120 an effect's interval says nothing. Every interval
//! holds what it encloses all the same.
//!
//! **Work.** Reading the chain once charges one unit a link and one for the measure, and the
//! [`Stop`] is asked after each charge. The first reading, over the whole box, bounds both ends; a
//! part then takes at most three. The searches for the lowest and the highest result divide a part
//! each in turn, so neither starves the other. A budget that runs out is no error: the range proved
//! by then is returned, and a verdict it leaves open is [`Verdict::Undecided`]. A set [`Stop`] ends
//! the search with [`ChainError::Stopped`] and no range, as `scx_num::budget` asks of every
//! routine.

use core::fmt;

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::interval::{Ivl, cmax, cmin, round_up};
use scx_num::math::{Affine, PI, Point3, Vec3};
use scx_num::trig::Trig;

use super::datum::Line;

mod search;
#[cfg(test)]
mod tests;

/// The most links a chain may have.
pub const MAX_LINKS: usize = 256;

/// The most inputs a chain may have.
pub const MAX_INPUTS: usize = 64;

/// The most parts of the input box the search for one end of a range keeps to divide further. With
/// the most inputs a chain has this bounds the memory of both searches to about 32 MB. A search
/// that would keep more ends as if its budget had run out, however large that is.
pub const MAX_PARTS: usize = 16_384;

/// How far the images of the axes under a [`Link::Fixed`] may be from unit and from square to each
/// other.
pub const RIGID: f64 = 1e-9;

/// The sines and cosines there are, and the components of a unit vector.
const UNIT: Ivl = Ivl::new(-1.0, 1.0);

/// One step of a [`Chain`], in the frame the step before it leaves.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Link {
    /// A placement that does not vary.
    Fixed(Affine),
    /// A shift along `axis` by the input numbered `input`, in mm.
    Shift {
        /// The direction of the shift, of any length but zero.
        axis: Vec3,
        /// The input that gives its length.
        input: usize,
    },
    /// A right-handed turn about `axis` through the current origin by the input numbered `input`,
    /// in radians.
    Turn {
        /// The axis of the turn, of any length but zero.
        axis: Vec3,
        /// The input that gives its angle.
        input: usize,
    },
}

/// The number read at the end of a chain.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Measure {
    /// The end's coordinate along a direction of the start frame, of any length but zero, in mm.
    /// Less a constant, this is the end's signed distance from a plane.
    Along(Vec3),
    /// The end's distance from the chain's start, in mm.
    Distance,
    /// The angle between a direction of the end frame and one of the start frame, each of any
    /// length but zero, in radians from 0 to a half turn.
    Angle {
        /// The direction in the end frame.
        end: Vec3,
        /// The direction in the start frame.
        start: Vec3,
    },
    /// How far a point on an axis of the end frame stands from an axis of the start frame, in mm.
    AxisOffset {
        /// The axis in the end frame.
        end: Line,
        /// Where the point is on it: this far from its origin along its direction, in mm.
        station: f64,
        /// The axis in the start frame.
        start: Line,
    },
}

/// Why a chain, or a question about one, has no answer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ChainError {
    /// More than [`MAX_LINKS`] links.
    TooManyLinks {
        /// The links given.
        links: usize,
    },
    /// More than [`MAX_INPUTS`] inputs.
    TooManyInputs {
        /// The inputs asked for.
        inputs: usize,
    },
    /// A link takes its amount from an input the chain does not have.
    NoSuchInput {
        /// The link's index.
        link: usize,
        /// The input it names.
        input: usize,
    },
    /// A link's axis or placement has a number that is not finite.
    LinkNotFinite {
        /// The link's index.
        link: usize,
    },
    /// A link's axis is zero, or its length is too small or too large to take a direction from.
    LinkNoAxis {
        /// The link's index.
        link: usize,
    },
    /// A fixed placement is no turn and shift within [`RIGID`]: it stretches, skews or mirrors.
    NotRigid {
        /// The link's index.
        link: usize,
    },
    /// A direction, a point or the station of the measure is not finite.
    MeasureNotFinite,
    /// A direction of the measure is zero, or its length is too small or too large to take a
    /// direction from.
    MeasureNoDirection,
    /// Not one value or range for each input.
    InputCount {
        /// The inputs the chain has.
        expected: usize,
        /// The values or ranges given.
        given: usize,
    },
    /// An input's value, or an end of its range, is not finite.
    InputNotFinite {
        /// The input's index.
        input: usize,
    },
    /// An input's range ends before it starts.
    RangeReversed {
        /// The input's index.
        input: usize,
    },
    /// The limits are not two numbers in order. An infinite end is allowed: it is no limit.
    Limits,
    /// The gap is negative or not finite.
    Gap,
    /// The result has no derivative here, or none that is proved: a distance or an offset of 0, or
    /// an angle of 0 or a half turn, or one so close to it that its enclosure holds it.
    NoSlope,
    /// The result, or its derivative by an input, is past the largest number.
    TooLarge,
    /// The caller stopped the search.
    Stopped,
}

impl ChainError {
    /// [`ErrorKind::Cancelled`] for [`ChainError::Stopped`], [`ErrorKind::Refused`] for the rest:
    /// each is a question the caller must change.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Stopped => ErrorKind::Cancelled,
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::TooManyLinks { .. } => "placement_chain_too_many_links",
            Self::TooManyInputs { .. } => "placement_chain_too_many_inputs",
            Self::NoSuchInput { .. } => "placement_chain_no_such_input",
            Self::LinkNotFinite { .. } => "placement_chain_link_not_finite",
            Self::LinkNoAxis { .. } => "placement_chain_link_no_axis",
            Self::NotRigid { .. } => "placement_chain_not_rigid",
            Self::MeasureNotFinite => "placement_chain_measure_not_finite",
            Self::MeasureNoDirection => "placement_chain_measure_no_direction",
            Self::InputCount { .. } => "placement_chain_input_count",
            Self::InputNotFinite { .. } => "placement_chain_input_not_finite",
            Self::RangeReversed { .. } => "placement_chain_range_reversed",
            Self::Limits => "placement_chain_limits",
            Self::Gap => "placement_chain_gap",
            Self::NoSlope => "placement_chain_no_slope",
            Self::TooLarge => "placement_chain_too_large",
            Self::Stopped => "placement_chain_stopped",
        }
    }
}

impl fmt::Display for ChainError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::TooManyLinks { links } => {
                write!(f, "{links} links: a chain has at most {MAX_LINKS}")
            }
            Self::TooManyInputs { inputs } => {
                write!(f, "{inputs} inputs: a chain has at most {MAX_INPUTS}")
            }
            Self::NoSuchInput { link, input } => {
                write!(f, "link {link}: the chain has no input {input}")
            }
            Self::LinkNotFinite { link } => write!(f, "link {link}: a number is not finite"),
            Self::LinkNoAxis { link } => write!(f, "link {link}: the axis has no direction"),
            Self::NotRigid { link } => {
                write!(f, "link {link}: the placement is not a turn and a shift")
            }
            Self::MeasureNotFinite => f.write_str("a number of the measure is not finite"),
            Self::MeasureNoDirection => f.write_str("a direction of the measure has no length"),
            Self::InputCount { expected, given } => {
                write!(f, "the chain has {expected} inputs, {given} were given")
            }
            Self::InputNotFinite { input } => write!(f, "input {input} is not finite"),
            Self::RangeReversed { input } => {
                write!(f, "input {input}: the range ends before it starts")
            }
            Self::Limits => f.write_str("the limits are not two numbers in order"),
            Self::Gap => f.write_str("the gap is negative or not finite"),
            Self::NoSlope => f.write_str("the result has no derivative here"),
            Self::TooLarge => f.write_str("the result is past the largest number"),
            Self::Stopped => f.write_str("the search was stopped"),
        }
    }
}

impl core::error::Error for ChainError {}

/// A chain's result at given inputs, and how fast each input moves it.
#[derive(Clone, Debug, PartialEq)]
pub struct Effects {
    /// Holds the result.
    pub value: Ivl,
    /// For each input, holds the result's derivative by it, summed over the links that share it:
    /// for a result in mm, mm per mm for a shift and mm per radian for a turn.
    pub by_input: Vec<Ivl>,
}

/// Inputs, and the result they give.
#[derive(Clone, Debug, PartialEq)]
pub struct Reached {
    /// The inputs, each inside its range.
    pub at: Vec<f64>,
    /// Holds the result there.
    pub value: Ivl,
}

/// One end of a range. The exact extreme lies between `bound` and the value `reached`.
#[derive(Clone, Debug, PartialEq)]
pub struct Extreme {
    /// No inputs in the ranges take the result past this. Infinite where nothing is proved.
    pub bound: f64,
    /// The farthest inputs found, and the result there. `None` where the work ran out before the
    /// first were read, or no result read was finite.
    pub reached: Option<Reached>,
}

impl Extreme {
    /// How much is left open between what is proved and what is reached. Infinite where either is
    /// missing or infinite; never NaN.
    #[must_use]
    pub fn gap(&self) -> f64 {
        let Some(Reached { value, .. }) = &self.reached else {
            return f64::INFINITY;
        };
        if !self.bound.is_finite() {
            // An infinite bound less an infinite result is not a number.
            return f64::INFINITY;
        }
        // The result lies anywhere in its enclosure: the end farther from the bound counts.
        let open = cmax((self.bound - value.lo).abs(), (self.bound - value.hi).abs());
        round_up(open)
    }
}

/// The range of a chain's result.
#[derive(Clone, Debug, PartialEq)]
pub struct Range {
    /// The low end.
    pub lowest: Extreme,
    /// The high end.
    pub highest: Extreme,
}

impl Range {
    /// The interval the result is proved to stay in.
    #[must_use]
    pub const fn proved(&self) -> Ivl {
        Ivl::new(self.lowest.bound, self.highest.bound)
    }
}

/// Whether a chain's result stays within limits.
#[derive(Clone, Debug, PartialEq)]
pub enum Verdict {
    /// Proved: every choice of inputs keeps the result within the limits.
    Within(Range),
    /// Proved: these inputs, each inside its range, take the result out of the limits.
    Outside(Reached),
    /// Neither is proved: the budget ran out, a search had [`MAX_PARTS`] parts to divide, or the
    /// result comes closer to a limit than the gap or the rounding can tell. The range is what is
    /// proved so far.
    Undecided(Range),
}

/// A run of placements whose end depends on numbered inputs.
#[derive(Clone, Debug, PartialEq)]
pub struct Chain {
    links: Vec<Link>,
    /// The links with their axes enclosed, in the same order.
    ready: Vec<Ready>,
    inputs: usize,
}

/// A link's numbers that no input changes.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Ready {
    Fixed { turn: Turned, shift: Vec3<Ivl> },
    Shift { axis: Vec3<Ivl>, input: usize },
    Turn { axis: Vec3<Ivl>, input: usize },
}

/// An enclosure of a turn: the images of the three axes, the columns of its matrix.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Turned {
    x: Vec3<Ivl>,
    y: Vec3<Ivl>,
    z: Vec3<Ivl>,
}

impl Turned {
    /// Rodrigues' formula `k kᵀ + cos (I - k kᵀ) + sin [k]×` about the unit `k`, each entry with one
    /// cosine and one sine in it. So a wide angle is enclosed about as tightly as the entries
    /// allow, and a turn about an axis of the frame leaves the coordinate along it as it is.
    fn about(k: Vec3<Ivl>, sin: Ivl, cos: Ivl) -> Self {
        let one = Ivl::from(1.0);
        let versed = one - cos;
        let own = |k: Ivl| both(k.square() + cos * (one - k.square()), UNIT);
        let plus = |a: Ivl, b: Ivl, c: Ivl| both(a * b * versed + c * sin, UNIT);
        let less = |a: Ivl, b: Ivl, c: Ivl| both(a * b * versed - c * sin, UNIT);
        Self {
            x: Vec3::new(own(k.x), plus(k.x, k.y, k.z), less(k.x, k.z, k.y)),
            y: Vec3::new(less(k.x, k.y, k.z), own(k.y), plus(k.y, k.z, k.x)),
            z: Vec3::new(plus(k.x, k.z, k.y), less(k.y, k.z, k.x), own(k.z)),
        }
    }

    /// The turn nearest to the matrix `A` of these columns, which is rigid within [`RIGID`] and no
    /// mirror. `A = U H` with `U` that turn and `H` the root of `AᵀA`, so `|A - U| = |H - I|`, which
    /// is at most `|AᵀA - I|`: `|sqrt(1 + e) - 1| <= |e|`. The greatest row sum bounds that norm, and
    /// the norm every entry.
    fn nearest(x: Vec3, y: Vec3, z: Vec3) -> Self {
        let columns = [x, y, z].map(enclosed);
        let whole = |c: f64| c == 0.0 || c.abs() == 1.0;
        let [ex, ey, ez] = if [x, y, z]
            .iter()
            .all(|v| v.to_array().into_iter().all(whole))
        {
            // The axes of the frame, in any order and sense, are a turn as written.
            columns
        } else {
            let [x, y, z] = columns;
            let one = Ivl::from(1.0);
            let own = |v: Vec3<Ivl>| Ivl::from((v.dot(v) - one).mag());
            let across = |a: Vec3<Ivl>, b: Vec3<Ivl>| Ivl::from(a.dot(b).mag());
            let (xy, yz, zx) = (across(x, y), across(y, z), across(z, x));
            let rows = [own(x) + xy + zx, own(y) + xy + yz, own(z) + yz + zx];
            let off = rows.iter().fold(0.0, |most, row| cmax(most, row.hi));
            columns.map(|v| v.map(|c| both(c + Ivl::new(-off, off), UNIT)))
        };
        Self {
            x: ex,
            y: ey,
            z: ez,
        }
    }

    fn apply(&self, v: Vec3<Ivl>) -> Vec3<Ivl> {
        self.x * v.x + self.y * v.y + self.z * v.z
    }

    /// The reverse turn, whose matrix is the transposed one.
    fn undo(&self, v: Vec3<Ivl>) -> Vec3<Ivl> {
        Vec3::new(self.x.dot(v), self.y.dot(v), self.z.dot(v))
    }
}

/// A link on one part of the input box.
#[derive(Clone, Copy)]
struct Step {
    turn: Option<Turned>,
    /// None where the measure follows a direction, which no shift moves.
    shift: Option<Vec3<Ivl>>,
    moved: Moved,
    /// What the measure follows, in the frame before the link and in the one it leaves.
    before: Vec3<Ivl>,
    after: Vec3<Ivl>,
}

/// How a link's input moves what the measure follows.
#[derive(Clone, Copy)]
enum Moved {
    Not,
    /// Along this axis, by the input of this number.
    Along(Vec3<Ivl>, usize),
    /// About this axis, by the input of this number.
    About(Vec3<Ivl>, usize),
}

/// A measure from what it is measured from, in one frame of the chain.
#[derive(Clone, Copy)]
enum Sight {
    Along {
        start: Vec3<Ivl>,
        direction: Vec3<Ivl>,
    },
    Distance {
        start: Vec3<Ivl>,
    },
    Angle {
        start: Vec3<Ivl>,
    },
    AxisOffset {
        origin: Vec3<Ivl>,
        direction: Vec3<Ivl>,
    },
}

/// A measure checked and made ready.
#[derive(Clone, Copy)]
struct Question {
    /// The measure in the start frame.
    sight: Sight,
    /// The point or direction it follows, in the end frame.
    followed: Vec3<Ivl>,
    /// Whether that is a direction, which no shift moves.
    is_of_direction: bool,
}

/// What a measure reads in one frame.
struct Seen {
    value: Ivl,
    /// The result's gradient by what the measure follows.
    gradient: Vec3<Ivl>,
    /// For an angle the unit vector it opens about, along which a turn changes it at its full rate.
    hinge: Option<Vec3<Ivl>>,
    /// None for a coordinate.
    base: Option<Base>,
}

/// The place or the direction a result is measured from: the start, the foot of the end on the start
/// frame's axis, or the start frame's direction.
struct Base {
    place: Vec3<Ivl>,
    /// The way that place moves to make the result smaller at its full rate.
    pull: Vec3<Ivl>,
}

/// A result and its derivatives over a part of the input box.
struct Reading {
    value: Ivl,
    by_input: Vec<Ivl>,
}

/// The part two enclosures of one quantity share.
fn both(a: Ivl, b: Ivl) -> Ivl {
    Ivl::new(cmax(a.lo, b.lo), cmin(a.hi, b.hi))
}

/// `x` with an end that is not a number put out to infinity: past the largest number the outward
/// rounding has none for the nearer end.
fn numbered(x: Ivl) -> Ivl {
    Ivl::new(
        if x.lo.is_nan() {
            f64::NEG_INFINITY
        } else {
            x.lo
        },
        if x.hi.is_nan() { f64::INFINITY } else { x.hi },
    )
}

fn enclosed(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// The exact unit vector along `v`, enclosed; along an axis of the frame it is that axis exactly.
/// `None` where `v` is too short ([`Vec3::normalized`]'s rule) or too long to take a direction from.
fn direction(v: Vec3) -> Option<Vec3<Ivl>> {
    v.normalized()?;
    let along = |a: f64, b: f64, c: f64| a != 0.0 && b == 0.0 && c == 0.0;
    if along(v.x, v.y, v.z) || along(v.y, v.z, v.x) || along(v.z, v.x, v.y) {
        let sign = |c: f64| if c == 0.0 { 0.0 } else { c.signum() };
        return Some(enclosed(v.map(sign)));
    }
    enclosed(v).unit().map(|u| u.map(|c| both(c, UNIT)))
}

/// The unit vector along `v`; the box of all of them where `v` may be 0. A component `x` is
/// `x / sqrt(x² + r²)` with `r` the length of the other two, which grows with `x` and nears 0 as `r`
/// grows. So each end is read at one end of `x` and of `r`, with no width lost to `x` standing both
/// above and below the line.
fn unit_or_any(v: Vec3<Ivl>) -> Vec3<Ivl> {
    let part = |x: Ivl, a: Ivl, b: Ivl| {
        let rest = a.square() + b.square();
        let (near, far) = (Ivl::from(cmax(0.0, rest.lo)), Ivl::from(rest.hi));
        let at = |x: f64, rest: Ivl| {
            let x = Ivl::from(x);
            numbered(x / (x.square() + rest).sqrt())
        };
        let low = at(x.lo, if x.lo < 0.0 { near } else { far });
        let high = at(x.hi, if x.hi > 0.0 { near } else { far });
        both(Ivl::new(low.lo, high.hi), UNIT)
    };
    Vec3::new(
        part(v.x, v.y, v.z),
        part(v.y, v.z, v.x),
        part(v.z, v.x, v.y),
    )
}

/// A length, which is never negative.
fn length(v: Vec3<Ivl>) -> Ivl {
    let l = numbered(v.norm());
    Ivl::new(cmax(0.0, l.lo), l.hi)
}

/// The triple product `g . (axis x v)`, read two ways: the first is tight where `v` is along the
/// axis, the second where `g` is.
fn triple(g: Vec3<Ivl>, axis: Vec3<Ivl>, v: Vec3<Ivl>) -> Ivl {
    both(
        numbered(g.dot(axis.cross(v))),
        numbered(g.cross(axis).dot(v)),
    )
}

/// The angle whose sine and cosine are as `sin`, not negative, to `cos`. Past a right angle it is
/// read from the half turn, so it is as tight there as near 0.
fn angle(sin: Ivl, cos: Ivl) -> Ivl {
    let half_turn = Ivl::new(PI, PI.next_up());
    let turned = if cos.hi < 0.0 {
        half_turn - Trig::atan2(sin, -cos)
    } else {
        Trig::atan2(sin, cos)
    };
    both(turned, Ivl::new(0.0, half_turn.hi))
}

impl Measure {
    fn question(&self) -> Result<Question, ChainError> {
        let unit = |v: Vec3| {
            if v.is_finite() {
                direction(v).ok_or(ChainError::MeasureNoDirection)
            } else {
                Err(ChainError::MeasureNotFinite)
            }
        };
        let place = |p: Point3| {
            if p.is_finite() {
                Ok(enclosed(p.to_vec()))
            } else {
                Err(ChainError::MeasureNotFinite)
            }
        };
        let here = enclosed(Vec3::ZERO);
        let (sight, followed) = match *self {
            Self::Along(v) => {
                let direction = unit(v)?;
                (
                    Sight::Along {
                        start: here,
                        direction,
                    },
                    here,
                )
            }
            Self::Distance => (Sight::Distance { start: here }, here),
            Self::Angle { end, start } => (
                Sight::Angle {
                    start: unit(start)?,
                },
                unit(end)?,
            ),
            Self::AxisOffset {
                end,
                station,
                start,
            } => {
                if !station.is_finite() {
                    return Err(ChainError::MeasureNotFinite);
                }
                let along = unit(end.direction.as_vec())?;
                (
                    Sight::AxisOffset {
                        origin: place(start.origin)?,
                        direction: unit(start.direction.as_vec())?,
                    },
                    place(end.origin)? + along * Ivl::from(station),
                )
            }
        };
        Ok(Question {
            sight,
            followed,
            is_of_direction: matches!(self, Self::Angle { .. }),
        })
    }

    /// Whether the result has no derivative at a value that `value` holds.
    fn is_kink(&self, value: Ivl) -> bool {
        match self {
            Self::Along(_) => false,
            Self::Distance | Self::AxisOffset { .. } => value.lo <= 0.0,
            Self::Angle { .. } => value.lo <= 0.0 || value.hi >= PI,
        }
    }
}

impl Sight {
    /// The result with what the measure follows at `end`, both in this frame.
    fn read(&self, end: Vec3<Ivl>) -> Seen {
        match *self {
            Self::Along { start, direction } => Seen {
                value: direction.dot(end - start),
                gradient: direction,
                hinge: None,
                base: None,
            },
            Self::Distance { start } => {
                let w = end - start;
                let gradient = unit_or_any(w);
                Seen {
                    value: length(w),
                    gradient,
                    hinge: None,
                    base: Some(Base {
                        place: start,
                        pull: gradient,
                    }),
                }
            }
            // With `n` the unit vector along `start x end`, moving `end` by `d` changes the angle by
            // `(n x end) . d`, and moving `start` by `-(n x start) . d`.
            Self::Angle { start } => {
                let across = start.cross(end);
                let n = unit_or_any(across);
                Seen {
                    value: angle(length(across), start.dot(end)),
                    gradient: n.cross(end),
                    hinge: Some(n),
                    base: Some(Base {
                        place: start,
                        pull: n.cross(start),
                    }),
                }
            }
            // `|w x t|` with `w` from the axis's origin to the point and `t` along the axis. Its
            // gradient is the unit vector from the axis to the point, `t x n` with `n` that along
            // `w x t`.
            Self::AxisOffset { origin, direction } => {
                let w = end - origin;
                let across = w.cross(direction);
                let gradient = direction.cross(unit_or_any(across));
                Seen {
                    value: length(across),
                    gradient,
                    hinge: None,
                    base: Some(Base {
                        place: origin + direction * w.dot(direction),
                        pull: gradient,
                    }),
                }
            }
        }
    }

    /// The same measure in the frame a step leaves.
    fn through(&self, step: &Step) -> Self {
        let direction = |v| step.turn.map_or(v, |turn| turn.undo(v));
        let place = |p| direction(step.shift.map_or(p, |shift| p - shift));
        match *self {
            Self::Along {
                start,
                direction: d,
            } => Self::Along {
                start: place(start),
                direction: direction(d),
            },
            Self::Distance { start } => Self::Distance {
                start: place(start),
            },
            Self::Angle { start } => Self::Angle {
                start: direction(start),
            },
            Self::AxisOffset {
                origin,
                direction: d,
            } => Self::AxisOffset {
                origin: place(origin),
                direction: direction(d),
            },
        }
    }
}

impl Seen {
    /// The effect of a turn about `axis` through the origin of this frame, `end` being what the
    /// measure follows. Turning the start and the end together changes no distance, angle or
    /// offset, so turning the end acts as turning what the result is measured from the other way.
    /// That second reading is 0 for a turn about the start, where the first is 0 only but for the
    /// width of the box.
    fn effect_of_turn(&self, axis: Vec3<Ivl>, end: Vec3<Ivl>) -> Ivl {
        let mut effect = triple(self.gradient, axis, end);
        if let Some(Base { place, pull }) = self.base {
            effect = both(effect, triple(pull, axis, place));
        }
        if let Some(hinge) = self.hinge {
            effect = both(effect, numbered(hinge.dot(axis)));
        }
        effect
    }
}

impl Ready {
    fn new(index: usize, link: &Link, inputs: usize) -> Result<Self, ChainError> {
        let check = |axis: Vec3, input: usize| {
            if input >= inputs {
                return Err(ChainError::NoSuchInput { link: index, input });
            }
            if !axis.is_finite() {
                return Err(ChainError::LinkNotFinite { link: index });
            }
            direction(axis).ok_or(ChainError::LinkNoAxis { link: index })
        };
        match *link {
            Link::Fixed(place) => {
                if !place.is_finite() {
                    return Err(ChainError::LinkNotFinite { link: index });
                }
                let (x, y, z) = (place.x_axis(), place.y_axis(), place.z_axis());
                // A mirror passes `is_rigid`: no part of an assembly is placed by one.
                if !place.is_rigid(RIGID) || x.cross(y).dot(z) <= 0.0 {
                    return Err(ChainError::NotRigid { link: index });
                }
                Ok(Self::Fixed {
                    turn: Turned::nearest(x, y, z),
                    shift: enclosed(place.translation_part()),
                })
            }
            Link::Shift { axis, input } => Ok(Self::Shift {
                axis: check(axis, input)?,
                input,
            }),
            Link::Turn { axis, input } => Ok(Self::Turn {
                axis: check(axis, input)?,
                input,
            }),
        }
    }

    /// The link with its input in the range `inputs` gives, `after` being what the measure follows
    /// in the frame it leaves: a direction, or a point.
    fn step(&self, inputs: &[Ivl], after: Vec3<Ivl>, is_direction: bool) -> Step {
        // The constructor checked every index; the whole line proves nothing.
        let of = |input: usize| inputs.get(input).copied().unwrap_or(Ivl::whole());
        let (turn, shift, moved) = match *self {
            Self::Fixed { turn, shift } => (Some(turn), Some(shift), Moved::Not),
            Self::Shift { axis, input } => {
                (None, Some(axis * of(input)), Moved::Along(axis, input))
            }
            Self::Turn { axis, input } => {
                let (sin, cos) = Trig::sin_cos(of(input));
                let turn = Turned::about(axis, sin, cos);
                (Some(turn), None, Moved::About(axis, input))
            }
        };
        let turned = turn.map_or(after, |turn| turn.apply(after));
        let shift = shift.filter(|_| !is_direction);
        Step {
            turn,
            shift,
            moved: match moved {
                Moved::Along(..) if is_direction => Moved::Not,
                moved => moved,
            },
            before: shift.map_or(turned, |shift| turned + shift),
            after,
        }
    }
}

impl Chain {
    /// The chain of `links`, whose inputs are numbered from 0 to below `inputs`. A chain of no
    /// links ends where it starts.
    ///
    /// # Errors
    ///
    /// [`ChainError`]: too many links or inputs, a link that names an input the chain does not have,
    /// a number that is not finite, an axis without a direction, or a fixed placement that is not
    /// rigid.
    pub fn new(links: Vec<Link>, inputs: usize) -> Result<Self, ChainError> {
        if links.len() > MAX_LINKS {
            return Err(ChainError::TooManyLinks { links: links.len() });
        }
        if inputs > MAX_INPUTS {
            return Err(ChainError::TooManyInputs { inputs });
        }
        let ready = links
            .iter()
            .enumerate()
            .map(|(i, link)| Ready::new(i, link, inputs))
            .collect::<Result<_, _>>()?;
        Ok(Self {
            links,
            ready,
            inputs,
        })
    }

    /// The chain's links.
    #[must_use]
    pub fn links(&self) -> &[Link] {
        &self.links
    }

    /// The number of its inputs.
    #[must_use]
    pub const fn inputs(&self) -> usize {
        self.inputs
    }

    /// The frame each link leaves, in the chain's start frame, with the inputs at `values`: the map
    /// from that frame to the start frame. In `f64`, for drawing the chain; nothing is proved about
    /// their rounding.
    ///
    /// # Errors
    ///
    /// [`ChainError`]: not one finite value for each input, or a placement past the largest number.
    pub fn placements(&self, values: &[f64]) -> Result<Vec<Affine>, ChainError> {
        self.points(values)?;
        let of = |input: usize| values.get(input).copied().unwrap_or(f64::NAN);
        let mut frame = Affine::IDENTITY;
        self.links
            .iter()
            .map(|link| {
                let step = match *link {
                    Link::Fixed(place) => place,
                    // The constructor refused an axis without a direction.
                    Link::Shift { axis, input } => {
                        Affine::translation(axis.normalized().map_or(Vec3::ZERO, |a| a * of(input)))
                    }
                    Link::Turn { axis, input } => Affine::rotation(Point3::ORIGIN, axis, of(input))
                        .map_err(|_| ChainError::TooLarge)?,
                };
                frame = frame * step;
                frame
                    .is_finite()
                    .then_some(frame)
                    .ok_or(ChainError::TooLarge)
            })
            .collect()
    }

    /// The result with the inputs at `values`, and the effect of each input on it.
    ///
    /// # Errors
    ///
    /// [`ChainError`]: a measure without a direction or with a number that is not finite, not one
    /// finite value for each input, a result past the largest number, or one without a derivative
    /// here, or too close to one for the rounding to tell ([`ChainError::NoSlope`]).
    pub fn effects(&self, measure: Measure, values: &[f64]) -> Result<Effects, ChainError> {
        let question = measure.question()?;
        let Reading { value, by_input } = self.read(&question, &self.points(values)?);
        if !value.is_finite() {
            return Err(ChainError::TooLarge);
        }
        if measure.is_kink(value) {
            return Err(ChainError::NoSlope);
        }
        if !by_input.iter().all(|effect| effect.is_finite()) {
            return Err(ChainError::TooLarge);
        }
        Ok(Effects { value, by_input })
    }

    /// The range of the result while each input takes any value in its range, all independent. Each
    /// end is searched for until it is known to within `gap`, in the result's unit, or to four
    /// times the width of the best point's interval evaluation where that is more. A search also
    /// ends, with the gap still open, when an interval has no representable split left,
    /// when the budget runs out or when it has [`MAX_PARTS`] parts to divide, even with an
    /// unlimited budget. What is proved always holds; [`Extreme::gap`] says how close the search
    /// came.
    ///
    /// # Errors
    ///
    /// [`ChainError`]: a measure as [`effects`](Self::effects) refuses it, not one finite, ordered
    /// range for each input, a bad gap, or [`ChainError::Stopped`].
    pub fn range(
        &self,
        measure: Measure,
        inputs: &[Ivl],
        gap: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Range, ChainError> {
        let question = measure.question()?;
        self.check_ranges(inputs)?;
        search::Ask {
            chain: self,
            question,
            limits: None,
            gap: checked_gap(gap)?,
            most_parts: MAX_PARTS,
        }
        .run(inputs, budget, stop)
        .map(search::Found::range)
    }

    /// Whether the result stays within `limits`, ends included, while each input takes any value in
    /// its range. An infinite end of the limits is no limit. The search stops as soon as a limit is
    /// proved broken or both are proved kept, so the range returned may be wider than
    /// [`range`](Self::range) gives. An extreme that lies on a limit, but for a few roundings, is
    /// undecided: a caller that means to accept it gives limits wider by what it accepts.
    ///
    /// # Errors
    ///
    /// [`ChainError`]: as [`range`](Self::range), or limits that are not two numbers in order.
    pub fn verdict(
        &self,
        measure: Measure,
        inputs: &[Ivl],
        limits: Ivl,
        gap: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Verdict, ChainError> {
        let question = measure.question()?;
        self.check_ranges(inputs)?;
        // !(lo <= hi): a NaN end fails it too
        let ordered = limits.lo <= limits.hi;
        if !ordered {
            return Err(ChainError::Limits);
        }
        search::Ask {
            chain: self,
            question,
            limits: Some(limits),
            gap: checked_gap(gap)?,
            most_parts: MAX_PARTS,
        }
        .run(inputs, budget, stop)
        .map(search::Found::verdict)
    }

    /// The units one reading charges: one a link and one for the measure.
    fn cost(&self) -> u64 {
        self.links.len() as u64 + 1
    }

    fn check_count(&self, given: usize) -> Result<(), ChainError> {
        if given == self.inputs {
            Ok(())
        } else {
            Err(ChainError::InputCount {
                expected: self.inputs,
                given,
            })
        }
    }

    fn points(&self, values: &[f64]) -> Result<Vec<Ivl>, ChainError> {
        self.check_count(values.len())?;
        match values.iter().position(|v| !v.is_finite()) {
            Some(input) => Err(ChainError::InputNotFinite { input }),
            None => Ok(values.iter().copied().map(Ivl::from).collect()),
        }
    }

    fn check_ranges(&self, inputs: &[Ivl]) -> Result<(), ChainError> {
        self.check_count(inputs.len())?;
        for (input, range) in inputs.iter().enumerate() {
            if !(range.lo.is_finite() && range.hi.is_finite()) {
                return Err(ChainError::InputNotFinite { input });
            }
            if range.lo > range.hi {
                return Err(ChainError::RangeReversed { input });
            }
        }
        Ok(())
    }

    /// The result and its derivatives over the box `inputs`. What the measure follows is carried
    /// back to the start link by link, then what it is measured from forward. A motion of both
    /// changes no result, so the result is read in every frame on the way and is in all it is read
    /// to be. In a link's own frame neither end carries the width of the links on its other side,
    /// so a wide turn far up the chain does not blur the effects below it.
    fn read(&self, question: &Question, inputs: &[Ivl]) -> Reading {
        let mut end = question.followed;
        let steps: Vec<Step> = self
            .ready
            .iter()
            .rev()
            .map(|link| {
                let step = link.step(inputs, end, question.is_of_direction);
                end = step.before;
                step
            })
            .collect();
        let mut sight = question.sight;
        let mut seen = sight.read(end);
        let mut value = numbered(seen.value);
        let mut by_input = vec![Ivl::from(0.0); self.inputs];
        for step in steps.iter().rev() {
            let effect = match step.moved {
                Moved::Not => None,
                Moved::Along(axis, input) => Some((input, seen.gradient.dot(axis))),
                Moved::About(axis, input) => Some((input, seen.effect_of_turn(axis, step.before))),
            };
            if let Some((input, effect)) = effect
                && let Some(sum) = by_input.get_mut(input)
            {
                *sum = numbered(sum.add_ulp(numbered(effect)));
            }
            sight = sight.through(step);
            seen = sight.read(step.after);
            value = both(value, numbered(seen.value));
        }
        Reading { value, by_input }
    }
}

fn checked_gap(gap: f64) -> Result<f64, ChainError> {
    if gap.is_finite() && gap >= 0.0 {
        Ok(gap)
    } else {
        Err(ChainError::Gap)
    }
}
