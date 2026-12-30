// Written for solidcorex. Apache-2.0.
//! How far the places a file gives may be off by rounding: its directions, the axes made of them,
//! its origins and the products of one place with the next.
//!
//! An axis is made square to another by a difference. Of two directions that are nearly one it
//! leaves little more than their rounding, so what it takes goes by one over their sine.
//!
//! A turn moves what it turns and keeps its size, however little is known of it. It does so no
//! more where a map further out stretches one way more than another: the turn says then what is
//! stretched. One rule holds for a whole chain of places ([`Turned::distorts`]): once a turn is
//! uncertain, a length or an area is known only if every map further out turns, mirrors or scales
//! all ways alike.
//!
//! Beside the rounding of the numbers read there is that of the numbers written: a direction with
//! seven decimals may be off by half of the last ([`rounded`]). [`Made`] keeps the two apart, and
//! [`Written`] is both, for the place of an occurrence. What a file means by a direction that is
//! exact as it stands cannot be told: a tiny turn that was rounded to (0, 0, 1) looks like none.
//! [`Written::turn`] allows nothing for it. [`Written::open`] allows it the digits that the directions
//! beside it show, and only beyond that is a point said to be elsewhere. Where all directions of a place
//! are of whole numbers there are none to go by, and they are exact.

use std::sync::Arc;

use scx_num::fmath::{asin, atan2, cos, powi, sin};
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_p21::part42::geom::Placement;
use scx_p21::product::{Frame, Operator};

use crate::tessellated::read_error;
use crate::validation::sums::norm;

/// What the digits, the unit length and the products of directions take of an axis, where they are
/// square to each other.
const TURN: f64 = 32.0 * f64::EPSILON;

/// An axis nothing is known of is at most turned round: a point moves by twice its distance.
const UNKNOWN: f64 = 2.0;

/// The sine under which rounding may turn an axis round.
const NOISE: f64 = 4.0 * TURN;

/// The largest turn that is charged to the sides whatever maps are further out; more than this is
/// uncertain, and is not.
const CHARGED: f64 = 1024.0 * TURN;

/// What is left of a zero in a direction: its digits say nothing of how the others are written.
const LEFT: f64 = 8.0 * f64::EPSILON;

/// The map of a placement or an operator, and how far it may be off.
pub(crate) struct Made {
    map: Affine,
    /// How far its axes may be turned, in radians, by the digits its directions are written with
    /// ([`digits`]). Not in `turn` or `shear`.
    written: f64,
    /// Its directions for Z, X and Y, as the file has them.
    directions: [Option<[f64; 3]>; 3],
    /// For an operator, the sine that says on which side of the plane of the others Y is.
    side: Option<f64>,
    /// The turn of its axes, as a part of their length.
    turn: f64,
    /// What of that their lengths and the angles between them are off by, or are taken to be.
    shear: f64,
    /// Whether it scales all ways alike, by the file's own numbers.
    even: bool,
}

const fn vec([x, y, z]: [f64; 3]) -> Vec3 {
    Vec3::new(x, y, z)
}

/// What axes made by dividing by `sine` may be off by.
fn by_sine(sine: f64) -> f64 {
    if sine > NOISE { TURN / sine } else { UNKNOWN }
}

/// The sine of the angle between `z`, made unit, and `hint`, or the X axis where the file gives
/// none: ISO 10303-42 takes Y then for a `z` along X, which one within rounding of it may not be.
fn sine(z: Option<[f64; 3]>, hint: Option<[f64; 3]>) -> Option<f64> {
    let unit = |v: [f64; 3]| vec(v).normalized().map(|u| *u);
    let z = z.map_or(Some(Vec3::Z), unit)?;
    let Some(hint) = hint else {
        let across = z.cross(Vec3::X);
        return Some(if across == Vec3::ZERO {
            1.0
        } else if crate::geom::default_ref(z) == Vec3::X {
            across.length()
        } else {
            0.0
        });
    };
    Some(z.cross(unit(hint)?).length())
}

/// Whether the directions of `o` are in one plane by what is written of them and not by a product
/// that may round to it: all have the same coordinate 0.
fn flat(o: &Operator) -> bool {
    let z = o.axis3.unwrap_or([0.0, 0.0, 1.0]);
    let x = o
        .axis1
        .unwrap_or_else(|| crate::geom::default_ref(vec(z)).to_array());
    let y = o.axis2.unwrap_or([0.0, 1.0, 0.0]);
    let zero = |(x, (y, z)): (f64, (f64, f64))| x == 0.0 && y == 0.0 && z == 0.0;
    x.into_iter().zip(y.into_iter().zip(z)).any(zero)
}

/// How far a direction may be from the one the file means by the digits it is written with, as a
/// part of its length. A direction whose length is 1 as far as its digits go, and not just 1, was
/// rounded to them. Any other is what it says, as (1, 2, 3) and (0.6, 0.8, 0) are, and so is one of
/// whole numbers, as (1, 1, 0).
///
/// A file does not say whether it writes so many decimals or so many significant digits, so the
/// larger of the two errors counts:
/// - by decimals half of the last place on each axis, the root of three for all. The last place is
///   the finest of the three, as a writer may leave out the zeros at the end of a number.
/// - by [`significant`] digits.
///
/// What is left of a zero, as 6.123233995736766E-17, has no say in either.
///
/// The digits are those of the numbers read, not of the text: the zeros at the end of one are gone.
/// A direction whose components all end in zeros seems coarser than it was written.
fn rounded(v: [f64; 3]) -> f64 {
    let v = without_left(v);
    let shown = Shown::of(v);
    if shown.places == 0 {
        return 0.0;
    }
    let by_places = shown.half();
    let (by_digits, turned) = significant(v, shown.digits);
    let off = (norm(v) - 1.0).abs();
    if off > LEFT && off <= by_places.max(by_digits) {
        by_places.max(turned)
    } else {
        0.0
    }
}

fn without_left(v: [f64; 3]) -> [f64; 3] {
    v.map(|x| if x.abs() <= LEFT { 0.0 } else { x })
}

/// The digits numbers show.
#[derive(Clone, Copy, Debug, Default)]
struct Shown {
    /// The most decimals any has.
    places: i32,
    /// The most significant digits any has.
    digits: i32,
}

impl Shown {
    /// Those of `v`, by the shortest number that reads as each.
    fn of(v: [f64; 3]) -> Self {
        without_left(v)
            .into_iter()
            .fold(Self::default(), |most, x| {
                // With no exponent: 1.E-7 has seven decimals.
                let places = format!("{x}").split_once('.').map_or(0, |(_, d)| d.len());
                Self {
                    places: i32::try_from(places).unwrap_or(i32::MAX),
                    digits: read(x).1,
                }
                .and(most)
            })
    }

    /// The more of these and `other`.
    fn and(self, other: Self) -> Self {
        Self {
            places: self.places.max(other.places),
            digits: self.digits.max(other.digits),
        }
    }

    /// Half of the last decimal on each of three axes.
    fn half(self) -> f64 {
        3.0_f64.sqrt() * 0.5 * powi(10.0, -self.places)
    }
}

/// The size of `x`, the number of digits of the shortest number that reads as it, and the power of ten
/// of the first.
fn read(x: f64) -> (f64, i32, i32) {
    let text = format!("{:e}", x.abs());
    let (digits, power) = text.split_once('e').unwrap_or((&text, "0"));
    let digits = digits.bytes().filter(u8::is_ascii_digit).count();
    let digits = i32::try_from(digits).unwrap_or(i32::MAX);
    (x.abs(), digits, power.parse().unwrap_or(0))
}

/// How far a direction may be off if its three components are written with `most` significant
/// digits: each by half of the last of that many digits of its own.
/// The root of the sum of the squares, and how much of it can turn the direction.
///
/// An error of the largest component turns the direction only by as much as the other two are of the
/// length. Next to an axis that is next to nothing: the 1 of (1.E-7, 0, 1) has one digit, and does
/// not leave the direction open by half a radian.
fn significant(v: [f64; 3], most: i32) -> (f64, f64) {
    let mut off = v.map(read).map(|(x, _, power)| {
        // What was rounded to 1 was less, and its first digit a decimal.
        let half = 0.5 * powi(10.0, power.min(-1) + 1 - most);
        (x, if x > 0.0 { half } else { 0.0 })
    });
    off.sort_by(|a, b| a.0.total_cmp(&b.0));
    let [(a, of_a), (b, of_b), (_, of_largest)] = off;
    let all = norm([of_a, of_b, of_largest]);
    let turned = norm([of_a, of_b, 0.0]) + of_largest * norm([a, b, 0.0]);
    (all, turned.min(all))
}

/// The angle a direction may be off by the digits it is written with. [`rounded`] is what of the
/// error is square to it, and the exact one has the length 1: that is the angle's sine.
fn angle(v: Option<[f64; 3]>) -> f64 {
    v.map_or(0.0, |v| asin(rounded(v).min(1.0)))
}

/// How far axes with the directions `z` and `x` may be turned, in radians, by the digits these are
/// written with: Z by its own `a`, and X about it by both, as it is made square to Z. Of an `x` at
/// the angle `t` to Z that is (b + a |cos t|) / sin t, `b` being its own. On the way from the exact
/// directions to those written `t` is within `a` + `b` of what it is here, and the least sine and
/// the largest cosine there count. At most [`UNKNOWN`].
fn digits(z: Option<[f64; 3]>, x: Option<[f64; 3]>) -> f64 {
    turned(z, x, [angle(z), angle(x)])
}

/// The angle a direction may be off by if it was rounded to the digits `shown`, however exact it
/// seems.
fn at_most(v: Option<[f64; 3]>, shown: Shown) -> f64 {
    let Some(v) = v.filter(|_| shown.places > 0) else {
        return 0.0;
    };
    let (_, turned) = significant(without_left(v), shown.digits);
    let off = shown.half().max(turned) / norm(v);
    asin(off.min(1.0)).max(angle(Some(v)))
}

/// [`digits`] for a Z that is off by `a` and an X that is by `b`.
fn turned(z: Option<[f64; 3]>, x: Option<[f64; 3]>, [a, b]: [f64; 2]) -> f64 {
    if a + b <= 0.0 {
        return 0.0;
    }
    let t = asin(sine(z, x).unwrap_or(0.0).min(1.0)) - (a + b);
    if t > 0.0 {
        norm([a, (b + a * cos(t)) / sin(t), 0.0]).min(UNKNOWN)
    } else {
        UNKNOWN
    }
}

/// How far a place an occurrence gives may be off by the directions of its axes: by the digits they
/// are written with, and by the rounding of what is worked out from them. It is made of one placement or of two, what is in the first put on the second. An
/// error of either turns what is placed about the origin of the first: that is where the two meet,
/// so what is placed is as far from the one as from the other.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Written {
    /// The turn of both, in radians: a point is off by this for each millimetre from `about`.
    pub turn: f64,
    /// The same if the directions that seem exact, as (0.6, 0.8, 0), were rounded as well, to the
    /// digits the others show. No less than `turn`.
    ///
    /// Both are the most a point can go, and do not say that it goes to a certain place. A centre that is
    /// over its limit matches only where directions are found that are written with the same numbers
    /// and take it there. The file does not say either whether a direction such as (0.6, 0.8, 0) is
    /// exact. So one that is off by no more than this, and for which none are found, is not checked
    /// ([`Why::FewDigits`](crate::validation::Why::FewDigits)): to say that it differs could be false.
    /// The price is that a wrong centre as far from `about` as the right one is not found there. At
    /// another distance it differs, as no turn changes that. Where all directions of a placement are
    /// of whole numbers no digits show that they were rounded, and this allows nothing for it: with
    /// few decimals a right centre can still be said to differ there.
    pub open: f64,
    /// The origin of the first, in the frame of what is placed (mm).
    pub about: [f64; 3],
    /// The directions of the second, and of the first if there is one.
    pub(crate) hands: [Hand; 2],
    /// Whether the digits count for more of `open` than the rounding of numbers.
    pub(crate) rounded: bool,
}

impl Written {
    /// The place that puts what is in `from`, or in the frame it is in, on `to`.
    pub(crate) fn of(to: &Made, from: Option<&Made>) -> Self {
        let both = |of: &dyn Fn(&Made) -> f64| of(to) + from.map_or(0.0, of);
        // One program wrote both.
        let shown = to
            .shown()
            .and(from.map_or_else(Shown::default, Made::shown));
        let open = both(&|made| made.open(shown));
        Self {
            turn: both(&|made| made.turn + made.written).min(UNKNOWN),
            open: (both(&|made| made.turn) + open).min(UNKNOWN),
            about: from.map_or([0.0; 3], |f| f.map.translation_part().to_array()),
            hands: [to.hand(), from.map_or_else(Hand::default, Made::hand)],
            rounded: open > TURN,
        }
    }

    /// How far things of the weight `w` may be off together, times `w`, whose places times their
    /// weights add up to `sum`: by `turn`, and by `open`.
    pub(crate) fn moved(&self, sum: [f64; 3], w: f64) -> [f64; 2] {
        let ([x, y, z], [ax, ay, az]) = (sum, self.about);
        let far = norm([x - ax * w, y - ay * w, z - az * w]);
        [self.turn, self.open].map(|turn| if turn > 0.0 { known(turn * far) } else { 0.0 })
    }
}

/// The directions of one placement for Z, X and Y as the file has them, for the question whether others
/// would have been written so.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Hand {
    directions: [Option<[f64; 3]>; 3],
    /// Whether the digits leave open how the axes are made of them.
    unsure: bool,
}

/// How a program writes the numbers of a direction.
#[derive(Clone, Copy, Debug)]
enum Format {
    /// So many decimals.
    Decimals,
    /// So many significant digits.
    Significant,
}

impl Format {
    /// What `x` reads as when it is written so, with the digits `shown`.
    fn read_back(self, x: f64, shown: Shown) -> Option<f64> {
        let text = match self {
            Self::Decimals => format!("{x:.*}", usize::try_from(shown.places).ok()?),
            Self::Significant => {
                format!("{x:.*e}", usize::try_from(shown.digits - 1).ok()?)
            }
        };
        text.parse().ok()
    }
}

/// A direction as it is written, the unit vector the reader makes of it, and at most how far each
/// component of the one that was rounded may be from it: nowhere where it is taken as exact. Just
/// under a power of ten a number has a digit more, and may be off by a tenth of that only: `off` is to
/// look for directions, and [`Direction::is`] says whether one is written so.
#[derive(Clone, Copy, Debug)]
struct Direction {
    written: Vec3,
    unit: Vec3,
    off: Option<[f64; 3]>,
    by: Format,
    shown: Shown,
}

impl Direction {
    fn of(v: [f64; 3], by: Format) -> Option<Self> {
        let unit = *vec(v).normalized()?;
        let shown = Shown::of(v);
        if rounded(v) <= 0.0 {
            return Some(Self {
                written: unit,
                unit,
                off: None,
                by,
                shown,
            });
        }
        let v = without_left(v);
        let off = v.map(read).map(|(x, _, power)| match by {
            Format::Decimals => 0.5 * powi(10.0, -shown.places),
            Format::Significant if x > 0.0 => 0.5 * powi(10.0, power.min(-1) + 1 - shown.digits),
            Format::Significant => 0.0,
        });
        Some(Self {
            written: vec(v),
            unit,
            off: Some(off),
            by,
            shown,
        })
    }

    /// Whether the unit vector `v` is written as this is: with the same digits, or, where this is
    /// exact, by being it.
    fn is(&self, v: Vec3) -> bool {
        if self.off.is_none() {
            let by = (v - self.written).to_array();
            return by.into_iter().all(|by| by.abs() <= LEFT);
        }
        without_left(v.to_array())
            .into_iter()
            .zip(self.written.to_array())
            .all(|(x, written)| self.by.read_back(x, self.shown) == Some(written))
    }
}

/// `v` turned by the angle `by` round the unit vector `axis`.
fn round(v: Vec3, axis: Vec3, by: f64) -> Vec3 {
    let along = axis * axis.dot(v);
    let across = v - along;
    along + across * cos(by) + axis.cross(across) * sin(by)
}

/// The angle round the unit vector `axis` that takes `a` to the side `b` is on.
fn angle_round(axis: Vec3, a: Vec3, b: Vec3) -> f64 {
    let across = a - axis * axis.dot(a);
    atan2(axis.dot(across.cross(b)), across.dot(b))
}

impl Hand {
    /// Z, X and the Y that is given, the first two exact where the file gives none; `None` where axes
    /// turned with the directions would not be made of them: where it is unsure, or X is the reader's
    /// choice for a Z that was rounded.
    fn read(&self, by: Format) -> Option<[Option<Direction>; 3]> {
        let [z, x, y] = self.directions;
        let z = Direction::of(z.unwrap_or([0.0, 0.0, 1.0]), by)?;
        if self.unsure || (x.is_none() && z.off.is_some()) {
            return None;
        }
        let of = |v: Option<[f64; 3]>| match v {
            Some(v) => Direction::of(v, by).map(Some),
            None => Some(None),
        };
        let x = x.unwrap_or_else(|| crate::geom::default_ref(z.unit).to_array());
        Some([Some(z), of(Some(x))?, of(y)?])
    }
}

/// Whether there is a turn that takes `a` to within `slack` of `b`, and each direction of `hand` to
/// one that is written as it is. It is worked out and then tried: `false` says that this one is none.
fn reaches(hand: &[Option<Direction>; 3], a: Vec3, b: Vec3, slack: f64) -> bool {
    let given = || hand.iter().flatten();
    // Halfway into what is allowed, as the digits may just not reach `b` itself.
    let off = (a - b).length();
    let goal = b + (a - b) * (0.5 * slack / off).min(1.0);
    let ends = |end: Vec3| (end - b).length() <= slack;
    // A direction that is exact stays, and the turn is round it.
    if let Some(axis) = given().find(|d| d.off.is_none()).map(|d| d.unit) {
        let by = angle_round(axis, a, goal);
        return ends(round(a, axis, by)) && given().all(|d| d.is(round(d.unit, axis, by)));
    }
    // The least turn there, and one round where it ends.
    let Some(end) = goal.normalized().map(|v| *v) else {
        return false;
    };
    let least = |v: Vec3| {
        let axis = a.cross(goal).normalized();
        axis.map_or(v, |axis| round(v, *axis, angle_round(*axis, a, goal)))
    };
    // Each component of each direction goes by the second as by a line, near enough to find it.
    let (mut low, mut high) = (f64::NEG_INFINITY, f64::INFINITY);
    for d in given() {
        let at = least(d.unit);
        let by = (d.written - at).to_array().into_iter();
        let rate = end.cross(at).to_array();
        for ((by, rate), off) in by.zip(rate).zip(d.off.unwrap_or_default()) {
            if rate != 0.0 {
                let (one, other) = ((by - off) / rate, (by + off) / rate);
                low = low.max(one.min(other));
                high = high.min(one.max(other));
            }
        }
    }
    let by = 0.5 * (low + high);
    by.is_finite()
        && ends(round(least(a), end, by))
        && given().all(|d| d.is(round(least(d.unit), end, by)))
}

/// The one place whose axes the digits may have turned, of all that some bodies stand in. The bodies
/// are turned about its origin as one, so their centre keeps its distance from it whatever the digits
/// were.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Turn {
    written: Written,
    /// The place itself.
    map: Affine,
    /// Those around it.
    out: Affine,
    /// Its number among the places something is reached through: what has the same one is turned as one.
    /// `None` for another, which nothing else is known to share.
    place: Option<usize>,
    /// How much further its turn may take what is in it, for each millimetre from its origin in the
    /// outermost frame, than there: 1 where all maps scale all ways alike. It is made of the maps one by one ([`Level`]).
    carry: f64,
}

/// Which of the places some things stand in may be turned by the digits its axes are written with.
#[derive(Clone, Copy, Debug, PartialEq)]
#[allow(clippy::large_enum_variant)] // a plain `Copy` value, held inline in each sum
pub(crate) enum Turns {
    /// None.
    None,
    /// This one, and all of them stand in it.
    One(Turn),
    /// More than one, or one that only some of them stand in.
    Several,
}

impl Turns {
    /// Those of these things and of `more` beside them.
    pub(crate) fn beside(self, more: Self) -> Self {
        match (self, more) {
            (Self::None, Self::None) => Self::None,
            (Self::One(a), Self::One(b)) if a.place.is_some() && a.place == b.place => self,
            _ => Self::Several,
        }
    }
}

/// How far from square, or from one length, the images of a map's axes may be, relatively, for it to
/// scale every area alike.
const SIMILAR: f64 = 1e-9;

/// By how much `map` scales, where it scales all ways alike and keeps what is square so.
pub(crate) fn alike(map: &Affine) -> Option<f64> {
    let (ax, ay, az) = (map.x_axis(), map.y_axis(), map.z_axis());
    let [x, y, z] = [ax, ay, az].map(|a| norm(a.to_array()));
    let scale = (x + y + z) / 3.0;
    let even = |l: f64| (l - scale).abs() <= SIMILAR * scale;
    // Of the axes as long as one or so: the product of two that are very small is lost.
    let unit = |a: Vec3| vec(a.to_array().map(|x| x / scale));
    let square = |a: Vec3, b: Vec3| unit(a).dot(unit(b)).abs() <= SIMILAR;
    let all = map.is_finite() && scale > 0.0 && even(x) && even(y) && even(z);
    (all && square(ax, ay) && square(ay, az) && square(az, ax)).then_some(scale)
}

/// The images of a map's axes.
fn axes_of(map: &Affine) -> [Vec3; 3] {
    [map.x_axis(), map.y_axis(), map.z_axis()]
}

/// The largest component of the three, and they in units of it: no product of two is lost then that
/// says anything beside the largest. `None` where there is none, or one is no number.
fn in_units([a, b, c]: [Vec3; 3]) -> Option<(f64, [Vec3; 3])> {
    let largest = |v: Vec3| {
        v.to_array()
            .into_iter()
            .fold(0.0, |m: f64, x| m.max(x.abs()))
    };
    let most = largest(a).max(largest(b)).max(largest(c));
    let by = |v: Vec3| vec(v.to_array().map(|x| x / most));
    let finite = a.is_finite() && b.is_finite() && c.is_finite();
    (finite && most > 0.0).then(|| (most, [by(a), by(b), by(c)]))
}

/// At most how much longer a vector is by the matrix of these columns, or of these rows. It is that,
/// but for rounding up, where they are square to each other.
fn longest(axes: [Vec3; 3]) -> f64 {
    let Some((most, axes)) = in_units(axes) else {
        return if axes.iter().all(|a| *a == Vec3::ZERO) {
            f64::MIN_POSITIVE
        } else {
            f64::INFINITY
        };
    };
    // The most a row of the transpose times the matrix adds up to: no less than its largest
    // eigenvalue, which is the square of what is asked.
    let rows = axes.map(|a| axes.iter().map(|b| a.dot(*b).abs()).sum::<f64>());
    let by = rows.into_iter().fold(0.0, f64::max).sqrt();
    let by = by.min(norm(axes.map(|a| norm(a.to_array()))));
    times(by * (1.0 + 16.0 * f64::EPSILON), most)
}

/// At most how much longer `map` makes a vector. The mean [`alike`] gives is not that: where the lengths
/// are not quite one it is below the largest.
fn stretch(map: &Affine) -> f64 {
    longest(axes_of(map))
}

/// At most how much longer what undoes `map` makes a vector; all there is where it can't be told.
fn stretch_back(map: &Affine) -> f64 {
    let Some((most, [a, b, c])) = in_units(axes_of(map)) else {
        return f64::INFINITY;
    };
    let across = b.cross(c);
    let volume = a.dot(across);
    let rows = [across, c.cross(a), a.cross(b)].map(|r| vec(r.to_array().map(|x| x / volume)));
    // How far these times the map are from doing nothing: what truly undoes it is longer by no more
    // than that leaves.
    let [x, y, z] = rows.map(|r| vec([r.dot(a), r.dot(b), r.dot(c)]));
    let off = norm([x - Vec3::X, y - Vec3::Y, z - Vec3::Z].map(|v| norm(v.to_array())));
    if off < 0.5 {
        known(longest(rows) / (1.0 - off) / most).max(f64::MIN_POSITIVE)
    } else {
        f64::INFINITY
    }
}

/// The mapped items a body or a mesh is reached through, by what the digits of their placements leave
/// open of where it is ([`Written`] says it for an occurrence).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Through(Option<Arc<Level>>);

/// One of them. The exact places differ from those that are read by a sum with a term for each: the
/// exact ones around it, the difference it makes itself, and those in it as they are read. So each turns
/// what is read, about its own origin, and that difference goes out through the maps around it one by
/// one. Their product does not say how far: one map may stretch what the next makes small again, and a
/// turn between the two is stretched all the same.
#[derive(Debug, PartialEq)]
struct Level {
    turn: Turn,
    /// [`stretch`] of its map times that of each around it.
    stretch: f64,
    above: Through,
}

/// How much further than its image by `all` a vector may be after maps that stretch it by no more than
/// `stretch`, one by one, and that `all` is the product of. That is no less than 1: less says that a number
/// was lost. So does more than the rounding of the product leaves of it.
fn carry(stretch: f64, all: &Affine) -> f64 {
    let by = stretch * stretch_back(all);
    let rounding = 256.0 * f64::EPSILON * by;
    if by > 0.5 && rounding < 0.5 {
        (by / (1.0 - rounding)).max(1.0)
    } else {
        f64::INFINITY
    }
}

impl Through {
    /// These and `turn` within them, number `place`, `out` being the map from the frame around it to
    /// that of the part.
    pub(crate) fn and(&self, turn: &Turn, place: usize, out: Affine) -> Self {
        let stretch = times(self.stretch(), stretch(&turn.map));
        Self(Some(Arc::new(Level {
            turn: Turn {
                out,
                place: Some(place),
                carry: carry(stretch, &(out * turn.map)),
                ..*turn
            },
            stretch,
            above: self.clone(),
        })))
    }

    /// At most how much longer a vector is after all of their maps, one by one.
    pub(crate) fn stretch(&self) -> f64 {
        self.0.as_ref().map_or(1.0, |level| level.stretch)
    }

    /// Whether there are any.
    pub(crate) const fn any(&self) -> bool {
        self.0.is_some()
    }

    fn turns(&self) -> impl Iterator<Item = &Turn> {
        let levels = core::iter::successors(self.0.as_deref(), |l| l.above.0.as_deref());
        levels.map(|l| &l.turn)
    }
}

/// The places one body has in a part, of which it is not known which a copy of it is at.
#[derive(Debug, Default)]
pub(crate) struct Places<'a> {
    first: Option<&'a Through>,
    /// How many there are.
    count: usize,
    /// What each is turned about: the number of the place, where that is, and by how much, by
    /// [`Written::turn`] and by [`Written::open`].
    about: Vec<(usize, Vec3, [f64; 2])>,
    /// Whether the directions of any were rounded.
    rounded: bool,
}

impl<'a> Places<'a> {
    pub(crate) fn add(&mut self, through: &'a Through) {
        self.first.get_or_insert(through);
        for turn in through.turns() {
            let Written { turn: a, open, .. } = turn.written;
            let by = [a, open].map(|a| times(a, turn.carry));
            self.about.push((self.count, turn.centre(), by));
            self.rounded |= turn.written.rounded;
        }
        self.count += 1;
    }

    /// What they come to. A body copied many times is asked about for each copy, so that no answer may
    /// go through all the places again.
    pub(crate) fn around(self) -> Around<'a> {
        if let (1, Some(first)) = (self.count, self.first) {
            return Around::One(first);
        }
        let mut span = [(f64::INFINITY, f64::NEG_INFINITY); 3];
        for (_, centre, _) in &self.about {
            for ((low, high), c) in span.iter_mut().zip(centre.to_array()) {
                (*low, *high) = (low.min(c), high.max(c));
            }
        }
        let middle = span.map(|(low, high)| 0.5 * (low + high));
        let (mut by, mut more) = ([0.0_f64; 2], [0.0_f64; 2]);
        for place in self.about.chunk_by(|a, b| a.0 == b.0) {
            let (mut sums, mut offs) = ([0.0; 2], [0.0; 2]);
            for (_, centre, turn) in place {
                let far = (*centre - vec(middle)).length();
                for ((sum, off), turn) in sums.iter_mut().zip(&mut offs).zip(turn) {
                    *sum += turn;
                    *off += times(*turn, far);
                }
            }
            for (most, sum) in by.iter_mut().zip(sums) {
                *most = most.max(sum);
            }
            for (most, off) in more.iter_mut().zip(offs) {
                *most = most.max(off);
            }
        }
        Around::Any {
            middle,
            by,
            more,
            rounded: self.rounded,
        }
    }
}

/// `by` times `far`, or all there is where that is no number; nothing by nothing, however far. A product
/// of two that are something is something, however small: what it is times next may be large.
fn times(by: f64, far: f64) -> f64 {
    if by == 0.0 || far == 0.0 {
        0.0
    } else {
        known(by * far).max(f64::MIN_POSITIVE)
    }
}

/// How far the digits of [`Places`] leave open where something in them is.
#[derive(Debug)]
pub(crate) enum Around<'a> {
    /// There is one place.
    One(&'a Through),
    /// It may be at any of several.
    Any {
        /// The middle of what they are turned about.
        middle: [f64; 3],
        /// By how much the most turned of them is, by [`Written::turn`] and by [`Written::open`].
        by: [f64; 2],
        /// The most that comes to at the middle, mm.
        more: [f64; 2],
        /// Whether the directions of any were rounded.
        rounded: bool,
    },
}

impl Around<'_> {
    /// [`Digits::of`] the one place. Of several, no less than the most of them: as if what turns the
    /// most were at the middle, and what that leaves out on top.
    pub(crate) fn digits(&self, at: [f64; 3], half: f64) -> Digits {
        match *self {
            Self::One(through) => Digits::of(through, at, half),
            Self::Any {
                middle,
                by,
                more,
                rounded,
            } => {
                let far = (vec(at) - vec(middle)).length() + half;
                let ([turn, open], [turn_more, open_more]) = (by.map(|by| times(by, far)), more);
                let (turn, open) = (turn + turn_more, open + open_more);
                Digits {
                    turn,
                    open,
                    others: open,
                    turns: if rounded { Turns::Several } else { Turns::None },
                }
            }
        }
    }
}

/// How far the digits its places are written with let something be from where it is, mm.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Digits {
    /// By [`Written::turn`].
    pub(crate) turn: f64,
    /// By [`Written::open`].
    pub(crate) open: f64,
    /// What of `open` is not by the one place of `turns`.
    pub(crate) others: f64,
    pub(crate) turns: Turns,
}

impl Digits {
    /// Nothing is left open.
    pub(crate) const NONE: Self = Self {
        turn: 0.0,
        open: 0.0,
        others: 0.0,
        turns: Turns::None,
    };

    /// Of what is reached `through` these places and is no more than `half` mm from `at`, in the frame
    /// of the part.
    pub(crate) fn of(through: &Through, at: [f64; 3], half: f64) -> Self {
        through.turns().fold(Self::NONE, |sum, turn| {
            let [by, open] = turn.charge(at, half);
            let rigid = alike(&turn.map).is_some() && alike(&turn.out).is_some();
            let turns = if !turn.written.rounded {
                Turns::None
            } else if rigid {
                Turns::One(*turn)
            } else {
                Turns::Several
            };
            let others = if turns == Turns::None { open } else { 0.0 };
            sum.within(&Self {
                turn: by,
                open,
                others,
                turns,
            })
        })
    }

    /// These and what `more` places around or in them add.
    pub(crate) fn within(&self, more: &Self) -> Self {
        Self {
            turn: self.turn + more.turn,
            open: self.open + more.open,
            others: self.others + more.others,
            turns: match (self.turns, more.turns) {
                (Turns::None, turns) | (turns, Turns::None) => turns,
                _ => Turns::Several,
            },
        }
    }

    /// These or `more`, for things beside each other: the larger of the two.
    pub(crate) fn beside(&self, more: &Self) -> Self {
        Self {
            turn: self.turn.max(more.turn),
            open: self.open.max(more.open),
            others: self.others.max(more.others),
            turns: self.turns.beside(more.turns),
        }
    }

    /// These of what `through` puts in the frame around it, by `map` in all.
    pub(crate) fn moved(&self, map: &Affine, through: &Through) -> Self {
        let even = alike(map);
        let by = stretch(map).max(through.stretch());
        Self {
            turn: times(self.turn, by),
            open: times(self.open, by),
            others: times(self.others, by),
            turns: match self.turns {
                Turns::One(turn) if even.is_some() => Turns::One(turn.moved(map)),
                Turns::One(_) => Turns::Several,
                turns => turns,
            },
        }
    }
}

impl Turn {
    /// That of a place that puts things by `map`.
    pub(crate) fn of(written: Written, map: Affine) -> Self {
        Self {
            written,
            map,
            out: Affine::IDENTITY,
            place: None,
            carry: carry(stretch(&map), &map),
        }
    }

    /// This in the frame `map` puts it in. It has no number there: another map may put it elsewhere.
    pub(crate) fn moved(&self, map: &Affine) -> Self {
        Self {
            out: *map * self.out,
            place: None,
            ..*self
        }
    }

    /// The origin it turns about, in the frame around it.
    fn about(&self) -> Vec3 {
        self.map.apply_vec(vec(self.written.about)) + self.map.translation_part()
    }

    /// The origin it turns about, in the outermost frame.
    fn centre(&self) -> Vec3 {
        self.out.apply_vec(self.about()) + self.out.translation_part()
    }

    /// How far what is no more than `half` mm from `at` may go by the turn: by [`Written::turn`] and by
    /// [`Written::open`].
    fn charge(&self, at: [f64; 3], half: f64) -> [f64; 2] {
        let far = ((vec(at) - self.centre()).length() + half) * self.carry;
        let Written { turn, open, .. } = self.written;
        [turn, open].map(|turn| times(turn, far))
    }

    /// Whether `stated` is as far from the origin of the place as `found`, to `slack` mm. Whatever its
    /// directions were, no turn takes a point nearer to it or further from it.
    pub(crate) fn keeps(&self, found: [f64; 3], stated: [f64; 3], slack: f64) -> bool {
        let about = self.centre();
        let (p, q) = (vec(found) - about, vec(stated) - about);
        let slack = slack + TURN * (p.length() + about.length());
        (q.length() - p.length()).abs() <= slack
    }

    /// Whether directions are known that are written as those of the place are, and that take what is
    /// at `found` to within `slack` mm of `stated`. They are looked for in one placement of a pair,
    /// with the other as it is read. `false` says that none was found, and not that there is none:
    /// a direction that is taken as exact here, as (0, 0, 1), may have been rounded to that
    /// ([`Written::open`]), and both placements may have been.
    pub(crate) fn takes(&self, found: [f64; 3], stated: [f64; 3], slack: f64) -> bool {
        let (Some(back), Some(within)) = (self.out.inverse(), self.map.inverse()) else {
            return false;
        };
        let into = |at| back.apply_vec(vec(at)) + back.translation_part() - self.about();
        let (p, q) = (into(found), into(stated));
        // In the frame of the first placement of a pair the bodies stay, and the place goes the other
        // way.
        let (first_p, first_q) = (within.apply_vec(p), within.apply_vec(q));
        let off = (vec(found) - vec(stated)).length();
        // `slack` where `off` is as long as `there`.
        let slack = |there: Vec3| slack * (there.length() / off);
        let [to, from] = self.written.hands;
        [Format::Decimals, Format::Significant]
            .into_iter()
            .any(|by| {
                let (Some(to), Some(from)) = (to.read(by), from.read(by)) else {
                    return false;
                };
                let as_read =
                    |hand: &[Option<Direction>; 3]| hand.iter().flatten().all(|d| d.is(d.unit));
                (as_read(&from) && reaches(&to, p, q, slack(p - q)))
                    || (as_read(&to) && reaches(&from, first_q, first_p, slack(first_p - first_q)))
            })
    }
}

impl Made {
    /// `AXIS2_PLACEMENT_3D` `p`; `None` where it has no map. Its axes are unit and square to each
    /// other however near its directions are.
    pub(crate) fn placement(p: &Placement) -> Option<Self> {
        let turn = by_sine(sine(p.axis, p.ref_direction).unwrap_or(0.0));
        Some(Self {
            map: crate::products::placement(p)?,
            written: digits(p.axis, p.ref_direction),
            directions: [p.axis, p.ref_direction, None],
            side: None,
            turn,
            shear: turn.min(CHARGED),
            even: true,
        })
    }

    /// `CARTESIAN_TRANSFORMATION_OPERATOR_3D` `o`; `None` where it has no map. Its axes are not
    /// made square again, and its Y goes by what the other two leave of `axis2`.
    fn operator(o: &Operator) -> Option<Self> {
        let (map, [x, _, z], product) = crate::products::operator_axes(o)?;
        let first = sine(o.axis3, o.axis1).unwrap_or(0.0);
        // Of `axis2` to the plane of the others, on the side of their product.
        let second = o.axis2.map_or(Vec3::Y, vec).length_and_unit();
        let second = second.map_or(0.0, |(_, v)| v.dot(z.cross(x)));
        // `axis2` says no more than on which side of the plane of the others Y is. Its digits, and
        // theirs, leave that open where it is as near to that plane as they allow it to be off.
        let written = digits(o.axis3, o.axis1);
        let either = written + angle(o.axis2);
        let written = if either > 0.0 && !product && second.abs() <= either {
            UNKNOWN
        } else {
            written
        };
        let turn = if !product {
            by_sine(first * second.abs())
        } else if first * second > NOISE || flat(o) {
            by_sine(first)
        } else {
            // Nothing says that Y is not the other way.
            UNKNOWN
        };
        Some(Self {
            map,
            written,
            directions: [o.axis3, o.axis1, o.axis2],
            side: (!product).then_some(second.abs()),
            turn,
            // The product is square to the others whichever way it is.
            shear: if product { by_sine(first) } else { turn },
            even: {
                let first = o.scale.unwrap_or(1.0).abs();
                let is = |scale: Option<f64>| scale.is_none_or(|s| s.abs() == first);
                is(o.scale2) && is(o.scale3)
            },
        })
    }

    pub(crate) fn frame(f: &Frame) -> Option<Self> {
        match f {
            Frame::Placement(p) => Self::placement(p),
            Frame::Operator(o) => Self::operator(o),
        }
    }

    pub(crate) const fn map(&self) -> &Affine {
        &self.map
    }

    /// The digits its directions show.
    fn shown(&self) -> Shown {
        let each = self.directions.iter().flatten().map(|&v| Shown::of(v));
        each.fold(Shown::default(), Shown::and)
    }

    /// Its directions.
    fn hand(&self) -> Hand {
        Hand {
            directions: self.directions,
            unsure: self.written >= UNKNOWN,
        }
    }

    /// How far its axes may be turned if each of its directions was rounded to the digits `shown`; not
    /// at all where they are all of whole numbers.
    fn open(&self, shown: Shown) -> f64 {
        if self.shown().places == 0 {
            return 0.0;
        }
        let [z, x, y] = self.directions;
        let off = turned(z, x, [z, x].map(|v| at_most(v, shown)));
        let either = off + at_most(y, shown);
        if either > 0.0 && self.side.is_some_and(|side| side <= either) {
            UNKNOWN
        } else {
            off
        }
    }

    /// Whether more of its turn is uncertain than is charged to the sides.
    fn uncertain(&self) -> bool {
        self.turn > self.shear
    }
}

/// At most how much longer `map` makes a vector.
pub(crate) fn scale(map: &Affine) -> f64 {
    norm([map.x_axis(), map.y_axis(), map.z_axis()].map(|a| norm(a.to_array())))
}

fn from(map: &Affine) -> f64 {
    norm(map.translation_part().to_array())
}

/// `error`, or all there is where it is no number: the larger of two leaves that out.
fn known(error: f64) -> f64 {
    if error.is_nan() { f64::INFINITY } else { error }
}

/// Places in places, the outermost first, and how far what is in the last may be from where the
/// file puts it, in the frame around the first.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Turned {
    map: Affine,
    /// Whatever is moved, mm.
    at: f64,
    /// And by how far it is from the origin of its own frame.
    by: f64,
    /// By how much of its length there a side is off.
    sheared: f64,
    /// Whether all of them scale all ways alike.
    even: bool,
    /// Whether the turn of one is uncertain.
    uncertain: bool,
    /// Whether one further out than that does not scale all ways alike.
    distorts: bool,
}

impl Turned {
    /// No place.
    pub(crate) const NONE: Self = Self {
        map: Affine::IDENTITY,
        at: 0.0,
        by: 0.0,
        sheared: 0.0,
        even: true,
        uncertain: false,
        distorts: false,
    };

    /// These with what is put from `origin`, or from the frame it is in, to `target`. `None` for
    /// an origin with no inverse.
    pub(crate) fn then(&self, target: &Made, origin: Option<&Made>) -> Option<Self> {
        let (back, wide, own, shear) = match origin {
            Some(o) => (o.map.inverse()?, scale(&o.map), o.turn, o.shear),
            None => (Affine::IDENTITY, 0.0, 0.0, 0.0),
        };
        let out = origin.map_or(0.0, |o| from(&o.map));
        let (outer, to, in_it) = (scale(&self.map), scale(&target.map), scale(&back));
        let local = target.map * back;
        // Off in the target's own axes, and in the origin's, whose inverse is.
        let of = |target: f64, origin: f64| to * in_it * (target + in_it * wide * origin);
        let turn = of(target.turn, own);
        let map = self.map * local;
        let origins = read_error(from(&target.map) + to * in_it * out);
        // The inverse of the origin turns first and scales then.
        let even = self.even && target.even && origin.is_none_or(|o| o.even);
        let from_origin = origin.is_some_and(Made::uncertain);
        Some(Self {
            map,
            at: self.at
                + self.by * from(&local)
                + outer * (turn * out + origins)
                + read_error(from(&map)),
            by: self.by * scale(&local) + outer * turn,
            sheared: self.sheared * scale(&local) + outer * of(target.shear, shear),
            even,
            uncertain: self.uncertain || target.uncertain() || from_origin,
            distorts: self.distorts || (target.uncertain() && !self.even) || (from_origin && !even),
        })
    }

    /// How far a point `far` mm from the origin of its own frame may be off, mm.
    pub(crate) fn moved(&self, far: f64) -> f64 {
        known(self.at + self.by * far)
    }

    /// How far a side may be off, as a part of its length in its own frame.
    pub(crate) fn sheared(&self) -> f64 {
        known(self.sheared)
    }

    /// Whether a turn among them is uncertain.
    pub(crate) const fn uncertain(&self) -> bool {
        self.uncertain
    }

    /// Whether the size of what is in the last is unknown, as an uncertain turn says which way it
    /// is stretched; `turned`: what is in it has an uncertain turn of its own.
    pub(crate) const fn distorts(&self, turned: bool) -> bool {
        self.distorts || (turned && !self.even)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_base::hash::Rng;
    use scx_num::vector3d::Point3;

    use super::*;

    /// Numbers as a file writes them.
    #[derive(Clone, Copy, Debug)]
    enum Digits {
        Decimals(usize),
        Significant(usize),
    }

    impl Digits {
        fn of(self, x: f64) -> f64 {
            let text = match self {
                Self::Decimals(n) => format!("{x:.n$}"),
                Self::Significant(n) => format!("{x:.*e}", n - 1),
            };
            text.parse().unwrap()
        }
    }

    fn axes(z: [f64; 3], x: [f64; 3]) -> Made {
        Made::placement(&Placement {
            origin: [0.0; 3],
            axis: Some(z),
            ref_direction: Some(x),
        })
        .unwrap()
    }

    /// The angle of the turn between the axes of the two.
    fn between(a: &Made, b: &Made) -> f64 {
        let of = |m: &Made| [m.map.x_axis(), m.map.y_axis(), m.map.z_axis()];
        let apart = of(a).into_iter().zip(of(b)).map(|(a, b)| (a - b).length());
        let apart: Vec<f64> = apart.collect();
        2.0 * asin((norm([apart[0], apart[1], apart[2]]) / 8.0_f64.sqrt()).min(1.0))
    }

    /// Just under a power of ten a number has a digit more: with three digits 0.1 is what 0.09995 to
    /// 0.1005 are written as. With three decimals it is 0.0995 to 0.1005. So 1 begins at 0.9995 either
    /// way, as what is less has a decimal for its first digit.
    #[test]
    fn a_direction_is_written_as_one_only_with_its_own_digits() {
        use Format::{Decimals, Significant};
        // A direction, the component that is changed, and what is written so and what is not.
        for (written, by, k, is, not) in [
            (
                [0.1, 0.995, 0.0],
                Significant,
                0,
                [0.099_96, 0.100_4],
                [0.099_94, 0.100_6],
            ),
            (
                [0.1, 0.995, 0.0],
                Decimals,
                0,
                [0.099_6, 0.100_4],
                [0.099_4, 0.100_6],
            ),
            (
                [0.01, 0.999_95, 0.0],
                Significant,
                0,
                [0.009_999_96, 0.010_000_4],
                [0.009_999_94, 0.010_000_6],
            ),
            (
                [0.01, 0.999_95, 0.0],
                Decimals,
                0,
                [0.009_996, 0.010_004],
                [0.009_994, 0.010_006],
            ),
            (
                [0.031_6, 1.0, 0.0],
                Significant,
                1,
                [0.999_6, 1.0],
                [0.999_4, 0.99],
            ),
            (
                [0.031_6, 1.0, 0.0],
                Decimals,
                1,
                [0.999_96, 1.0],
                [0.999_94, 0.99],
            ),
        ] {
            for sign in [1.0, -1.0] {
                let direction = Direction::of(written.map(|x| sign * x), by).unwrap();
                assert!(direction.off.is_some(), "{direction:?}");
                let with = |x: f64| {
                    let mut v = written;
                    v[k] = x;
                    direction.is(vec(v) * sign)
                };
                assert_eq!(is.map(with), [true; 2], "{direction:?}");
                assert_eq!(not.map(with), [false; 2], "{direction:?}");
            }
        }
    }

    /// The reader makes a direction unit, and that may be another in its digits: 0.1 of this one is
    /// 0.0999941, which is 0.09999 with four digits. A placement that stands as it is read has to be
    /// written as it is too.
    #[test]
    fn a_direction_made_unit_may_be_written_in_another_way() {
        let of = |by| Direction::of([0.1, 0.6, 0.793_8], by).unwrap();
        let by_digits = of(Format::Significant);
        assert!(!by_digits.is(by_digits.unit));
        let by_places = of(Format::Decimals);
        assert!(by_places.is(by_places.unit));
    }

    /// Exact axes against those of their directions written with some number of digits: they are
    /// turned by no more than is said, and by more than half of it at the worst. 50,000 turns in each
    /// format: any way round; within a hundredth to a millionth of an axis; about an axis, where a
    /// zero is written as such or as what is left of one; and with the second direction not square to
    /// the first, down to a hundredth of a radian from it.
    #[test]
    fn axes_are_turned_by_no_more_than_their_digits_say() {
        for digits in [
            Digits::Significant(6),
            Digits::Significant(7),
            Digits::Significant(15),
            Digits::Decimals(5),
            Digits::Decimals(7),
        ] {
            let mut draw = Rng::new(1111);
            let mut worst = 0.0_f64;
            for k in 0..50_000 {
                let mut one = || draw.next_signed_unit();
                let mut z = [one(), one(), one()];
                let other = [one(), one(), one()];
                if k % 4 == 1 {
                    // 1e-2 to 1e-6.
                    let small = powi(0.1, 2 + (k / 4) % 5);
                    (z[0], z[1]) = (z[0] * small, z[1] * small);
                } else if k % 4 == 2 {
                    z[k as usize / 4 % 3] = 0.0;
                }
                let [Some(z), Some(other)] = [z, other].map(|v| vec(v).normalized().map(|u| *u))
                else {
                    continue;
                };
                let square = *(other - z * other.dot(z)).normalized().unwrap();
                let x = if k % 4 == 3 {
                    *(z + square * powi(0.5, k / 4 % 7)).normalized().unwrap()
                } else {
                    square
                };
                let (z, x) = (z.to_array(), x.to_array());
                let left = [0.0, 6.1e-17, 6.123_233_995_736_766e-17, 1e-20][k as usize / 16 % 4];
                let written = |v: [f64; 3]| v.map(|x| if x == 0.0 { left } else { digits.of(x) });
                let (wz, wx) = (written(z), written(x));
                // What is written as an axis itself says nothing of a turn that was rounded away.
                let axis = |v: [f64; 3]| v.iter().filter(|x| x.abs() > LEFT).count() < 2;
                if axis(wz) || axis(wx) {
                    continue;
                }
                let made = axes(wz, wx);
                let (off, said) = (between(&axes(z, x), &made), made.turn + made.written);
                // 1e-12: what the exact axes and the angle are worked out to.
                assert!(
                    off <= said + 1e-12,
                    "{digits:?} {k}: {off:e} {said:e} {wz:?} {wx:?}"
                );
                if made.written > 1e-9 {
                    worst = worst.max(off / said);
                }
            }
            let fine = matches!(digits, Digits::Significant(15));
            assert!(fine || worst > 0.5, "{digits:?} {worst}");
        }
    }

    /// Two directions as near to each other as their digits are coarse leave the turn about the
    /// first open, and an operator's `axis2` as near to the plane of the other two leaves open on
    /// which side of it Y is: such axes may be turned round. Off that plane its digits do not count.
    #[test]
    fn directions_nearer_than_their_digits_leave_the_turn_open() {
        let near = axes([0.267, 0.535, 0.802], [0.268, 0.535, 0.801]);
        assert!(near.written >= UNKNOWN, "{}", near.written);
        let turn = |y: [f64; 3]| {
            let operator = Operator {
                axis1: Some([0.8, 0.6, 0.0]),
                axis2: Some(y),
                origin: [0.0; 3],
                scale: None,
                axis3: Some([0.0, 0.0, 1.0]),
                scale2: None,
                scale3: None,
            };
            Made::frame(&Frame::Operator(operator)).unwrap().written
        };
        assert!(turn([0.801, 0.6, 0.0]) >= UNKNOWN);
        assert!(turn([-0.601, 0.8, 0.0]) <= 0.0);
        assert!(turn([-0.6, 0.8, 0.0]) <= 0.0);
    }

    /// The exact direction is within what is said of the one written with fewer digits, and what is
    /// said is no more than the root of three halves of the last place. One that is what it says has
    /// nothing said of it, nor has one with all its digits.
    #[test]
    fn a_direction_is_rounded_by_the_digits_it_has() {
        // (1, 2, 3) made unit, to 17 places.
        let exact = [
            0.267_261_241_912_424_4,
            0.534_522_483_824_848_8,
            0.801_783_725_737_273_2,
        ];
        for (written, last) in [
            ([0.267, 0.535, 0.802], 1e-3),
            ([0.267_26, 0.534_52, 0.801_78], 1e-5),
            ([0.267_261_2, 0.534_522_5, 0.801_783_7], 1e-7),
        ] {
            let off = norm([0, 1, 2].map(|i: usize| written[i] - exact[i]));
            let said = rounded(written);
            assert!(off <= said && said < 0.87 * last, "{off:e} {said:e}");
        }
        // The finest place counts, as a writer may leave out zeros, and with an exponent too:
        // 1.E-7 has seven.
        // And next to an axis the 1 says no less than the others do.
        for (written, last) in [
            ([0.6, 0.801, 0.0], 1e-3),
            ([1e-7, 0.0, 1.0], 1e-7),
            ([1e-4, 0.0, 1.0], 1e-4),
        ] {
            let said = rounded(written) / (0.75_f64.sqrt() * last);
            assert!((said - 1.0).abs() < 1e-12, "{written:?} {said}");
        }
        for as_it_says in [
            exact,
            [1.0, 2.0, 3.0],
            [0.6, 0.8, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, 2.5],
            [1.0, 1.0, 0.0],
            [1.0, 1.0, 1.0],
            [1.0, 0.5, 0.0],
        ] {
            assert!(rounded(as_it_says) <= 0.0, "{as_it_says:?}");
        }
    }

    /// Written with seven significant digits each, the smallest of the three has the finest decimal,
    /// and the others are off by more than that: by half of their own seventh digit.
    #[test]
    fn a_direction_is_rounded_by_the_significant_digits_it_has() {
        // Z of a turn by 1 radian about (1, 2, 3), and 50 degrees from Y to Z with what is left of a
        // zero, worked out with 50 digits.
        for (written, exact, said) in [
            (
                [0.548_291_8, -0.027_879_28, 0.835_822_3],
                [
                    0.548_291_809_608_599_9,
                    -0.027_879_282_947_946_23,
                    0.835_822_252_095_764_2,
                ],
                // The root of 0.5² + 0.05² + 0.5², in units of 1e-7.
                7.088_723e-8,
            ),
            (
                [6.1e-17, 0.642_787_6, 0.766_044_4],
                [0.0, 0.642_787_609_686_539_3, 0.766_044_443_118_978],
                // Seven decimals as well: the root of three halves of the last.
                8.660_254e-8,
            ),
        ] {
            let off = norm([0, 1, 2].map(|i: usize| written[i] - exact[i]));
            let by = rounded(written);
            assert!(off <= by, "{off:e} {by:e}");
            assert!((by / said - 1.0).abs() < 1e-6, "{by:e} {said:e}");
        }
    }

    /// Both directions of both placements count, each by 0.87e-3 (three decimals), and what is
    /// placed is off by how far it is from the origin of the first, not from its own: 100 mm here.
    #[test]
    fn a_pair_of_placements_is_off_by_all_its_directions() {
        let exact = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        // Square to each other, and of length 1 but for the last place.
        let short = ([0.601, 0.0, 0.799], [0.799, 0.0, -0.601]);
        let at = |origin, (axis, x)| {
            Frame::Placement(Placement {
                origin,
                axis: Some(axis),
                ref_direction: Some(x),
            })
        };
        let (from, to) = ([900.0, 0.0, 0.0], [0.0, 5000.0, 0.0]);
        let one = 0.75_f64.sqrt() * 1e-3;
        for (first, second, directions) in [
            (exact, exact, 0.0),
            (short, exact, 2.0_f64.sqrt()),
            (exact, short, 2.0_f64.sqrt()),
            (short, short, 8.0_f64.sqrt()),
            (exact, (exact.0, [0.6, 0.801, 0.0]), 1.0),
            (exact, (short.0, [0.0, 1.0, 0.0]), 1.0),
        ] {
            let [to, from] = [at(to, second), at(from, first)].map(|f| Made::frame(&f).unwrap());
            let written = Written::of(&to, Some(&from));
            // A weight of 2 at (1000, 0, 0).
            let off = written.moved([2000.0, 0.0, 0.0], 2.0)[0] / 2.0;
            assert!(
                // No less than the errors are to the first order, and little more.
                (-1e-9..one).contains(&(off - 100.0 * one * directions)),
                "{off} {directions}"
            );
        }
    }

    /// (1,1,1) and (1,1+d,1+2d) make the axes (-1,0,1)/√2, (1,-2,1)/√6 and (1,1,1)/√3, whatever `d`
    /// is and however long the two are, each way round the axes: a point 1 mm out on each is off by
    /// no more than is said, and at the worst by more than a thousandth of it.
    #[test]
    fn axes_are_off_by_no_more_than_is_said() {
        let [a, b, c] = [2.0_f64, 6.0, 3.0].map(|n| 1.0 / n.sqrt());
        let (mut worst, mut met, mut d) = (0.0_f64, 0, 1.0);
        for k in 1..=38 {
            d /= 2.0;
            for long in [1.0, 0.3, 7.0, 1e5] {
                for turn in 0..3 {
                    let round = |mut v: [f64; 3]| {
                        v.rotate_left(turn);
                        v
                    };
                    let made = Made::placement(&Placement {
                        origin: [0.0; 3],
                        axis: Some(round([1.0; 3])),
                        ref_direction: Some(round([1.0, 1.0 + d, 1.0 + 2.0 * d])),
                    })
                    .unwrap();
                    let longer = Made::placement(&Placement {
                        origin: [0.0; 3],
                        axis: Some([long; 3]),
                        ref_direction: Some(round([1.0, 1.0 + d, 1.0 + 2.0 * d])),
                    })
                    .unwrap();
                    for made in [made, longer] {
                        let said = Turned::NONE.then(&made, None).unwrap().moved(1.0);
                        for (at, to) in [
                            ([1.0, 0.0, 0.0], [-a, 0.0, a]),
                            ([0.0, 1.0, 0.0], [b, -2.0 * b, b]),
                            ([0.0, 0.0, 1.0], [c, c, c]),
                        ] {
                            let p = made.map().apply(Point3::ORIGIN + vec(at));
                            let off = (p - (Point3::ORIGIN + vec(round(to)))).length();
                            assert!(off <= said, "{k} {long} {turn}: {off:e} {said:e}");
                            worst = worst.max(off / said);
                            met += 1;
                        }
                    }
                }
            }
        }
        assert_eq!(met, 38 * 4 * 3 * 2 * 3);
        assert!(worst > 1e-3, "{worst}");
    }

    /// What mapped items in mapped items put somewhere is no further from where the exact directions put
    /// it than [`super::Digits`] says: for frames in any place, turned and mirrored, and scaled one way
    /// more than another. Where all scale alike it says no more than some times too much.
    #[test]
    fn what_maps_put_somewhere_is_off_by_no_more_than_their_digits() {
        let mut draw = Rng::new(11950);
        let (mut most, mut looked_at) = ([0.0_f64; 2], 0);
        for k in 0..20_000_usize {
            let digits = [
                Digits::Decimals(3),
                Digits::Decimals(6),
                Digits::Significant(5),
            ][k % 3];
            let stretched = k % 2 == 1;
            let mut one = || draw.next_signed_unit();
            let (mut exact, mut out) = (Affine::IDENTITY, Affine::IDENTITY);
            let (mut through, mut known) = (Through::default(), true);
            for level in 0..=k % 3 {
                let mut frame = |operator: bool| {
                    let [z, x] = [(); 2].map(|()| vec([one(), one(), one()]).normalized());
                    let (z, x) = (*z?, *x?);
                    if z.dot(x).abs() > 0.9 {
                        return None;
                    }
                    let origin = [(); 3].map(|()| 1e3 * one());
                    let y = z.cross(x) * if one() < 0.0 { -1.0 } else { 1.0 };
                    let scales = [(); 3].map(|()| 1.5 + one());
                    let made = |of: &dyn Fn(f64) -> f64| {
                        let [z, x] = [z, x].map(|v| Some(v.to_array().map(of)));
                        if !operator {
                            let (axis, ref_direction) = (z, x);
                            return Made::placement(&Placement {
                                origin,
                                axis,
                                ref_direction,
                            });
                        }
                        let [sx, sy, sz] = scales;
                        Made::operator(&Operator {
                            axis1: x,
                            axis2: Some(y.normalized()?.to_array().map(of)),
                            axis3: z,
                            origin,
                            scale: Some(sx),
                            scale2: stretched.then_some(sy),
                            scale3: stretched.then_some(sz),
                        })
                    };
                    Some((made(&|x| x)?, made(&|x| digits.of(x))?))
                };
                let (Some((to, to_written)), Some((from, from_written))) =
                    (frame(level % 2 == 0), frame(false))
                else {
                    known = false;
                    break;
                };
                exact = exact * *to.map() * from.map().inverse().unwrap();
                let map = *to_written.map() * from_written.map().inverse().unwrap();
                let written = Written::of(&to_written, Some(&from_written));
                known &= written.open < 0.5;
                through = through.and(&Turn::of(written, map), level + 1, out);
                out = out * map;
            }
            if !known {
                continue;
            }
            let at = Point3::new(1e3 * one(), 1e3 * one(), 1e3 * one());
            let (right, found) = (exact.apply(at), out.apply(at));
            let said = super::Digits::of(&through, found.to_array(), 0.0).open;
            let off = (right - found).length();
            assert!(off <= said * (1.0 + 1e-9) + 1e-8, "{k}: {off} {said}");
            // Of two places, one with nothing open, no less than of the other.
            let (mut places, none) = (Places::default(), Through::default());
            places.add(&through);
            places.add(&none);
            let most_of = places.around().digits(found.to_array(), 0.0).open;
            assert!(most_of >= said * (1.0 - 1e-9), "{k}: {most_of} {said}");
            let most = &mut most[usize::from(stretched)];
            *most = most.max(off / said);
            looked_at += 1;
        }
        assert!(looked_at > 5_000, "{looked_at}");
        assert!(most[0] > 0.4 && most[1] > 0.02, "{most:?}");
    }

    /// Of a body copied to many places, what is open for a copy is no less than at the worst of them.
    /// It is no more than twice that where all may be turned as far, and else by as much more as the most
    /// turned may be turned further than the least.
    #[test]
    fn copies_leave_open_what_the_worst_of_their_places_does() {
        let mut draw = Rng::new(11951);
        let digits = Digits::Decimals(5);
        let mut looked_at = 0;
        for k in 0..200 {
            let mut one = || draw.next_signed_unit();
            let square = k % 2 == 0;
            let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
            let mut all = Vec::new();
            for _ in 0..2 + k % 7 {
                let [z, x] = [(); 2].map(|()| vec([one(), one(), one()]).normalized());
                let (Some(z), Some(mut x)) = (z, x) else {
                    continue;
                };
                if square {
                    let Some(across) = z.cross(*x).normalized() else {
                        continue;
                    };
                    x = across;
                }
                let [axis, ref_direction] =
                    [z, x].map(|v| Some((*v).to_array().map(|x| digits.of(x))));
                let origin = [(); 3].map(|()| 1e5 * one());
                let to = Placement {
                    origin,
                    axis,
                    ref_direction,
                };
                let from = Made::placement(&Placement {
                    origin: [0.0; 3],
                    axis: None,
                    ref_direction: None,
                });
                let (Some(to), Some(from)) = (Made::placement(&to), from) else {
                    continue;
                };
                let map = *to.map() * from.map().inverse().unwrap();
                let written = Written::of(&to, Some(&from));
                // Directions nearly along each other leave far more open than the rest.
                if written.open < 1e-4 {
                    let turn = Turn::of(written, map);
                    (least, most) = (least.min(written.open), most.max(written.open));
                    all.push(Through::default().and(&turn, 1, Affine::IDENTITY));
                }
            }
            if all.len() < 2 {
                continue;
            }
            let mut places = Places::default();
            for one in &all {
                places.add(one);
            }
            let around = places.around();
            for _ in 0..20 {
                let at = [(); 3].map(|()| 2e5 * one());
                let worst = all.iter().map(|t| super::Digits::of(t, at, 1.0).open);
                let worst = worst.fold(0.0, f64::max);
                let said = around.digits(at, 1.0).open;
                assert!(said >= worst * (1.0 - 1e-9), "{k}: {said} {worst}");
                looked_at += 1;
                let further = most / least;
                assert!(
                    said <= 2.0 * further * worst,
                    "{k}: {said} {worst} {further}"
                );
            }
        }
        assert!(looked_at > 2_000, "{looked_at}");
    }

    /// An operator that scales along X alone, `k` times.
    fn along_x(k: f64) -> Made {
        Made::operator(&Operator {
            axis1: None,
            axis2: None,
            axis3: None,
            origin: [0.0; 3],
            scale: Some(k),
            scale2: Some(1.0),
            scale3: Some(1.0),
        })
        .unwrap()
    }

    /// What may be off in one place is stretched by each map around it, also where their product stretches
    /// nothing. Along X `k` times, turned, along X 1/`k` times, turned: where the digits put the point
    /// it is at the origin of the outer turn, and the inner one, about an origin 100 mm off, moves it
    /// from there by 3 mm. The outer turn tips that along X, and it grows with `k`.
    #[test]
    fn what_one_map_stretches_and_another_makes_small_again_is_charged_with_each() {
        let (sin, cos) = (sin(0.03), cos(0.03));
        let v = (1.0 - 0.04_f64 * 0.04).sqrt();
        let outer = [0.04, 0.6 * v, 0.8 * v];
        let inner = [0.0, 0.6 * cos + 0.8 * sin, 0.8 * cos - 0.6 * sin];
        let written = [0.0, 0.6, 0.8];
        for z in [outer, inner] {
            assert_eq!(z.map(|x| Digits::Decimals(1).of(x)), written);
        }
        let place = |z, origin| {
            let (axis, ref_direction) = (Some(z), Some([1.0, 0.0, 0.0]));
            Made::placement(&Placement {
                origin,
                axis,
                ref_direction,
            })
            .unwrap()
        };
        let chain = |k: f64, [outer, inner]: [[f64; 3]; 2]| {
            let there = [0.0, -60.0, -80.0];
            [
                along_x(k),
                place(outer, [0.0; 3]),
                along_x(1.0 / k),
                place(inner, there),
            ]
        };
        let through = |chain: &[Made]| {
            let (mut out, mut all) = (Affine::IDENTITY, Through::default());
            for (place, to) in (1..).zip(chain) {
                all = all.and(&Turn::of(Written::of(to, None), to.map), place, out);
                out = out * to.map;
            }
            (all, out)
        };
        let at = Point3::new(0.0, 0.0, 100.0);
        let none = Through::default();
        let mut before = 0.0;
        for (k, apart) in [
            (1.0, 2.999_89),
            (100.0, 7.931_72),
            (1000.0, 73.490_31),
            (10_000.0, 734.297_05),
        ] {
            let (all, map) = through(&chain(k, [written; 2]));
            let (_, exact) = through(&chain(k, [outer, inner]));
            let found = map.apply(at);
            assert!(norm(found.to_array()) < 1e-9, "{k}: {found:?}");
            let off = (exact.apply(at) - found).length();
            assert!((off - apart).abs() < 1e-4, "{k}: {off}");

            let said = super::Digits::of(&all, found.to_array(), 0.0);
            assert_eq!(said.turns, Turns::Several);
            assert!(
                said.open >= off && said.open > 9.9 * before,
                "{k}: {said:?}"
            );
            before = said.open;
            // Something 5 mm from there in all, and a copy: no less.
            let around = super::Digits::of(&all, found.to_array(), 5.0);
            assert!(around.open > said.open);
            let mut places = Places::default();
            places.add(&all);
            places.add(&none);
            assert!(places.around().digits(found.to_array(), 0.0).open >= said.open);
        }
        // With nothing stretched, or all alike, it is the sum of the two turns, as before.
        let plain = |k: f64, scale: [f64; 2]| {
            let [_, outer, _, inner] = chain(1.0, [written; 2]);
            let even = |k: f64| {
                Made::operator(&Operator {
                    axis1: None,
                    axis2: None,
                    axis3: None,
                    origin: [0.0; 3],
                    scale: Some(k),
                    scale2: None,
                    scale3: None,
                })
                .unwrap()
            };
            let (all, map) = through(&[even(scale[0]), outer, even(scale[1]), inner]);
            let found = map.apply(at).to_array();
            (super::Digits::of(&all, found, 0.0).open - 13.480_94 * k).abs()
        };
        assert!(plain(1.0, [1.0, 1.0]) < 1e-4);
        assert!(plain(1.0, [1000.0, 0.001]) < 1e-4);
        assert!(plain(3.0, [3.0, 1.0]) < 1e-3);
    }

    /// The same for chains of any kind: turns between maps that stretch one way up to 1000 times and
    /// maps that undo it, about origins that are often where the point is read. No point is further
    /// off than is said, and many are further than their turns alone make of it.
    #[test]
    fn a_chain_whose_stretches_cancel_is_off_by_no_more_than_is_said() {
        let mut draw = Rng::new(1_195_002);
        let (mut looked_at, mut further) = (0, 0);
        for k in 0..20_000_usize {
            let mut one = || draw.next_signed_unit();
            let digits = Digits::Decimals(2 + k % 4);
            // The innermost first.
            let start = [(); 3].map(|()| 100.0 * one());
            let (mut exact, mut read) = (Point3::from_array(start), Point3::from_array(start));
            let mut maps = Vec::new();
            let mut undo: Vec<[f64; 3]> = Vec::new();
            for level in 0..4 + k % 4 {
                let to = if level % 2 == 1 {
                    let scales = if let Some(scales) = undo.pop() {
                        scales.map(|s| 1.0 / s)
                    } else {
                        let s = [(); 3].map(|()| scx_num::fmath::powf(10.0, 3.0 * one()));
                        undo.push(s);
                        s
                    };
                    let [x, y, z] = scales.map(Some);
                    let to = Made::operator(&Operator {
                        axis1: None,
                        axis2: None,
                        axis3: None,
                        origin: [0.0; 3],
                        scale: x,
                        scale2: y,
                        scale3: z,
                    });
                    let to = to.unwrap();
                    exact = to.map.apply(exact);
                    (to, None)
                } else {
                    let mut direction = || vec([one(), one(), one()]).normalized().map(|v| *v);
                    let (Some(z), Some(x)) = (direction(), direction()) else {
                        break;
                    };
                    // What is placed is turned about a point near where it is read, or anywhere.
                    let about = if one() > 0.0 {
                        read.to_array()
                    } else {
                        [(); 3].map(|()| 100.0 * one())
                    };
                    let origin = [(); 3].map(|()| 100.0 * one());
                    let made = |of: &dyn Fn(f64) -> f64| {
                        Made::placement(&Placement {
                            origin,
                            axis: Some(z.to_array().map(of)),
                            ref_direction: Some(x.to_array().map(of)),
                        })
                    };
                    let from = Made::placement(&Placement {
                        origin: about,
                        axis: None,
                        ref_direction: None,
                    });
                    let (Some(true_to), Some(to), Some(from)) =
                        (made(&|x| x), made(&|x| digits.of(x)), from)
                    else {
                        break;
                    };
                    let back = from.map.inverse().unwrap();
                    exact = true_to.map.apply(back.apply(exact));
                    (to, Some(from))
                };
                let (to, from) = to;
                let back = from
                    .as_ref()
                    .map_or(Affine::IDENTITY, |f| f.map.inverse().unwrap());
                let map = to.map * back;
                read = map.apply(read);
                maps.push((Written::of(&to, from.as_ref()), map));
            }
            let (mut all, mut out) = (Through::default(), Affine::IDENTITY);
            for (place, (written, map)) in (1..).zip(maps.iter().rev()) {
                all = all.and(&Turn::of(*written, *map), place, out);
                out = out * *map;
            }
            // Directions nearly along each other say nothing.
            if maps.iter().any(|(written, _)| written.open > 0.5) {
                continue;
            }
            let said = super::Digits::of(&all, read.to_array(), 0.0).open;
            let off = (exact - read).length();
            assert!(
                off <= said * (1.0 + 1e-9) + 1e-9 * all.stretch(),
                "{k}: {off} {said}"
            );
            let turns = all.turns();
            let alone =
                turns.map(|t| t.written.open * (vec(read.to_array()) - t.centre()).length());
            looked_at += 1;
            further += usize::from(off > alone.sum::<f64>());
        }
        assert!(looked_at > 10_000 && further > 100, "{looked_at} {further}");
    }

    /// The map of three columns.
    fn columns(axes: [[f64; 3]; 3]) -> Affine {
        let [x, y, z] = axes.map(vec);
        Affine::from_axes(x, y, z, Point3::ORIGIN)
    }

    /// A bound is no less than what it bounds, however small or large the map is: products of its numbers
    /// are lost from about 2^-538 on, and what undoes it has a volume that is from about 2^358 on.
    #[test]
    fn a_stretch_is_not_lost_in_very_small_or_large_maps() {
        // Lengths of 1/1024, 1 and 1 in turned axes, and one that shears.
        let turned = frame_of([0.36, 0.48, 0.8], [0.8, -0.6, 0.0]);
        let narrow = turned.map(|a| [a[0] / 1024.0, a[1], a[2]]);
        let sheared = [[1.0, 0.0, 0.0], [0.6, 0.8, 0.0], [0.0, 0.0, 1.0]];
        for h in [
            0, 1, 300, 357, 358, 500, 531, 537, 538, 539, 550, 600, 900, 1000,
        ] {
            for h in [powi(2.0, h), powi(2.0, -h)] {
                for (axes, most, least) in [
                    (narrow, 1.0, 1.0 / 1024.0),
                    (sheared, 1.6_f64.sqrt(), 0.4_f64.sqrt()),
                ] {
                    let map = columns(axes.map(|a| a.map(|x| x * h)));
                    let [by, back] = [stretch(&map) / h, stretch_back(&map) * h];
                    assert!(by >= most && by < 1.5 * most, "{h:e}: {by}");
                    assert!(back >= 1.0 / least && back < 1.8 / least, "{h:e}: {back}");
                    let carry = carry(stretch(&map), &map);
                    assert!(carry >= most / least && carry < 3.0 * most / least, "{h:e}");
                    // Tiny or not, neither scales all ways alike.
                    assert_eq!(alike(&map), None, "{h:e}");
                }
            }
        }
        // The largest length counts, not the mean that stands for an area.
        let more = 1.0 + 1e-9;
        let nearly = columns([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, more]]);
        assert!(alike(&nearly).unwrap() < more);
        assert!(stretch(&nearly) >= more && stretch(&nearly) < more + 1e-12);

        // Nothing undoes a flat map, nor one with something that is no number.
        for axes in [
            [[0.0; 3]; 3],
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0; 3]],
            [[f64::NAN, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            [[f64::INFINITY, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        ] {
            let map = columns(axes);
            assert_eq!(stretch_back(&map), f64::INFINITY);
            assert_eq!(carry(stretch(&map), &map), f64::INFINITY);
        }
        // Two bounds whose product is lost are a bound still.
        let tiny = powi(2.0, -600);
        assert!(times(tiny, tiny) > 0.0);
        assert!(times(times(tiny, tiny), powi(2.0, 1000)) > 0.0);
        assert_eq!(
            [times(0.0, f64::INFINITY), times(f64::INFINITY, 0.0)],
            [0.0; 2]
        );
    }

    /// X, Y and Z of the frame of these two, which are unit and square to each other.
    fn frame_of(z: [f64; 3], x: [f64; 3]) -> [[f64; 3]; 3] {
        [x, vec(z).cross(vec(x)).to_array(), z]
    }
}
