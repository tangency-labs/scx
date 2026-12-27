// Written for solidcorex. Apache-2.0.
//! Whether two statements of one thing agree.
//!
//! Three things bear on that and are kept apart. The *allowance* is how far the two may differ
//! and still be one: an accuracy on record, a body's resolution. How well their difference is
//! known in doubles is the width of an [`Ivl`]. And what the *digits* written leave open is
//! taken off number by number: each may be off by half a unit of a last digit, and no other
//! number can make up for one that is off by more. That digit is the finest one written among
//! the numbers stated together, such as those of a centre and its diameter, so a coarse number
//! beside a fine one is held to more than it says by itself. An [`Off`] is a difference, whole
//! and with the most the digits explain taken off number by number. Of a line or a direction
//! what is left is searched for ([`lowest`]): the [`Ivl`] holds it for the multiple found and
//! is no proof that none leaves less. A search that misses the best can only make more of what
//! is left, and so [`Fit::Not`] of an open difference; the whole one, which alone makes a
//! [`Fit::Same`], has no search in it. Neither doubles nor digits make an allowance larger. A
//! difference that is within the allowance with all its rounding is [`Fit::Same`]; one whose
//! rest is beyond it is [`Fit::Not`]; and what lies between the document leaves open, which is
//! [`Fit::Open`] and is named. A difference that could be more than [`MAX_ACCURACY`] is
//! [`Fit::Not`] whatever the allowance. What adds up at one place is one [`Off`], with one allowance.
//!
//! Places are compared by their differences axis by axis, so that a part far from the origin
//! along one says nothing of the others.

use std::ops::{Add, Mul};

use scx_num::interval::{Ivl, round_down, round_up};

use super::document::V3;
use super::model::MAX_ACCURACY;

/// How two statements of one thing agree, from the best.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Fit {
    /// They are the same, for certain.
    Same,
    /// They may be: what is written, or the doubles, do not tell.
    Open,
    /// They are not, or could be apart by more than the largest accuracy anything is read with.
    Not,
}

/// Three numbers and how well each is known.
pub(super) type I3 = [Ivl; 3];

/// A difference of two statements, mm: how large it is, and what is left of it if every number is
/// as far off as its digits let it be, the way that suits best.
#[derive(Clone, Copy, Debug)]
pub(super) struct Off {
    whole: Ivl,
    left: Ivl,
}

impl Off {
    /// One that no digits explain.
    pub fn sure(x: Ivl) -> Self {
        Self::number(x, 0.0)
    }

    /// Of two numbers, one of which may be `digits` off.
    pub fn number(x: Ivl, digits: f64) -> Self {
        Self {
            whole: short(x, 0.0),
            left: short(x, digits),
        }
    }

    /// Of two places, each number of one of which may be `digits` off.
    pub fn place(d: I3, digits: f64) -> Self {
        Self {
            whole: size(d),
            left: size(d.map(|x| short(x, digits))),
        }
    }

    /// Of a place and a line along the unit vector `way`, whose nearest point is `d` from it and
    /// whose places may each be `digits` off, number by number. The nearest is another then.
    pub fn aside(d: I3, way: V3, digits: f64) -> Self {
        Self {
            whole: size(d),
            left: left_along(d, way, digits),
        }
    }

    /// Of a direction, as the way a point at the distance 1 goes: `a`, whose three numbers may
    /// each be `digits` off, and `b`, either way round. Both have the length 1, what is left as
    /// well: that is the chord to the nearest direction the digits allow, not its sine.
    pub fn turn(a: V3, b: V3, digits: f64) -> Self {
        let (x, y) = (unit_known(a), unit_known(b));
        let less = size(moved(x, y, Ivl::from(-1.0)));
        Self {
            whole: less.pointwise_min(size(moved(x, y, Ivl::from(1.0)))),
            left: chord(least_sine(x, b, digits)),
        }
    }

    /// The most it can be.
    pub fn most(self) -> f64 {
        self.whole.mag()
    }

    /// The least that is left of it.
    pub fn least(self) -> f64 {
        self.left.mig()
    }
}

impl Add for Off {
    type Output = Self;

    fn add(self, o: Self) -> Self {
        Self {
            whole: self.whole + o.whole,
            left: self.left + o.left,
        }
    }
}

impl Mul<f64> for Off {
    type Output = Self;

    fn mul(self, by: f64) -> Self {
        let by = known(by);
        Self {
            whole: self.whole * by,
            left: self.left * by,
        }
    }
}

/// How large `x` is, less `digits`.
fn short(x: Ivl, digits: f64) -> Ivl {
    let less = |x: f64, round: fn(f64) -> f64| {
        if digits == 0.0 {
            x
        } else {
            round(x - digits).max(0.0)
        }
    };
    Ivl::new(less(x.mig(), round_down), less(x.mag(), round_up))
}

/// What is left of `d` less the best multiple of the unit vector `way` that is found, where each
/// number may be `digits` off. What is left is a convex function of the multiple. The result
/// encloses it for the multiple found, which is the least of all but for how near the search comes.
fn left_along(d: I3, way: V3, digits: f64) -> Ivl {
    let mid = d.map(Ivl::mid);
    let far = mid.iter().fold(2.0 * digits, |m, x: &f64| m + x.abs());
    let s = lowest([-far, far], |s| left_at(mid, way, s, digits));
    let there = moved(d, way.map(Ivl::from), Ivl::from(-s));
    size(there.map(|x| short(x, digits)))
}

/// The sine of the least angle between `b`, either way round, and a vector each of whose numbers is
/// at most `digits` off from that of `a`; 1 where none is less than square to it. Both have the
/// length 1. As in [`left_along`] the result encloses it for the multiple found, not the least of all
/// for certain.
///
/// The sine is how near `b` comes to a multiple of such a vector. By the multiple `u` its numbers
/// are `u digits` off, so how near that is is a convex function of `u`.
fn least_sine(a: I3, b: V3, digits: f64) -> Ivl {
    // The nearest multiple is no longer than 1, and no vector shorter than its greatest number.
    let short_of = a.iter().fold(0.0_f64, |m, x| m.max(x.mig())) - digits;
    if short_of <= 0.0 {
        // The digits do not even say which way it goes.
        return Ivl::from(0.0);
    }
    let mid = a.map(Ivl::mid);
    let each = [1.0, -1.0].map(|way| {
        let b = b.map(|x| way * x);
        let u = lowest([0.0, round_up(1.0 / short_of)], |u| {
            left_at(b, mid, u, u * digits)
        });
        let there = moved(unit_known(b), a, Ivl::from(-u));
        size(there.map(|x| short(x, u * digits)))
    });
    let [x, y] = each;
    x.pointwise_min(y).pointwise_min(Ivl::from(1.0))
}

/// The chord of the angle, at most a right one, that has this sine.
fn chord(sine: Ivl) -> Ivl {
    let one = Ivl::from(1.0);
    let cosine = |s: f64| {
        let square = one - Ivl::from(s).square();
        Ivl::new(square.lo.max(0.0), square.hi.max(0.0)).sqrt()
    };
    // It grows with the sine, and this way no digit of a small one is lost.
    let of = |s: f64| Ivl::from(s) * (Ivl::from(2.0) / (one + cosine(s))).sqrt();
    Ivl::new(of(sine.lo.max(0.0)).lo.max(0.0), of(sine.hi).hi)
}

/// The square of what is left of `d` less `s` times `way`, each number by `digits`.
fn left_at(d: V3, way: V3, s: f64, digits: f64) -> f64 {
    let each = d.iter().zip(way);
    let left = each.map(|(x, w)| ((x - s * w).abs() - digits).max(0.0));
    left.map(|x| x * x).sum()
}

/// Where in `lo` to `hi` the convex function `of` is least, by thirds and as nearly as doubles tell
/// its values apart.
fn lowest([mut lo, mut hi]: [f64; 2], of: impl Fn(f64) -> f64) -> f64 {
    for _ in 0..96 {
        let third = (hi - lo) / 3.0;
        if of(lo + third) <= of(hi - third) {
            hi -= third;
        } else {
            lo += third;
        }
    }
    0.5 * (lo + hi)
}

/// How the difference `off` stands to the allowance `allowed`, mm. Nothing is the same or open
/// beyond [`MAX_ACCURACY`].
pub(super) fn judge(off: Off, allowed: f64) -> Fit {
    let most = off.most();
    if most <= MAX_ACCURACY && most <= allowed {
        Fit::Same
    } else if most <= MAX_ACCURACY && off.least() <= allowed {
        Fit::Open
    } else {
        // Also what is no number.
        Fit::Not
    }
}

/// `x`, which was read, converted and used in at most a few operations, each rounded.
pub(super) fn known(x: f64) -> Ivl {
    within(Ivl::from(x), 8.0 * f64::EPSILON * x.abs())
}

/// `x`, known to `by` less.
pub(super) fn within(x: Ivl, by: f64) -> Ivl {
    Ivl::new(round_down(x.lo - by), round_up(x.hi + by))
}

/// `a - b` of two places.
pub(super) fn between(a: V3, b: V3) -> I3 {
    let less = |a: f64, b: f64| {
        let d = Ivl::difference(a, b);
        if a == 0.0 && b == 0.0 {
            return d;
        }
        within(d, 8.0 * f64::EPSILON * (a.abs() + b.abs()))
    };
    let ([a, b, c], [x, y, z]) = (a, b);
    [less(a, x), less(b, y), less(c, z)]
}

/// A direction, whose length was made 1.
pub(super) fn unit_known(v: V3) -> I3 {
    v.map(|x| within(Ivl::from(x), 8.0 * f64::EPSILON))
}

pub(super) fn dot([a, b, c]: I3, [x, y, z]: I3) -> Ivl {
    a * x + b * y + c * z
}

pub(super) fn cross([a, b, c]: I3, [x, y, z]: I3) -> I3 {
    [b * z - c * y, c * x - a * z, a * y - b * x]
}

pub(super) fn size([x, y, z]: I3) -> Ivl {
    (x.square() + y.square() + z.square()).sqrt()
}

/// `p + h d`.
pub(super) fn moved([a, b, c]: I3, [x, y, z]: I3, h: Ivl) -> I3 {
    [a + h * x, b + h * y, c + h * z]
}

/// Whether two directions run along one line for certain, either way, as nearly as the writer
/// takes two for one. By their cross product: the cosine of a small angle does not tell it.
pub(super) fn along(a: I3, b: I3) -> bool {
    size(cross(a, b)).mag() <= ONE_WAY
}

/// Whether every two of `all`, and each of them and `way`, run along one line for certain.
pub(super) fn one_way(all: &[I3], way: I3) -> bool {
    let mut each = all.iter().enumerate();
    each.all(|(k, a)| along(*a, way) && all.iter().skip(k + 1).all(|b| along(*a, *b)))
}

/// The most two directions of one line are apart, as the sine of the angle between them.
const ONE_WAY: f64 = 1e-6;

/// A band of a round wall: a point of its axis and that axis, the least and the greatest height of
/// the band along it from there, and its radius, mm.
#[derive(Clone, Copy, Debug)]
pub(super) struct Band {
    pub at: V3,
    pub axis: V3,
    pub reach: [f64; 2],
    pub radius: f64,
}

impl Band {
    /// How far the axis of `o` is from the line of this one's at most, where `o` has its wall. The
    /// distance of a line from another is convex along it, so it is most at one of the two ends.
    fn aside(&self, o: &Self) -> f64 {
        let (axis, way) = (unit_known(self.axis), unit_known(o.axis));
        let from = between(o.at, self.at);
        let ends = o.reach.map(|h| {
            let end = moved(from, way, Ivl::from(h));
            size(cross(end, axis)).mag()
        });
        ends[0].max(ends[1])
    }

    /// Whether the two are of one cylinder for certain: neither axis leaves the other by more than
    /// `allowed` over the heights of both walls, with what their radii differ by.
    fn joins(&self, o: &Self, allowed: f64) -> bool {
        let radii = Ivl::difference(self.radius, o.radius).mag();
        let apart = Ivl::from(self.aside(o).max(o.aside(self))) + Ivl::from(radii);
        apart.hi <= allowed && along(unit_known(self.axis), unit_known(o.axis))
    }

    /// Whether the axis is square to the unit vector `way`, as nearly as [`along`] takes it.
    pub fn square_to(&self, way: I3) -> bool {
        dot(unit_known(self.axis), way).mag() <= ONE_WAY
    }

    /// Whether the axis of `o` is to that side of the line of this one's that the unit vector
    /// `way` points to, or to the other, and nowhere else, over all the height where `o` has its
    /// wall. `None` where that is not so for certain.
    ///
    /// What is square to this axis of the way from it to a place of the other changes evenly along
    /// that. So both how much of it goes along `way`, which is to be of one sign, and the most of
    /// it that does not are known from the two ends.
    fn side(&self, o: &Self, way: I3) -> Option<bool> {
        let (axis, along) = (unit_known(self.axis), unit_known(o.axis));
        let from = between(o.at, self.at);
        let ends = o.reach.map(|h| {
            let end = moved(from, along, Ivl::from(h));
            let across = moved(end, axis, dot(end, axis) * Ivl::from(-1.0));
            (dot(across, way), size(cross(across, way)).mag())
        });
        let [(a, x), (b, y)] = ends;
        let ahead = if a.lo > 0.0 && b.lo > 0.0 {
            true
        } else if a.hi < 0.0 && b.hi < 0.0 {
            false
        } else {
            return None;
        };
        let near = Ivl::from(a.mig().min(b.mig())) * Ivl::from(ONE_WAY);
        (x.max(y) <= near.lo).then_some(ahead)
    }
}

/// Whether every one of the axes `to` is apart from every one of `from` along the unit vector
/// `way` for certain, all to one side, and so for each of the two over the heights of both walls.
/// So it does not hang on where along an axis a surface has its place.
pub(super) fn heads(from: &[Band], to: &[Band], way: I3) -> bool {
    let mut sides = from.iter().flat_map(|a| {
        to.iter().map(move |b| {
            let there = a.side(b, way)?;
            let back = b.side(a, way)?;
            (there != back && along(unit_known(a.axis), unit_known(b.axis))).then_some(there)
        })
    });
    let first = sides.next().flatten();
    first.is_some() && sides.all(|side| side == first)
}

/// Whether each two of `bands` are of one cylinder for certain, to `allowed` mm. It is asked of
/// every two, so it does not hang on their order, on which way an axis runs, or on where along it
/// a surface has its place.
pub(super) fn one_cylinder(bands: &[Band], allowed: f64) -> bool {
    let each = bands.iter().enumerate();
    let mut pairs = each.flat_map(|(k, a)| bands.iter().skip(k + 1).map(move |b| (a, b)));
    pairs.all(|(a, b)| a.joins(b, allowed))
}

/// Whether two directions are square to each other for certain, but for rounding.
pub(super) fn square(a: V3, b: V3) -> bool {
    dot(unit_known(a), unit_known(b)).mag() <= 1e-9
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_is_uncertain_widens_no_allowance() {
        let off = |x: f64, by: f64| Off::sure(within(Ivl::from(x), by));
        assert_eq!(judge(off(0.9e-5, 1e-7), 1e-5), Fit::Same);
        assert_eq!(judge(off(1.0e-5, 1e-7), 1e-5), Fit::Open);
        assert_eq!(judge(off(0.0, 2e-5), 1e-5), Fit::Open);
        assert_eq!(judge(off(1.2e-5, 1e-6), 1e-5), Fit::Not);
        let digits = |by| Off::number(within(Ivl::from(-1.2e-5), 1e-6), by);
        assert_eq!(judge(digits(2e-6), 1e-5), Fit::Open);
        // Not even where nothing is known, or much is allowed.
        assert_eq!(judge(off(0.0, 1.0), 1e-5), Fit::Not);
        assert_eq!(judge(Off::sure(Ivl::whole()), 1e-5), Fit::Not);
        assert_eq!(judge(off(0.06, 1e-7), 0.1), Fit::Not);
    }

    #[test]
    fn digits_explain_each_number_by_itself() {
        let at = |v: V3| v.map(Ivl::from);
        // 0.01 is not 0 written to two decimals, whatever the others could be off by.
        assert_eq!(
            judge(Off::place(at([0.0, 0.01, 0.0]), 0.005), 2e-5),
            Fit::Not
        );
        let all = at([0.005, -0.005, 0.005]);
        assert_eq!(judge(Off::place(all, 0.005), 2e-5), Fit::Open);
        // Off by half a unit each, seen square to a line that leans, one is by more.
        let way = [1.0, 1.0, 1.0].map(|x| x / 3.0_f64.sqrt());
        let along = Ivl::from(-0.005 / 3.0);
        let d = moved(at([0.005, 0.005, -0.005]), at([1.0; 3]), along);
        assert!(d[2].mig() > 0.006);
        assert_eq!(judge(Off::aside(d, way, 0.005), 2e-5), Fit::Open);
        assert_eq!(judge(Off::aside(d, way, 0.004), 2e-5), Fit::Not);
    }

    #[test]
    fn digits_turn_a_direction_as_far_as_they_go() {
        let z = [0.0, 0.0, 1.0];
        let left = |v: V3, digits: f64| {
            let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            Off::turn(v.map(|x| x / l), z, digits / l).least()
        };
        // To (0.1, 0, 1.1) at the most, and to the like for the other way round.
        let angle = scx_num::fmath::atan2(0.1, 1.1);
        let want = 2.0 * scx_num::fmath::sin_cos(0.5 * angle).0;
        for v in [[0.2, 0.0, 1.0], [0.0, -0.2, -1.0]] {
            assert!((left(v, 0.1) - want).abs() < 1e-12, "{v:?}");
        }
        assert_eq!(left([0.05, 0.0, 1.0], 0.05), 0.0);
        // Square to it, whatever its sine would say.
        assert!((left([1.0, 0.0, 0.0], 0.0) - 2.0_f64.sqrt()).abs() < 1e-6);
        assert_eq!(left([1.0, 0.0, 0.0], 1.0), 0.0);
    }

    #[test]
    fn a_turn_moves_a_rim_by_its_chord() {
        for (degrees, chord) in [(0.0, 0.0), (55.0_f64, 0.055_410), (125.0, 0.055_410)] {
            let (s, c) = scx_num::fmath::sin_cos(degrees.to_radians());
            let off = Off::turn([s, 0.0, c], [0.0, 0.0, 1.0], 0.0) * 0.06;
            assert!((off.most() - chord).abs() < 1e-6, "{degrees}");
            // With no digit to explain it that is what is left.
            assert!((off.least() - off.most()).abs() < 1e-14, "{degrees}");
        }
    }

    #[test]
    fn bands_are_of_one_cylinder_where_they_have_their_walls() {
        let band = |x: f64, lean: f64, reach: [f64; 2], radius: f64| {
            let l = (1.0 + lean * lean).sqrt();
            Band {
                at: [x, 2.0, 0.0],
                axis: [lean / l, 0.0, 1.0 / l],
                reach,
                radius,
            }
        };
        // The same band from a place further along its axis, and with that the other way round.
        let from = |b: Band, h: f64| Band {
            at: [0, 1, 2].map(|i| b.at[i] + h * b.axis[i]),
            reach: b.reach.map(|x| x - h),
            ..b
        };
        let turned = |b: Band| Band {
            axis: b.axis.map(|x| -x),
            reach: [-b.reach[1], -b.reach[0]],
            ..b
        };
        let says = |a: Band, b: Band, want: bool| {
            for h in [0.0, 100.0, -40.0] {
                for (a, b) in [(a, from(b, h)), (from(a, h), turned(from(b, h)))] {
                    assert_eq!(one_cylinder(&[a, b], 1e-5), want, "{a:?} {b:?}");
                    assert_eq!(one_cylinder(&[b, a], 1e-5), want, "{a:?} {b:?}");
                }
            }
        };
        let low = band(1.0, 0.0, [0.0, 10.0], 3.0);
        says(low, band(1.0, 0.0, [90.0, 100.0], 3.0), true);
        // Two axes through one place, 5e-5 mm apart at a height of 100 mm.
        says(low, band(1.0, 5e-7, [90.0, 100.0], 3.0), false);
        says(low, band(1.0, 5e-7, [10.0, 15.0], 3.0), true);
        // The difference of the radii comes on top.
        says(low, band(1.0 + 6e-6, 0.0, [10.0, 15.0], 3.0), true);
        says(low, band(1.0, 0.0, [10.0, 15.0], 3.0 + 6e-6), true);
        says(low, band(1.0 + 6e-6, 0.0, [10.0, 15.0], 3.0 + 6e-6), false);
        // Each is near the first, and the other two are not near each other.
        let [a, b] = [7.5e-6, -7.5e-6].map(|x| band(1.0 + x, 0.0, [0.0, 10.0], 3.0));
        for all in [[low, a, b], [a, low, b], [a, b, low]] {
            assert!(!one_cylinder(&all, 1e-5));
        }
        assert!(one_cylinder(&[low, a], 1e-5) && one_cylinder(&[b, low], 1e-5));
    }

    #[test]
    fn a_place_far_along_one_axis_is_as_well_known_along_the_others() {
        let [x, y, z] = between([1.0, 2.5e-5, 536_870_912.0], [1.0, 0.0, 536_870_912.0]);
        assert!(x.mag() < 1e-14 && (y.mag() - 2.5e-5).abs() < 1e-18);
        assert!(z.mag() > 1e-7 && z.mag() < 1e-5);
    }

    #[test]
    fn axes_are_apart_one_way_where_they_have_their_walls() {
        let band = |x: f64, lean: f64, h: f64| {
            let l = (1.0 + lean * lean).sqrt();
            Band {
                at: [x, 10.0 - lean * h, -h],
                axis: [0.0, lean / l, 1.0 / l],
                reach: [h * l, (h + 10.0) * l],
                radius: 3.0,
            }
        };
        let to = |x: f64, y: f64| {
            let l = (x * x + y * y).sqrt();
            unit_known([x / l, y / l, 0.0])
        };
        let one = [band(15.0, 0.0, 0.0), band(15.0, 0.0, 500.0)];
        for h in [0.0, 1e3, 1e5, 1e6] {
            let says = |x: f64, lean: f64, way: I3| {
                let other = [band(x, lean, h)];
                let back = way.map(|x| x * Ivl::from(-1.0));
                let all = [
                    heads(&one, &other, way),
                    heads(&other, &one, way),
                    heads(&one, &other, back),
                    heads(&other, &one, back),
                ];
                assert!(all.iter().all(|a| *a == all[0]), "{x} {lean} {h}: {all:?}");
                all[0]
            };
            // 5e-6 mm over the wall, 30 mm off: as good as parallel, wherever it is stated from.
            assert!(says(45.0, 5e-7, to(1.0, 0.0)), "{h}");
            assert!(says(45.0, 0.0, to(1.0, 0.0)), "{h}");
            // Where the places of the two are off from each other for a height of 1e6.
            assert!(!says(45.0, 5e-7, to(30.0, -0.5)), "{h}");
            // The same lean 1 mm off is another way at the top than at the bottom.
            assert!(!says(16.0, 5e-7, to(1.0, 0.0)), "{h}");
            // One cylinder is nowhere from itself.
            assert!(!says(15.0, 0.0, to(1.0, 0.0)), "{h}");
        }
        // Between two axes that are one there is no side.
        let two = [band(15.0 - 4e-6, 0.0, 0.0), band(15.0 + 4e-6, 0.0, 0.0)];
        assert!(!heads(&two, &[band(15.0, 0.0, 0.0)], to(1.0, 0.0)));
    }
}
