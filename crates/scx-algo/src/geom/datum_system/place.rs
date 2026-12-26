// Written for solidcorex. Apache-2.0.
//! Where the references of a datum system meet, exactly: points as quotients of exact sums
//! ([`Expansion`]), so a reference given by a far point loses nothing to the subtraction of that
//! point. The products and sums that compare sizes are exact too, and their exponents have no end:
//! none is too small or too large for them. A length is not exact: it is a square root taken in
//! `f64`, of a way scaled to about 1 ([`Way::length`]), so it is rounded in its last digits.
// perf: exact sums cost some 130,000 instructions for a system of references along simple
// directions, about a million on average for slanted ones and some millions where the numbers are
// of any size; sums in `f64` took under 10,000. A list is worked out once and read many times.

use scx_num::expansion::Expansion;
use scx_num::math::Point3;
use scx_num::vector3d::{UnitVec3, Vec3};

/// The most a unit direction read from `f64` is off in each part, relative: its length and its
/// quotient are each rounded. A part below the normal numbers is off by up to [`LEAST`] beside.
const DIRECTION_ROUNDING: f64 = 2.0 * f64::EPSILON;

/// The least number above 0.
const LEAST: f64 = f64::from_bits(1);

/// A direction of any length but 0, exactly.
#[derive(Clone, Debug)]
pub(super) struct Way([Expansion; 3]);

impl Way {
    pub(super) fn of(v: Vec3) -> Self {
        Self(v.to_array().map(Expansion::of))
    }

    fn dot(&self, other: &Self) -> Expansion {
        let [x, y, z] = &self.0;
        let [a, b, c] = &other.0;
        x.mul(a).add(&y.mul(b)).add(&z.mul(c))
    }

    pub(super) fn cross(&self, other: &Self) -> Self {
        let [x, y, z] = &self.0;
        let [a, b, c] = &other.0;
        Self([
            y.mul(c).sub(&z.mul(b)),
            z.mul(a).sub(&x.mul(c)),
            x.mul(b).sub(&y.mul(a)),
        ])
    }

    fn scaled(&self, by: &Expansion) -> Self {
        Self([0, 1, 2].map(|i| self.part(i).mul(by)))
    }

    fn sub(&self, other: &Self) -> Self {
        Self([0, 1, 2].map(|i| self.part(i).sub(other.part(i))))
    }

    /// Its part square to `other`, times the square of `other`'s length.
    pub(super) fn square_to(&self, other: &Self) -> Self {
        self.scaled(&other.dot(other))
            .sub(&other.scaled(&self.dot(other)))
    }

    /// Itself over `by`, each part converted out of its exact sums once.
    fn over(&self, by: &Expansion) -> Vec3 {
        Vec3::from_array([0, 1, 2].map(|i| self.part(i).quotient(by)))
    }

    /// The sum of its parts' magnitudes: a measure to read it by whatever its size.
    fn size(&self) -> Expansion {
        let zero = Expansion::of(0.0);
        self.0.iter().fold(zero, |sum, x| sum.add(&magnitude(x)))
    }

    /// Its unit direction, for the frame's axes; `None` for one of length 0.
    pub(super) fn unit(&self) -> Option<UnitVec3> {
        let (_, unit) = self.over(&self.size()).length_and_unit()?;
        Some(unit)
    }

    /// Its length, 0 only for one of length 0: rounded in `f64` as that of the way over its
    /// [`Way::size`], and multiplied by that size exactly.
    pub(super) fn length(&self) -> Expansion {
        let size = self.size();
        // between 1/√3 and 1, or 0
        size.mul(&Expansion::of(self.over(&size).length()))
    }

    /// The cosine of its angle to `v`, without a sign.
    pub(super) fn cosine(&self, v: UnitVec3) -> Share {
        Share {
            part: magnitude(&self.dot(&Self::of(*v))),
            whole: self.length(),
        }
    }

    /// The sine of its angle to `v`.
    pub(super) fn sine(&self, v: UnitVec3) -> Share {
        Share {
            part: self.cross(&Self::of(*v)).length(),
            whole: self.length(),
        }
    }

    #[allow(clippy::indexing_slicing)] // three parts, and every caller counts to three
    fn part(&self, i: usize) -> &Expansion {
        &self.0[i]
    }
}

fn magnitude(x: &Expansion) -> Expansion {
    if x.sign() < 0 { x.neg() } else { x.clone() }
}

/// Whether `a > b`.
pub(super) fn exceeds(a: &Expansion, b: &Expansion) -> bool {
    a.sub(b).sign() > 0
}

/// A sine or a cosine without its sign: `part / whole`, neither below 0 and `whole` above it.
pub(super) struct Share {
    part: Expansion,
    whole: Expansion,
}

impl Share {
    /// Whether it is more than `bound`.
    pub(super) fn exceeds(&self, bound: f64) -> bool {
        exceeds(&self.part, &self.whole.mul(&Expansion::of(bound)))
    }

    /// Whether a tilt of this sine moves a point by at most `linear` across `extent`.
    pub(super) fn is_within(&self, linear: &Expansion, extent: &Expansion) -> bool {
        !exceeds(&self.part.mul(extent), &self.whole.mul(linear))
    }
}

/// The way between two places, exactly: `way / over`.
pub(super) struct Offset {
    way: Way,
    over: Expansion,
}

impl Offset {
    /// Itself, converted once.
    pub(super) fn converted(&self) -> Vec3 {
        self.way.over(&self.over)
    }

    /// Whether it is longer than `linear`: with 0, whether it is not exactly 0.
    pub(super) fn is_past(&self, linear: &Expansion) -> bool {
        exceeds(&self.way.length(), &magnitude(&self.over).mul(linear))
    }

    /// Its unit direction, from the exact way and turned round where the divisor is negative;
    /// `None` for one of length 0.
    pub(super) fn unit(&self) -> Option<UnitVec3> {
        let unit = self.way.unit()?;
        Some(if self.over.sign() < 0 { -unit } else { unit })
    }
}

/// A point, exactly: `from / over` from the system's base.
#[derive(Clone, Debug)]
pub(super) struct Place {
    from: Way,
    over: Expansion,
}

impl Place {
    /// `point` as seen from `base`: both finite.
    pub(super) fn seen(point: Point3, base: Point3) -> Self {
        let (p, b) = (point.to_vec(), base.to_vec());
        Self {
            from: Way([
                Expansion::difference(p.x, b.x),
                Expansion::difference(p.y, b.y),
                Expansion::difference(p.z, b.z),
            ]),
            over: Expansion::of(1.0),
        }
    }

    /// The point in the coordinates `base` is given in, converted once.
    pub(super) fn in_world(&self, base: Point3) -> Point3 {
        let whole = Way::of(base.to_vec()).scaled(&self.over);
        let sum = Way([0, 1, 2].map(|i| self.from.part(i).add(whole.part(i))));
        sum.over(&self.over).to_point()
    }

    /// The way here from `other`, times both divisors.
    pub(super) fn way_from(&self, other: &Self) -> Way {
        self.from
            .scaled(&other.over)
            .sub(&other.from.scaled(&self.over))
    }

    /// The way here from `other`.
    pub(super) fn from(&self, other: &Self) -> Offset {
        Offset {
            way: self.way_from(other),
            over: self.over.mul(&other.over),
        }
    }

    /// Where the line through here along `way` crosses the plane through `at` square to `normal`;
    /// `None` for a line exactly along it.
    pub(super) fn crossing(&self, way: &Way, at: &Self, normal: &Way) -> Option<Self> {
        let rate = way.dot(normal);
        if rate.sign() == 0 {
            return None;
        }
        let own = at.over.mul(&rate);
        let run = way.scaled(&at.way_from(self).dot(normal));
        Some(Self {
            from: Way([0, 1, 2].map(|i| self.from.part(i).mul(&own).add(run.part(i)))),
            over: self.over.mul(&own),
        })
    }

    /// The point nearest `at` of the line through here along `way`.
    pub(super) fn foot(&self, way: &Way, at: &Self) -> Option<Self> {
        self.crossing(way, at, way)
    }

    /// The way here from the line through `on` along `way`, square to it.
    pub(super) fn off(&self, on: &Self, way: &Way) -> Offset {
        Offset {
            way: self.way_from(on).square_to(way),
            over: self.over.mul(&on.over).mul(&way.dot(way)),
        }
    }

    /// The distance to `other`, both as given ([`Place::seen`]).
    pub(super) fn apart(&self, other: &Self) -> Expansion {
        self.way_from(other).length()
    }

    /// Whether a line given by `at` along `direction` may be off here by more than `linear` by the
    /// rounding of its direction, and with `is_normal` a plane square to it. A part of 0 or 1 is
    /// exact: a plane or an axis square to the world stays where it is however far away it is
    /// given.
    pub(super) fn is_lost(
        &self,
        at: &Self,
        direction: UnitVec3,
        is_normal: bool,
        linear: &Expansion,
    ) -> bool {
        let Offset { way, over } = self.from(at);
        let mut off = Expansion::of(0.0);
        for (way, d) in way.0.iter().zip(direction.to_array()) {
            if d != 0.0 && d.abs() != 1.0 {
                // multiplied exactly: in `f64` the product of a small part may be 0
                let part = Expansion::of(if is_normal { d.abs() } else { 1.0 });
                let by = part.mul(&Expansion::of(DIRECTION_ROUNDING));
                off = off.add(&magnitude(way).mul(&by.add(&Expansion::of(LEAST))));
            }
        }
        exceeds(&off, &magnitude(&over).mul(linear))
    }
}

/// The most the sine or cosine of two unit directions is off by their rounding.
pub(super) const TILT_ROUNDING: f64 = 2.0 * DIRECTION_ROUNDING;
