// Written for solidcorex. Apache-2.0.
//! A body's mass properties after a rigid move, from its own: nothing is integrated.

use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use crate::rounding::gamma;
use crate::spec::{Mass, MassErrors, Sym3};

/// The most a map's `A^T A` may stand from the identity for the map to be read as a rigid
/// move. What it does stand off is in the stated errors, whatever its size; past this it is
/// a scaling or a shear its caller meant, and the body is measured.
pub(crate) const NEARLY_RIGID: f64 = 1e-6;
/// The roundings of a product of two three-term sums, each term a product.
const TWO_SUMS: u32 = 8;
/// The roundings of a mapped point: three products and three additions a coordinate.
const POINT: u32 = 6;

/// The absolute values of `v`'s components.
const fn abs(v: Vec3) -> Vec3 {
    Vec3::new(v.x.abs(), v.y.abs(), v.z.abs())
}

/// `v`'s dot product with each of `rows`.
pub(crate) fn times(rows: [Vec3; 3], v: Vec3) -> Vec3 {
    let [x, y, z] = rows.map(|r| r.dot(v));
    Vec3::new(x, y, z)
}

/// The rows of `s`.
const fn rows_of(s: Sym3) -> [Vec3; 3] {
    [
        Vec3::new(s.xx, s.xy, s.zx),
        Vec3::new(s.xy, s.yy, s.yz),
        Vec3::new(s.zx, s.yz, s.zz),
    ]
}

/// `R S R^T`, `rows` those of `R`.
pub(crate) fn turned(rows: [Vec3; 3], s: Sym3) -> Sym3 {
    let [x, y, z] = rows;
    let [sx, sy, sz] = rows.map(|r| times(rows_of(s), r));
    Sym3 {
        xx: x.dot(sx),
        yy: y.dot(sy),
        zz: z.dot(sz),
        yz: y.dot(sz),
        zx: z.dot(sx),
        xy: x.dot(sy),
    }
}

/// Each entry of `s` through `f`.
fn each(s: Sym3, f: impl Fn(f64) -> f64) -> Sym3 {
    Sym3 {
        xx: f(s.xx),
        yy: f(s.yy),
        zz: f(s.zz),
        yz: f(s.yz),
        zx: f(s.zx),
        xy: f(s.xy),
    }
}

/// `a + b`, entry by entry.
fn plus(a: Sym3, b: Sym3) -> Sym3 {
    Sym3 {
        xx: a.xx + b.xx,
        yy: a.yy + b.yy,
        zz: a.zz + b.zz,
        yz: a.yz + b.yz,
        zx: a.zx + b.zx,
        xy: a.xy + b.xy,
    }
}

/// `s` by `k`.
fn scaled(s: Sym3, k: f64) -> Sym3 {
    each(s, |v| v * k)
}

/// A bound of the norm of `A^T A - 1`, `axes` the columns of `A`, its own rounding in it.
pub(crate) fn off_rigid(axes: [Vec3; 3]) -> f64 {
    let [a, b, c] = axes;
    let off = [
        a.dot(a) - 1.0,
        b.dot(b) - 1.0,
        c.dot(c) - 1.0,
        2.0 * a.dot(b).abs(),
        2.0 * b.dot(c).abs(),
        2.0 * c.dot(a).abs(),
    ];
    // The entries' absolute sum is over the Frobenius norm, that over the spectral one. Nine
    // entries, each of three products no larger together than 1 + the sum itself.
    let sum: f64 = off.iter().map(|x| x.abs()).sum();
    sum + 9.0 * gamma(POINT) * (1.0 + sum)
}

/// A rigid move and how far it may stand from the exact one: the product of several moves is
/// rounded, and its error is part of what [`Mass::moved`] states.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Motion {
    map: Affine,
    /// The most an entry of the map's linear part may be off.
    turn: f64,
    /// The most a coordinate of its translation may be off.
    shift: f64,
}

/// The largest absolute row or column sum of a map's linear part.
fn widest(map: &Affine) -> f64 {
    let [a, b, c] = [map.x_axis(), map.y_axis(), map.z_axis()].map(abs);
    let rows = a + b + c;
    let sum = |v: Vec3| v.x + v.y + v.z;
    [sum(a), sum(b), sum(c), rows.x, rows.y, rows.z]
        .into_iter()
        .fold(0.0, f64::max)
}

impl From<Affine> for Motion {
    /// `map`, taken as exact.
    fn from(map: Affine) -> Self {
        Self {
            map,
            turn: 0.0,
            shift: 0.0,
        }
    }
}

impl Motion {
    /// Also cover the map between two stored frames. The linear part
    /// differs by at most `turn` in norm and the origins by `shift` under
    /// the given map, so at zero the error includes the lever of the origin.
    pub(crate) fn covering(self, turn: f64, shift: f64, lever: f64) -> Self {
        Self {
            turn,
            shift: (shift + turn * lever) * (1.0 + gamma(8)),
            ..self
        }
    }

    /// The map.
    #[must_use]
    pub const fn map(&self) -> &Affine {
        &self.map
    }

    /// Whether the map, its own error in it, is still read as a rigid move: what
    /// [`Mass::moved`] takes.
    #[must_use]
    pub fn is_rigid(&self) -> bool {
        self.off().is_some()
    }

    /// How far the exact map's `A^T A` may stand from the identity; `None` for no rigid move.
    fn off(&self) -> Option<f64> {
        let axes = [self.map.x_axis(), self.map.y_axis(), self.map.z_axis()];
        let [a, b, c] = axes;
        // The exact map's entries are within `t` of these, so each of the nine of its `A^T A`
        // within `2 t` times a column's sum, and `3 t^2`, of what is read here.
        let t = self.turn;
        let off = off_rigid(axes) + 9.0 * t * (2.0 * widest(&self.map) + 3.0 * t);
        // A NaN fails both comparisons.
        (off <= NEARLY_RIGID && a.cross(b).dot(c) > 0.0).then_some(off)
    }

    /// This move, then `next`: one map, its error both moves' and the product's rounding.
    #[must_use]
    pub fn then(&self, next: &Self) -> Self {
        let (first, second) = (widest(&self.map), widest(&next.map));
        let t = abs(self.map.translation_part());
        let far = t.x + t.y + t.z;
        let last = abs(next.map.translation_part());
        let g = gamma(POINT);
        let up = 1.0 + gamma(32);
        let turn = second * self.turn
            + next.turn * first
            + 3.0 * next.turn * self.turn
            + g * second * first;
        let shift = second * self.shift
            + next.turn * (far + 3.0 * self.shift)
            + next.shift
            + g * (second * far + last.x.max(last.y).max(last.z));
        Self {
            map: next.map * self.map,
            turn: turn * up,
            shift: shift * up,
        }
    }
}

impl Mass {
    /// The mass properties of the measured body moved by `motion`: the volume and the area
    /// kept to the bit, the reference moved with the body and the moments turned about it.
    /// `None` for a map that is no rotation and translation (a mirror, a scaling, a shear) or
    /// whose results are not finite: such a body is measured itself.
    ///
    /// Each error in [`Mass::error`] is this measurement's own, turned with its value, plus a
    /// bound of what the move adds: how far `motion` is from rigid (its `A^T A` against the
    /// identity), its own error where it is a product ([`Motion::then`]) and the rounding here. They are of the measured body's exact image; a copy
    /// stored in `f64` has its own coordinates rounded, which is not in them.
    #[must_use]
    pub fn moved(&self, motion: &Motion) -> Option<Self> {
        self.moved_adding(motion).map(|(m, _)| m)
    }

    /// [`Mass::moved`], and what the move alone adds to each error: not this measurement's own
    /// error, turned, but all that a map off rigid, its own error, the rounded reference and the
    /// rounding here put on top of it.
    pub(crate) fn moved_adding(&self, motion: &Motion) -> Option<(Self, MassErrors)> {
        let map = &motion.map;
        let axes = [map.x_axis(), map.y_axis(), map.z_axis()];
        let [a, b, c] = axes;
        let t = motion.turn;
        let off = motion.off()?;
        // The singular values' squares lie within `off` of 1, so the map scales a volume (by at
        // most (1 + off)^1.5) and any piece of area (by at most 1 + off) by within `s` of 1.
        let s = 2.0 * off;
        let k = 1.0 + s;
        let rows = [
            Vec3::new(a.x, b.x, c.x),
            Vec3::new(a.y, b.y, c.y),
            Vec3::new(a.z, b.z, c.z),
        ];
        // The exact entries are no larger than these.
        let slack = Vec3::new(t, t, t);
        let sizes = rows.map(|r| abs(r) + slack);
        let shift = map.translation_part();
        let about = map.apply(self.about);
        // How far the rounded reference may stand from the exact image of the old one.
        let from = Vec3::new(self.about.x, self.about.y, self.about.z);
        let d = (times(sizes, abs(from)) + abs(shift)) * (gamma(POINT) * k)
            + times([slack; 3], abs(from))
            + Vec3::new(motion.shift, motion.shift, motion.shift);

        let e = &self.error;
        let (volume, area) = (self.volume.abs(), self.area.abs());
        let first = times(rows, self.first);
        let sides = rows.map(abs);
        let own_first = times(sides, e.first);
        let add_first = own_first * s
            + times(sizes, abs(self.first)) * (s + gamma(TWO_SUMS) * k)
            + times([slack; 3], abs(self.first) + e.first) * k
            + d * ((volume + e.volume) * k);
        let e_first = own_first + add_first;
        let second = turned(rows, self.second);
        let own_second = turned(sides, e.second);
        let magnitudes = turned(sizes, each(self.second, f64::abs));
        // The entries' own error on either side of `R S R^T`: each at most `t`, times the sum of
        // `S`'s sizes and the largest entry.
        let m = plus(each(self.second, f64::abs), e.second);
        let all = m.xx + m.yy + m.zz + 2.0 * (m.yz + m.zx + m.xy);
        let skew = 2.0 * t * (widest(map) + t) * all * k;
        let rounded = scaled(magnitudes, s + gamma(2 * TWO_SUMS) * k);
        let own = each(plus(scaled(own_second, s), rounded), |v| v + skew);
        // About a reference `d` off: S + F d^T + d F^T + V d d^T.
        let f = abs(first) + e_first;
        let v = (volume + e.volume) * k;
        let add_second = Sym3 {
            xx: own.xx + 2.0 * d.x * f.x + v * d.x * d.x,
            yy: own.yy + 2.0 * d.y * f.y + v * d.y * d.y,
            zz: own.zz + 2.0 * d.z * f.z + v * d.z * d.z,
            yz: own.yz + d.y * f.z + d.z * f.y + v * d.y * d.z,
            zx: own.zx + d.z * f.x + d.x * f.z + v * d.z * d.x,
            xy: own.xy + d.x * f.y + d.y * f.x + v * d.x * d.y,
        };
        let area_first = times(rows, self.area_first);
        // Each piece of area is scaled on its own, no farther from the reference than `reach`.
        let pieces = s * self.reach * (area + e.area) * k;
        let own_area_first = times(sides, e.area_first);
        let add_area_first = own_area_first * s
            + times(sizes, abs(self.area_first)) * (gamma(TWO_SUMS) * k)
            + times([slack; 3], abs(self.area_first) + e.area_first) * k
            + d * ((area + e.area) * k)
            + Vec3::new(pieces, pieces, pieces);
        // The bounds' own sums round too.
        let up = 1.0 + gamma(32);
        let added = MassErrors {
            volume: s * (volume + e.volume) * up,
            first: add_first * up,
            second: scaled(add_second, up),
            area: s * (area + e.area) * up,
            area_first: add_area_first * up,
        };
        let out = Self {
            about,
            first,
            second,
            area_first,
            error: MassErrors {
                volume: (e.volume + added.volume) * up,
                first: (own_first + added.first) * up,
                second: scaled(plus(own_second, added.second), up),
                area: (e.area + added.area) * up,
                area_first: (own_area_first + added.area_first) * up,
            },
            removed: self.removed * (k * up),
            reach: self.reach * (k * up),
            // A shell lies within `reach`, so its volume is under `8 reach^3`.
            guard: ((self.guard - 8.0 * s * self.reach * self.reach * self.reach) / (k * up))
                .max(0.0),
            ..*self
        };
        out.is_finite().then_some((out, added))
    }

    /// Whether the reference and every integral are numbers.
    fn is_finite(&self) -> bool {
        let Point3 { x, y, z } = self.about;
        let s = self.second;
        [x, y, z, self.volume, self.area]
            .into_iter()
            .chain([s.xx, s.yy, s.zz, s.yz, s.zx, s.xy])
            .all(f64::is_finite)
            && self.first.is_finite()
            && self.area_first.is_finite()
    }
}
