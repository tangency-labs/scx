// Written for solidcorex. Apache-2.0.
//! What an offset leaves of a round's radius, and whether that is anything (row `PF8767`): the
//! one decision for the faces an inset drops ([`crate::drop`]), the rounds made again at their
//! new radius and those asked themselves, and a law round's values ([`crate::blends`]).
//!
//! A round `r` whose placement scales by `k` (made by a blend, or `k = 1`), offset by `d` towards
//! its ball's centre, keeps `k r - d`. Beside a large radius a small rest is lost if anything is
//! rounded before the subtraction, so the product is kept whole ([`two_prod`]) and the signs are
//! read exactly. The scale itself is as the map states it, or known within bounds
//! ([`BlendSurface::scale_bounds`]: a scale composed with a turn). Where the sign differs over
//! those bounds the rest is not decided, however small it is, and the caller declines. That it is
//! within a tolerance bounds the radius and not the solid: the sharp edge of a wedge of included
//! angle `a` stands `r (1 / sin(a / 2) - 1)` past a round `r`, 2.86 of them at 30 degrees, and no
//! reader here bounds that angle.

use scx_num::eft::two_prod;
use scx_num::expansion::Expansion;
use scx_surface::blend::Size;
use scx_surface::{BlendSurface, Surface};

/// What is left of a radius, `k r - by` for a `k` within bounds.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Left {
    /// `k r`, exactly, as the double nearest it and the rest: at the scale read, and at its
    /// least and greatest.
    at: [(f64, f64); 3],
    by: f64,
}

impl Left {
    /// Of the length `r`, zero or more, scaled by `k` within `bounds`.
    pub(crate) fn of(r: f64, (k, [least, most]): (f64, [f64; 2]), by: f64) -> Self {
        Self {
            at: [k, least, most].map(|k| two_prod(k, r)),
            by,
        }
    }

    /// Of a length `r` as it stands.
    pub(crate) fn plain(r: f64, by: f64) -> Self {
        Self::of(r, (1.0, [1.0; 2]), by)
    }

    /// Of the constant round `b`, the surface of `face`, offset by `along` along the surface's
    /// normal, both where the body stands. `None` for a round whose size varies, under a map
    /// that is no similarity, or whose side is not read
    /// ([`towards_centre`](crate::surface::towards_centre)).
    pub(crate) fn of_round(face: &Surface, b: &BlendSurface, along: f64) -> Option<Self> {
        let Size::Constant(r) = b.base().blend().size() else {
            return None;
        };
        // (a round held on an edge has another radius, its own at each place)
        if !b.base().blend().two_sided() {
            return None;
        }
        let k = b.scale()?;
        let toward = crate::surface::towards_centre(face, b, k)?;
        Some(Self::of(r.mm(), (k, b.scale_bounds()?), toward * along))
    }

    /// The radius left, `0` where it is none: zero or less, or less than `least`. `None` where
    /// the scale's bounds do not decide that.
    pub(crate) fn radius(&self, least: f64) -> Option<f64> {
        let none = |sign: i32| sign < 0 || (sign == 0 && least == 0.0);
        let [_, lo, hi] = self.at;
        match (none(self.sign(lo, least)), none(self.sign(hi, least))) {
            (true, true) => Some(0.0),
            (false, false) => Some(self.mm().max(least)),
            _ => None,
        }
    }

    /// What is left with its sign; `None` where the scale's bounds do not decide the sign.
    pub(crate) fn value(&self) -> Option<f64> {
        let [_, lo, hi] = self.at;
        (self.sign(lo, 0.0) == self.sign(hi, 0.0)).then(|| self.mm())
    }

    /// The double by the rest at the scale read: the subtraction first, exact where the two are
    /// near each other.
    fn mm(&self) -> f64 {
        let [(p, e), ..] = self.at;
        (p - self.by) + e
    }

    /// The sign of `p + e - by - least`, exactly.
    fn sign(&self, (p, e): (f64, f64), least: f64) -> i32 {
        Expansion::difference(p, self.by)
            .add(&Expansion::difference(e, least))
            .sign()
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    fn two(n: i32) -> f64 {
        scx_num::fmath::powi(2.0, n)
    }

    /// The hair of 1281Q's two examples on large bodies, and 1278A's:
    /// each leaves a round.
    #[test]
    fn a_small_rest_of_a_large_radius_counts() {
        let exact = |k: f64| (k, [k, k]);
        let mean = (1.4 + 1.4 + 1.4) / 3.0;
        for (r, k, by, rest) in [
            (two(36), 1.4, mean * two(36), two(-16)),
            (1.1 * two(38), 1.25, 1.375 * two(38), two(-15)),
            (two(27), 0.5, two(26) - two(-14), two(-14)),
        ] {
            let left = Left::of(r, exact(k), by);
            assert_eq!(left.radius(0.0), Some(rest));
            assert_eq!(left.value(), Some(rest));
        }
        assert_eq!(Left::plain(1.0, 1.0).radius(0.0), Some(0.0));
        assert_eq!(Left::plain(1.0, -1.0).radius(0.0), Some(2.0));
        assert_eq!(Left::plain(1.0, 3.0).radius(0.0), Some(0.0));
        assert_eq!(Left::plain(1.0, 3.0).value(), Some(-2.0));
    }

    /// A least radius is met exactly at it, and not a hair under.
    #[test]
    fn a_least_radius_is_told_from_a_hair_under_it() {
        let least = two(-17);
        let left = |by: f64| Left::of(1.0, (1.25, [1.25, 1.25]), by).radius(least);
        assert_eq!(left(1.25 - least), Some(least));
        assert_eq!(left((1.25 - least).next_up()), Some(0.0));
    }

    /// A scale known within bounds: a wall of the radius itself is not decided at any size, not
    /// even where all that could be left is under the section tolerance (1284J: at an included
    /// angle of 30 degrees the sharp edge is 2.86 such radii away). Clear of the bounds it is.
    #[test]
    fn a_rest_the_scale_does_not_decide_is_declined() {
        let k = 1.4;
        let scale = (k, [k * (1.0 - two(-46)), k * (1.0 + two(-46))]);
        let at = |r: f64, by: f64| Left::of(r, scale, by);
        // the greatest rest is 2^-46 of it: 2e-14, then 5.3e-6 (its edge 1.5e-5 away), then 1e-3
        for r in [1.0, two(28), two(36)] {
            assert_eq!(at(r, k * r).radius(0.0), None);
            assert_eq!(at(r, k * r).value(), None);
            assert!(at(r, k * r * (1.0 - two(-44))).radius(0.0).unwrap() > 0.0);
            assert_eq!(at(r, k * r * (1.0 + two(-44))).radius(0.0), Some(0.0));
        }
        // so too about a least radius
        let least = two(-17);
        assert_eq!(at(1.0, k - least).radius(least), None);
        assert_eq!(at(1.0, k - 0.5 * least).radius(least), Some(0.0));
    }
}
