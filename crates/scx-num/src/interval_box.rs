// Written for solidcorex. Apache-2.0.
//! Boxes of intervals, `[Ivl; N]`, as a search for the roots of a system in `N` unknowns takes
//! them: whether one lies in another, whether two meet, and a box with room about it.
//!
//! The boxes are closed, so a side may be a point, and two boxes that share only a corner meet.
//! A NaN end is in no order: a box that has one lies in none, holds none and meets none.

use crate::interval::Ivl;

/// Whether `x` lies in `y`; a box lies in itself.
#[must_use]
#[inline]
pub fn within<const N: usize>(x: &[Ivl; N], y: &[Ivl; N]) -> bool {
    x.iter().zip(y).all(|(a, b)| a.lo >= b.lo && a.hi <= b.hi)
}

/// Whether `x` and `y` have a point in common.
#[must_use]
#[inline]
pub fn meets<const N: usize>(x: &[Ivl; N], y: &[Ivl; N]) -> bool {
    x.iter().zip(y).all(|(a, b)| a.lo <= b.hi && b.lo <= a.hi)
}

/// `x` grown by an eighth of each side and a little more, so that a root on a face of `x` is
/// inside: Krawczyk's test proves a root only inside the box it is made on. A side with an end
/// that is not finite is not finite after it either, and can have a NaN end.
#[must_use]
#[inline]
pub fn grow<const N: usize>(x: &[Ivl; N]) -> [Ivl; N] {
    x.map(|i| {
        let pad = 0.125 * (i.hi - i.lo) + 1e-15 * (1.0 + i.lo.abs().max(i.hi.abs()));
        (Ivl::from(i.lo) - Ivl::from(pad)).hull(Ivl::from(i.hi) + Ivl::from(pad))
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::indexing_slicing)]

    use super::*;

    /// Every box in the plane with whole ends from 0 to 3, those without width too.
    fn boxes() -> Vec<[Ivl; 2]> {
        let mut sides = Vec::new();
        for lo in 0..4 {
            for hi in lo..4 {
                sides.push(Ivl::new(f64::from(lo), f64::from(hi)));
            }
        }
        let with = |a: &Ivl| sides.iter().map(|b| [*a, *b]).collect::<Vec<_>>();
        sides.iter().flat_map(with).collect()
    }

    /// The points of `x` on the whole numbers.
    fn points(x: &[Ivl; 2]) -> Vec<[i32; 2]> {
        let held = |i: usize, k: i32| x[i].lo <= f64::from(k) && f64::from(k) <= x[i].hi;
        let all = (0..4).flat_map(|a| (0..4).map(move |b| [a, b]));
        all.filter(|p| held(0, p[0]) && held(1, p[1])).collect()
    }

    /// Two boxes with whole ends share a point only if they share a whole one, and one lies in
    /// the other only if its whole points do.
    #[test]
    fn boxes_lie_in_each_other_and_meet_as_their_points_do() {
        let (mut inside, mut met) = (0, 0);
        for x in boxes() {
            for y in boxes() {
                let (p, q) = (points(&x), points(&y));
                let (all, any) = (
                    p.iter().all(|p| q.contains(p)),
                    p.iter().any(|p| q.contains(p)),
                );
                assert_eq!(within(&x, &y), all, "{x:?} {y:?}");
                assert_eq!(meets(&x, &y), any, "{x:?} {y:?}");
                inside += usize::from(all);
                met += usize::from(any);
            }
        }
        assert_eq!((boxes().len(), inside, met), (100, 1225, 4900));
    }

    #[test]
    fn a_nan_end_is_in_no_box_and_an_infinite_one_is_an_end() {
        let (one, whole) = (Ivl::new(0.0, 1.0), Ivl::whole());
        for bad in [Ivl::new(f64::NAN, 1.0), Ivl::new(0.0, f64::NAN)] {
            for (x, y) in [([one, bad], [one, whole]), ([one, whole], [one, bad])] {
                assert!(!within(&x, &y) && !meets(&x, &y), "{x:?} {y:?}");
            }
            assert!(!within(&[bad], &[bad]));
        }
        let up = Ivl::new(1.0, f64::INFINITY);
        assert!(within(&[up], &[whole]) && within(&[whole], &[whole]));
        assert!(!within(&[whole], &[up]));
        assert!(meets(&[up], &[one]) && !meets(&[up], &[Ivl::new(-1.0, 0.0)]));
    }

    /// Every side stands off by an eighth of its length and by little more, also a side that is
    /// a point and one far from 0.
    #[test]
    fn a_grown_box_has_room_on_every_side() {
        let sides = [
            Ivl::new(-1.0, 3.0),
            Ivl::from(0.0),
            Ivl::from(1e9),
            Ivl::new(-1e-9, 2e-9),
            Ivl::new(1e300, 2e300),
        ];
        let grown = grow(&sides);
        assert!(within(&sides, &grown) && !within(&grown, &sides));
        for (x, g) in sides.iter().zip(grown) {
            let least = 0.125 * (x.hi - x.lo);
            let most = 1.001 * least + 1e-14 * (1.0 + x.mag());
            for off in [x.lo - g.lo, g.hi - x.hi] {
                assert!(off > 0.0 && off >= least && off <= most, "{x:?} {g:?}");
            }
        }
    }

    #[test]
    fn a_side_that_is_not_finite_stays_so_and_leaves_the_others_alone() {
        let inf = f64::INFINITY;
        for bad in [
            Ivl::whole(),
            Ivl::new(0.0, inf),
            Ivl::new(-inf, 0.0),
            Ivl::from(inf),
            Ivl::new(f64::NAN, 1.0),
            Ivl::new(0.0, f64::NAN),
        ] {
            let one = Ivl::new(0.0, 1.0);
            let [first, second] = grow(&[one, bad]);
            assert_eq!([first], grow(&[one]), "{bad:?}");
            assert!(!second.is_finite(), "{bad:?}: {second:?}");
        }
    }
}
