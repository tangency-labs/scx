// Written for solidcorex. Apache-2.0.
//! Numbers by value: as a key, where equal numbers have equal bits, and in order, where equal
//! numbers are level.
//!
//! `-0.0 == 0.0`, but their bits differ, and a NaN has many bit patterns. So a map keyed by
//! [`f64::to_bits`] can hold one place twice. The conventions (`docs/07-conventions.md` §6
//! rule 6) say where a key has to be by [`key_bits`] and where the plain bits are right.
//!
//! [`f64::total_cmp`] puts `-0.0` before `0.0`. So of places in the order of `x` and then `y`, one
//! at `x = -0.0` comes before all at `x = 0.0`, whatever its `y`. [`value_cmp`] has the two zeros
//! level, and so have [`Point2::value_cmp`](crate::vector2d::Point2::value_cmp) and
//! [`Point3::value_cmp`](crate::vector3d::Point3::value_cmp).

use core::cmp::Ordering;

/// The bits of `x` as a key, with `-0.0` as `+0.0` and every NaN as one: two numbers have the
/// same key exactly when they are equal, and all NaNs have one key of their own.
///
/// The keys are for looking up, not for sorting: they are not in the order of the numbers.
/// [`value_cmp`] sorts.
#[must_use]
#[inline]
pub const fn key_bits(x: f64) -> u64 {
    if x.is_nan() {
        // Which bits a NaN has depends on how it was made and on the compiler.
        return f64::NAN.to_bits();
    }
    // -0.0 + 0.0 is +0.0, and any other number stays as it is
    (x + 0.0).to_bits()
}

/// `a` against `b` by value: the order of [`f64::total_cmp`], but with `-0.0` and `0.0` level, and
/// every NaN level with the others and after all numbers.
///
/// A total order, whose equals are the numbers of one [`key_bits`]. A stable sort by it leaves
/// equals in the order they came, and `min_by` takes the first of them.
#[must_use]
#[inline]
pub fn value_cmp(a: f64, b: f64) -> Ordering {
    match (a.is_nan(), b.is_nan()) {
        // -0.0 + 0.0 is +0.0, and any other number stays as it is
        (false, false) => (a + 0.0).total_cmp(&(b + 0.0)),
        (a_is_nan, b_is_nan) => a_is_nan.cmp(&b_is_nan),
    }
}

#[cfg(test)]
mod tests {
    use super::{key_bits, value_cmp};
    use crate::vector2d::Point2;
    use crate::vector3d::Point3;
    use core::cmp::Ordering;

    /// Zeros, the ends of every range of doubles, and neighbours one step apart.
    fn numbers() -> Vec<f64> {
        let up = [
            0.0,
            f64::from_bits(1),
            f64::from_bits(2),
            f64::MIN_POSITIVE.next_down(),
            f64::MIN_POSITIVE,
            0.1,
            1.0_f64.next_down(),
            1.0,
            1.0_f64.next_up(),
            1e300,
            f64::MAX,
            f64::INFINITY,
        ];
        up.iter().flat_map(|&x| [x, -x]).collect()
    }

    #[test]
    fn numbers_have_one_key_exactly_when_they_are_equal() {
        for a in numbers() {
            for b in numbers() {
                assert_eq!(key_bits(a) == key_bits(b), a == b, "{a:e} {b:e}");
            }
        }
    }

    #[test]
    fn only_a_negative_zero_changes_its_bits() {
        assert_eq!(key_bits(-0.0), 0);
        for x in numbers() {
            if x != 0.0 || x.is_sign_positive() {
                assert_eq!(key_bits(x), x.to_bits(), "{x:e}");
            }
        }
    }

    /// Quiet and signalling, of either sign, with any payload.
    const NANS: [u64; 6] = [
        0x7FF8_0000_0000_0000,
        0xFFF8_0000_0000_0000,
        0x7FF0_0000_0000_0001,
        0xFFF0_0000_0000_0001,
        0x7FFF_FFFF_FFFF_FFFF,
        0xFFFF_FFFF_FFFF_FFFF,
    ];

    #[test]
    fn every_nan_has_the_same_key() {
        let one = key_bits(f64::NAN);
        for bits in NANS {
            let x = f64::from_bits(bits);
            assert!(x.is_nan());
            assert_eq!(key_bits(x), one, "{bits:x}");
        }
        assert!(numbers().iter().all(|&x| key_bits(x) != one));
    }

    /// Whether `cmp` is a total order on `all`: the other way round it answers the other way, and
    /// what is not after a second, itself not after a third, is not after the third.
    fn assert_total<T: Copy + core::fmt::Debug>(all: &[T], cmp: impl Fn(T, T) -> Ordering) {
        for &a in all {
            assert_eq!(cmp(a, a), Ordering::Equal, "{a:?}");
            for &b in all {
                assert_eq!(cmp(a, b), cmp(b, a).reverse(), "{a:?} {b:?}");
                for &c in all {
                    if cmp(a, b).is_le() && cmp(b, c).is_le() {
                        assert!(cmp(a, c).is_le(), "{a:?} {b:?} {c:?}");
                        let level = cmp(a, b).is_eq() && cmp(b, c).is_eq();
                        assert_eq!(cmp(a, c).is_eq(), level, "{a:?} {b:?} {c:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn the_order_by_value_is_total_and_its_equals_have_one_key() {
        let all: Vec<f64> = numbers()
            .into_iter()
            .chain(NANS.map(f64::from_bits))
            .collect();
        assert_total(&all, value_cmp);
        for &a in &all {
            for &b in &all {
                let one = key_bits(a) == key_bits(b);
                assert_eq!(value_cmp(a, b).is_eq(), one, "{a:e} {b:e}");
            }
        }
    }

    #[test]
    fn the_order_by_value_is_total_cmp_but_for_zeros_and_nans() {
        for a in numbers() {
            for b in numbers() {
                let want = if a == 0.0 && b == 0.0 {
                    Ordering::Equal
                } else {
                    a.total_cmp(&b)
                };
                assert_eq!(value_cmp(a, b), want, "{a:e} {b:e}");
            }
            // total_cmp has the negative ones before every number
            for nan in NANS.map(f64::from_bits) {
                assert_eq!(value_cmp(a, nan), Ordering::Less, "{a:e}");
            }
        }
    }

    /// By `x`, then `y`, then `z`, a zero of either sign the same place.
    #[test]
    fn points_are_in_the_order_of_their_coordinates() {
        let few = [
            f64::NEG_INFINITY,
            -1.0,
            -0.0,
            0.0,
            1.0,
            f64::INFINITY,
            f64::NAN,
            -f64::NAN,
        ];
        let flat: Vec<Point2> = few
            .iter()
            .flat_map(|&x| few.map(|y| Point2::new(x, y)))
            .collect();
        assert_total(&flat, Point2::value_cmp);
        let some = [-1.0, -0.0, 0.0, f64::NAN, -f64::NAN];
        let solid: Vec<Point3> = some
            .iter()
            .flat_map(|&x| some.map(|y| (x, y)))
            .flat_map(|(x, y)| some.map(|z| Point3::new(x, y, z)))
            .collect();
        assert_total(&solid, Point3::value_cmp);

        let p = Point3::new;
        let rising = [
            p(-1.0, 9.0, 9.0),
            p(-0.0, -1.0, 9.0),
            p(0.0, 0.0, -1.0),
            p(-0.0, -0.0, 0.0),
            p(-0.0, 0.0, 1.0),
            p(0.0, 1.0, -9.0),
            p(-0.0, 2.0, -9.0),
            p(1.0, -9.0, -9.0),
        ];
        for (i, &a) in rising.iter().enumerate() {
            for (j, &b) in rising.iter().enumerate() {
                assert_eq!(a.value_cmp(b), i.cmp(&j), "{a:?} {b:?}");
                let (a, b) = (Point2::new(a.x, a.y), Point2::new(b.x, b.y));
                // the third to the fifth differ in z alone
                let level = |k: usize| if (2..=4).contains(&k) { 2 } else { k };
                assert_eq!(a.value_cmp(b), level(i).cmp(&level(j)), "{a:?} {b:?}");
            }
        }
    }
}
