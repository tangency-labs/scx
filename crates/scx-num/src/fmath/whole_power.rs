// Written for solidcorex. Apache-2.0.
//! The fast path of `powi`: repeated squaring in double-double, from the top bit of the exponent.
//!
//! The loop of [`power`] is that of `pown_small` in Fushimi
//! (<https://github.com/mattiasgronlund/fushimi>, commit `2a14f1be`, `src/dyadic/pow.rs`), and
//! [`inverse`] is its `dd_div` (`src/dyadic/fast.rs`) for a numerator of 1. The limits and the
//! rounding test are not Fushimi's. The code from [`power`] to [`powi`] follows a version with a
//! proof (research note 70, section 4.6, says where it is and what it covers): a value that the
//! fast path returns is `x^n` rounded to nearest, ties to even. [`powi_rare`] takes the other
//! arguments.
//!
//! # Speed
//!
//! MEASURED 2026-12-26, off the repository, on a Ryzen 9 3900X, before the fast path and after,
//! for `x` from -10 to 10: `n = 3` 20 ns and 10 ns, `n = 8` 23 ns and 13 ns, `n = 17` 34 ns and
//! 19 ns, a random `n` from -8 to 8 29 ns and 22 ns. `powi` is slower than before where only the
//! rounded power is outside `2^-900` to `2^900`, because it then takes both paths. An `x` outside
//! that range, also 0 and the infinities, goes to [`powi_rare`] at once: 0 takes 6 ns (before:
//! 4 ns). For `x` and `n` of random bits, a call takes 178 ns (before: 160 ns). The slowest call
//! seen takes 3 µs, as before (research note 70, section 4.6). The figures for `powi` in the docs
//! of `fmath` are of the function before.

use super::pow::powi_rare;
use crate::eft::{fast_two_sum, two_prod_err};

const ONE: f64 = 1.0;
/// The largest `|n|` of the fast path.
const LARGEST: u32 = 4096;
/// `2^-900` and `2^900`, the limits of `|h|` in the fast path, where `h` is the rounded high part of
/// `x^|n|` from [`power`]. The exact power can be just outside them, which costs no accuracy. No step
/// of [`power`] moves `|h|` towards 1, so `x` and the steps before an `|h|` in this range are in it
/// too. Then the factors that [`two_prod_err`] gets are normal and below `2^996`, and each product
/// is from `2^-900` to `2^900`: that is inside its range, and the error of each product is exact. For
/// any other `|h|`, [`powi`] does not use the pair.
const LEAST: f64 = f64::from_bits(0x07b0_0000_0000_0000);
const MOST: f64 = f64::from_bits(0x7830_0000_0000_0000);
/// `1 + 129 2^-18`, the margin of the rounding test.
const CLEAR: f64 = f64::from_bits(0x3ff0_0204_0000_0000);

/// `x^count` as an unevaluated sum, for a `count` of at least 1.
#[expect(
    clippy::manual_ilog2,
    reason = "`ilog2` can panic, and the copy that is proved has this form"
)]
#[inline]
fn power(x: f64, count: u32) -> (f64, f64) {
    let (mut h, mut l) = (x, 0.0);
    let mut place = 31 - count.leading_zeros();
    while place > 0 {
        place -= 1;
        let s = h * h;
        l = two_prod_err(h, h, s) + (h + h) * l;
        h = s;
        if (count >> place) & 1 == 1 {
            let p = h * x;
            l = two_prod_err(h, x, p) + l * x;
            h = p;
        }
    }
    (h, l)
}

/// `1 / (h + l)` as an unevaluated sum.
#[inline]
fn inverse(h: f64, l: f64) -> (f64, f64) {
    let q = ONE / h;
    let p = q * h;
    let rest = ((ONE - p) - two_prod_err(q, h, p)) - q * l;
    (q, rest * q)
}

/// `x^n`.
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn powi(x: f64, n: i32) -> f64 {
    if n == 0 {
        return ONE;
    }
    if x.is_nan() {
        return f64::NAN;
    }
    if n == 1 {
        return x;
    }
    if n == 2 {
        return x * x;
    }
    if n == -1 {
        return ONE / x;
    }
    let count = n.unsigned_abs();
    let a = x.abs();
    if count <= LARGEST && LEAST <= a && a <= MOST {
        let (h, l) = power(x, count);
        let size = h.abs();
        if LEAST <= size && size <= MOST {
            let (h, l) = if n < 0 { inverse(h, l) } else { (h, l) };
            let (h, l) = fast_two_sum(h, l);
            if h + l * CLEAR == h {
                return h;
            }
        }
    }
    powi_rare(x, n)
}

#[cfg(test)]
mod tests {
    use super::super::fast_check::{count, log_uniform, parse_hex, ulps, uniform};
    use super::super::{accurate, exp2};
    use super::*;
    use crate::hash::Rng;

    /// The function as it was before the fast path: its first cases, and then the code that is
    /// now [`powi_rare`].
    fn powi_before(x: f64, n: i32) -> f64 {
        if n == 0 {
            return 1.0;
        }
        if x.is_nan() {
            return f64::NAN;
        }
        match n {
            1 => x,
            2 => x * x,
            -1 => 1.0 / x,
            _ => powi_rare(x, n),
        }
    }

    /// Whether the rounding test leaves a power in the range of the fast path to [`powi_rare`].
    fn is_left(x: f64, n: i32) -> bool {
        let (h, l) = power(x, n.unsigned_abs());
        let (h, l) = if n < 0 { inverse(h, l) } else { (h, l) };
        let (h, l) = fast_two_sum(h, l);
        h + l * CLEAR != h
    }

    /// Whether the rounded high part of `x^|n|` is in the range of the fast path.
    fn in_range(x: f64, n: i32) -> bool {
        let size = power(x, n.unsigned_abs()).0.abs();
        (LEAST..=MOST).contains(&size)
    }

    /// `powi` bit for bit against the function before the fast path.
    fn same(x: f64, n: i32) {
        let (got, want) = (powi(x, n), powi_before(x, n));
        assert_eq!(got.to_bits(), want.to_bits(), "powi({x:e}, {n})");
    }

    /// [`same`], and also against the last phase, forced, which has no sign.
    fn same_as_last(x: f64, n: i32) {
        same(x, n);
        if x.is_finite() && x != 0.0 && n != 0 {
            let (got, want) = (powi(x, n).abs(), accurate::powi(x, n));
            assert_eq!(got.to_bits(), want.to_bits(), "accurate::powi({x:e}, {n})");
        }
    }

    /// Random arguments over the whole domain and at the ends of the range of the fast path, and
    /// bases of few bits, which have exact powers and ties.
    fn run(calls: u64) {
        let mut r = Rng::new(0x2196_0b21);
        let mut left = 0;
        for i in 0..calls {
            let small = uniform(&mut r, -20.0, 21.0).floor() as i32;
            let any = uniform(&mut r, -4200.0, 4201.0).floor() as i32;
            // A power of about 2^900 or 2^-900
            let edge = uniform(&mut r, 890.0, 910.0) / f64::from(any.unsigned_abs().max(1));
            let wide = log_uniform(&mut r, -1074.0, 1024.0);
            let near = log_uniform(&mut r, -3.0, 3.0);
            let one = 1.0 + log_uniform(&mut r, -53.0, -3.0);
            for (x, n) in [
                (wide, small),
                (near, small),
                (near, any),
                (one, any),
                (exp2(edge), any),
                (one, r.next_u64() as i32),
            ] {
                if i % 16 == 0 {
                    same_as_last(x, n);
                } else {
                    same(x, n);
                }
            }
            left += u64::from(is_left(near, 3 + (i % 18) as i32));
            let bits = uniform(&mut r, 2.0, 28.0);
            let few = (exp2(bits).floor() + 1.0) * if i & 1 == 0 { 1.0 } else { -0.125 };
            let n = (54.0 / bits).round() as i32;
            for n in [n - 1, n, n + 1, -n] {
                same_as_last(few, n);
            }
        }
        println!("powi: {left} of {calls} powers in the range left to the slow path");
        // The margin of the test is 129 2^-18, so it leaves about 1 power in 2,000.
        assert!(left < calls / 1000 + 10, "{left} of {calls}");
    }

    #[test]
    fn fast_path_changes_no_bit() {
        run(count(20_000));
    }

    #[test]
    #[ignore = "minutes; for release builds"]
    fn fast_path_changes_no_bit_long() {
        run(count(20_000_000));
    }

    #[test]
    fn every_place_of_the_exponent_and_each_special_base() {
        let bases = [
            0.0,
            f64::from_bits(1),
            f64::MIN_POSITIVE,
            LEAST,
            0.5,
            1.0,
            1781.0,
            MOST,
            f64::MAX,
            f64::INFINITY,
        ];
        let exponents = (-70..=70)
            .chain((6..31).flat_map(|k| [1 << k, (1 << k) - 1, (1 << k) + 1]))
            .flat_map(|n: i32| [n, -n])
            .chain([i32::MAX, i32::MIN]);
        for n in exponents {
            same(f64::NAN, n);
            for x in bases {
                for x in if x.is_normal() { -2..=2 } else { 0..=0 }.map(|k| ulps(x, k)) {
                    same(x, n);
                    same(-x, n);
                }
            }
        }
    }

    /// The bases next to each limit: the ends of the range, of the normal results and of the
    /// finite ones, for exponents to both sides of [`LARGEST`].
    #[test]
    fn the_doubles_beside_each_limit() {
        let (mut inside, mut outside) = (0, 0);
        for n in (3..=40).chain([60, 100, 900, 1000, 4095, 4096, 4097]) {
            for end in [900.0, 1022.0, 1024.0, 1074.0, 1075.0] {
                for root in [exp2(end / f64::from(n)), exp2(-end / f64::from(n))] {
                    for x in (-8..=8).map(|k| ulps(root, k)) {
                        for n in [n, -n] {
                            same_as_last(x, n);
                            same_as_last(-x, n);
                        }
                        if end == 900.0 && n <= 4096 {
                            if in_range(x, n) {
                                inside += 1;
                            } else {
                                outside += 1;
                            }
                        }
                    }
                }
            }
        }
        println!("powi: {inside} bases inside the range at its ends, {outside} outside");
        assert!(inside > 100 && outside > 100);
    }

    /// The vendored worst cases of CORE-MATH's `pow` whose exponent is an `i32`, also with the other
    /// sign of the exponent. The rounding test leaves many of those in the range (the others are
    /// near a double, not near a tie), and the last phase gives the result of before.
    #[test]
    fn the_worst_cases_reach_the_slow_path() {
        let text = include_str!("../../tests/data/core-math/pow.wc");
        let (mut n, mut left) = (0, 0);
        for line in text
            .lines()
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
        {
            let (x, y) = line.split_once(',').expect("two numbers");
            let number = |s: &str| parse_hex(s.trim()).expect("a hex float");
            let (x, y) = (number(x), number(y));
            let whole = y as i32;
            if f64::from(whole) != y || x.is_nan() {
                continue;
            }
            for whole in [whole, whole.saturating_neg()] {
                same_as_last(x, whole);
            }
            if whole.unsigned_abs() > 2 && whole.unsigned_abs() <= LARGEST && in_range(x, whole) {
                n += 1;
                left += u32::from(is_left(x, whole));
            }
        }
        println!("powi: {left} of {n} worst cases in the range left to the slow path");
        assert!(left > 50, "{left} of {n}");
    }
}
