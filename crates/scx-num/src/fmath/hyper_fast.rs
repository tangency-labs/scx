// Written for solidcorex. Apache-2.0.
//! The fast paths of `sinh`, `cosh`, `sinh_cosh`, `tanh` and `exp_m1`, from the estimate of `exp`.
//! Where the rounding test fails, and outside the range of a fast path, the functions of `hyper`
//! decide.
//!
//! They follow a version with a proof (research note 70, section 4.1, says where it is and what
//! it covers), so the names, the expressions and the order of the operations stay as they are.
//!
//! Each product that [`two_prod_err`] takes is in its range. In [`halves`] it is near 1. In
//! [`quotient`] it is near the first argument, which `tanh` gives a size of `2^-6` or more, because
//! `|x|` is at least `1/32`. The divisor there is between `1/2` and 4.
//!
//! Speed, before and after. MEASURED 2026-12-26, off the repository, on a Ryzen 9 3900X, one core
//! pinned, random inputs from -10 to 10: `sinh` 38 ns and 22 ns, `cosh` 34 ns and 20 ns,
//! `sinh_cosh` 47 ns and 27 ns, `tanh` 42 ns and 22 ns, `exp_m1` 27 ns and 16 ns (wasm32: 46 ns and
//! 29 ns, 42 ns and 29 ns, 54 ns and 32 ns, 48 ns and 31 ns, 29 ns and 24 ns). An argument below
//! `2^-27` in size (`exp_m1`: `2^-54`), also 0, has its result at once. This takes 2 to 3 ns, as
//! before, and the proof covers it. Where the fast path gives no result, the functions are slower
//! than before: 1 to 5 ns outside its range, and 20 ns where the rounding test of `tanh` fails.
//!
//! The slowest call seen, for `sinh_cosh`: 22 µs, as before. For the other four: 11 µs, as before.

use super::dd::pow2;
use super::exp::fast_exp;
use super::hyper::{cosh_rare, exp_m1_rare, sinh_cosh_rare, sinh_rare, tanh_rare};
use super::wave::quotient;
use crate::eft::{fast_two_sum, two_prod_err};

const ZERO: f64 = 0.0;
const ONE: f64 = 1.0;
const TWO: f64 = 2.0;
/// `1 + 129 2^-14`: the factor of the low part in the rounding tests. It allows an error of
/// `127 2^-68` of the result.
const CLEAR: f64 = f64::from_bits(0x3ff0_2040_0000_0000);
/// `2^-27`: for an argument below it in size, the hyperbolic cosine rounds to 1, and the hyperbolic
/// sine and tangent round to the argument.
const TINY: f64 = 7.450_580_596_923_828e-9;
/// `2^-54`: for an argument below it in size, `e^x - 1` rounds to the argument.
const TINIEST: f64 = 5.551_115_123_125_783e-17;
/// Below `1/32` the differences lose too many digits.
const SMALLEST: f64 = 0.03125;
/// The largest argument of the exponential.
const LARGEST: f64 = 40.0;
/// The powers of two in `e^x` stay between `2^-64` and `2^64` here, so the products with them are
/// exact.
const FEW: i32 = 64;

/// `e^a/2` and `e^-a/2`, each as a pair, for `e^a = (h + l) 2^e`.
#[inline]
fn halves(h: f64, l: f64, e: i32) -> (f64, f64, f64, f64) {
    let up = pow2(e - 1);
    let down = pow2(-1 - e);
    let q = ONE / h;
    let p = q * h;
    let m = q * (((ONE - p) - two_prod_err(q, h, p)) - q * l);
    (h * up, l * up, q * down, m * down)
}

/// `(a + b) + (c + d)` as a pair, for `|a| >= |c|`.
#[inline]
fn joined(a: f64, b: f64, c: f64, d: f64) -> (f64, f64) {
    let (s, t) = fast_two_sum(a, c);
    fast_two_sum(s, t + (b + d))
}

/// The hyperbolic sine, correctly rounded: `(e^a - e^-a)/2` when its rounding test passes, else
/// [`sinh_rare`].
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn sinh(x: f64) -> f64 {
    let a = x.abs();
    if a < TINY {
        return x;
    }
    if SMALLEST <= a
        && a <= LARGEST
        && let Some((h, l, e)) = fast_exp(a, ZERO)
        && e < FEW
    {
        let (ah, al, bh, bl) = halves(h, l, e);
        let (s, t) = joined(ah, al, -bh, -bl);
        if s + t * CLEAR == s {
            return s.copysign(x);
        }
    }
    sinh_rare(x)
}

/// The hyperbolic cosine, correctly rounded, as [`sinh`].
#[inline]
pub(super) fn cosh(x: f64) -> f64 {
    let a = x.abs();
    if a < TINY {
        return ONE;
    }
    if a <= LARGEST
        && let Some((h, l, e)) = fast_exp(a, ZERO)
        && e < FEW
    {
        let (ah, al, bh, bl) = halves(h, l, e);
        let (c, d) = joined(ah, al, bh, bl);
        if c + d * CLEAR == c {
            return c;
        }
    }
    cosh_rare(x)
}

/// The hyperbolic sine and cosine, each as [`sinh`].
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn sinh_cosh(x: f64) -> (f64, f64) {
    let a = x.abs();
    if a < TINY {
        return (x, ONE);
    }
    if SMALLEST <= a
        && a <= LARGEST
        && let Some((h, l, e)) = fast_exp(a, ZERO)
        && e < FEW
    {
        let (ah, al, bh, bl) = halves(h, l, e);
        let (s, t) = joined(ah, al, -bh, -bl);
        let (c, d) = joined(ah, al, bh, bl);
        if s + t * CLEAR == s && c + d * CLEAR == c {
            return (s.copysign(x), c);
        }
    }
    sinh_cosh_rare(x)
}

/// The hyperbolic tangent, correctly rounded: `(e^2a - 1)/(e^2a + 1)`, both parts times `2^-e`,
/// as [`sinh`].
#[inline]
pub(super) fn tanh(x: f64) -> f64 {
    let a = x.abs();
    if a < TINY {
        return x;
    }
    let b = TWO * a;
    if SMALLEST <= a
        && b <= LARGEST
        && let Some((h, l, e)) = fast_exp(b, ZERO)
    {
        let one = pow2(-e);
        let (n, nl) = joined(h, l, -one, ZERO);
        let (d, dl) = joined(h, l, one, ZERO);
        let (q, r) = quotient(n, nl, d, dl);
        if q + r * CLEAR == q {
            return q.copysign(x);
        }
    }
    tanh_rare(x)
}

/// `e^x - 1`, correctly rounded, as [`sinh`].
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn exp_m1(x: f64) -> f64 {
    let a = x.abs();
    if a < TINIEST {
        return x;
    }
    if SMALLEST <= a
        && a <= LARGEST
        && let Some((h, l, e)) = fast_exp(x, ZERO)
        && -FEW < e
        && e < FEW
    {
        let up = pow2(e);
        let (ah, al) = (h * up, l * up);
        let (s, t) = if x > ZERO {
            joined(ah, al, -ONE, ZERO)
        } else {
            joined(-ONE, ZERO, ah, al)
        };
        if s + t * CLEAR == s {
            return s;
        }
    }
    exp_m1_rare(x)
}

#[cfg(test)]
mod tests {
    use super::super::accurate;
    use super::super::fast_check::{count, hard_cases, log_uniform, parse_hex, ulps, uniform};
    use super::*;
    use crate::hash::Rng;
    use scx_testkit::mp;

    /// One function: with the fast path, as it was before (now its `*_rare`), its last phase, and
    /// where the last phase and the fast path have a value.
    struct Hyper {
        /// The name in CORE-MATH.
        name: &'static str,
        now: fn(f64) -> f64,
        before: fn(f64) -> f64,
        last: fn(f64) -> f64,
        /// The reference of the test kit, which shares no code with `fmath`.
        mp: fn(f64) -> Option<f64>,
        /// Outside these limits, and at 0, the special cases give the result.
        ends: (f64, f64),
        /// The pair of the fast path, for an argument in its range.
        pair: fn(f64) -> (f64, f64),
        /// The range of `|x|` of the fast path.
        range: (f64, f64),
    }

    /// `e^a/2` and `e^-a/2` for `a = |x|`, with the second one times `sign`, joined.
    fn both(x: f64, sign: f64) -> (f64, f64) {
        let (h, l, e) = fast_exp(x.abs(), ZERO).expect("in range");
        let (ah, al, bh, bl) = halves(h, l, e);
        joined(ah, al, sign * bh, sign * bl)
    }

    const ALL: [Hyper; 4] = [
        Hyper {
            name: "sinh",
            now: sinh,
            before: sinh_rare,
            last: accurate::sinh,
            mp: mp::sinh,
            ends: (-711.0, 711.0),
            pair: |x| both(x, -ONE),
            range: (SMALLEST, LARGEST),
        },
        Hyper {
            name: "cosh",
            now: cosh,
            before: cosh_rare,
            last: accurate::cosh,
            mp: mp::cosh,
            ends: (-711.0, 711.0),
            pair: |x| both(x, ONE),
            range: (ZERO, LARGEST),
        },
        Hyper {
            name: "tanh",
            now: tanh,
            before: tanh_rare,
            last: accurate::tanh,
            mp: mp::tanh,
            ends: (-22.0, 22.0),
            pair: |x| {
                let (h, l, e) = fast_exp(TWO * x.abs(), ZERO).expect("in range");
                let (n, nl) = joined(h, l, -pow2(-e), ZERO);
                let (d, dl) = joined(h, l, pow2(-e), ZERO);
                quotient(n, nl, d, dl)
            },
            range: (SMALLEST, LARGEST / TWO),
        },
        Hyper {
            name: "expm1",
            now: exp_m1,
            before: exp_m1_rare,
            last: accurate::exp_m1,
            mp: mp::exp_m1,
            ends: (-38.0, 710.0),
            pair: |x| {
                let (h, l, e) = fast_exp(x, ZERO).expect("in range");
                let (ah, al) = (h * pow2(e), l * pow2(e));
                if x > ZERO {
                    joined(ah, al, -ONE, ZERO)
                } else {
                    joined(-ONE, ZERO, ah, al)
                }
            },
            range: (SMALLEST, LARGEST),
        },
    ];

    impl Hyper {
        fn in_range(&self, x: f64) -> bool {
            (self.range.0..=self.range.1).contains(&x.abs())
        }

        /// Whether the fast path leaves `x` to the function before.
        fn is_left(&self, x: f64) -> bool {
            !self.in_range(x) || {
                let (h, l) = (self.pair)(x);
                h + l * CLEAR != h
            }
        }

        /// Checks the last phase, forced, against the function.
        fn check_last(&self, x: f64) {
            if x != 0.0 && (self.ends.0..=self.ends.1).contains(&x) {
                let (got, want) = ((self.last)(x), (self.now)(x));
                let name = self.name;
                assert_eq!(got.to_bits(), want.to_bits(), "accurate {name}({x:e})");
            }
        }
    }

    /// Checks the five functions bit for bit, at `x` and at `-x`, against the functions as they
    /// were before the fast path.
    fn check(x: f64) {
        for x in [x, -x] {
            for f in &ALL {
                let (got, want) = ((f.now)(x), (f.before)(x));
                assert_eq!(got.to_bits(), want.to_bits(), "{}({x:e})", f.name);
            }
            let (s, c) = sinh_cosh(x);
            let (sr, cr) = sinh_cosh_rare(x);
            let (sine, cosine) = (sinh_rare(x).to_bits(), cosh_rare(x).to_bits());
            assert_eq!((s.to_bits(), c.to_bits()), (sine, cosine), "both({x:e})");
            assert_eq!((sr.to_bits(), cr.to_bits()), (sine, cosine), "rare({x:e})");
        }
    }

    /// [`check`], and the last phase of each function.
    fn check_all(x: f64) {
        check(x);
        for f in &ALL {
            f.check_last(x);
            f.check_last(-x);
        }
    }

    /// Random inputs, the doubles beside each limit, and the hard cases of `FMATH_HARD_DIR` if
    /// given.
    fn run(n: u64) {
        let mut r = Rng::new(0x0a7e_5124);
        let mut left = [(0u64, 0u64); 4];
        for i in 0..n {
            let x = match i % 4 {
                0 => uniform(&mut r, -1.0, 1.0),
                1 => uniform(&mut r, -50.0, 50.0),
                2 => uniform(&mut r, -750.0, 750.0),
                _ => log_uniform(&mut r, -30.0, 10.0),
            };
            check(x);
            if i % 32 < 4 {
                check_all(x);
            }
            for (f, (left, tried)) in ALL.iter().zip(&mut left) {
                if i % 4 < 2 && f.in_range(x) {
                    *tried += 1;
                    *left += u64::from(f.is_left(x));
                }
            }
        }
        for (f, (left, tried)) in ALL.iter().zip(left) {
            let name = f.name;
            println!("{name}: {left} of {tried} inputs in its range left by the fast path");
            assert!(left < tried / 50 + 10, "{name}: {left} of {tried}");
        }
        for _ in 0..n / 4 {
            check(log_uniform(&mut r, -1074.0, 1023.0));
        }
        let fast = [SMALLEST, 20.0, LARGEST];
        // Where the functions before go from one method to the next, and their ends.
        let before = [
            5.551115123125783e-17,
            7.450580596923828e-9,
            0.125,
            1.0,
            22.0,
            36.0,
            38.0,
            64.0,
            709.0,
            709.782_712_893_384,
            710.0,
            710.475_860_073_943_9,
            711.0,
        ];
        for limit in fast.into_iter().chain(before) {
            for i in -100..=100 {
                let x = ulps(limit, i);
                if i % 10 == 0 { check_all(x) } else { check(x) }
            }
        }
        for name in ["sinh", "cosh", "tanh", "expm1"] {
            for x in hard_cases(name) {
                check(x);
            }
        }
        for x in [
            0.0,
            5e-324,
            f64::MIN_POSITIVE,
            f64::MAX,
            f64::INFINITY,
            f64::NAN,
        ] {
            check(x);
        }
    }

    #[test]
    fn fast_path_changes_no_bit() {
        run(count(20_000));
    }

    #[test]
    #[ignore = "minutes; for release builds"]
    fn fast_path_changes_no_bit_long() {
        run(count(100_000_000));
    }

    /// The vendored worst cases of CORE-MATH, with both signs, for each of the functions: the
    /// function before, the last phase and the reference of the test kit give one result.
    #[test]
    fn the_worst_cases_agree_with_the_last_phase() {
        let texts = [
            include_str!("../../tests/data/core-math/sinh.wc"),
            include_str!("../../tests/data/core-math/cosh.wc"),
            include_str!("../../tests/data/core-math/tanh.wc"),
            include_str!("../../tests/data/core-math/expm1.wc"),
        ];
        for (f, text) in ALL.iter().zip(texts) {
            let (mut n, mut left, mut inside) = (0, 0, 0);
            for line in text
                .lines()
                .filter(|l| !l.is_empty() && !l.starts_with('#'))
            {
                let x = parse_hex(line).expect("a hex float");
                check(x);
                f.check_last(x);
                f.check_last(-x);
                if let Some(want) = (f.mp)(x) {
                    assert_eq!((f.now)(x).to_bits(), want.to_bits(), "mp {}({x:e})", f.name);
                }
                n += 1;
                left += u32::from(f.is_left(x));
                inside += u32::from(f.is_left(x) && f.in_range(x));
            }
            let name = f.name;
            println!("{name}: {left} of {n} worst cases left by the fast path, {inside} in range");
            assert!(inside > 20, "{name}: {inside} of {n}");
        }
    }
}
