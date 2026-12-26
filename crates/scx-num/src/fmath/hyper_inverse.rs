// Written for solidcorex, with parts of Fushimi and Rattle. Apache-2.0.
//! The fast paths of `asinh`, `acosh` and `atanh`, from the estimate of `ln`. The argument of the
//! logarithm is a pair `s + e`, and its logarithm is `ln(s) + e/s`: the next term is below `2^-99`.
//! Where the rounding test fails, and outside the range of a fast path, the functions of
//! `hyper.rs` decide.
//!
//! The formulas are those of Fushimi (<https://github.com/mattiasgronlund/fushimi>, commit
//! `2a14f1be`, `src/dyadic/log.rs` and `src/dyadic/fast.rs`). The steps of `atanh` are also those
//! of Rattle's `ln_of_quotient` (<https://github.com/anthropics/rattle>, commit `3237c149`,
//! `log.rt`). `docs/06-licence-and-source.md` and `NOTICE` record this. The code from `of_root` to
//! `atanh` is the text that has a proof: research note 70, section 4.2a, says where it is and what
//! it covers.
//!
//! Each product that [`two_prod_err`] takes is in its range: `a` and `x` are in `[2^-12, 2^400]`,
//! the root of `of_root` is in `[2^-5, 2^401]`, and in `atanh` the quotient is in `[1, 2^54]` and
//! the divisor in `[2^-53, 1]`.
//!
//! The speed, before and after, MEASURED 2026-12-26, off the repository, on a Ryzen 9 3900X, one
//! core pinned: `asinh` in `[-10, 10]` 70 ns and 22 ns, `acosh` in `[1, 20]` 53 ns and 22 ns,
//! `atanh` in `(-1, 1)` 52 ns and 20 ns (wasm32: 77 ns and 24 ns, 63 ns and 25 ns, 73 ns and 26 ns).
//!
//! The slowest call seen: 34 µs, as before (research note 70, section 4.2a).

use super::hyper::{acosh_rare, asinh_rare, atanh_rare};
use super::log::fast_ln;
use crate::eft::{fast_two_sum, two_prod_err, two_sum};

const ONE: f64 = 1.0;
const HALF: f64 = 0.5;
/// The least argument of the fast path of [`asinh`], `2^-12`.
const LEAST_SINH: f64 = 0.000244140625;
/// The least argument of the fast path of [`acosh`], `1 + 2^-10`: nearer to 1, too much of
/// `x^2 - 1` is lost.
const LEAST_COSH: f64 = 1.0009765625;
/// The least argument of the fast path of [`atanh`], `2^-7`.
const LEAST_TANH: f64 = 0.0078125;
/// `2^400`: up to here, no square overflows.
const LARGEST: f64 = f64::from_bits(0x58f0_0000_0000_0000);
/// `1 + 129 2^-18`: the factor of the low part in the rounding tests, as for `ln`.
const CLEAR: f64 = f64::from_bits(0x3ff0_0204_0000_0000);

/// `ln(a + sqrt(t + rest))`, for a `rest` that is small beside `t`.
#[inline]
fn of_root(a: f64, t: f64, rest: f64) -> (f64, f64) {
    let r = t.sqrt();
    let q = r * r;
    let c = (((t - q) - two_prod_err(r, r, q)) + rest) * HALF / r;
    let (s, e) = two_sum(a, r);
    let (h, l) = fast_ln(s.to_bits());
    fast_two_sum(h, l + (e + c) / s)
}

/// `asinh(x)`, correctly rounded: `ln(a + sqrt(a^2 + 1))`, `a = |x|`, when the rounding test
/// passes, else [`asinh_rare`].
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn asinh(x: f64) -> f64 {
    let a = x.abs();
    if LEAST_SINH <= a && a <= LARGEST {
        let p = a * a;
        let (t, te) = two_sum(p, ONE);
        let (h, l) = of_root(a, t, te + two_prod_err(a, a, p));
        if h + l * CLEAR == h {
            return h.copysign(x);
        }
    }
    asinh_rare(x)
}

/// `acosh(x)`, correctly rounded: `ln(x + sqrt(x^2 - 1))` when the rounding test passes, else
/// [`acosh_rare`].
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn acosh(x: f64) -> f64 {
    if LEAST_COSH <= x && x <= LARGEST {
        let p = x * x;
        let (t, te) = two_sum(p, -ONE);
        let (h, l) = of_root(x, t, te + two_prod_err(x, x, p));
        if h + l * CLEAR == h {
            return h;
        }
    }
    acosh_rare(x)
}

/// `atanh(x)`, correctly rounded: half of `ln((1 + a)/(1 - a))`, `a = |x|`, when the rounding
/// test passes, else [`atanh_rare`].
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn atanh(x: f64) -> f64 {
    let a = x.abs();
    if LEAST_TANH <= a && a < ONE {
        let (p, pe) = two_sum(ONE, a);
        let (q, qe) = two_sum(ONE, -a);
        let r = p / q;
        let m = r * q;
        let rest = ((p - m) - two_prod_err(r, q, m)) + (pe - r * qe);
        let (h, l) = fast_ln(r.to_bits());
        let (h, l) = fast_two_sum(h * HALF, (l + rest / p) * HALF);
        if h + l * CLEAR == h {
            return h.copysign(x);
        }
    }
    atanh_rare(x)
}

#[cfg(test)]
mod tests {
    use super::super::accurate;
    use super::super::fast_check::{count, hard_cases, log_uniform, parse_hex, ulps, uniform};
    use super::*;
    use crate::hash::Rng;

    /// One function: with the fast path, as it was before (now its `*_rare`), its last phase, and
    /// where the last phase and the fast path have a value.
    struct Inverse {
        name: &'static str,
        now: fn(f64) -> f64,
        before: fn(f64) -> f64,
        last: fn(f64) -> f64,
        /// The finite arguments whose result is not 0.
        domain: fn(f64) -> bool,
        /// The rounding test of the fast path, for an argument in its range.
        passes: fn(f64) -> bool,
    }

    /// Whether the rounding test passes for the pair.
    fn clear((h, l): (f64, f64)) -> bool {
        h + l * CLEAR == h
    }

    const ALL: [Inverse; 3] = [
        Inverse {
            name: "asinh",
            now: asinh,
            before: asinh_rare,
            last: accurate::asinh,
            domain: |x| x != 0.0 && x.is_finite(),
            passes: |x| {
                let a = x.abs();
                let (t, te) = two_sum(a * a, ONE);
                (LEAST_SINH..=LARGEST).contains(&a)
                    && clear(of_root(a, t, te + two_prod_err(a, a, a * a)))
            },
        },
        Inverse {
            name: "acosh",
            now: acosh,
            before: acosh_rare,
            last: accurate::acosh,
            domain: |x| x > 1.0 && x.is_finite(),
            passes: |x| {
                let (t, te) = two_sum(x * x, -ONE);
                (LEAST_COSH..=LARGEST).contains(&x)
                    && clear(of_root(x, t, te + two_prod_err(x, x, x * x)))
            },
        },
        Inverse {
            name: "atanh",
            now: atanh,
            before: atanh_rare,
            last: accurate::atanh,
            domain: |x| x != 0.0 && x.abs() < 1.0,
            passes: |x| {
                let a = x.abs();
                let ((p, pe), (q, qe)) = (two_sum(ONE, a), two_sum(ONE, -a));
                let r = p / q;
                let rest = ((p - r * q) - two_prod_err(r, q, r * q)) + (pe - r * qe);
                let (h, l) = fast_ln(r.to_bits());
                (LEAST_TANH..ONE).contains(&a)
                    && clear(fast_two_sum(h * HALF, (l + rest / p) * HALF))
            },
        },
    ];

    impl Inverse {
        /// Checks the function bit for bit against the one before the fast path.
        fn check(&self, x: f64) {
            let (got, want) = ((self.now)(x), (self.before)(x));
            assert_eq!(got.to_bits(), want.to_bits(), "{}({x:e})", self.name);
        }

        /// [`Inverse::check`], and the last phase, forced, against the function.
        fn check_last(&self, x: f64) {
            self.check(x);
            if (self.domain)(x) {
                let (got, want) = ((self.last)(x), (self.now)(x));
                let name = self.name;
                assert_eq!(got.to_bits(), want.to_bits(), "accurate {name}({x:e})");
            }
        }
    }

    /// Random inputs over the whole domain, near its ends and in the range of each fast path, the
    /// doubles beside each limit, and the hard cases of `FMATH_HARD_DIR` if given.
    fn run(n: u64) {
        let mut r = Rng::new(0x2195_01e6);
        let mut left = [0u64; 3];
        let [sinh, cosh, tanh] = &ALL;
        for i in 0..n {
            let usual = [
                uniform(&mut r, LEAST_SINH, 10.0),
                uniform(&mut r, LEAST_COSH, 20.0),
                uniform(&mut r, LEAST_TANH, 1.0),
            ];
            for ((f, x), left) in ALL.iter().zip(usual).zip(&mut left) {
                f.check(x);
                *left += u64::from(!(f.passes)(x));
            }
            let inputs = [
                (sinh, log_uniform(&mut r, -30.0, 5.0)),
                (sinh, log_uniform(&mut r, -1074.0, 1023.0)),
                (cosh, 1.0 + log_uniform(&mut r, -53.0, 5.0).abs()),
                (cosh, log_uniform(&mut r, 0.0, 1023.0).abs()),
                (tanh, log_uniform(&mut r, -30.0, 0.0)),
                (tanh, 1.0 - log_uniform(&mut r, -53.0, 0.0).abs()),
                (tanh, log_uniform(&mut r, -1074.0, 0.0)),
            ];
            for (f, x) in inputs {
                f.check(x);
                if i % 16 == 0 {
                    f.check_last(x);
                }
            }
        }
        println!("asinh, acosh, atanh: {left:?} of {n} usual inputs left by the fast path");
        assert!(left.iter().all(|&k| k < n / 500 + 10), "{left:?} of {n}");
        for f in &ALL {
            let limits = [LEAST_SINH, LEAST_COSH, LEAST_TANH, LARGEST];
            let ends = [1.0, 268_435_456.0, 7.450580596923828e-9, f64::MIN_POSITIVE];
            for limit in limits.into_iter().chain(ends) {
                for x in (-100..=100).map(|i| ulps(limit, i)) {
                    f.check_last(x);
                    f.check_last(-x);
                }
            }
            for i in 0..=100 {
                f.check_last(ulps(f64::MAX, -i));
                f.check_last(ulps(f64::from_bits(1), i));
            }
            for x in [0.0, f64::INFINITY, f64::NAN, 2.0] {
                f.check(x);
                f.check(-x);
            }
            for x in hard_cases(f.name) {
                f.check(x);
            }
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

    /// The vendored worst cases of CORE-MATH, with both signs: the last phase gives the result that
    /// the function had before. The fast path leaves those outside its range and those beside a
    /// halfway point; the others lie beside a double, for the directed roundings.
    #[test]
    fn the_worst_cases_reach_the_last_phase() {
        let texts = [
            include_str!("../../tests/data/core-math/asinh.wc"),
            include_str!("../../tests/data/core-math/acosh.wc"),
            include_str!("../../tests/data/core-math/atanh.wc"),
        ];
        for (f, text) in ALL.iter().zip(texts) {
            let (mut n, mut left) = (0, 0);
            for line in text
                .lines()
                .filter(|l| !l.is_empty() && !l.starts_with('#'))
            {
                let x = parse_hex(line).expect("a hex float");
                f.check_last(x);
                f.check_last(-x);
                n += 1;
                left += u32::from(!(f.passes)(x));
            }
            println!(
                "{}: {left} of {n} worst cases left by the fast path",
                f.name
            );
            assert!(left > 400, "{}: {left} of {n}", f.name);
        }
    }
}
