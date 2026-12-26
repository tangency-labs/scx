// Written for solidcorex. Apache-2.0.
//! The fast paths of `sin`, `cos`, `sin_cos` and `tan`.
//!
//! They follow a version with a proof (research note 70, section 4.3, says where it is and what
//! it covers), so the names, the expressions and the order of the operations stay as they are.
//! A value that a fast path returns is the double nearest to the true value. The functions in
//! `trig` take the arguments that the rounding test leaves.
//!
//! An argument below `2^-27` in size, also 0, has its result at once. The proof covers this too.
//!
//! [`two_prod_err`] needs a product of 0 or of at least `2^-968` in size. Its first factor in
//! `crest` is a cosine from the table, which is 0 or above `2^-6` in size. The second is `y`. It
//! can be very small only for `k = 0`, where it is `x`. For `sin`, the factor from the table is
//! then 1, so the result is below `2^-27` and is refused. For `cos`, it is 0. In [`quotient`], the
//! product is near its first argument, which is at least `2^-27` in size in `tan`.
//!
//! Speed: MEASURED 2026-12-26, off the repository, on a Ryzen 9 3900X, one core pinned, random
//! inputs in `[-10, 10]`, before and after: `sin` and `cos` 28 ns and 11 ns, `sin_cos` 36 ns and
//! 17 ns (wasm32: 42 ns and 14 ns, 60 ns and 19 ns). An argument below `2^-54` in size, also 0,
//! takes 1 to 2 ns (before: 2 to 3 ns). The slowest call seen takes 13 µs, as before (research
//! note 70, section 4.3).
//!
//! Speed of `tan`, measured in the same way: 38 ns and 23 ns (wasm32: 60 ns and 27 ns). A tiny
//! argument, also 0, takes 2 ns, as before. The slowest call seen: 27 µs, as before.

use super::dd::at;
use super::trig::{cos_rare, sin_cos_rare, sin_rare, tan_rare};
use super::wave_table::WAVE;
use crate::eft::{fast_two_sum, two_prod_err};

/// `1.5 2^52`: the sum with it is a whole number, whose last bits are in the low bits.
const SHIFT: f64 = 6_755_399_441_055_744.0;
/// `128/pi`, and `pi/128` in three parts. The first two have 36 and 35 bits, so their products
/// with a whole number below `2^17` are exact.
const RATE: f64 = f64::from_bits(0x4044_5f30_6dc9_c883);
const STEP_HIGH: f64 = f64::from_bits(0x3f99_21fb_5444_0000);
const STEP_MIDDLE: f64 = f64::from_bits(0x3d26_8c23_4c50_0000);
const STEP_LOW: f64 = f64::from_bits(0xbafc_ceba_3f91_f197);
/// The coefficients of the two series, `1/6` to `1/720`, rounded.
const SIXTH: f64 = f64::from_bits(0x3fc5_5555_5555_5555);
const OF_FIFTH: f64 = f64::from_bits(0x3f81_1111_1111_1111);
const OF_SEVENTH: f64 = f64::from_bits(0x3f2a_01a0_1a01_a01a);
const OF_FOURTH: f64 = f64::from_bits(0x3fa5_5555_5555_5555);
const OF_SIXTH: f64 = f64::from_bits(0x3f56_c16c_16c1_6c17);
const HALF: f64 = 0.5;
const ONE: f64 = 1.0;
/// `1 + 129 2^-14`: the factor of the low part in the rounding tests. It allows an error of
/// `127 2^-68` of the result, a little less than `2^-61`.
const CLEAR: f64 = f64::from_bits(0x3ff0_2040_0000_0000);
/// The largest argument of the fast paths, and `2^-27`, their smallest result. For an argument
/// below `2^-27` in size, the sine and the tangent round to the argument, and the cosine to 1.
const MOST: f64 = 2048.0;
const LEAST: f64 = 7.450_580_596_923_828e-9;

/// `(k mod 256, y, yl)` for `x = k pi/128 + (y + yl)`, where `y + yl` is about `pi/256` at most.
#[inline]
fn reduced(x: f64) -> (u64, f64, f64) {
    let shifted = x * RATE + SHIFT;
    let k = shifted - SHIFT;
    let (y, e) = fast_two_sum(x - k * STEP_HIGH, -(k * STEP_MIDDLE));
    (shifted.to_bits() & 255, y, e - k * STEP_LOW)
}

/// `sin(x + more pi/128)` as a pair.
#[inline]
fn wave(x: f64, more: u64) -> (f64, f64) {
    let (j, y, yl) = reduced(x);
    crest(j + more, y, yl)
}

/// `sin(i pi/128 + y + yl)` as a pair.
///
/// With `s` and `c` the sine and the cosine of `i pi/128`, from the table, it is `s + c y` and
/// small terms: `c (sin(y) - y) - s (1 - cos(y))`.
#[inline]
fn crest(i: u64, y: f64, yl: f64) -> (f64, f64) {
    let [sh, sl] = at(&WAVE, (i & 255) as usize).map(f64::from_bits);
    let [ch, cl] = at(&WAVE, ((i + 64) & 255) as usize).map(f64::from_bits);
    let bend = yl - sine_bend(y);
    let drop = cosine_drop(y) + y * yl;
    let p = ch * y;
    let (h, e) = fast_two_sum(sh, p);
    let small = (sl + cl * y) + (ch * bend - sh * drop);
    fast_two_sum(h, (e + two_prod_err(ch, y, p)) + small)
}

/// `y - sin(y)`.
#[inline]
fn sine_bend(y: f64) -> f64 {
    let v = y * y;
    (y * v) * ((SIXTH - v * OF_FIFTH) + (v * v) * OF_SEVENTH)
}

/// `1 - cos(y)`.
#[inline]
fn cosine_drop(y: f64) -> f64 {
    let v = y * y;
    v * ((HALF - v * OF_FOURTH) + (v * v) * OF_SIXTH)
}

/// The sine, correctly rounded: [`wave`] when its rounding test passes, else [`sin_rare`].
#[inline]
pub(super) fn sin(x: f64) -> f64 {
    if x.abs() < LEAST {
        return x;
    }
    if x.abs() <= MOST {
        let (h, l) = wave(x, 0);
        if LEAST <= h.abs() && h + l * CLEAR == h {
            return h;
        }
    }
    sin_rare(x)
}

/// The cosine, correctly rounded, as [`sin`].
#[inline]
pub(super) fn cos(x: f64) -> f64 {
    if x.abs() < LEAST {
        return ONE;
    }
    if x.abs() <= MOST {
        let (h, l) = wave(x, 64);
        if LEAST <= h.abs() && h + l * CLEAR == h {
            return h;
        }
    }
    cos_rare(x)
}

/// The sine and the cosine. The compiler joins the common part of the two calls.
#[inline]
pub(super) fn sin_cos(x: f64) -> (f64, f64) {
    if x.abs() < LEAST {
        return (x, ONE);
    }
    if x.abs() <= MOST {
        let (h, l) = wave(x, 0);
        let (g, m) = wave(x, 64);
        if LEAST <= h.abs() && h + l * CLEAR == h && LEAST <= g.abs() && g + m * CLEAR == g {
            return (h, g);
        }
    }
    sin_cos_rare(x)
}

/// `(h + l)/(g + m)` as a pair.
///
/// `q` is near `h/g`, and `rest` is what `q (g + m)` leaves of `h + l`. The reciprocal of `g`
/// serves for the two divisions.
#[inline]
pub(super) fn quotient(h: f64, l: f64, g: f64, m: f64) -> (f64, f64) {
    let inverse = ONE / g;
    let q = h * inverse;
    let p = q * g;
    let rest = ((h - p) - two_prod_err(q, g, p)) + (l - q * m);
    fast_two_sum(q, rest * inverse)
}

/// The tangent, correctly rounded, as [`sin`].
#[inline]
pub(super) fn tan(x: f64) -> f64 {
    if x.abs() < LEAST {
        return x;
    }
    if x.abs() <= MOST {
        let (h, l) = wave(x, 0);
        let (g, m) = wave(x, 64);
        if LEAST <= h.abs() && LEAST <= g.abs() {
            let (q, r) = quotient(h, l, g, m);
            if q + r * CLEAR == q {
                return q;
            }
        }
    }
    tan_rare(x)
}

#[cfg(test)]
mod tests {
    use super::super::accurate;
    use super::super::dd::pow2;
    use super::super::fast_check::{count, hard_cases, log_uniform, parse_hex, ulps, uniform};
    use super::*;
    use crate::hash::Rng;
    use core::f64::consts::PI;
    use scx_testkit::mp;

    /// Whether the fast path of the sine, or of the cosine for `more = 64`, leaves `x` to `trig`.
    fn is_left(x: f64, more: u64) -> bool {
        let (h, l) = wave(x, more);
        !(x.abs() <= MOST && LEAST <= h.abs() && h + l * CLEAR == h)
    }

    /// Whether the fast path of the tangent leaves `x` to `trig`.
    fn tan_is_left(x: f64) -> bool {
        let ((h, l), (g, m)) = (wave(x, 0), wave(x, 64));
        let (q, r) = quotient(h, l, g, m);
        !(x.abs() <= MOST && LEAST <= h.abs() && LEAST <= g.abs() && q + r * CLEAR == q)
    }

    /// Checks the four functions bit for bit, at `x` and at `-x`, against the functions as they
    /// were before the fast path, which are the `*_rare` functions.
    fn check(x: f64) {
        for x in [x, -x] {
            assert_eq!(tan(x).to_bits(), tan_rare(x).to_bits(), "tan({x:e})");
            let (sine, cosine) = (sin_rare(x).to_bits(), cos_rare(x).to_bits());
            assert_eq!(sin(x).to_bits(), sine, "sin({x:e})");
            assert_eq!(cos(x).to_bits(), cosine, "cos({x:e})");
            for (s, c) in [sin_cos(x), sin_cos_rare(x)] {
                assert_eq!(s.to_bits(), sine, "sin_cos({x:e}).0");
                assert_eq!(c.to_bits(), cosine, "sin_cos({x:e}).1");
            }
        }
    }

    /// Checks the last phase, forced, against `sin`, `cos` and `tan`, for a finite `x` that is
    /// not zero.
    fn check_last(x: f64) {
        let t = accurate::tan(x);
        assert_eq!(t.to_bits(), tan(x).to_bits(), "last phase, tan({x:e})");
        let (s, c) = (accurate::sin_quadrant(x, 0), accurate::sin_quadrant(x, 1));
        assert_eq!(s.to_bits(), sin(x).to_bits(), "last phase, sin({x:e})");
        assert_eq!(c.to_bits(), cos(x).to_bits(), "last phase, cos({x:e})");
    }

    /// Random inputs, the doubles next to each limit, and the hard cases of `FMATH_HARD_DIR` if
    /// given.
    fn run(n: u64) {
        let (mut left, mut tan_left, mut near) = (0, 0, 0);
        let mut r = Rng::new(0x0a7e_5123);
        for i in 0..n {
            let x = match i % 4 {
                0 => uniform(&mut r, -4.0, 4.0),
                1 => uniform(&mut r, -2100.0, 2100.0),
                2 => log_uniform(&mut r, -40.0, 14.0),
                // Near a multiple of pi/256: a table entry, or the limit between two.
                _ => {
                    let k = (r.next_u64() % 170_000) as f64;
                    ulps(k * (PI / 256.0), (r.next_u64() % 17) as i64 - 8)
                }
            };
            check(x);
            if i % 4 == 0 {
                near += 1;
                left += u64::from(is_left(x, 0));
                tan_left += u64::from(tan_is_left(x));
            }
            // `ulps` of zero can be a NaN.
            if i % 16 < 4 && x != 0.0 && x.is_finite() {
                check_last(x);
            }
        }
        for (name, left) in [("sin", left), ("tan", tan_left)] {
            println!("{name}: {left} of {near} inputs in [-4, 4] left to the function before");
            assert!(left < near / 50 + 10, "{name}: {left} of {near}");
        }
        // The doubles next to each multiple of pi/2: the zeros and the largest values of `tan`.
        for k in 1..=1304 {
            for i in -2..=2 {
                check(ulps(f64::from(k) * (PI / 2.0), i));
            }
        }
        for _ in 0..n / 4 {
            check(log_uniform(&mut r, 11.0, 1024.0));
        }
        for x in [MOST, LEAST, PI, PI / 2.0, 1.0, pow2(-1000)] {
            for i in -200..=200 {
                check(ulps(x, i));
            }
        }
        for name in ["sin", "cos", "tan"] {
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
        assert_eq!(sin(-0.0).to_bits(), (-0.0_f64).to_bits());
        assert_eq!(tan(-0.0).to_bits(), (-0.0_f64).to_bits());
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

    /// The vendored worst cases of CORE-MATH: the last phase, forced, gives the result that the
    /// function has. The fast path leaves most of them, and accepts those whose value is beside a
    /// double and not beside a halfway point. The test kit's `mp` is a reference that shares no
    /// code with them.
    #[test]
    fn the_worst_cases_agree_with_the_last_phase() {
        let sines = include_str!("../../tests/data/core-math/sin.wc");
        let cosines = include_str!("../../tests/data/core-math/cos.wc");
        let tangents = include_str!("../../tests/data/core-math/tan.wc");
        for (name, text) in [("sin", sines), ("cos", cosines), ("tan", tangents)] {
            let (mut n, mut left) = (0, 0);
            for line in text
                .lines()
                .filter(|l| !l.is_empty() && !l.starts_with('#'))
            {
                let x = parse_hex(line).expect("a hex float");
                check(x);
                if x == 0.0 || !x.is_finite() {
                    continue;
                }
                check_last(x);
                let want = (mp::sin(x), mp::cos(x));
                assert_eq!(Some(sin(x)), want.0, "sin({x:e})");
                assert_eq!(Some(cos(x)), want.1, "cos({x:e})");
                assert_eq!(Some(tan(x)), mp::tan(x), "tan({x:e})");
                n += 1;
                left += u32::from(match name {
                    "sin" => is_left(x, 0),
                    "cos" => is_left(x, 64),
                    _ => tan_is_left(x),
                });
            }
            println!("{name}: {left} of {n} worst cases left by the fast path");
            assert!(left > 800, "{name}: {left} of {n}");
        }
    }
}
