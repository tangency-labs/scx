// Written for solidcorex. Apache-2.0.
//! `cbrt` and `hypot`.
//!
//! `hypot` has a fast path of its own ([`diagonal`]). MEASURED 2026-12-26, off the repository:
//! 19 ns before and 11 ns now for sides from -10 to 10 (wasm32: 30 ns and 16 ns), on a Ryzen 9
//! 3900X.
//!
//! `cbrt` has a fast path of its own also ([`cube_root`]). Measured in the same way, from -10 to
//! 10: 15 ns before and 13 ns now (wasm32: 26 ns and 17 ns).
//!
//! Where a fast path gives no result, the exact search of [`exact_root`] decides, for 1 argument
//! in 2,000. Such a call takes 37 to 44 ns (wasm32: about 82 ns). Research note 70, section 4.5,
//! has all the times.

use super::dd;
use super::{accurate, exact_root};
use crate::eft::{fast_two_sum, two_prod, two_prod_err};

// `cbrt`, from `LEAST` to `cbrt_rare` below, follows a version with a proof (research note 70,
// section 4.5, says where it is and what it covers): the result is the root rounded to nearest,
// for each argument. The fit in `cube_start` is that of the earlier `cbrt` of this file. The split
// of the exponent, the reciprocal, the cube of the start with its error, and the test of the start
// come from `fast_cbrt` and `cbrt_step` of Fushimi (https://github.com/mattiasgronlund/fushimi,
// commit 2a14f1be, `src/dyadic/root.rs`), which follow CORE-MATH's `cbrt`. The rounding test has
// the form of Rattle's `estimate` module (`NOTICE`).

/// `2^-290` and `2^800`, the sizes that [`cube_root`] takes.
const LEAST: f64 = f64::from_bits(0x2dd0_0000_0000_0000);
const MOST: f64 = f64::from_bits(0x71f0_0000_0000_0000);
/// `2^900` and `2^-900`, which bring any other size in that range, and their roots.
const RAISE: f64 = f64::from_bits(0x7830_0000_0000_0000);
const LOWER: f64 = f64::from_bits(0x07b0_0000_0000_0000);
const ROOT_OF_RAISE: f64 = f64::from_bits(0x52b0_0000_0000_0000);
const ROOT_OF_LOWER: f64 = f64::from_bits(0x2d30_0000_0000_0000);
/// `3 2^-16`: where the start's cube is farther from `a`, relative, [`cbrt`] does not use it.
const GAP: f64 = f64::from_bits(0x3f08_0000_0000_0000);

/// A start for the cube root of `a`, within `2^-16.2` of it relative for a normal `a`. The
/// proof uses nothing about it: [`cube_root`] measures how good it is.
#[inline]
fn cube_start(a: f64) -> f64 {
    let bits = a.to_bits();
    let field = bits >> 52;
    // 2^(i/3), with 341 thirds of the exponent's bias taken off.
    let part = match field % 3 {
        0 => 0x2aa0_0000_0000_0000,
        1 => 0x2aa4_28a2_f98d_728b,
        _ => 0x2aa9_65fe_a53d_6e3d,
    };
    let scale = f64::from_bits(part + ((field / 3) << 52));
    let z = f64::from_bits((bits & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    // A fit to the cube root on [1, 2].
    let low = 0.509_248_133_549_24 + z * 0.711_742_386_602_599_6;
    let high = 0.083_079_035_479_642_42 - z * 0.010_102_212_336_340_12;
    (low + (z * z) * (z * high - 0.293_954_118_084_835_07)) * scale
}

/// The cube root of `a` in `[2^-290, 2^800]` as `(h, l)` with `h = fl(h + l)`, and `y^3 - a`,
/// rounded, for the start `y`. With `y^3 = a (1 + g)`, the root is `y (1 + g)^(-1/3)`, by four
/// terms of its series. Where `|g| <= 3 2^-16` ([`GAP`]), the relative error is at most `2^-65`:
/// the series leaves `2^-74`, and the roundings a few units of `2^-53 |g| / 3`.
///
/// For such a `g`, `y` is between `2^-98` and `2^270`, so the factors are in the range of
/// [`two_prod_err`]. For any other start, the callers use the result only as a guess, or not at all.
#[inline]
fn cube_root(a: f64) -> (f64, f64, f64) {
    let y = cube_start(a);
    // The division does not wait for the start.
    let share = 1.0 / a;
    let y2 = y * y;
    let y3 = y2 * y;
    let rest = two_prod_err(y2, y, y3) + two_prod_err(y, y, y2) * y;
    let d = y3 - a;
    let g = (d + rest) * share;
    // -1/3 + 2/9 g - 14/81 g^2 + 35/243 g^3
    let first = g * 0.222_222_222_222_222_22 - 0.333_333_333_333_333_3;
    let second = 0.172_839_506_172_839_5 - g * 0.144_032_921_810_699_6;
    let series = first - (g * g) * second;
    let (h, l) = fast_two_sum(y, (y * g) * series);
    (h, l, d)
}

/// The cube root, correctly rounded: that of [`cube_root`] when its start is good and its
/// rounding test passes, else [`cbrt_rare`].
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the version with a proof"
)]
pub(super) fn cbrt(x: f64) -> f64 {
    let a = x.abs();
    if LEAST <= a && a <= MOST {
        let (h, l, d) = cube_root(a);
        if d.abs() <= a * GAP && h + l * CLEAR == h {
            return h.copysign(x);
        }
    }
    cbrt_rare(x)
}

/// [`cbrt`] where its rounding test fails and outside its range, special values included: the
/// exact search. No cube root is a tie.
#[cold]
#[inline(never)]
fn cbrt_rare(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    let a = x.abs();
    if a == 0.0 || a == f64::INFINITY {
        return x;
    }
    // As for `hypot_rare`, the guess is near, and the search is right from any guess.
    let (scale, back) = if a > MOST {
        (LOWER, ROOT_OF_RAISE)
    } else if a < LEAST {
        (RAISE, ROOT_OF_LOWER)
    } else {
        (1.0, 1.0)
    };
    let near = a * scale;
    let (h, l, d) = cube_root(near);
    if d.abs() <= near * GAP && h + l * CLEAR == h {
        return (h * back).copysign(x);
    }
    let guess = (h * back).to_bits();
    f64::from_bits(exact_root::cube(a.to_bits() * 2, guess)).copysign(x)
}

// `hypot`, from `diagonal` to `hypot_rare` below, follows a version with a proof (research note
// 70, section 4.5, says where it is and what it covers): the result is the root rounded to
// nearest, ties to even, for each pair. `diagonal` is `hypot_dd` of Fushimi
// (https://github.com/mattiasgronlund/fushimi, commit 2a14f1be, `src/dyadic/root.rs`) without
// its scaling. Its last step and the rounding test have the form of Rattle's `estimate`
// module; that step comes from CORE-MATH's `hypot` (`NOTICE`).

/// `2^-90` and `2^300`, the longer sides that [`diagonal`] takes.
const SHORTEST: f64 = f64::from_bits(0x3a50_0000_0000_0000);
const LONGEST: f64 = f64::from_bits(0x52b0_0000_0000_0000);
/// `2^-60`: a shorter side of at most this part of the longer one changes nothing. [`hypot_rare`]
/// returns the longer side for it at once.
const SLIGHT: f64 = f64::from_bits(0x3c30_0000_0000_0000);
/// `1 + 129 2^-18`, the margin of the rounding tests in [`cbrt`] and [`hypot`]. It is good for
/// a relative error of `2^-65` ([`dd::rounds_to_hi`]).
const CLEAR: f64 = f64::from_bits(0x3ff0_0204_0000_0000);
/// `2^600` and `2^-600`: times one of them, any other side has a square clear of overflow and
/// of underflow.
const UP: f64 = f64::from_bits(0x6570_0000_0000_0000);
const DOWN: f64 = f64::from_bits(0x1a70_0000_0000_0000);
/// `2^-1000`: from here up, the root times [`DOWN`] is a normal number, and so exact.
const LOWEST: f64 = f64::from_bits(0x0170_0000_0000_0000);

/// `sqrt(long^2 + short^2)` as `(h, l)` with `h = fl(h + l)`, within `2^-65` of it relative,
/// for `long` from `2^-400` to `2^510` and `short` from `2^-62 long` to `long`. [`hypot`] gives it
/// a `long` from `2^-90` to `2^300`, and [`hypot_rare`] also the sizes that it scales to. The two
/// give it only a `short` above `2^-60 long`. For a side below [`LOWEST`], [`hypot_rare`] uses the
/// result only as a guess.
///
/// So `long`, `short` and `root` are at least `2^-462`, and each square is from `2^-924` to
/// `3 2^1020`. That is in the range of [`two_prod_err`].
#[inline]
fn diagonal(long: f64, short: f64) -> (f64, f64) {
    let a = long * long;
    let b = short * short;
    let ae = two_prod_err(long, long, a);
    let be = two_prod_err(short, short, b);
    let (s, e) = fast_two_sum(a, b);
    let root = s.sqrt();
    // s - root^2 exactly: the remainder of a square root is a double.
    let p = root * root;
    let left = (s - p) - two_prod_err(root, root, p);
    let rest = left + (e + ae + be);
    // Newton's step; its division does not wait for the rest.
    fast_two_sum(root, rest * (0.5 / root))
}

/// `sqrt(x^2 + y^2)` without overflow or underflow on the way, correctly rounded: the root of
/// [`diagonal`] when its rounding test passes, else [`hypot_rare`].
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the version with a proof"
)]
pub(super) fn hypot(x: f64, y: f64) -> f64 {
    let (a, b) = (x.abs(), y.abs());
    let (long, short) = if a > b { (a, b) } else { (b, a) };
    // A NaN fails the range as `long`, and the test against `SLIGHT` as `short`.
    if SHORTEST <= long && long <= LONGEST {
        if short == 0.0 {
            return long;
        }
        if long * SLIGHT < short {
            let (h, l) = diagonal(long, short);
            if h + l * CLEAR == h {
                return h;
            }
        }
    }
    hypot_rare(a, b)
}

/// [`hypot`] of the sizes `a` and `b`, where its rounding test fails and outside its range,
/// special values included: the exact search, which also decides ties.
#[cold]
#[inline(never)]
fn hypot_rare(a: f64, b: f64) -> f64 {
    if a == f64::INFINITY || b == f64::INFINITY {
        return f64::INFINITY;
    }
    if a.is_nan() || b.is_nan() {
        return f64::NAN;
    }
    let (long, short) = if a > b { (a, b) } else { (b, a) };
    if short <= long * SLIGHT {
        return long;
    }
    // The guess is within a double or two. The search is right from any guess, but from a far
    // one it does not end in any useful time.
    let (up, down) = if long > LONGEST {
        (DOWN, UP)
    } else if long < SHORTEST {
        (UP, DOWN)
    } else {
        (1.0, 1.0)
    };
    let (h, l) = diagonal(long * up, short * up);
    if long >= LOWEST && h + l * CLEAR == h {
        return h * down;
    }
    let guess = (h * down).to_bits();
    f64::from_bits(exact_root::diagonal(
        long.to_bits() * 2,
        short.to_bits() * 2,
        guess,
    ))
}

/// The unit vector `(x, y) / sqrt(x^2 + y^2)`, each component correctly rounded (to nearest,
/// ties to even), for finite `x` and `y` not both zero; any magnitude (no overflow or
/// underflow on the way). PF1607, research 95 D1.
///
/// With `mx` the larger magnitude and `mn` the smaller:
/// - `mn <= 2^-60 mx` (also `mn = 0`): the ratio `t = mn / mx` is at most `2^-60`, so the
///   true components are `sign 1 / sqrt(1 + t^2)`, within `2^-121` below 1 (and 1 rounds
///   them: the half-gap below 1 is `2^-54`), and `sign t (1 - e)` with `0 <= e <= 2^-121`.
///   The second is `t` correctly rounded (one division) unless a midpoint lies in
///   `(t (1 - e), t]`: for a result above the least normal none can (a quotient of two 53-bit
///   significands that is not a midpoint lies at least `2^-108` relative from one, and none
///   is one, a midpoint having 54 significant bits); for a subnormal one, or the least normal,
///   the gap from a midpoint to any other such quotient is at least `2^-1128`, above
///   `t e < 2^-1143`, so only a quotient equal to a midpoint matters, decided exactly
///   ([`accurate::is_midpoint_ratio`]), and rounds toward zero (the true value lies just
///   below it).
/// - otherwise, scaled by `2^-exponent(mx)` (exact: both scaled values are normal), the
///   double-double root `(h, l)` of the sum of the exact squares, and each
///   component `c / (h + l)` in double-double, rounded once when its test ([`UNIT_ERR`])
///   passes. When it fails (within about `2^-98` of a midpoint), the exact search
///   ([`accurate::unit_exact`]) compares `c^2` with `mid^2 (x^2 + y^2)` for the midpoints
///   either side, exactly: one deterministic answer, decided as part of the algorithm.
pub(crate) fn unit2(x: f64, y: f64) -> (f64, f64) {
    let (a, b) = (x.abs(), y.abs());
    let x_larger = a >= b;
    let (mx, mn) = if x_larger { (a, b) } else { (b, a) };
    let (big, small) = if mn <= mx * dd::pow2(-60) {
        let t = mn / mx;
        // The midpoint below the least normal rounds up to it, so `t` can be that number too.
        let small = if t <= f64::MIN_POSITIVE && t > 0.0 && accurate::is_midpoint_ratio(mn, mx, t) {
            // t is a midpoint, rounded to even; the true value lies just below it.
            accurate::below_midpoint(mn, mx, t)
        } else {
            t
        };
        (1.0, small)
    } else {
        let k = -dd::exponent(mx);
        let (sx, sn) = (dd::scale(mx, k), dd::scale(mn, k));
        let sum = dd::add(two_prod(sx, sx), two_prod(sn, sn));
        let root = dd::sqrt(sum);
        let comp = |c: f64| {
            let (qh, ql) = dd::div((c, 0.0), root);
            dd::round_or(qh, ql, UNIT_ERR, || accurate::unit_exact(c, sx, sn, qh))
        };
        (comp(sx), comp(sn))
    };
    let (ux, uy) = if x_larger { (big, small) } else { (small, big) };
    (ux.copysign(x), uy.copysign(y))
}

/// The relative error of [`unit2`]'s double-double quotient, twice its bound of `2^-99`.
///
/// The root is within `2^-103`: the squares are exact, their sum (both positive) within
/// `2^-104`, and the root's Newton step from a correctly rounded `sqrt` within `2^-104` more
/// (its residual is exact to `2^-106` of the sum, the correction's division and the step's
/// truncation, below `2^-108`, add little). The division's correction step adds below `2^-104`
/// (its residual exact to `2^-106`, the root's low part and the final division).
const UNIT_ERR: f64 = 3.155_443_620_884_047_2e-30; // 2^-98

#[cfg(test)]
mod tests {
    use super::super::fast_check::{count, hard_cases, log_uniform, ulps, uniform};
    use super::*;
    use scx_base::hash::Rng;

    fn run(n: u64) {
        let mut r = Rng::new(0x2195_CB27);
        for i in 0..n {
            let x = match i % 4 {
                // every finite double, subnormals included
                0 => loop {
                    let v = f64::from_bits(r.next_u64());
                    if v.is_finite() {
                        break v;
                    }
                },
                // the cubic's scales
                1 => log_uniform(&mut r, -60.0, 60.0),
                // near exact cubes, where the root sits on or next to a double
                2 => {
                    let k = (r.next_u64() % (1 << 17)) as f64 + 1.0;
                    let c = dd::scale(k * k * k, (r.next_u64() % 600) as i32 - 300);
                    ulps(c, (r.next_u64() % 9) as i64 - 4)
                }
                // near the ends of each binade of m and of 2^r
                _ => {
                    let e = (r.next_u64() % 2000) as i32 - 1000;
                    ulps(dd::pow2(e), (r.next_u64() % 64) as i64 - 32)
                }
            };
            check_cbrt(x);
        }
        for x in hard_cases("cbrt") {
            check_cbrt(x);
        }
    }

    #[test]
    fn cbrt_rounds_correctly() {
        run(count(20_000));
    }

    /// Whether `cbrt(x)` leaves its fast path. Checks `cbrt` bit for bit against its exact search,
    /// also from the two doubles beside the result, and against `cbrt_exact`, the search in `Big`
    /// that decided before. Where the fast path leaves `x`, the test kit's `mp::cbrt` is a
    /// reference that shares no code with them.
    fn check_cbrt(x: f64) -> bool {
        let got = cbrt(x);
        let same = |want: f64, by: &str| {
            assert_eq!(got.to_bits(), want.to_bits(), "cbrt({x:e}) by {by}");
        };
        same(cbrt_rare(x), "the rare path");
        let a = x.abs();
        if a > 0.0 && a.is_finite() {
            same(
                accurate::cbrt_exact(a, got.abs()).copysign(x),
                "the search in Big",
            );
            for k in -1..=1 {
                let guess = ulps(got.abs(), k).to_bits();
                let last = f64::from_bits(exact_root::cube(a.to_bits() * 2, guess));
                same(last.copysign(x), "the exact search");
            }
        }
        let near = (LEAST..=MOST).contains(&a) && {
            let (h, l, d) = cube_root(a);
            // The start is good on all of the range, or usual arguments would be slow.
            assert!(d.abs() <= a * GAP, "the start at {x:e} leaves {d:e}");
            h + l * CLEAR == h
        };
        if !near && let Some(want) = scx_testkit::mp::cbrt(x) {
            same(want, "the reference");
        }
        !near
    }

    /// Random arguments for the fast path and for all its limits: the doubles beside [`LEAST`]
    /// and [`MOST`], beside each power of two (where the start changes its parts) and beside
    /// exact cubes, the sizes outside the range, and the special values.
    fn run_cbrt(n: u64) {
        let mut r = Rng::new(0xcb27_fa57);
        let left = (0..n)
            .filter(|_| check_cbrt(uniform(&mut r, -10.0, 10.0)))
            .count() as u64;
        println!("cbrt: {left} of {n} arguments left the fast path");
        // The test fails for 1 argument in 2,000.
        assert!(left < n / 500 + 10);
        for _ in 0..n / 4 {
            check_cbrt(log_uniform(&mut r, -290.0, 800.0));
            assert!(check_cbrt(log_uniform(&mut r, -1074.0, -290.0)));
            assert!(check_cbrt(log_uniform(&mut r, 800.0, 1024.0)));
            // The cube of a double that is itself a double: the test always passes it.
            let k = (r.next_u64() % (1 << 17)) as f64 + 1.0;
            let cube = dd::scale(k * k * k, 3 * ((r.next_u64() % 340) as i32 - 96));
            assert!(!check_cbrt(cube), "{cube:e}");
            check_cbrt(ulps(cube, (r.next_u64() % 9) as i64 - 4));
        }
        for e in -1022..=1023 {
            for k in -3..=3 {
                check_cbrt(ulps(dd::pow2(e), k));
            }
        }
        for end in [LEAST, MOST] {
            for k in -200..=200 {
                check_cbrt(ulps(end, k));
                check_cbrt(-ulps(end, k));
            }
        }
        for x in [
            0.0,
            f64::from_bits(1),
            f64::MIN_POSITIVE,
            f64::MAX,
            f64::INFINITY,
            f64::NAN,
        ] {
            assert!(check_cbrt(x));
            assert!(check_cbrt(-x));
        }
    }

    #[test]
    fn cbrt_fast_path_changes_no_bit() {
        run_cbrt(count(20_000));
    }

    #[test]
    #[ignore = "minutes; for release builds"]
    fn cbrt_fast_path_changes_no_bit_long() {
        run_cbrt(count(100_000_000));
    }

    /// The vendored worst cases of CORE-MATH. 954 of the 1,000 are exact cubes, and stay on the
    /// fast path. The 26 whose root is beside a midpoint leave it.
    #[test]
    fn the_worst_cases_of_cbrt_change_no_bit() {
        let text = include_str!("../../tests/data/core-math/cbrt.wc");
        let (mut n, mut left) = (0, 0);
        for line in text
            .lines()
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
        {
            let x = scx_testkit::mp::parse_f64(line).expect("a hex float");
            n += 1;
            left += u32::from(check_cbrt(x));
        }
        println!("cbrt: {left} of {n} worst cases left the fast path");
        assert!(left > 20, "{left} of {n}");
    }

    /// `hypot` against the reference, bit for bit: random pairs over the exponent range
    /// (subnormals and the scaled paths included), Pythagorean pairs whose root is a
    /// double, and pairs `(3k, 4k)` whose root `5k` is a midpoint (a tie to even).
    #[test]
    fn hypot_rounds_correctly() {
        let mut r = Rng::new(0x2195_4790);
        let check = |a: f64, b: f64| {
            // (the reference leaves zeros and infinities to C99)
            let Some(want) = scx_testkit::mp::hypot(a, b) else {
                return;
            };
            assert_eq!(hypot(a, b).to_bits(), want.to_bits(), "hypot({a:e}, {b:e})");
        };
        for i in 0..count(20_000) {
            let a = log_uniform(&mut r, -1074.0, 1023.0);
            let b = match i % 3 {
                0 => log_uniform(&mut r, -1074.0, 1023.0),
                1 => ulps(a.abs(), (r.next_u64() % 1_000_000) as i64),
                _ => a * log_uniform(&mut r, -62.0, 0.0),
            };
            check(a, b);
        }
        for _ in 0..count(2_000) {
            // k odd with 5k in [2^53, 2^54): 3k and 4k are doubles, 5k a midpoint.
            let k = ((r.next_u64() % (1 << 50)) | 1) as f64 + 1_801_439_850_948_198.0;
            let e = (r.next_u64() % 1800) as i32 - 900;
            let (a, b) = (dd::scale(3.0 * k, e), dd::scale(4.0 * k, e));
            check(a, b);
            check(dd::scale(3.0, e), dd::scale(4.0, e));
        }
    }

    /// Whether `hypot(x, y)` leaves its fast path. Checks `hypot` bit for bit against its exact
    /// search, also from the two doubles beside the result, and against `hypot_exact`, the search
    /// in `Big` that decided before. Where the fast path leaves a pair, the test kit's `mp::hypot`
    /// is a reference that shares no code with them.
    fn check_hypot(x: f64, y: f64) -> bool {
        let got = hypot(x, y);
        let same = |want: f64, by: &str| {
            assert_eq!(got.to_bits(), want.to_bits(), "hypot({x:e}, {y:e}) by {by}");
        };
        let (a, b) = (x.abs(), y.abs());
        same(hypot_rare(a, b), "the rare path");
        let (long, short) = if a > b { (a, b) } else { (b, a) };
        // (a NaN beside a number comes out as `short`; the search takes finite sizes only)
        if long.is_finite() && long > 0.0 && !short.is_nan() {
            for k in [-1, 0, 1] {
                let guess = got.to_bits().saturating_add_signed(k);
                let marks = (long.to_bits() * 2, short.to_bits() * 2);
                let last = exact_root::diagonal(marks.0, marks.1, guess);
                same(f64::from_bits(last), "the exact search");
            }
            // The numbers of `Big` hold the sum of the squares when the sides are near.
            if short > long * dd::pow2(-60) {
                same(accurate::hypot_exact(a, b, got), "the search in Big");
            }
        }
        let near = (SHORTEST..=LONGEST).contains(&long) && {
            let (h, l) = diagonal(long, short);
            h + l * CLEAR == h
        };
        if !near && let Some(want) = scx_testkit::mp::hypot(x, y) {
            same(want, "the reference");
        }
        !near
    }

    /// Random pairs for the fast path and for all its limits: the longer side beside
    /// [`SHORTEST`] and [`LONGEST`], a shorter side whose square underflows or that is a few
    /// binades from the last place of the longer one, the ties, and the special values.
    fn run_hypot(n: u64) {
        let mut r = Rng::new(0x4790_fa57);
        let left = (0..n)
            .filter(|_| {
                let (x, y) = (uniform(&mut r, -10.0, 10.0), uniform(&mut r, -10.0, 10.0));
                check_hypot(x, y)
            })
            .count() as u64;
        println!("hypot: {left} of {n} pairs left the fast path");
        // The test fails for 1 pair in 2,000.
        assert!(left < n / 500 + 10);
        for _ in 0..n / 4 {
            let a = log_uniform(&mut r, -90.0, 300.0);
            check_hypot(a, a * log_uniform(&mut r, -62.0, 0.0));
            check_hypot(log_uniform(&mut r, -1074.0, -900.0), a);
            check_hypot(a, log_uniform(&mut r, -560.0, -480.0));
            // k odd with 5k in [2^53, 2^54): 3k and 4k are doubles, 5k a midpoint.
            let k = ((r.next_u64() % (1 << 50)) | 1) as f64 + 1_801_439_850_948_198.0;
            let e = (r.next_u64() % 330) as i32 - 140;
            assert!(check_hypot(dd::scale(3.0 * k, e), dd::scale(4.0 * k, e)));
        }
        for end in [SHORTEST, LONGEST] {
            for k in -200..=200 {
                let long = ulps(end, k);
                for part in [1.0, 0.75, dd::pow2(-26), dd::pow2(-53), dd::pow2(-61), 0.0] {
                    check_hypot(long, -long * part);
                }
                check_hypot(f64::from_bits(1), long);
            }
        }
        let special = [
            0.0,
            f64::from_bits(1),
            f64::MIN_POSITIVE,
            1.0,
            f64::MAX,
            f64::INFINITY,
            f64::NAN,
        ];
        for x in special {
            for y in special {
                check_hypot(x, y);
                check_hypot(-x, y);
                check_hypot(x, -y);
            }
        }
    }

    #[test]
    fn hypot_fast_path_changes_no_bit() {
        run_hypot(count(20_000));
    }

    #[test]
    #[ignore = "minutes; for release builds"]
    fn hypot_fast_path_changes_no_bit_long() {
        run_hypot(count(100_000_000));
    }

    /// The vendored worst cases of CORE-MATH: many of them leave the fast path, and the last
    /// phase gives the result that the function had before.
    #[test]
    fn the_worst_cases_of_hypot_change_no_bit() {
        let text = include_str!("../../tests/data/core-math/hypot.wc");
        let (mut n, mut left) = (0, 0);
        for line in text
            .lines()
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
        {
            let (x, y) = line.split_once(',').expect("two numbers");
            let number = |s| scx_testkit::mp::parse_f64(s).expect("a hex float");
            n += 1;
            left += u32::from(check_hypot(number(x), number(y)));
        }
        println!("hypot: {left} of {n} worst cases left the fast path");
        assert!(left > 500, "{left} of {n}");
    }

    /// `unit2` against the exact reference, bit for bit, component by component: random
    /// pairs over the exponent range (subnormals, the scaled path and the `2^-60` branch),
    /// pairs one ulp apart, Pythagorean pairs (exact units), lengths past `f64::MAX`, and
    /// tiny ratios whose quotient is a subnormal midpoint (the exact check).
    #[test]
    fn unit2_rounds_correctly() {
        let mut r = Rng::new(0x1607_2d17);
        let check = |a: f64, b: f64| {
            let (ux, uy) = unit2(a, b);
            for (c, got) in [(a, ux), (b, uy)] {
                let want = scx_testkit::mp::unit_component(c, a, b).unwrap();
                assert_eq!(
                    got.to_bits(),
                    want.to_bits(),
                    "unit2({a:e}, {b:e}) at {c:e}"
                );
            }
        };
        for i in 0..count(20_000) {
            let a = log_uniform(&mut r, -1074.0, 1023.0);
            let b = match i % 4 {
                0 => log_uniform(&mut r, -1074.0, 1023.0),
                1 => ulps(a.abs(), (r.next_u64() % 1_000) as i64),
                2 => a * log_uniform(&mut r, -70.0, 0.0),
                _ => log_uniform(&mut r, -3.0, 3.0),
            };
            check(a, b);
        }
        for (a, b) in [
            (3.0, 4.0),
            (-5.0, 12.0),
            (f64::MAX, f64::MAX),
            (-f64::MAX, f64::MAX / 3.0),
            (1.0, f64::MIN_POSITIVE),
            (5e-324, 5e-324),
            (5e-324, 0.0),
            (0.0, -7.0),
            // 3 2^-1074 / 2 = 1.5 2^-1074: a subnormal midpoint; the unit lies just below.
            (2.0, 3.0 * 5e-324),
            (-2.0, -5.0 * 5e-324),
            (4.0, 6.0 * 5e-324),
        ] {
            check(a, b);
            check(b, a);
        }
    }

    /// How far, in units of the last place, the exact search moves each component of `unit2(x, y)` from the
    /// double-double quotient's own double: one entry for each component the quotient can't decide.
    /// The quotient is formed as in `unit2`: keep the two alike.
    fn searched(x: f64, y: f64) -> Vec<i64> {
        let (long, short) = (x.abs().max(y.abs()), x.abs().min(y.abs()));
        let k = -dd::exponent(long);
        let [long, short] = [long, short].map(|c| dd::scale(c, k));
        let root = dd::sqrt(dd::add(two_prod(long, long), two_prod(short, short)));
        let (ux, uy) = unit2(x, y);
        [(dd::scale(x.abs(), k), ux), (dd::scale(y.abs(), k), uy)]
            .into_iter()
            .filter_map(|(c, u)| {
                let (qh, ql) = dd::div((c, 0.0), root);
                let undecided = dd::round_if(qh, ql, UNIT_ERR).is_none();
                undecided.then(|| u.abs().to_bits() as i64 - qh.to_bits() as i64)
            })
            .collect()
    }

    /// Pairs whose unit vector has a component within `2^-105` of a midpoint between two doubles, relative.
    /// The double-double quotient can't tell the side there (it can't within `2^-98`), and the exact search
    /// decides. A random pair comes within `2^-98` about once in `2^44`, so these are made: for a midpoint
    /// `m`, a convergent `p / q` of the continued fraction of `sqrt(1 - m^2) / m`, whose
    /// `q / sqrt(q^2 + p^2)` is that near `m`, some of them scaled by a power of two. In each the search
    /// decides one component, and moves it by the number beside the pair.
    #[test]
    fn unit2_rounds_correctly_beside_a_midpoint() {
        let pairs: [(u64, u64, i64); 12] = [
            (0x04a8_443f_460a_c48a, 0x04b4_2cad_df99_6ca2, 1),
            (0x7b6c_3e72_c21b_1312, 0x7b64_b71b_5ef2_800a, 1),
            (0x4321_46ef_fb08_dbf6, 0x432c_d8c7_4d15_13cc, 1),
            (0x3077_907d_dad8_f4db, 0x3079_c756_a670_ffb9, 1),
            (0x04a3_a404_c210_82ba, 0x04a1_a713_8fbd_a990, -1),
            (0x433b_c1f2_8107_30c8, 0x4309_4453_951c_faf8, -1),
            (0x04b8_3e6c_f3ba_df73, 0x04b1_815a_3cc7_4bc0, -1),
            (0x4330_dca6_1817_7cc9, 0x4337_6031_d6c1_fe7b, -1),
            (0x04ad_30cd_120d_0136, 0x0493_84da_3860_c624, 0),
            (0x433d_430e_d3d1_400d, 0x433e_95c7_1091_12bf, 0),
            (0x7b66_6a4f_ae58_b0c8, 0x7b72_f20f_0001_4189, 0),
            (0x6328_2795_53b9_25fd, 0x6329_4436_d2de_7ddf, 0),
        ];
        for (x, y, moved) in pairs {
            let (x, y) = (f64::from_bits(x), f64::from_bits(y));
            for (x, y) in [(x, y), (-y, x), (y, -x)] {
                assert_eq!(searched(x, y), [moved], "{x:e}, {y:e}");
                let (ux, uy) = unit2(x, y);
                for (c, got) in [(x, ux), (y, uy)] {
                    let want = scx_testkit::mp::unit_component(c, x, y).unwrap();
                    assert_eq!(
                        got.to_bits(),
                        want.to_bits(),
                        "unit2({x:e}, {y:e}) at {c:e}"
                    );
                }
            }
        }
    }

    /// Four such pairs worked out by hand from the series of `1 / sqrt(1 + t^2)`. The longer part beside
    /// `1 - 2^-54`, the midpoint below a power of two, where the gap below is half as wide: `t^2 / 2` is
    /// `2^-54` and a little more, then a little less. The shorter part, of a longer one just below 1, beside
    /// the midpoint above a power of two: `2^-53` leaves it `2^-107` above, `2^-52` leaves it `2^-106` below.
    #[test]
    fn unit2_beside_a_midpoint_at_a_power_of_two() {
        let below_one = 1.0 - f64::EPSILON / 2.0;
        // the doubles either side of 2^-26.5
        let [under, over] = [0x3e46_a09e_667f_3bcc, 0x3e46_a09e_667f_3bcd].map(f64::from_bits);
        let (half_ulp, ulp) = (dd::pow2(-53), dd::pow2(-52));
        for (x, y, moved, want) in [
            (1.0, over, -1, (below_one, over)),
            (1.0, under, 0, (1.0, under)),
            (below_one, half_ulp, 1, (1.0, half_ulp.next_up())),
            (below_one, ulp, 0, (1.0, ulp)),
        ] {
            assert_eq!(searched(x, y), [moved], "{x:e}, {y:e}");
            let (ux, uy) = unit2(x, y);
            assert_eq!((ux, uy), want, "{x:e}, {y:e}");
            assert_eq!(unit2(y, x), (uy, ux));
        }
    }

    /// The quotient is the midpoint `2^-1022 - 2^-1075`, which rounds to `f64::MIN_POSITIVE`. The
    /// component lies just below it, so it is the largest subnormal.
    #[test]
    fn unit2_rounds_down_from_the_midpoint_below_the_least_normal() {
        let largest = f64::from_bits(f64::MIN_POSITIVE.to_bits() - 1);
        for k in 1..=1023 {
            // (2^53 - 1) 2^(k - 1075), exact also where it is near the subnormals
            let mx = dd::pow2(k);
            let mn = f64::from_bits(((k as u64) << 52) | ((1 << 52) - 1));
            assert_eq!(unit2(mx, mn), (1.0, largest), "k = {k}");
            assert_eq!(unit2(-mn, mx), (-largest, 1.0), "k = {k}");
            let want = scx_testkit::mp::unit_component(mn, mx, mn).unwrap();
            assert_eq!(want.to_bits(), largest.to_bits(), "k = {k}");
            // The two quotients beside the midpoint
            for near in [mn.next_down(), mn.next_up()] {
                let want = scx_testkit::mp::unit_component(near, mx, near).unwrap();
                assert_eq!(unit2(mx, near).1.to_bits(), want.to_bits(), "k = {k}");
            }
        }
    }

    /// The long run (release): `FMATH_FAST_N` inputs and the hard cases.
    #[test]
    #[ignore = "long: run in release with FMATH_FAST_N and FMATH_HARD_DIR"]
    fn cbrt_rounds_correctly_long() {
        run(count(100_000_000));
    }
}
