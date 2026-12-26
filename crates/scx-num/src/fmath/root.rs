// Written for solidcorex. Apache-2.0.
//! `cbrt` and `hypot`.
//!
//! `hypot` has a fast path of its own ([`diagonal`]). MEASURED 2026-12-26, off the repository:
//! 19 ns before and 11 ns now for sides from -10 to 10 (wasm32: 30 ns and 16 ns), on a Ryzen 9
//! 3900X. Where the fast path gives no result, `hypot` is slower than before: 1 to 5 ns for a NaN,
//! an infinity, two zeros, or sizes that are far apart, very large or very small, and 10 ns where
//! the rounding test fails. The slowest call seen takes 0.7 µs, as before (research note 70,
//! section 4.5).
//!
//! `cbrt` has a fast path of its own also ([`cube_root`]). Measured in the same way, from -10 to
//! 10: 15 ns before and 13 ns now (wasm32: 26 ns and 17 ns). The slowest call seen takes 0.4 µs,
//! as before (research note 70, section 4.5).

use super::accurate;
use super::dd;
use super::tables::{CBRT2, CBRT4};
use crate::eft::{fast_two_sum, two_prod, two_prod_err};

// The fast path of `cbrt`, from `LEAST` to `cbrt` below, follows a version with a proof
// (research note 70, section 4.5, says where it is and what it covers): a value that it
// returns is the root rounded to nearest. The fit in `cube_start` is that of `fast_cbrt` below,
// and the series is like its series. The split of the exponent, the reciprocal, the cube of the
// start with its error, and the test of the start come from `fast_cbrt` and `cbrt_step` of
// Fushimi (https://github.com/mattiasgronlund/fushimi, commit 2a14f1be, `src/dyadic/root.rs`),
// which follow CORE-MATH's `cbrt`. The rounding test has the form of Rattle's `estimate` module
// (`NOTICE`).

/// `2^-290` and `2^800`, the sizes that [`cube_root`] takes.
const LEAST: f64 = f64::from_bits(0x2dd0_0000_0000_0000);
const MOST: f64 = f64::from_bits(0x71f0_0000_0000_0000);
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
/// `y` is between `2^-97` and `2^267`, so the factors are in the range of [`two_prod_err`].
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

/// [`cbrt`] where its rounding test fails and outside its range, special values included:
/// `x = 2^(3q + r) m` with `m` in `[1, 2)`, and `cbrt(m 2^r)` from
/// [`fast_cbrt`] when its rounding test passes, else from [`cbrt_dd`] when its test
/// ([`DD_ERR`]) passes, else the exact search. The result, at least `2^-358`, is normal,
/// and the scaling exact.
#[cold]
#[inline(never)]
fn cbrt_rare(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    if x == 0.0 || x.is_infinite() {
        return x;
    }
    let a = x.abs();
    let (a, bias) = if a < f64::MIN_POSITIVE {
        (a * dd::pow2(54), -18)
    } else {
        (a, 0)
    };
    let e = dd::exponent(a);
    // The mantissa, by its bits (2^-e is not a normal double for e = 1023).
    let m = f64::from_bits((a.to_bits() & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    let (q, r) = (e.div_euclid(3), e.rem_euclid(3));
    let (hi, lo) = fast_cbrt(m, r);
    let p = dd::pow2(q + bias);
    let root = if dd::rounds_to_hi(hi, lo, FAST_TEST) {
        hi
    } else {
        cbrt_slow(x.abs(), m, r, p)
    };
    (root * p).copysign(x)
}

/// [`cbrt_dd`]'s root of `m 2^r`, rounded when its test passes, else the double nearest
/// `cbrt(a) / p` by the exact search (`a = m 2^r p^3`).
#[inline(never)]
fn cbrt_slow(a: f64, m: f64, r: i32, p: f64) -> f64 {
    let (h, l) = cbrt_dd(m, r);
    dd::round_or(h, l, DD_ERR, || accurate::cbrt_exact(a, h * p) / p)
}

/// The relative error of [`cbrt_dd`], twice its bound of `2^-96`: Halley's steps leave
/// `y` within `2^-51` (rounding), so Newton's step leaves `2^-102`; the residual's
/// double-double product and sum are within a few `2^-104` of `m` and enter divided by
/// `3 y^2`, and the correction's division and the table's product add `2^-104` each.
const DD_ERR: f64 = 2.524_354_896_707_238e-29; // 2^-95

/// `cbrt(m 2^r)` as a double-double whose high part is the rounded result, for `m` in
/// `[1, 2)` and `r` in `0..3`: `cbrt(m)` from a quadratic start and two Halley steps in
/// doubles, then one Newton step in double-double, times `2^(r/3)` from the table.
fn cbrt_dd(m: f64, r: i32) -> (f64, f64) {
    // m^(1/3) within 1e-3, then Halley's step twice (cubic: 1e-9, then rounding).
    let mut y = 0.6221 + m * (0.4369 - 0.059 * m);
    for _ in 0..2 {
        let y3 = y * y * y;
        y *= (y3 + 2.0 * m) / (2.0 * y3 + m);
    }
    // One Newton step on the exact residual: y + d with d = -(y^3 - m) / (3 y^2).
    let y2 = two_prod(y, y);
    let y3 = dd::mul(y2, (y, 0.0));
    let res = dd::add(y3, (-m, 0.0));
    let d = -(res.0 + res.1) / (3.0 * y2.0);
    let root = fast_two_sum(y, d);
    match r {
        0 => root,
        1 => dd::mul(root, CBRT2),
        _ => dd::mul(root, CBRT4),
    }
}

/// The rounding-test constant for [`fast_cbrt`]: `1 + 2^-9`, good for
/// `eps < 2^-54 (1 - (1 + 2^-53)/(1 + 2^-9)) = 2^-63.01` ([`dd::rounds_to_hi`]). The
/// fast path's error against the true root is at most `2^-65`: a margin of 4. The test
/// fails for about 0.2% of arguments.
const FAST_TEST: f64 = 1.001_953_125;

/// `cbrt(m 2^r)` for `m` in `[1, 2)` and `r` in `0..3`, as an unevaluated `hi + lo` with
/// relative error at most `2^-65`, in doubles alone. A start `y0` on the grid `2^-16`
/// has at most 17 bits, so `y0^3` (51 bits) and `m 2^r - y0^3` (Sterbenz) are exact, and
/// `cbrt(m 2^r) = y0 (1 + t)^(1/3)` with `t = (m 2^r - y0^3)/y0^3` is `y0` plus a
/// correction from four terms of the binomial series.
///
/// Error: the start (a degree-4 fit to `cbrt` on `[1, 2]`, relative error `2^-16.2`
/// at most, sampled at 10^5 points, times `2^(r/3)` in a double) then the rounding to the
/// grid (`2^-17` absolute, `y0 >= 1 - 2^-16`) leave `|t| <= 3 (2^-16.2 + 2^-17) < 2^-13.9`. The
/// series' truncation is `22/729 |t|^5 < 2^-74`. The correction is below
/// `2^-15.5 y0`, and its roundings (`t`'s division, the coefficient `1/3`, the Horner
/// sum and two products: five units of `2^-53`) are within `2^-66.2 y0`.
#[inline]
fn fast_cbrt(m: f64, r: i32) -> (f64, f64) {
    // Rounding to the grid 2^-16: ROUND has ulp 2^-16 (1.5 2^36), y below 2^35.
    const ROUND: f64 = 103_079_215_104.0;
    let (scale, cr) = match r {
        0 => (1.0, 1.0),
        1 => (2.0, CBRT2.0),
        _ => (4.0, CBRT4.0),
    };
    let y = cr
        * (0.509_248_133_549_24
            + m * (0.711_742_386_602_599_6
                + m * (-0.293_954_118_084_835_07
                    + m * (0.083_079_035_479_642_42 - m * 0.010_102_212_336_340_12))));
    let y0 = (y + ROUND) - ROUND;
    let y3 = y0 * y0 * y0;
    let t = (m * scale - y3) / y3;
    let p = 1.0 / 3.0 + t * (-1.0 / 9.0 + t * (5.0 / 81.0 - t * (10.0 / 243.0)));
    fast_two_sum(y0, y0 * (t * p))
}

// The fast path of `hypot`, `diagonal` and `hypot` below, follows a version with a proof
// (research note 70, section 4.5, says where it is and what it covers): a value that it
// returns is the root rounded to nearest, ties to even. `diagonal` is `hypot_dd` of Fushimi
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

/// `sqrt(long^2 + short^2)` as `(h, l)` with `h = fl(h + l)`, within `2^-65` of it relative,
/// for `0 <= short <= long` and `long` in `[2^-90, 2^300]`.
///
/// `long` and `root` are in the range of [`two_prod_err`], as `|long^2| >= 2^-180`. A small
/// `short` is not: below about `2^-484`, the error of its square is not exact, with an FMA or
/// without. But it is then within a few `2^-1074`, and so far below the bound.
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

/// [`hypot`] where its rounding test fails and outside its range, special values included: the
/// double-double root when its test ([`HYPOT_ERR`]) passes, else the exact search (also for
/// exact midpoints).
#[cold]
#[inline(never)]
fn hypot_rare(x: f64, y: f64) -> f64 {
    let (a, b) = (x.abs(), y.abs());
    if a == f64::INFINITY || b == f64::INFINITY {
        return f64::INFINITY;
    }
    if a.is_nan() || b.is_nan() {
        return f64::NAN;
    }
    let (mn, mx) = if a > b { (b, a) } else { (a, b) };
    // Below 2^-60 of the larger, the smaller changes nothing (and covers mn == 0): the
    // root is mx (1 + t^2/2) with t^2/2 below 2^-120, short of the half-gap above mx
    // (2^-54 mx, or 2^-1075 for an mx below 2^-962, where the product may round).
    if mn <= mx * dd::pow2(-60) {
        return mx;
    }
    // Keep the squares and their error terms inside the normal range.
    let k = dd::exponent(mx);
    let s = if (-450..=450).contains(&k) { 0 } else { -k };
    let (sx, sn) = (dd::scale(mx, s), dd::scale(mn, s));
    let sum = dd::add(two_prod(sx, sx), two_prod(sn, sn));
    let (h, l) = dd::sqrt(sum);
    // Unscaled, the root lies in [2^-450, 2^452): h is the result when the test passes.
    if s == 0 && dd::rounds_to_hi(h, l, HYPOT_TEST) {
        return h;
    }
    hypot_slow(x, y, s, h, l)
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
///   `(t (1 - e), t]`: for a normal result none can (a quotient of two 53-bit significands
///   that is not a midpoint lies at least `2^-108` relative from one, and none is one, a
///   midpoint having 54 significant bits); for a subnormal one the gap from a midpoint to
///   any other such quotient is at least `2^-1128`, above `t e < 2^-1143`, so only `t`
///   equal to a midpoint matters, decided exactly ([`accurate::is_midpoint_ratio`]), and
///   rounds toward zero (the true value lies just below it).
/// - otherwise, scaled by `2^-exponent(mx)` (exact: both scaled values are normal), the
///   double-double root `(h, l)` of the sum of the exact squares (as [`hypot_rare`]), and each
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
        let small = if t < f64::MIN_POSITIVE && t > 0.0 && accurate::is_midpoint_ratio(mn, mx, t) {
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

/// The relative error of [`unit2`]'s double-double quotient, twice its bound of `2^-99`: the
/// root as [`HYPOT_ERR`] states (within `2^-103` of the true root), and the division's
/// correction step (its residual exact to `2^-106`, the root's low part and the final
/// division adding below `2^-104`).
const UNIT_ERR: f64 = 3.155_443_620_884_047_2e-30; // 2^-98

/// [`hypot_rare`]'s scaled roots, and the exact search when the test fails.
#[inline(never)]
fn hypot_slow(x: f64, y: f64, s: i32, h: f64, l: f64) -> f64 {
    dd::round_scaled_or(h, l, HYPOT_ERR, -s, || {
        accurate::hypot_exact(x.abs(), y.abs(), dd::round_scaled(h, l, -s))
    })
}

/// The relative error of [`hypot_rare`]'s double-double root, twice its bound of `2^-99`:
/// the squares are exact, their sum (both positive) within `2^-104`, and the root's
/// Newton step from a correctly rounded `sqrt` within `2^-104` more (its residual is
/// exact to `2^-106` of the sum, the correction's division and the step's truncation,
/// below `2^-108`, add little), all well inside `2^-99`.
const HYPOT_ERR: f64 = 3.155_443_620_884_047_2e-30; // 2^-98

/// [`HYPOT_ERR`] as [`dd::round_or`] takes it.
const HYPOT_TEST: f64 = 1.0 + HYPOT_ERR * 18_014_398_509_481_984.0;

#[cfg(test)]
mod tests {
    use super::super::fast_check::{Stats, count, hard_cases, log_uniform, ulps, uniform};
    use super::*;
    use crate::hash::Rng;

    /// `cbrt` against its double-double path alone, bit for bit.
    fn check(x: f64, st: &mut Stats) {
        let got = cbrt(x);
        if x.is_nan() || x == 0.0 || x.is_infinite() {
            assert_eq!(
                got.to_bits(),
                if x.is_nan() { f64::NAN } else { x }.to_bits()
            );
            return;
        }
        // The same split as cbrt_rare's.
        let a = x.abs();
        let (a, bias) = if a < f64::MIN_POSITIVE {
            (a * dd::pow2(54), -18)
        } else {
            (a, 0)
        };
        let e = dd::exponent(a);
        let m = f64::from_bits((a.to_bits() & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
        let (q, r) = (e.div_euclid(3), e.rem_euclid(3));
        let slow = cbrt_dd(m, r);
        let p = dd::pow2(q + bias);
        let want = (cbrt_slow(x.abs(), m, r, p) * p).copysign(x);
        assert_eq!(got.to_bits(), want.to_bits(), "cbrt({x:e})");
        let (hi, lo) = fast_cbrt(m, r);
        st.add((hi, lo), dd::rounds_to_hi(hi, lo, FAST_TEST), slow);
    }

    fn run(n: u64) {
        let mut st = Stats::default();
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
            check(x, &mut st);
        }
        for x in hard_cases("cbrt") {
            check(x, &mut st);
        }
        st.report("cbrt");
    }

    #[test]
    fn fast_path_changes_no_bit() {
        run(count(20_000));
    }

    /// Whether `cbrt(x)` leaves its fast path. Checks `cbrt` bit for bit against `cbrt_rare`,
    /// the function as it was before the fast path, and against the last phase, forced from the
    /// result and from the two doubles beside it. Where the fast path leaves `x`, the test
    /// kit's `mp::cbrt` is a reference that shares no code with them.
    fn check_cbrt(x: f64) -> bool {
        let got = cbrt(x);
        let same = |want: f64, by: &str| {
            assert_eq!(got.to_bits(), want.to_bits(), "cbrt({x:e}) by {by}");
        };
        same(cbrt_rare(x), "the function before");
        let a = x.abs();
        if a > 0.0 && a.is_finite() {
            for k in -1..=1 {
                let last = accurate::cbrt_exact(a, ulps(got.abs(), k));
                same(last.copysign(x), "the last phase");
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
    /// fast path. The 26 whose root is beside a midpoint leave it, and reach the last phase.
    #[test]
    fn the_worst_cases_of_cbrt_change_no_bit() {
        let text = include_str!("../../tests/data/core-math/cbrt.wc");
        let (mut n, mut left, mut last) = (0, 0, 0);
        for line in text
            .lines()
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
        {
            let x = scx_testkit::mp::parse_f64(line).expect("a hex float");
            n += 1;
            if !check_cbrt(x) {
                continue;
            }
            left += 1;
            let e = dd::exponent(x.abs());
            let m = dd::scale(x.abs(), -e);
            let (h, l) = cbrt_dd(m, e.rem_euclid(3));
            last += u32::from(dd::round_or(h, l, DD_ERR, || f64::NAN).is_nan());
        }
        println!("cbrt: {left} of {n} worst cases left the fast path, {last} reached the search");
        assert!(left > 20 && last > 20, "{left} and {last} of {n}");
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

    /// Whether `hypot(x, y)` leaves its fast path. Checks `hypot` bit for bit against
    /// `hypot_rare`, the function as it was before the fast path, and against the last phase,
    /// forced from the result and from the two doubles beside it. Where the fast path leaves a
    /// pair, the test kit's `mp::hypot` is a reference that shares no code with them.
    fn check_hypot(x: f64, y: f64) -> bool {
        let got = hypot(x, y);
        let same = |want: f64, by: &str| {
            assert_eq!(got.to_bits(), want.to_bits(), "hypot({x:e}, {y:e}) by {by}");
        };
        same(hypot_rare(x, y), "the function before");
        let (a, b) = (x.abs(), y.abs());
        let (long, short) = if a > b { (a, b) } else { (b, a) };
        // The last phase takes the pairs that the function before does not decide at once.
        if long.is_finite() && short > long * dd::pow2(-60) {
            for k in -1..=1 {
                // (a guess of 0 is no guess of a root)
                if got.is_finite() && (got > f64::from_bits(1) || k >= 0) {
                    let guess = ulps(got, k);
                    same(accurate::hypot_exact(a, b, guess), "the last phase");
                }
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

    /// The long run (release): `FMATH_FAST_N` inputs and the hard cases.
    #[test]
    #[ignore = "long: run in release with FMATH_FAST_N and FMATH_HARD_DIR"]
    fn fast_path_changes_no_bit_long() {
        run(count(100_000_000));
    }
}
