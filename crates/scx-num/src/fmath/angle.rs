// Written for solidcorex. Apache-2.0.
//! The fast paths of `atan`, `atan2`, `asin` and `acos`: one table step and one division (two, and
//! one square root, for `asin` and `acos`), with a rounding test. `inverse` has the functions that
//! take over where the test fails.
//!
//! All from [`turned`] to [`acos`] follows a version with a proof (research note 70, section 4.4,
//! says where it is and what it covers): a value that the fast path returns is the double nearest
//! to the true angle. The functions in `inverse` have a proof too.
//!
//! [`two_prod_err`] has four uses here. In `q d`, `q` is above `2^-61` and at most 1, and `d` and the
//! product are in `[2^-501, 2^501]`. In `off gh`, `gh` is in `[1/2, 1]`, and `off` is `+0` or its size
//! is in `(2^-61, 2^-6)`. The two squares of [`other_leg`] have a factor in `[2^-53, 1]`. So all
//! factors are in its range, which permits a zero. The proof covers this too.
//!
//! Speed: MEASURED 2026-12-26, off the repository, in the same way as for `exp` (the module docs of
//! `fmath`), before and after: `atan` 34 ns and 17 ns, `atan2` 41 ns and 28 ns (wasm32: 45 ns and
//! 19 ns, 57 ns and 27 ns). The slowest call seen takes 31 µs, as before.
//!
//! Speed of `asin` and `acos`, measured in the same way for `[-1, 1]`: 52 ns and 29 ns, 36 ns
//! and 30 ns (wasm32: 65 ns and 31 ns, 50 ns and 32 ns). The slowest call seen: 34 µs, as before.

use super::atan_table::ATAN_PARTS;
use super::dd::at;
use super::inverse::{acos_rare, asin_rare, atan_rare, atan2_rare};
use crate::eft::{fast_two_sum, two_prod_err};

/// `1.5 2^46`: a double of at most 1 plus this is rounded to a multiple of 1/64, whose number is
/// in the low bits.
const SHIFT: f64 = 105_553_116_266_496.0;
const THIRD: f64 = f64::from_bits(0x3fd5_5555_5555_5555);
const FIFTH: f64 = f64::from_bits(0x3fc9_9999_9999_999a);
const SEVENTH: f64 = f64::from_bits(0x3fc2_4924_9249_2492);
const NINTH: f64 = f64::from_bits(0x3fbc_71c7_1c71_c71c);
/// `pi/2` and `pi` in two parts.
const QUARTER_HIGH: f64 = f64::from_bits(0x3ff9_21fb_5444_2d18);
const QUARTER_LOW: f64 = f64::from_bits(0x3c91_a626_3314_5c07);
const HALF_HIGH: f64 = f64::from_bits(0x4009_21fb_5444_2d18);
const HALF_LOW: f64 = f64::from_bits(0x3ca1_a626_3314_5c07);
/// `1 + 129 2^-14`: the factor of the low part in the rounding tests. It allows an error of
/// `127 2^-68` of the result, a little less than `2^-61`.
const CLEAR: f64 = f64::from_bits(0x3ff0_2040_0000_0000);
const ONE: f64 = 1.0;
/// `2^-27`: the least argument of the fast path of `asin`. Below it, `acos` takes `pi/2 - x`.
const TINY: f64 = 7.450_580_596_923_828e-9;
/// The largest double below `sqrt(1/2)`.
const DIAGONAL: f64 = f64::from_bits(0x3fe6_a09e_667f_3bcc);

/// `high + low + sign atan(n/d)` as a pair, for `n <= d`: `high + low` is 0, `pi/2` or `pi`,
/// `sign` is 1 or -1, and it is 1 if `high` is 0.
///
/// With `t = n/d` and `c` the multiple of 1/64 nearest to it, `atan(t) = atan(c) + atan(u)` for
/// `u = (t - c)/(1 + t c)`. For `y = (t - c)/(1 + c^2)` and `s = c y` the divisor is
/// `(1 + c^2)(1 + s)`, so `u = y - y s/(1 + s)`, and `(1 - s)(1 + s^2)(1 + s^4)` is
/// `(1 - s^8)/(1 + s)`. So one division is enough.
#[inline]
fn turned(n: f64, d: f64, high: f64, low: f64, sign: f64) -> (f64, f64) {
    let (q, rest) = ratio(n, d);
    placed(q, rest, high, low, sign)
}

/// [`turned`] for the ratio `q + rest`.
#[inline]
fn placed(q: f64, rest: f64, high: f64, low: f64, sign: f64) -> (f64, f64) {
    let shifted = q + SHIFT;
    let c = shifted - SHIFT;
    let [ah, al, gh, gl] = at(&ATAN_PARTS, (shifted.to_bits() & 127) as usize).map(f64::from_bits);
    let off = q - c;
    let y = off * gh;
    let yl = two_prod_err(off, gh, y) + (off * gl + rest * gh);
    let (h, e) = fast_two_sum(high, sign * ah);
    let (h, f) = fast_two_sum(h, sign * y);
    let small = al + beyond(c, y, yl);
    fast_two_sum(h, (e + f) + (low + sign * small))
}

/// `n/d` as a double and the rest.
#[inline]
fn ratio(n: f64, d: f64) -> (f64, f64) {
    let inverse = 1.0 / d;
    let q = n * inverse;
    let p = q * d;
    (q, ((n - p) - two_prod_err(q, d, p)) * inverse)
}

/// `atan(u) - y` for `u = z/(1 + c z)` and `z = y + yl`.
#[inline]
fn beyond(c: f64, y: f64, yl: f64) -> f64 {
    let s = c * y;
    let s2 = s * s;
    let bend = (y * s) * ((1.0 - s) * ((1.0 + s2) * (1.0 + s2 * s2)));
    let u = y - bend;
    let v = u * u;
    let cube = (u * v) * ((THIRD - v * FIFTH) + (v * v) * (SEVENTH - v * NINTH));
    (yl * (1.0 - 2.0 * s) - bend) - cube
}

/// The arctangent, correctly rounded: [`turned`] when its rounding test passes, else
/// [`atan_rare`]. The two limits are `2^-27` and `2^60`.
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn atan(x: f64) -> f64 {
    let a = x.abs();
    if 7.450_580_596_923_828e-9 <= a && a <= 1.152_921_504_606_847e18 {
        let (h, l) = if a <= 1.0 {
            turned(a, 1.0, 0.0, 0.0, 1.0)
        } else {
            turned(1.0, a, QUARTER_HIGH, QUARTER_LOW, -1.0)
        };
        if h + l * CLEAR == h {
            return h.copysign(x);
        }
    }
    atan_rare(x)
}

/// The angle of the point `(x, y)`, correctly rounded, as [`atan`]. The three limits are `2^-500`,
/// `2^500` and `2^-60`.
#[inline]
pub(super) fn atan2(y: f64, x: f64) -> f64 {
    let (a, b) = (y.abs(), x.abs());
    let steep = a > b;
    let (n, d) = if steep { (b, a) } else { (a, b) };
    if 3.054_936_363_499_605e-151 <= n
        && d <= 3.273_390_607_896_142e150
        && d * 8.673_617_379_884_035e-19 <= n
    {
        let (high, low) = if steep {
            (QUARTER_HIGH, QUARTER_LOW)
        } else if x < 0.0 {
            (HALF_HIGH, HALF_LOW)
        } else {
            (0.0, 0.0)
        };
        let sign = if steep == (x < 0.0) { 1.0 } else { -1.0 };
        let (h, l) = turned(n, d, high, low, sign);
        if h + l * CLEAR == h {
            return h.copysign(y);
        }
    }
    atan2_rare(y, x)
}

/// `c = sqrt(u - z^2)` as `s` and `m`: it is near `s (1 + m)`, and `m` is near `(c^2 - s^2)/(2 s^2)`.
///
/// `1 - a^2` has two such forms: `u = 1`, `z = a`, and `u = 2 v`, `z = v` for `v = 1 - a`, which
/// is exact from 1/2.
#[inline]
fn other_leg(u: f64, z: f64) -> (f64, f64) {
    let p = z * z;
    let (h, e) = fast_two_sum(u, -p);
    let s = h.sqrt();
    let s2 = s * s;
    let errors = two_prod_err(z, z, p) + two_prod_err(s, s, s2);
    // The division starts last: earlier, it would hold up the one in `ratio`.
    (s, 0.5 * (((h - s2) + (e - errors)) / s2))
}

/// `a/c` for `c = sqrt(1 - a^2)`, as [`ratio`], for `a <= DIAGONAL`.
#[inline]
fn flat(a: f64) -> (f64, f64) {
    let (s, m) = other_leg(1.0, a);
    let (q, rest) = ratio(a, s);
    (q, rest - q * m)
}

/// `c/a` for `c = sqrt(1 - a^2)`, as [`ratio`], for `a` above `DIAGONAL`.
#[inline]
fn steep(a: f64) -> (f64, f64) {
    let v = 1.0 - a;
    let (s, m) = other_leg(v + v, v);
    let (q, rest) = ratio(s, a);
    (q, rest + q * m)
}

/// The arcsine, correctly rounded, as [`atan`].
#[inline]
#[expect(
    clippy::manual_range_contains,
    reason = "the two comparisons stay as in the copy that is proved"
)]
pub(super) fn asin(x: f64) -> f64 {
    let a = x.abs();
    if TINY <= a && a < 1.0 {
        let (h, l) = if a <= DIAGONAL {
            let (q, rest) = flat(a);
            placed(q, rest, 0.0, 0.0, 1.0)
        } else {
            let (q, rest) = steep(a);
            placed(q, rest, QUARTER_HIGH, QUARTER_LOW, -1.0)
        };
        if h + l * CLEAR == h {
            return h.copysign(x);
        }
    }
    asin_rare(x)
}

/// `acos(x)` as a pair, for `a = |x|` from `TINY` and below 1.
#[inline]
fn obtuse_or_acute(x: f64, a: f64) -> (f64, f64) {
    // Not by a branch: the signs of the arguments have no pattern, and a wrong guess costs time.
    let sign = ONE.copysign(x);
    if a <= DIAGONAL {
        let (q, rest) = flat(a);
        placed(q, rest, QUARTER_HIGH, QUARTER_LOW, -sign)
    } else {
        let (q, rest) = steep(a);
        let high = if x < 0.0 { HALF_HIGH } else { 0.0 };
        let low = if x < 0.0 { HALF_LOW } else { 0.0 };
        placed(q, rest, high, low, sign)
    }
}

/// `pi/2 - x` as a pair. For `|x| < TINY` it is within `2^-82` of `acos(x)`.
#[inline]
fn before_quarter(x: f64) -> (f64, f64) {
    let (h, e) = fast_two_sum(QUARTER_HIGH, -x);
    fast_two_sum(h, e + QUARTER_LOW)
}

/// The arccosine, correctly rounded, as [`atan`].
#[inline]
pub(super) fn acos(x: f64) -> f64 {
    let a = x.abs();
    if a < 1.0 {
        let (h, l) = if a < TINY {
            before_quarter(x)
        } else {
            obtuse_or_acute(x, a)
        };
        if h + l * CLEAR == h {
            return h;
        }
    }
    acos_rare(x)
}

#[cfg(test)]
mod tests {
    use super::super::accurate;
    use super::super::dd::pow2;
    use super::super::fast_check::{count, hard_cases, log_uniform, parse_hex, ulps, uniform};
    use super::super::tables::ATAN_TAB;
    use super::*;
    use scx_base::hash::Rng;
    use scx_testkit::mp;

    /// Whether the rounding test of the fast path fails for the point `(x, y)` with positive
    /// sides, on the right for `sign` 1 and on the left for -1. `None` outside the limits.
    fn is_left(y: f64, x: f64, sign: f64) -> Option<bool> {
        let (n, d) = if y > x { (x, y) } else { (y, x) };
        if !(n >= pow2(-500) && d <= pow2(500) && n >= d * pow2(-60)) {
            return None;
        }
        let (h, l) = if y > x {
            turned(n, d, QUARTER_HIGH, QUARTER_LOW, -sign)
        } else if sign < 0.0 {
            turned(n, d, HALF_HIGH, HALF_LOW, sign)
        } else {
            turned(n, d, 0.0, 0.0, sign)
        };
        Some(h + l * CLEAR != h)
    }

    /// How many inputs the fast path took, and how many its rounding test left.
    #[derive(Default)]
    struct Counts {
        taken: u64,
        left: u64,
        forced: u64,
    }

    impl Counts {
        /// Counts one input, and says whether its last phase is to be forced: for each input that
        /// the test left, and for one in 64 of the others.
        fn add(&mut self, left: Option<bool>) -> bool {
            let Some(left) = left else { return false };
            self.taken += 1;
            self.left += u64::from(left);
            let force = left || self.taken.is_multiple_of(64);
            self.forced += u64::from(force);
            force
        }

        fn report(&self, name: &str) {
            println!(
                "{name}: the rounding test left {} of {} inputs; {} times the last phase forced",
                self.left, self.taken, self.forced
            );
        }
    }

    /// `atan` against the rare path alone, which is [`atan_rare`], bit for bit.
    /// Where [`Counts::add`] says so, also against the last phase, `accurate::atan`, and against
    /// the test kit's `mp::atan`, which shares no code with them.
    fn one(x: f64, counts: &mut Counts) {
        let got = atan(x);
        assert_eq!(got.to_bits(), atan_rare(x).to_bits(), "atan({x:e})");
        let a = x.abs();
        let left = (a >= pow2(-27))
            .then(|| is_left(a, 1.0, 1.0))
            .flatten()
            .filter(|_| a <= pow2(60));
        if counts.add(left) {
            let last = accurate::atan(x);
            assert_eq!(got.to_bits(), last.to_bits(), "accurate::atan({x:e})");
            let want = mp::atan(x).expect("a finite input");
            assert_eq!(got.to_bits(), want.to_bits(), "mp::atan({x:e})");
        }
    }

    /// As [`one`], for `atan2`.
    fn two(y: f64, x: f64, counts: &mut Counts) {
        let got = atan2(y, x);
        assert_eq!(
            got.to_bits(),
            atan2_rare(y, x).to_bits(),
            "atan2({y:e}, {x:e})"
        );
        let left = is_left(y.abs(), x.abs(), 1.0_f64.copysign(x));
        if counts.add(left) {
            let last = accurate::atan2(y, x);
            assert_eq!(
                got.to_bits(),
                last.to_bits(),
                "accurate::atan2({y:e}, {x:e})"
            );
            let want = mp::atan2(y, x).expect("a finite input");
            assert_eq!(got.to_bits(), want.to_bits(), "mp::atan2({y:e}, {x:e})");
        }
    }

    /// Each point with its mirror images.
    fn mirrored(y: f64, x: f64, counts: &mut Counts) {
        for (y, x) in [(y, x), (-y, x), (y, -x), (-y, -x), (x, y), (x, -y)] {
            two(y, x, counts);
        }
    }

    /// Random inputs over the whole domain, the doubles next to each limit, the table's points and
    /// the limits between them, and the hard cases of `FMATH_HARD_DIR` if given.
    fn run(n: u64) {
        let (mut c1, mut c2) = (Counts::default(), Counts::default());
        let mut r = Rng::new(0x0a7a_4e20);
        for i in 0..n {
            let most = if i % 2 == 0 { 70.0 } else { 7.0 };
            let x = log_uniform(&mut r, -most, most);
            one(x, &mut c1);
            one(uniform(&mut r, -2.0, 2.0), &mut c1);
            let scale = log_uniform(&mut r, -400.0, 400.0);
            mirrored(x * scale, scale, &mut c2);
        }
        c1.report("atan");
        c2.report("atan2");
        assert!(c1.left < c1.taken / 50 + 10, "atan: {} left", c1.left);
        assert!(c2.left < c2.taken / 50 + 10, "atan2: {} left", c2.left);
        // Each entry of the table, the limits between two entries, and their inverses.
        for j in 0..=128 {
            for i in -3..=3_i64 {
                let t = ulps(f64::from(j) / 128.0, if j == 0 { i.abs() } else { i });
                one(t, &mut c1);
                one(1.0 / t, &mut c1);
                mirrored(t, 1.0, &mut c2);
                mirrored(3.0 * t, 3.0, &mut c2);
            }
        }
        // The limits of the fast paths.
        for x in [pow2(-27), 1.0, pow2(60), f64::MIN_POSITIVE] {
            for i in -200..=200 {
                one(ulps(x, i), &mut c1);
                one(-ulps(x, i), &mut c1);
            }
        }
        for e in [-500, -440, 0, 440, 500] {
            let d = pow2(e);
            for t in [1.0, pow2(-60), pow2(-61)] {
                for i in -5..=5 {
                    mirrored(ulps(d * t, i), d, &mut c2);
                    mirrored(d * t, ulps(d, i), &mut c2);
                }
            }
        }
        for x in hard_cases("atan") {
            one(x, &mut c1);
            mirrored(x, 1.0, &mut c2);
        }
        let odd = [
            0.0,
            1.0,
            5e-324,
            f64::MIN_POSITIVE,
            f64::MAX,
            f64::INFINITY,
            f64::NAN,
        ];
        for y in odd {
            one(y, &mut c1);
            one(-y, &mut c1);
            for x in odd {
                mirrored(y, x, &mut c2);
            }
        }
        assert_eq!(atan(-0.0).to_bits(), (-0.0_f64).to_bits());
        assert_eq!(atan2(0.0, -1.0).to_bits(), HALF_HIGH.to_bits());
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

    /// The vendored worst cases of CORE-MATH. Each one that the fast path leaves is within `2^-80`
    /// of a midpoint of two doubles, so it goes to the last phase, at 512 bits.
    #[test]
    fn the_worst_cases_reach_the_last_phase() {
        let lines = |text: &'static str| {
            text.lines()
                .filter(|l| !l.is_empty() && !l.starts_with('#'))
        };
        let number = |s: &str| parse_hex(s.trim()).expect("a hex float");
        let (mut c1, mut c2) = (Counts::default(), Counts::default());
        for line in lines(include_str!("../../tests/data/core-math/atan.wc")) {
            one(number(line), &mut c1);
        }
        for line in lines(include_str!("../../tests/data/core-math/atan2.wc")) {
            let (y, x) = line.split_once(',').expect("two numbers");
            two(number(y), number(x), &mut c2);
        }
        c1.report("atan, worst cases");
        c2.report("atan2, worst cases");
        assert!(c1.left > 400, "atan: {} of {}", c1.left, c1.taken);
        assert!(c2.left > 300, "atan2: {} of {}", c2.left, c2.taken);
    }

    /// `asin` and `acos` of `x` and `-x` against the rare paths alone, which are [`asin_rare`] and
    /// [`acos_rare`], bit for bit. Where [`Counts::add`] says so, also as in [`one`].
    fn sines(x: f64, asins: &mut Counts, acoses: &mut Counts) {
        let a = x.abs();
        let inside = (TINY..1.0).contains(&a);
        for x in [x, -x] {
            let (got, want) = (asin(x), asin_rare(x));
            assert_eq!(got.to_bits(), want.to_bits(), "asin({x:e})");
            let left = inside.then(|| {
                let (h, l) = if a <= DIAGONAL {
                    let (q, rest) = flat(a);
                    placed(q, rest, 0.0, 0.0, 1.0)
                } else {
                    let (q, rest) = steep(a);
                    placed(q, rest, QUARTER_HIGH, QUARTER_LOW, -1.0)
                };
                h + l * CLEAR != h
            });
            if asins.add(left) {
                let last = accurate::asin(x);
                assert_eq!(got.to_bits(), last.to_bits(), "accurate::asin({x:e})");
                let want = mp::asin(x).expect("a finite input");
                assert_eq!(got.to_bits(), want.to_bits(), "mp::asin({x:e})");
            }
            let (got, want) = (acos(x), acos_rare(x));
            assert_eq!(got.to_bits(), want.to_bits(), "acos({x:e})");
            let left = (a < 1.0).then(|| {
                let (h, l) = if inside {
                    obtuse_or_acute(x, a)
                } else {
                    before_quarter(x)
                };
                h + l * CLEAR != h
            });
            if acoses.add(left) {
                let last = accurate::acos(x);
                assert_eq!(got.to_bits(), last.to_bits(), "accurate::acos({x:e})");
                let want = mp::acos(x).expect("a finite input");
                assert_eq!(got.to_bits(), want.to_bits(), "mp::acos({x:e})");
            }
        }
    }

    /// As [`run`], for `asin` and `acos`.
    fn run_sines(n: u64) {
        let (mut c1, mut c2) = (Counts::default(), Counts::default());
        let mut r = Rng::new(0x2195_ac05);
        for i in 0..n {
            let x = match i % 4 {
                0 => uniform(&mut r, 0.0, 1.0),
                // Near 1, where acos(x) is about sqrt(2 (1 - x)).
                1 => 1.0 - log_uniform(&mut r, -54.0, 0.0).abs(),
                // Near the limit between the two forms.
                2 => ulps(DIAGONAL, (r.next_u64() % 4097) as i64 - 2048),
                _ => log_uniform(&mut r, -60.0, 0.0),
            };
            sines(x, &mut c1, &mut c2);
        }
        c1.report("asin");
        c2.report("acos");
        assert!(c1.left < c1.taken / 50 + 10, "asin: {} left", c1.left);
        assert!(c2.left < c2.taken / 50 + 10, "acos: {} left", c2.left);
        // The ratio of the two sides at each table point and at the limits between two points.
        for j in 1..=128 {
            let t = f64::from(j) / 128.0;
            let c = (1.0 + t * t).sqrt();
            for i in -3..=3 {
                sines(ulps(t / c, i), &mut c1, &mut c2);
                sines(ulps(1.0 / c, i), &mut c1, &mut c2);
            }
        }
        // The limits of the fast paths, 1/2, from which 1 - x is exact, and 2^-60, below which
        // `acos_rare` gives pi/2 at once.
        for e in [-1, -54, -60, -1022] {
            for i in -200..=200 {
                sines(ulps(pow2(e), i), &mut c1, &mut c2);
            }
        }
        for x in [1.0, DIAGONAL, TINY] {
            for i in -200..=200 {
                sines(ulps(x, i), &mut c1, &mut c2);
            }
        }
        for name in ["asin", "acos"] {
            for x in hard_cases(name) {
                sines(x, &mut c1, &mut c2);
            }
        }
        for x in [0.0, 5e-324, 2.0, f64::MAX, f64::INFINITY, f64::NAN] {
            sines(x, &mut c1, &mut c2);
        }
        assert_eq!(asin(-0.0).to_bits(), (-0.0_f64).to_bits());
        assert_eq!(asin(1.0).to_bits(), QUARTER_HIGH.to_bits());
        assert_eq!(acos(1.0).to_bits(), 0);
        assert_eq!(acos(-1.0).to_bits(), HALF_HIGH.to_bits());
    }

    #[test]
    fn the_fast_paths_of_asin_and_acos_change_no_bit() {
        run_sines(count(20_000));
    }

    #[test]
    #[ignore = "minutes; for release builds"]
    fn the_fast_paths_of_asin_and_acos_change_no_bit_long() {
        run_sines(count(100_000_000));
    }

    /// The vendored worst cases of `asin` and `acos`, and their negatives. The fast path leaves 83 of
    /// the cases of `asin` and 357 of `acos`, and all of them but two of `acos` are within `2^-80`
    /// of a midpoint of two doubles, so they go to the last phase, at 512 bits.
    #[test]
    fn the_worst_cases_of_asin_and_acos_reach_the_last_phase() {
        let run = |text: &str| {
            let (mut c1, mut c2) = (Counts::default(), Counts::default());
            for line in text.lines() {
                if !line.is_empty() && !line.starts_with('#') {
                    let x = parse_hex(line.trim()).expect("a hex float");
                    sines(x, &mut c1, &mut c2);
                }
            }
            (c1, c2)
        };
        let (c, _) = run(include_str!("../../tests/data/core-math/asin.wc"));
        c.report("asin, worst cases and their negatives");
        assert!(c.left > 100, "asin: {} of {}", c.left, c.taken);
        let (_, c) = run(include_str!("../../tests/data/core-math/acos.wc"));
        c.report("acos, worst cases and their negatives");
        assert!(c.left > 100, "acos: {} of {}", c.left, c.taken);
    }

    /// `ATAN_PARTS` against the table of `inverse`, and against `1/(1 + c^2)` = `4096/(4096 + i^2)`.
    #[test]
    fn the_table_has_the_nearest_doubles() {
        for (i, (row, (ah, al))) in ATAN_PARTS.iter().zip(ATAN_TAB).enumerate() {
            let d = (4096 + i * i) as f64;
            let gh = 4096.0 / d;
            let p = gh * d;
            // The rest of a quotient is a double, so this quotient has one rounding.
            let gl = ((4096.0 - p) - two_prod_err(gh, d, p)) / d;
            assert_eq!(*row, [ah, al, gh, gl].map(f64::to_bits), "row {i}");
        }
    }
}
