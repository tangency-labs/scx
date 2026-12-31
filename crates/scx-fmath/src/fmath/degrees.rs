// Written for solidcorex. Apache-2.0.
//! `sind`, `cosd` and `sincosd`: sine and cosine of an angle in degrees. Their fast paths are in
//! `wave`. `sind_rare`, `cosd_rare` and `sincosd_rare` here take the arguments that the fast paths
//! leave: each argument above `2^17` in size, tiny results, and the arguments whose rounding test
//! fails there. They take every argument.
//!
//! They follow a version with a proof (research note 70, section 4.3, says where it is), so the
//! names, the expressions and the order of the operations stay as they are.
//!
//! The value is `sin(pi x / 180)` for the exact double `x`, correctly rounded (round to
//! nearest, ties to even), so a DXF `ARC 0..90` ends exactly on its neighbour:
//!
//! - exact at every multiple of 90 degrees, of any size: `sind(180) = 0`, `sind(270) = -1`,
//!   `cosd(90) = 0`, `cosd(180) = -1`, also at `x = 2^60` or `1e300` when that is a multiple
//!   of 90. The values at the other multiples of 30 degrees that are rational (`sind(30) =
//!   1/2`) come out exact too, since they are exactly representable and the rounding is
//!   correct. Zeros are `+0`, and by oddness `sind(-x) = -sind(x)`, `cosd(-x) = cosd(x)`.
//!
//! **Reduction, in degrees and exactly.** For `a = |x|`, `a = 90 n + r` with `n` an integer
//! and `|r| <= 45`, and `r` a double, with no rounding:
//!
//! - `a < 2^52`: `k = round(a fl(1/90))` and `r = a - 90 k`, corrected by one step when
//!   `|r| > 45` (the rounded `1/90` and quotient put `k` off by one only when `a/90` is within
//!   `2^-6` of a half). `90 k` is exact (`k < 2^46`, so `90 k < 2^53`), and so is the
//!   difference: it is `a` for `k = 0`, and else `a >= 32` and `90 k` are multiples of `2^-47`,
//!   and `|r| < 64`.
//! - `a >= 2^52`: `a` is an integer `m 2^s`, so `a mod 360 = (m mod 360)(2^s mod 360) mod
//!   360` in integers, and `n`, `r` are that residue's quadrant and offset, small integers.
//!   `2^(s + 12) - 2^s = 4095 2^s` is a multiple of 360 for `s >= 3`, so a shift below 15 is
//!   enough.
//!
//! **Evaluation.** `y = r pi/180` is a double-double: `pi/180` is the double-double `C`
//! (relative error `2^-110`; `C = 0x3f91df46a2529d39 + 0x3c15c1d8becdd291`), `r C_hi` is
//! one exact `two_prod`, and `r C_lo` and the sum add one rounding each, so `y` is within
//! `2^-103 |y|` of the true `r pi/180` (relative only: no absolute term, so no loss for tiny
//! `y`). `|y| <= 0.7854`, in the range of [`super::trig`]'s kernels, whose bounds (stated
//! there for a reduced argument with `2^-102 |y|` plus an absolute `2^-127`) hold with
//! room: its fast kernel (error `2^-61.3`) and its double-double kernel (`2^-82.4`) are used
//! unchanged, with their rounding tests; the test's margin was computed for a reduction
//! error of `2^-63.9 |y|`, here `2^-103`. When the double-double test fails, the accurate
//! phase recomputes in multi-precision: `y` from `pi/2` over 90 times `r` (the constant to
//! 640 bits), then the series ([`sin_quadrant_deg`]).
//!
//! **Where the rounding is easy and where it is not.** `sin(pi q)` for rational `q` is
//! rational only at 0, `±1/2` and `±1` (Niven), all doubles, so no result is an exact halfway
//! point and the Ziv strategy ends. Small `r`: `cosd` is 1 (or `-1`) when `|r| < 2^-26`
//! (`y < 2^-31`, `1 - y^2/2` rounds to 1 above `1 - 2^-54`). For `sind` below `2^-45`,
//! `y < 2^-50.8`, so `sin y = y` within `y^2/6 < 2^-104.2` of itself, and no kernel is
//! necessary: the double-double `y` is rounded through [`dd::round_scaled_if`], also when the
//! result is subnormal. `y` comes from `r 2^200` (exact), so that it loses no bits to underflow.

use super::accurate::sin_quadrant_deg;
use super::dd::{self, ROUND_SHIFT};
use super::trig::{FAST_TEST, PRECISE_ERR, Precise, fast_cos, fast_sin, neg};
use crate::eft::{fast_two_sum, two_prod};

/// `pi/180` as a double-double, within `2^-110` relative.
const DEG: (f64, f64) = (
    f64::from_bits(0x3f91_df46_a252_9d39),
    f64::from_bits(0x3c15_c1d8_becd_d291),
);

/// `2^52`: from here every double is an integer.
const TWO52: f64 = 4_503_599_627_370_496.0;

/// `1/90`, rounded.
const INV_90: f64 = 1.0 / 90.0;

/// Below this `|r|`, `cos(r pi/180)` rounds to 1 (`2^-26`).
const COS_ONE: f64 = 1.490_116_119_384_765_6e-8;

/// Below this `|r|`, `sin y` is `y` for the rounding test (`2^-45`).
const TINY: f64 = 2.842_170_943_040_401e-14;

/// `2^200`: `r` times this is exact, and so is its product with `pi/180` in two parts.
const UP: f64 = f64::from_bits(0x4c70_0000_0000_0000);

/// `2^-101`: twice the error of `y` for `sin y`, relative, for [`dd::round_scaled_if`].
const Y_ERR: f64 = 3.944_304_526_105_059e-31;

/// `(n mod 4, r)` with `a = 90 n + r` degrees exactly and `|r| <= 45`, for a finite
/// `a >= 0`.
#[inline]
fn reduce(a: f64) -> (u32, f64) {
    if a < TWO52 {
        reduce_near(a)
    } else {
        reduce_far(a)
    }
}

/// [`reduce`] for `a < 2^52`.
#[inline]
fn reduce_near(a: f64) -> (u32, f64) {
    // The last bits of `shifted` are those of the whole number k.
    let shifted = a * INV_90 + ROUND_SHIFT;
    let k = shifted - ROUND_SHIFT;
    let n = shifted.to_bits() & 3;
    let r = a - k * 90.0;
    if r > 45.0 {
        return (((n + 1) & 3) as u32, r - 90.0);
    }
    if r < -45.0 {
        return (((n + 3) & 3) as u32, r + 90.0);
    }
    (n as u32, r)
}

/// [`reduce`] for `a >= 2^52`.
#[inline]
fn reduce_far(a: f64) -> (u32, f64) {
    // a = mant 2^s, an integer.
    let bits = a.to_bits();
    let mant = (bits & 0x000f_ffff_ffff_ffff) | 0x0010_0000_0000_0000;
    let s = (bits >> 52) - 1075;
    // 2^s and 2^e have the same rest mod 360.
    let e = if s < 15 { s } else { (s - 3) % 12 + 3 };
    let q = ((mant % 360) << e) % 360;
    let n = (q + 45) / 90;
    let whole = q as f64;
    ((n & 3) as u32, whole - (90 * n) as f64)
}

/// `r pi/180` as a double-double.
#[inline]
fn radians(r: f64) -> (f64, f64) {
    let (p, pe) = two_prod(r, DEG.0);
    fast_two_sum(p, pe + r * DEG.1)
}

/// `sin(r deg + q 90 deg)` rounded, for `|r| <= 45` and `q` in `0..=3`.
#[inline]
fn quadrant(q: u32, r: f64) -> f64 {
    if r == 0.0 {
        return at_quarter(q);
    }
    let size = r.abs();
    if q & 1 == 0 {
        if size < TINY {
            return tiny_sin(q, r);
        }
    } else if size < COS_ONE {
        return at_quarter(q);
    }
    kernels(q, r)
}

/// `sin(q 90 deg)`.
#[inline]
fn at_quarter(q: u32) -> f64 {
    match q {
        1 => 1.0,
        3 => -1.0,
        _ => 0.0,
    }
}

/// The sine or the cosine for quadrant `q`, with its sign.
#[inline]
fn turned(q: u32, v: (f64, f64)) -> (f64, f64) {
    if q >= 2 { neg(v) } else { v }
}

/// [`quadrant`] by the fast kernel when its test passes, else [`slow`].
#[inline]
fn kernels(q: u32, r: f64) -> f64 {
    let y = radians(r);
    let (hi, lo) = turned(q, if q & 1 == 0 { fast_sin(y) } else { fast_cos(y) });
    if dd::rounds_to_hi(hi, lo, FAST_TEST) {
        return hi;
    }
    slow(q, r, y)
}

/// [`quadrant`] by the double-double kernel, else in multi-precision. The ball's radius is
/// [`PRECISE_ERR`] (`2^-81.5`, nearly twice the kernel's `2^-82.4`, which also covers the
/// `2^-103` of `y`), relative only.
#[inline(never)]
fn slow(q: u32, r: f64, y: (f64, f64)) -> f64 {
    let p = Precise::new(y);
    let (h, l) = turned(q, if q & 1 == 0 { p.sin() } else { p.cos() });
    match dd::round_ball(h, l, PRECISE_ERR * h.abs()) {
        Some(v) => v,
        None => sin_quadrant_deg(q, r, 0),
    }
}

/// The sine for a small `r` that is not 0 and an even `q`: `y = r 2^200 pi/180` rounded scaled
/// by `2^-200`.
#[inline(never)]
fn tiny_sin(q: u32, r: f64) -> f64 {
    let (h, l) = turned(q, radians(r * UP));
    match dd::round_scaled_if(h, l, Y_ERR, -200) {
        Some(v) => v,
        None => sin_quadrant_deg(q, r, 0),
    }
}

/// `sin(x pi/180)`, where the rounding test of `wave::sind` fails, and for the arguments that it
/// does not take.
#[cold]
#[inline(never)]
pub(super) fn sind_rare(x: f64) -> f64 {
    if !x.is_finite() {
        return f64::NAN;
    }
    if x == 0.0 {
        return x;
    }
    let (n, r) = reduce(x.abs());
    let v = quadrant(n, r);
    if x < 0.0 { -v } else { v }
}

/// `cos(x pi/180)`, like [`sind_rare`].
#[cold]
#[inline(never)]
pub(super) fn cosd_rare(x: f64) -> f64 {
    if !x.is_finite() {
        return f64::NAN;
    }
    let (n, r) = reduce(x.abs());
    quadrant((n + 1) & 3, r)
}

/// `(sin(x pi/180), cos(x pi/180))` over one reduction, like [`sind_rare`].
#[cold]
#[inline(never)]
pub(super) fn sincosd_rare(x: f64) -> (f64, f64) {
    if !x.is_finite() {
        return (f64::NAN, f64::NAN);
    }
    if x == 0.0 {
        return (x, 1.0);
    }
    let (n, r) = reduce(x.abs());
    let v = quadrant(n, r);
    (if x < 0.0 { -v } else { v }, quadrant((n + 1) & 3, r))
}

#[cfg(test)]
mod tests {
    use super::super::fast_check::{count, log_uniform, uniform};
    use super::super::wave::{cosd, sincosd, sind};
    use super::*;
    use scx_base::hash::Rng;

    /// `(x, sind x, cosd x)` as the bits `docs/research/79-data/degrees_reference.py`
    /// writes: values from rational reduction and 200-digit series, not from this crate.
    const VECTORS: &str = include_str!("degrees_vectors.txt");

    fn word(w: &str) -> u64 {
        u64::from_str_radix(w, 16).unwrap()
    }

    #[test]
    fn matches_the_independent_reference_bit_for_bit() {
        let mut n = 0;
        for line in VECTORS.lines() {
            let mut w = line.split(' ').map(word);
            let (x, s, c) = (
                f64::from_bits(w.next().unwrap()),
                w.next().unwrap(),
                w.next().unwrap(),
            );
            assert_eq!(sind(x).to_bits(), s, "sind({x:e})");
            assert_eq!(cosd(x).to_bits(), c, "cosd({x:e})");
            assert_eq!(sind_rare(x).to_bits(), s, "sind_rare({x:e})");
            assert_eq!(cosd_rare(x).to_bits(), c, "cosd_rare({x:e})");
            for (a, b) in [sincosd(x), sincosd_rare(x)] {
                assert_eq!((a.to_bits(), b.to_bits()), (s, c), "sincosd({x:e})");
            }
            n += 1;
        }
        assert!(n > 2000, "{n}");
    }

    #[test]
    fn exact_at_every_multiple_of_90_degrees() {
        let want: [(f64, f64); 4] = [(0.0, 1.0), (1.0, 0.0), (0.0, -1.0), (-1.0, 0.0)];
        for k in -2000_i64..=2000 {
            let x = 90.0 * k as f64;
            let (s, c) = want[(k & 3) as usize];
            let (gs, gc) = (sind(x), cosd(x));
            // A zero is +0 for cosd, and for sind follows the argument's sign.
            assert_eq!(gc.to_bits(), c.to_bits(), "cosd({x})");
            // sind is odd: the table gives sin(90 k) already, only a zero's sign follows x.
            let s = if s == 0.0 && x < 0.0 { -s } else { s };
            assert_eq!(gs.to_bits(), s.to_bits(), "sind({x})");
        }
        // Of any size a double can hold, where 90 divides it: 90 * 2^j is a multiple of
        // 90 whatever j, 2^j mod 360 is 8, 16, 32, ... (so not a multiple of 90 itself).
        for j in 0..=960 {
            let x = 90.0 * dd::pow2(j);
            let (s, c) = (sind(x), cosd(x));
            if x < TWO52 {
                // Exactly representable multiples of 90: the quadrant is that of `90 2^j`.
                let k = (x / 90.0) as u64;
                let w = want[(k & 3) as usize];
                assert_eq!(
                    (s.to_bits(), c.to_bits()),
                    (w.0.to_bits(), w.1.to_bits()),
                    "{x}"
                );
            } else {
                // 90 2^j = 360 (2^(j-2)) is a multiple of 360 for j >= 2: sind 0, cosd 1.
                assert_eq!((s, c), (0.0, 1.0), "90 * 2^{j}");
            }
        }
        // 30 degrees is exactly half.
        for (x, s, c) in [
            (30.0, 0.5, 3f64.sqrt() / 2.0),
            (150.0, 0.5, -(3f64.sqrt() / 2.0)),
            (210.0, -0.5, -(3f64.sqrt() / 2.0)),
            (330.0, -0.5, 3f64.sqrt() / 2.0),
        ] {
            assert_eq!(sind(x), s, "sind({x})");
            assert!((cosd(x) - c).abs() < 1.2e-16, "cosd({x})");
        }
        assert_eq!(cosd(60.0), 0.5);
        assert_eq!(cosd(120.0), -0.5);
        assert_eq!(sind(-30.0), -0.5);
    }

    #[test]
    fn specials_and_symmetry() {
        for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(sind(x).is_nan() && cosd(x).is_nan());
            let (s, c) = sincosd(x);
            assert!(s.is_nan() && c.is_nan());
        }
        assert_eq!(sind(-0.0).to_bits(), (-0.0_f64).to_bits());
        assert_eq!(sind(0.0).to_bits(), 0.0_f64.to_bits());
        assert_eq!(cosd(-0.0), 1.0);
        let mut r = Rng::new(0x0D0E_6EE5);
        for _ in 0..2000 {
            let x = log_uniform(&mut r, -30.0, 40.0);
            assert_eq!(sind(-x).to_bits(), (-sind(x)).to_bits());
            assert_eq!(cosd(-x).to_bits(), cosd(x).to_bits());
            let (s, c) = sincosd(x);
            assert_eq!(
                (s.to_bits(), c.to_bits()),
                (sind(x).to_bits(), cosd(x).to_bits())
            );
        }
    }

    /// `a = 90 n + r` exactly, `|r| <= 45`, for the reductions of both ranges.
    #[test]
    fn reduction_is_exact() {
        let mut rng = Rng::new(0x9090);
        for i in 0..20_000_u64 {
            let a = match i % 3 {
                0 => uniform(&mut rng, 0.0, 1000.0),
                1 => log_uniform(&mut rng, -10.0, 52.0).abs(),
                _ => (rng.next_u64() >> 11) as f64 * dd::pow2((rng.next_u64() % 40) as i32),
            };
            let (n, r) = reduce(a);
            assert!(r.abs() <= 45.0, "{a:e}: {r}");
            if a < TWO52 {
                // 90 k is exact; r + 90 k reproduces a with no rounding if r was exact.
                let k = (a - r) / 90.0;
                assert_eq!(k, k.round(), "{a:e}");
                assert_eq!(k as i64 & 3, i64::from(n), "{a:e}");
                assert_eq!(r + 90.0 * k, a, "{a:e}");
            } else {
                // An integer: its residue mod 360 is (90 n + r) mod 360, to the integer.
                let (m, e) = (
                    a.to_bits() & 0x000f_ffff_ffff_ffff | 1 << 52,
                    (a.to_bits() >> 52) as i32 - 1075,
                );
                let mut res = u128::from(m) % 360;
                for _ in 0..e {
                    res = res * 2 % 360;
                }
                assert_eq!(
                    (90 * i128::from(n) + r as i128).rem_euclid(360) as u128,
                    res,
                    "{a:e}"
                );
            }
        }
    }

    /// The fast kernel, the double-double kernel and the multi-precision phase give the same
    /// bits, on every kind of argument; the accurate phase alone against the dispatcher, and
    /// against the functions with their fast paths.
    #[test]
    fn the_three_phases_agree() {
        let mut rng = Rng::new(0xDE63_EE50);
        for i in 0..count(6000) {
            let x = match i % 4 {
                0 => uniform(&mut rng, -720.0, 720.0),
                1 => log_uniform(&mut rng, -1074.0, 1023.0),
                // near multiples of 45 degrees, where y or its complement is small
                2 => {
                    let k = (rng.next_u64() % 4000) as f64 - 2000.0;
                    f64::from_bits(
                        (45.0 * k)
                            .to_bits()
                            .wrapping_add(rng.next_u64() % 9)
                            .wrapping_sub(4),
                    )
                }
                _ => log_uniform(&mut rng, 0.0, 1023.0),
            };
            if !x.is_finite() || x == 0.0 {
                continue;
            }
            let (n, r) = reduce(x.abs());
            if r == 0.0 {
                continue;
            }
            for quarters in [0, 1] {
                let want = sin_quadrant_deg(n, r, quarters);
                let q = (n + quarters) & 3;
                let got = quadrant(q, r);
                assert_eq!(
                    got.to_bits(),
                    want.to_bits(),
                    "x = {x:e}, quarters {quarters}"
                );
                let whole = if quarters == 0 {
                    sind(x.abs())
                } else {
                    cosd(x)
                };
                assert_eq!(
                    whole.to_bits(),
                    want.to_bits(),
                    "whole, x = {x:e}, quarters {quarters}"
                );
                let least = if q & 1 == 0 { TINY } else { COS_ONE };
                if r.abs() >= least {
                    let s = slow(q, r, radians(r));
                    assert_eq!(
                        s.to_bits(),
                        want.to_bits(),
                        "slow, x = {x:e}, quarters {quarters}"
                    );
                }
            }
        }
    }
}
