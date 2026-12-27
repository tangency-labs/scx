// Written for solidcorex. Apache-2.0.
//! The transcendental functions, in plain `f64` arithmetic, so a result has the same bits
//! on every platform (`docs/01-architecture.md` §8.3, `docs/07-conventions.md` §7 rule 9).
//! The platform's libm (behind `f64::sin`, `f64::powi` and the rest) differs between
//! systems and versions; nothing in solidcorex calls it, and `clippy.toml` bans it.
//!
//! Every function reduces its argument exactly or in double-double, evaluates a short
//! polynomial against a table in double-double (through [`crate::eft`], whose fused
//! multiply-add is correctly rounded everywhere), and rounds once at the end. Only `+`,
//! `-`, `*`, `/`, `sqrt` and the error-free transformations are used, all of them
//! correctly rounded by IEEE 754, so the bits do not depend on the platform.
//!
//! Every function is correctly rounded (round to nearest, ties to even; for `erfc` and
//! `ln_gamma` at every input known, by a search and not by a proof, see Accuracy), by Ziv's
//! strategy: the double-double result carries a proven error bound, and a rounding test
//! (`dd::round_or` and its scaled forms) keeps it only when every value within the bound
//! rounds to the same double. Otherwise a slower path decides: for `sin`, `cos`, `tan` and
//! the inverse trigonometric functions first a tighter double-double, then
//! multi-precision evaluation (`accurate`, on `big`'s fixed-point numbers, again with a
//! bound and a test, at rising precision), which also detects the exact results and
//! the halfway points (`powf`, `powi`) and rounds those exactly. On the
//! inputs below the multi-precision path ran for under 0.04% of calls, the tighter
//! double-double for under 2%.
//! `cos`, `asin`, `acos`, `atan` and `atan2` keep a plain-double fast path ahead of the
//! double-double, tested the same way. `docs/research/70-fmath-correct-rounding.md` holds the design
//! and each bound's proof.
//! `cbrt` and `hypot` have one fast root. After it, an exact search (`exact_root`) decides.
//!
//! Depends on nothing in the crate but [`crate::eft`], so the two can move to a crate of
//! their own.
//!
//! # Accuracy
//!
//! Every function was correctly rounded (round to nearest, ties to even) on every random
//! input tried: 5,000 per function (4,997 for `sin` and 4,999 for `tan`, whose other inputs
//! were infinite), log-uniform over the whole domain and dense near the hard places
//! (arguments near multiples of `pi/2`, near 1 for the logarithms, near `±1` for `asin`,
//! subnormals), against Python's `decimal` at 90 digits. MEASURED 2026-11-27, off the
//! repository; the largest error found, in ulps of the true value:
//!
//! | function | max ulp | | function | max ulp | | function | max ulp |
//! |---|---|---|---|---|---|---|---|
//! | `exp` | 0.4998 | | `exp2` | 0.5000 | | `ln` | 0.5000 |
//! | `log2` | 0.4996 | | `log10` | 0.4999 | | `sin` | 0.4999 |
//! | `cos` | 0.5000 | | `tan` | 0.5000 | | `asin` | 0.4999 |
//! | `acos` | 0.4997 | | `atan` | 0.4998 | | `atan2` | 0.4998 |
//! | `sinh` | 0.5000 | | `cosh` | 0.4999 | | `tanh` | 0.5000 |
//! | `cbrt` | 0.4997 | | `hypot` | 0.4999 | | `powf` | 0.4999 |
//! | `powi` | 0.4999 | |  |  | |  |  |
//!
//! At CORE-MATH's worst cases (`tests/fmath_worst.rs`, the 1,000 inputs per function whose
//! true values lie closest to a halfway point) every function is
//! correctly rounded; before the rounding tests 3,174 of those 18,000 results were the
//! neighbour of the correct one, and `powf` misrounded exact halfway points
//! (`powf(1781, 5)`).
//!
//! `exp_m1`, `ln_1p`, `log`, `asinh`, `acosh` and `atanh` came later (PF5073), built and tested
//! the same way; they are not in these tables. Nor are `erfc` and `ln_gamma` (issue 522), whose
//! promise rests on one thing more. Of the others it is proved that no result lies halfway
//! between two doubles, or such results are decided exactly. For these two no theorem known to
//! us says so: that the accurate phase always reaches a decision rests on CORE-MATH's search for
//! the nearest cases. For `erfc` that is `2^-113` of the value away, where the phase resolves
//! `2^-439`; for `ln_gamma` `2^-118`, where it resolves `2^-463` of `max(|v|, 1)`. Each result
//! it decides is proved by its own rounding test. An input nearer than that, if there is one,
//! still ends after the 512 bits, with one of the two doubles beside its true value.
//!
//! `tests/fmath_worst.rs` keeps that, pinning each function's misround count at 0, and
//! `tests/fmath.rs` holds random inputs and a table of hard
//! cases against references computed in double-double in the test itself, each within
//! 0.501 ulp, and the C99 special values bit for bit.
//!
//! # Speed
//!
//! MEASURED 2026-11-27, off the repository: nanoseconds per call (best of 7 passes over
//! 200,000 inputs drawn as above, one core pinned, `--release`, the default x86-64 target),
//! against `f64`'s functions (the platform's libm). Two back-to-back runs agreed within
//! 3%; runs hours apart moved every column together by up to 35% with the machine's load,
//! so read the ratio, not the nanoseconds.
//!
//! | function | fmath ns | std ns | ratio | | function | fmath ns | std ns | ratio |
//! |---|---|---|---|---|---|---|---|---|
//! | `exp` | 12.8 | 5.3 | 2.41 | | `exp2` | 11.7 | 4.3 | 2.73 |
//! | `ln` | 17.8 | 5.6 | 3.20 | | `log2` | 20.0 | 5.4 | 3.72 |
//! | `log10` | 20.4 | 7.8 | 2.60 | | `sin` | 34.8 | 20.0 | 1.74 |
//! | `cos` | 34.8 | 20.2 | 1.72 | | `tan` | 37.9 | 21.9 | 1.73 |
//! | `sin_cos` | 35.5 | 24.2 | 1.47 | | `asin` | 30.2 | 10.1 | 2.99 |
//! | `acos` | 34.1 | 10.1 | 3.38 | | `atan` | 17.9 | 11.1 | 1.61 |
//! | `atan2` | 28.6 | 18.5 | 1.55 | | `sinh` | 17.9 | 13.7 | 1.31 |
//! | `cosh` | 17.9 | 7.8 | 2.29 | | `tanh` | 20.5 | 13.3 | 1.53 |
//! | `cbrt` | 24.2 | 12.8 | 1.90 | | `hypot` | 13.0 | 12.1 | 1.07 |
//! | `powf` | 40.1 | 12.5 | 3.22 | | `powi` | 57.3 | 26.8 | 2.14 |
//!
//! The table predates the rounding tests. MEASURED 2026-11-27, off the repository, in
//! instructions per call (callgrind, the inputs above, fallbacks included), before the
//! tests and after: `exp` 165 to 170, `exp2` 158 to 162, `ln` 190 to 195, `log2` 208 to
//! 216, `log10` 214 to 226, `sin` 298 to 237, `cos` 238 to 239, `tan` 427 to 337,
//! `sin_cos` 397 to 356, `asin` 309 to 317, `acos` 278 to 270, `atan` 196 to 206, `atan2`
//! 294 to 305, `sinh` 215 to 238, `cosh` 199 to 216, `tanh` 224 to 244, `cbrt` 123 to
//! 114, `hypot` 188 to 179, `powf` 444 to 466, `powi` 351 to 368.
//!
//! `exp` has had a fast path of its own since. MEASURED 2026-12-26, off the repository, on a
//! Ryzen 9 3900X, one core pinned, 4,096 random inputs in `[-10, 10]`, before and after:
//! independent calls 18.7 to 11.8 ns and dependent calls 32.4 to 17.7 ns on the default x86-64
//! target, 27.1 to 15.1 ns and 37.0 to 21.9 ns on `wasm32-wasip1`. No call takes more than
//! about 10 us on x86-64 and 33 us on wasm32 (research note 70, section 4.1).
//!
//! The default x86-64 target has no fused multiply-add instruction, so every
//! [`crate::eft::two_prod`] is a call to a library `fma`: on `x86_64-unknown-linux-gnu`,
//! `compiler_builtins`' own, which picks a hardware or software path at run time (each
//! correctly rounded, so the bits agree). Built with
//! `-C target-cpu=native` (which the workspace does not do) on a machine with one, fmath
//! is 30 to 40% faster (`sin` 21.8 ns, `ln` 11.3 ns, `powi` 35.2 ns) with the same bits.
//! Correct rounding is the reason for the cost; the speed that matters is the corpus's,
//! not one function's.
//!
//! Special values follow C99 Annex F (for example `atan2(±0, -0) = ±pi`,
//! `powf(-1, ±inf) = 1`, `hypot(inf, NaN) = inf`). Every NaN result is the one quiet NaN
//! [`f64::NAN`], whatever NaN came in.

mod accurate;
mod angle;
// Generated, as `tables`.
#[rustfmt::skip]
mod atan_table;
mod big;
pub(crate) mod dd;
mod degrees;
mod erf;
mod exact_root;
mod exp;
#[cfg(test)]
mod fast_check;
mod gamma;
mod hyper;
mod hyper_fast;
mod hyper_inverse;
mod inverse;
mod ln_table;
mod log;
mod pow;
mod root;
// Generated: one entry per line would bury the tables, so rustfmt leaves them alone.
#[rustfmt::skip]
mod tables;
mod trig;
mod wave;
#[rustfmt::skip]
mod wave_table;
mod whole_power;

/// `e^x`.
#[inline]
#[must_use]
pub fn exp(x: f64) -> f64 {
    exp::exp(x)
}

/// `e^x - 1`, accurate for small `x` too.
#[inline]
#[must_use]
pub fn exp_m1(x: f64) -> f64 {
    hyper_fast::exp_m1(x)
}

/// `2^x`.
#[inline]
#[must_use]
pub fn exp2(x: f64) -> f64 {
    exp::exp2(x)
}

/// The natural logarithm.
#[inline]
#[must_use]
pub fn ln(x: f64) -> f64 {
    log::ln(x)
}

/// `ln(1 + x)`, accurate for small `x` too.
#[inline]
#[must_use]
pub fn ln_1p(x: f64) -> f64 {
    log::ln_1p(x)
}

/// `erfc(x) = 1 - erf(x)`, the complementary error function: twice the area under
/// `e^(-t^2) / sqrt(pi)` past `x`. `erfc(z / sqrt(2)) / 2` is the part of a normal
/// distribution past `z` standard deviations. It keeps its relative accuracy where it is
/// tiny (`1 - erf(x)` in doubles is 0 from about 5.9 on); it is subnormal from about 26.543
/// and 0 from about 27.23.
///
/// Correctly rounded wherever the rounding test decides, which is every input known; if one
/// exists that it does not, the result is one of the two doubles beside the true value (see
/// the module's notes on accuracy).
#[inline]
#[must_use]
pub fn erfc(x: f64) -> f64 {
    erf::erfc(x)
}

/// `ln |Gamma(x)|`, the logarithm of the gamma function's magnitude, so
/// `ln_gamma(n + 1)` is `ln(n!)`. The sign of `Gamma(x)`, which is negative between -1 and 0,
/// -3 and -2 and so on, is not part of the result.
///
/// Infinite at the poles (zero and the negative integers), as C99's `lgamma`. Rounded as
/// [`erfc`] is. Below -1/2 every call takes the multi-precision path, some hundred times
/// slower.
#[inline]
#[must_use]
pub fn ln_gamma(x: f64) -> f64 {
    gamma::ln_gamma(x)
}

/// The logarithm of `x` to `base`, rounded once: a whole power of the base gives the whole
/// number (`log(1000, 10)` is 3, where `ln(1000) / ln(10)` in doubles is below it).
#[inline]
#[must_use]
pub fn log(x: f64, base: f64) -> f64 {
    log::log(x, base)
}

/// The base-2 logarithm.
#[inline]
#[must_use]
pub fn log2(x: f64) -> f64 {
    log::log2(x)
}

/// The base-10 logarithm.
#[inline]
#[must_use]
pub fn log10(x: f64) -> f64 {
    log::log10(x)
}

/// The sine, of any finite argument (reduced exactly).
#[inline]
#[must_use]
pub fn sin(x: f64) -> f64 {
    wave::sin(x)
}

/// The cosine, of any finite argument (reduced exactly).
#[inline]
#[must_use]
pub fn cos(x: f64) -> f64 {
    wave::cos(x)
}

/// `(sin x, cos x)`, sharing one reduction.
#[inline]
#[must_use]
pub fn sin_cos(x: f64) -> (f64, f64) {
    wave::sin_cos(x)
}

/// `(sin x, cos x)` of a finite `x`, each as three doubles whose exact sum is within `2^-150` of
/// it (and is it at zero): for a comparison that a double's rounding leaves open.
#[must_use]
pub fn sin_cos_terms(x: f64) -> ([f64; 3], [f64; 3]) {
    if x == 0.0 {
        return ([0.0; 3], [1.0, 0.0, 0.0]);
    }
    (
        accurate::sin_quadrant_terms(x, 0),
        accurate::sin_quadrant_terms(x, 1),
    )
}

/// The sine of an angle in degrees, exact at every multiple of 90 and correctly rounded
/// elsewhere (see the `degrees` module's notes).
#[inline]
#[must_use]
pub fn sind(x: f64) -> f64 {
    wave::sind(x)
}

/// The cosine of an angle in degrees, exact at every multiple of 90.
#[inline]
#[must_use]
pub fn cosd(x: f64) -> f64 {
    wave::cosd(x)
}

/// `(sind(x), cosd(x))`, sharing one reduction.
#[inline]
#[must_use]
pub fn sincosd(x: f64) -> (f64, f64) {
    wave::sincosd(x)
}

/// The tangent.
#[inline]
#[must_use]
pub fn tan(x: f64) -> f64 {
    wave::tan(x)
}

/// The arcsine, in `[-pi/2, pi/2]`; NaN outside `[-1, 1]`.
#[inline]
#[must_use]
pub fn asin(x: f64) -> f64 {
    angle::asin(x)
}

/// The arccosine, in `[0, pi]`; NaN outside `[-1, 1]`.
#[inline]
#[must_use]
pub fn acos(x: f64) -> f64 {
    angle::acos(x)
}

/// The arctangent, in `[-pi/2, pi/2]`.
#[inline]
#[must_use]
pub fn atan(x: f64) -> f64 {
    angle::atan(x)
}

/// The angle of the point `(x, y)`, in `[-pi, pi]`.
#[inline]
#[must_use]
pub fn atan2(y: f64, x: f64) -> f64 {
    angle::atan2(y, x)
}

/// The hyperbolic sine.
#[inline]
#[must_use]
pub fn sinh(x: f64) -> f64 {
    hyper_fast::sinh(x)
}

/// The hyperbolic cosine.
#[inline]
#[must_use]
pub fn cosh(x: f64) -> f64 {
    hyper_fast::cosh(x)
}

/// `(sinh(x), cosh(x))`, the bits of [`sinh`] and [`cosh`], for less than the cost of both.
#[inline]
#[must_use]
pub fn sinh_cosh(x: f64) -> (f64, f64) {
    hyper_fast::sinh_cosh(x)
}

/// The hyperbolic tangent.
#[inline]
#[must_use]
pub fn tanh(x: f64) -> f64 {
    hyper_fast::tanh(x)
}

/// The inverse hyperbolic sine.
#[inline]
#[must_use]
pub fn asinh(x: f64) -> f64 {
    hyper_inverse::asinh(x)
}

/// The inverse hyperbolic cosine (NaN below 1).
#[inline]
#[must_use]
pub fn acosh(x: f64) -> f64 {
    hyper_inverse::acosh(x)
}

/// The inverse hyperbolic tangent (NaN outside `[-1, 1]`).
#[inline]
#[must_use]
pub fn atanh(x: f64) -> f64 {
    hyper_inverse::atanh(x)
}

/// `sqrt(x^2 + y^2)`, without overflow or underflow on the way.
#[inline]
#[must_use]
pub fn hypot(x: f64, y: f64) -> f64 {
    root::hypot(x, y)
}

/// `(x, y) / sqrt(x^2 + y^2)` with each component correctly rounded, for finite `x` and `y`
/// not both zero (the core of [`Vec2::normalized`](crate::vector2d::Vec2::normalized)).
#[inline]
#[must_use]
pub(crate) fn unit2(x: f64, y: f64) -> (f64, f64) {
    root::unit2(x, y)
}

/// The cube root (negative for negative `x`).
#[inline]
#[must_use]
pub fn cbrt(x: f64) -> f64 {
    root::cbrt(x)
}

/// `x^n` for an integer `n`. Rounded once, not by repeated multiplication: for `n` other
/// than `0`, `±1` and `2` this differs from `f64::powi` in the last bit now and then.
#[inline]
#[must_use]
pub fn powi(x: f64, n: i32) -> f64 {
    whole_power::powi(x, n)
}

/// `x^y`.
#[inline]
#[must_use]
pub fn powf(x: f64, y: f64) -> f64 {
    pow::powf(x, y)
}
