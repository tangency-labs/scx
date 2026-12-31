// Written for solidcorex. Apache-2.0.
//! solidcorex's own elementary functions, correctly rounded, with the same bits on every
//! platform ([`fmath`]), and the error-free transformations they stand on ([`eft`]).
//!
//! The functions are also at the crate's root: `scx_fmath::sin(x)` is
//! `scx_fmath::fmath::sin(x)`.
//!
//! Depends on nothing in the workspace and nothing outside the standard library.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod eft;
pub mod fmath;

pub use fmath::{
    acos, acosh, asin, asinh, atan, atan2, atanh, cbrt, cos, cosd, cosh, erfc, exp, exp_m1, exp2,
    hypot, ln, ln_1p, ln_gamma, log, log2, log10, powf, powi, sin, sin_cos, sin_cos_terms, sincosd,
    sind, sinh, sinh_cosh, tan, tanh,
};

/// What `scx-num` alone needs of the inside of [`fmath`]: the double-double steps of its exact
/// sums and wide numbers, and the unit vector of two components. Not for other crates: it may
/// change or go without notice.
#[doc(hidden)]
pub mod internal {
    pub use crate::fmath::dd::{add, div, exponent, mul, round_scaled, scale, sqrt};

    /// `(x, y) / sqrt(x^2 + y^2)` with each component correctly rounded, for finite `x` and `y`
    /// not both zero.
    #[inline]
    #[must_use]
    pub fn unit2(x: f64, y: f64) -> (f64, f64) {
        crate::fmath::unit2(x, y)
    }
}
