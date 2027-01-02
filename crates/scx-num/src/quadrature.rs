// Written for solidcorex. Apache-2.0.
//! Gauss-Legendre rules: the tables of [`crate::consts`] on `[0, 1]`, and a rule of any number of
//! points.
//!
//! A rule is a list of `(node, weight)` in ascending node order. On `[-1, 1]` the integral of `f`
//! over `[a, b]` is `h` times the sum of `weight f(m + h node)`, with `m = (a + b) / 2` and
//! `h = (b - a) / 2`; on `[0, 1]` it is `b - a` times the sum of `weight f(a + (b - a) node)`.

use crate::fmath;

/// `rule` moved from `[-1, 1]` to `[0, 1]`, in the same order. Each weight is half the one it
/// had, exactly, and each node within `2^-53` of the exact one where `rule`'s are the nearest
/// `f64`.
pub const fn on_unit<const N: usize>(mut rule: [(f64, f64); N]) -> [(f64, f64); N] {
    let mut rest: &mut [(f64, f64)] = &mut rule;
    while let Some(((node, weight), more)) = rest.split_first_mut() {
        *node = 0.5 + 0.5 * *node;
        *weight *= 0.5;
        rest = more;
    }
    rule
}

/// The nodes and weights of the `n`-point Gauss-Legendre rule on `[-1, 1]` (exact for polynomials
/// up to degree `2 n - 1`), each node a root of the Legendre polynomial by Newton's method from
/// its asymptotic guess. Empty for no points.
///
/// Up to 64 points the nodes are within `2^-52` of the exact ones and the weights within `1e-12`
/// of their size, most of them far nearer. Where a table of [`crate::consts`] has the order, that
/// is the nearest `f64` and costs nothing. The work grows with the square of `n`.
pub fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let count = n as f64;
    (0..n)
        .map(|i| {
            let mut x = -fmath::cos(core::f64::consts::PI * (i as f64 + 0.75) / (count + 0.5));
            let mut slope = 1.0;
            for _ in 0..100 {
                let (mut before, mut value) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    let next = ((2.0 * k - 1.0) * x * value - (k - 1.0) * before) / k;
                    (before, value) = (value, next);
                }
                slope = count * (x * value - before) / (x * x - 1.0);
                let step = value / slope;
                x -= step;
                if step.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * slope * slope))
        })
        .collect()
}
