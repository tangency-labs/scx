// Written for solidcorex. Apache-2.0.
//! The Gauss-Legendre rules of `scx_num::consts` and `scx_num::quadrature` against the Legendre
//! polynomials in double-double arithmetic (`scx_testkit::dd`): no number is taken from a table.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::expect_used,
    clippy::panic
)]

use scx_num::consts::{
    GAUSS_LEGENDRE_2, GAUSS_LEGENDRE_3, GAUSS_LEGENDRE_4, GAUSS_LEGENDRE_5, GAUSS_LEGENDRE_6,
    GAUSS_LEGENDRE_8, GAUSS_LEGENDRE_10,
};
use scx_num::fmath;
use scx_num::quadrature::{gauss_legendre, on_unit};
use scx_testkit::dd::Dd;

const TABLES: [&[(f64, f64)]; 7] = [
    &GAUSS_LEGENDRE_2,
    &GAUSS_LEGENDRE_3,
    &GAUSS_LEGENDRE_4,
    &GAUSS_LEGENDRE_5,
    &GAUSS_LEGENDRE_6,
    &GAUSS_LEGENDRE_8,
    &GAUSS_LEGENDRE_10,
];

/// Legendre's `P_n(x)` and its derivative, for `n` of one or more.
fn legendre(n: usize, x: Dd) -> (Dd, Dd) {
    let one = Dd::new(1.0);
    let (mut before, mut value) = (one, x);
    for k in 2..=n {
        let k = k as f64;
        let next = (x * value * (2.0 * k - 1.0) - before * (k - 1.0)) / k;
        (before, value) = (value, next);
    }
    (
        value,
        (x * value - before) * (n as f64) / (x * x - Dd::new(1.0)),
    )
}

/// The exact node beside `x`, to some `1e-30`, and its weight.
fn exact(n: usize, x: f64) -> (Dd, Dd) {
    let mut root = Dd::new(x);
    for _ in 0..3 {
        let (value, slope) = legendre(n, root);
        root = root - value / slope;
    }
    let (_, slope) = legendre(n, root);
    let weight = Dd::new(2.0) / ((Dd::new(1.0) - root * root) * slope * slope);
    (root, weight)
}

/// Whether no `f64` is nearer to `truth` than `x`.
fn is_nearest(x: f64, truth: Dd) -> bool {
    let off = |x: f64| (Dd::new(x) - truth).abs().to_f64();
    off(x) < off(x.next_up()) && off(x) < off(x.next_down())
}

fn sum(rule: &[(f64, f64)], f: impl Fn(f64) -> f64) -> f64 {
    rule.iter().map(|&(x, w)| w * f(x)).sum()
}

/// The integral of `x^degree` over `[-1, 1]`.
fn power(degree: usize) -> f64 {
    if degree.is_multiple_of(2) {
        2.0 / (degree + 1) as f64
    } else {
        0.0
    }
}

#[test]
fn each_number_of_a_table_is_the_nearest_double() {
    for table in TABLES {
        let n = table.len();
        for &(x, w) in table {
            let (root, weight) = exact(n, x);
            assert!(is_nearest(x, root), "{n} points, node {x}: {root:?}");
            assert!(is_nearest(w, weight), "{n} points, weight {w}: {weight:?}");
        }
        assert!(table.windows(2).all(|pair| pair[0].0 < pair[1].0), "{n}");
        for (&(x, w), &(y, v)) in table.iter().zip(table.iter().rev()) {
            assert!(x == -y && w == v, "{n} points: {x} and {y}");
        }
    }
}

#[test]
fn a_table_is_exact_up_to_its_degree_and_no_further() {
    for table in TABLES {
        let n = table.len();
        for degree in 0..2 * n {
            let got = sum(table, |x| fmath::powi(x, degree as i32));
            assert!((got - power(degree)).abs() < 1e-15, "{n}, {degree}: {got}");
        }
        let past = sum(table, |x| fmath::powi(x, 2 * n as i32));
        assert!((past - power(2 * n)).abs() > 1e-7, "{n}: {past}");
    }
}

/// On `[0, 1]` the nodes keep their order and lie within `2^-53` of the exact ones, and each
/// weight is half the table's.
#[test]
fn a_rule_moved_to_the_unit_interval_is_the_rule_there() {
    fn check<const N: usize>(table: [(f64, f64); N]) {
        let moved = on_unit(table);
        for (&(x, w), &(u, v)) in table.iter().zip(&moved) {
            let truth = (exact(N, x).0 + Dd::new(1.0)) * 0.5;
            let off = (Dd::new(u) - truth).abs().to_f64();
            assert!(off <= 0.5 * f64::EPSILON, "{N} points, {u}: {off:e}");
            assert_eq!(v, 0.5 * w);
        }
        for degree in 0..2 * N {
            let got = sum(&moved, |x| fmath::powi(x, degree as i32));
            let want = 1.0 / (degree + 1) as f64;
            assert!((got - want).abs() < 1e-15, "{N}, {degree}: {got}");
        }
    }
    check(GAUSS_LEGENDRE_2);
    check(GAUSS_LEGENDRE_3);
    check(GAUSS_LEGENDRE_4);
    check(GAUSS_LEGENDRE_5);
    check(GAUSS_LEGENDRE_6);
    check(GAUSS_LEGENDRE_8);
    check(GAUSS_LEGENDRE_10);
}

#[test]
fn a_rule_of_any_number_of_points_is_near_the_exact_one() {
    assert!(gauss_legendre(0).is_empty());
    assert_eq!(gauss_legendre(1), [(0.0, 2.0)]);
    for n in 1..=64 {
        let rule = gauss_legendre(n);
        assert_eq!(rule.len(), n);
        assert!(rule.windows(2).all(|pair| pair[0].0 < pair[1].0), "{n}");
        for &(x, w) in &rule {
            let (root, weight) = exact(n, x);
            let off = (Dd::new(x) - root).abs().to_f64();
            assert!(off <= f64::EPSILON, "{n} points, node {x}: {off:e}");
            let off = ((Dd::new(w) - weight) / weight).abs().to_f64();
            assert!(off < 1e-12, "{n} points, weight {w}: {off:e}");
        }
        for degree in 0..2 * n {
            let got = sum(&rule, |x| fmath::powi(x, degree as i32));
            assert!((got - power(degree)).abs() < 1e-14, "{n}, {degree}: {got}");
        }
    }
}
