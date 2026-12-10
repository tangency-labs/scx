// Written for solidcorex. Apache-2.0.
//! Confluent interpolation ([`Confluent`]): the pin's `cad_nurbs::spline_space` tests for
//! `Interpolant::new` and `Interpolant::lowest`, SolidCraft's `spline_space` tests that reach
//! `lowest`, and checks against independent truths: every condition is met where it is asked,
//! a polynomial the space contains comes back exactly, and the degree is the lowest.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use scx_num::fmath;
use scx_nurbs::fit::{Cond, Confluent, FitError, Spline};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-10
}

fn curve<const N: usize>(s: Spline<N>) -> NurbsCurve<N> {
    s.into_curve().unwrap()
}

/// The `der`-th derivative of the first coordinate at `t`.
fn at<const N: usize>(c: &NurbsCurve<N>, t: f64, der: usize) -> f64 {
    c.derivs::<4>(t, Approach::Above).unwrap()[der][0]
}

fn cond(t: f64, der: usize) -> Cond {
    Cond { t, der }
}

/// The pin's `confluent_cubic_fit_matches_independently_derived_hermite_controls`: the
/// conditions in any order; `f(t) = 2 + 3t - 4t^2 + 5t^3` has `f(0) = 2`, `f'(0) = 3`,
/// `f(1) = 6`, `f'(1) = 10`, and Bezier controls `2, 3, 8/3, 6` (derived by hand: `P1 = P0 +
/// f'(0)/3`, `P2 = P3 - f'(1)/3`). Four coordinates carried at once (the pin's data).
#[test]
fn confluent_cubic_fit_matches_independently_derived_hermite_controls() {
    let number = |x: f64| [x, 2.0 * x, -x, 1.0];
    let conds = vec![cond(1.0, 1), cond(0.0, 0), cond(1.0, 0), cond(0.0, 1)];
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let it = Confluent::new(knots, conds).unwrap();
    let fit = it
        .fit(&[number(10.0), number(2.0), number(6.0), number(3.0)])
        .unwrap();
    for (got, want) in fit.points().iter().zip([2.0, 3.0, 8.0 / 3.0, 6.0]) {
        assert!((got[0] - want).abs() < 1e-12);
    }
    let c = curve(fit);
    for t in [0.0, 0.125, 0.5, 0.875, 1.0] {
        let p = c.point(t, Approach::Above).unwrap();
        let f = 2.0 + 3.0 * t - 4.0 * t * t + 5.0 * t * t * t;
        assert!((p[0] - f).abs() < 1e-12);
        assert!((p[1] - 2.0 * f).abs() < 1e-12);
        assert!((p[2] + f).abs() < 1e-12);
    }
}

/// SolidCraft's `interpolation_meets_values_and_derivatives`: the value, slope and second
/// derivative at 0 and the value at 2 give back the cubic they come from; two values give
/// the line; one value is held constant (a zero datum for its slope).
#[test]
fn interpolation_meets_values_and_derivatives() {
    let f = |t: f64| 1.0 + 2.0 * t - 3.0 * t * t + 0.5 * t * t * t;
    let df = |t: f64| 2.0 - 6.0 * t + 1.5 * t * t;
    let d2f = |t: f64| -6.0 + 3.0 * t;
    let conds = [cond(0.0, 0), cond(0.0, 1), cond(0.0, 2), cond(2.0, 0)];
    let it = Confluent::lowest(&conds, 0.0, 2.0).unwrap();
    assert_eq!(it.knot_vector().degree(), 3);
    let c = curve(
        it.fit(&[[f(0.0)], [df(0.0)], [d2f(0.0)], [f(2.0)]])
            .unwrap(),
    );
    for k in 0..=10 {
        let t = k as f64 * 0.2;
        assert!(close(c.point(t, Approach::Above).unwrap()[0], f(t)), "{t}");
    }
    let line = Confluent::lowest(&[cond(0.0, 0), cond(1.0, 0)], 0.0, 1.0).unwrap();
    assert_eq!(line.knot_vector().degree(), 1);
    let c = curve(line.fit(&[[2.0], [5.0]]).unwrap());
    assert!(close(c.point(0.25, Approach::Above).unwrap()[0], 2.75));
    let constant = Confluent::lowest(&[cond(0.3, 0)], 0.0, 1.0).unwrap();
    assert_eq!(constant.conds(), &[cond(0.3, 0), cond(0.3, 1)]);
    let c = curve(constant.fit(&[[4.0], [0.0]]).unwrap());
    assert!(close(c.point(0.9, Approach::Above).unwrap()[0], 4.0));
}

/// SolidCraft's `spline_interpolation_with_end_derivatives`: nine samples of `sin 2t` and its
/// slopes at both ends, a cubic spline with averaged knots; values and slopes exact, the
/// function itself close between the samples.
#[test]
fn spline_interpolation_with_end_derivatives() {
    let f = |t: f64| fmath::sin(2.0 * t);
    let df = |t: f64| 2.0 * fmath::cos(2.0 * t);
    let ts: Vec<f64> = (0..=8).map(|k| k as f64 / 8.0).collect();
    let mut conds: Vec<Cond> = ts.iter().map(|&t| cond(t, 0)).collect();
    conds.push(cond(0.0, 1));
    conds.push(cond(1.0, 1));
    let it = Confluent::lowest(&conds, 0.0, 1.0).unwrap();
    assert_eq!(it.knot_vector().degree(), 3);
    let mut data: Vec<[f64; 1]> = ts.iter().map(|&t| [f(t)]).collect();
    data.push([df(0.0)]);
    data.push([df(1.0)]);
    let c = curve(it.fit(&data).unwrap());
    for &t in &ts {
        assert!(close(at(&c, t, 0), f(t)));
    }
    assert!(close(at(&c, 0.0, 1), df(0.0)));
    assert!(close(at(&c, 1.0, 1), df(1.0)));
    assert!((at(&c, 0.53, 0) - f(0.53)).abs() < 1e-4);
}

/// Independent truth for the spline case: a cubic lies in every cubic space, so any set of
/// conditions that determines a spline gives it back exactly, whatever their order and
/// however many share a parameter; each condition is then met at its own parameter.
#[test]
fn a_cubic_comes_back_from_mixed_conditions_in_any_order() {
    let f = |t: f64| -0.5 + 1.25 * t + 0.75 * t * t - 2.0 * t * t * t;
    let d = |t: f64, der: usize| match der {
        0 => f(t),
        1 => 1.25 + 1.5 * t - 6.0 * t * t,
        2 => 1.5 - 12.0 * t,
        _ => -12.0,
    };
    let conds = [
        cond(0.7, 0),
        cond(-1.0, 1),
        cond(0.2, 0),
        cond(-1.0, 0),
        cond(0.2, 1),
        cond(2.0, 0),
        cond(-0.4, 0),
        cond(2.0, 2),
        cond(1.3, 0),
        cond(0.2, 2),
    ];
    let it = Confluent::lowest(&conds, -1.0, 2.0).unwrap();
    assert_eq!(it.knot_vector().point_count(), conds.len());
    // The second coordinate is the constant 3: its derivatives are zero.
    let data: Vec<[f64; 2]> = conds
        .iter()
        .map(|c| [d(c.t, c.der), if c.der == 0 { 3.0 } else { 0.0 }])
        .collect();
    let c = curve(it.fit(&data).unwrap());
    for c0 in conds {
        assert!(
            (at(&c, c0.t, c0.der) - d(c0.t, c0.der)).abs() < 1e-9,
            "{c0:?}"
        );
    }
    for k in 0..=30 {
        let t = -1.0 + k as f64 * 0.1;
        let p = c.point(t, Approach::Above).unwrap();
        assert!((p[0] - f(t)).abs() < 1e-10, "{t}");
        assert!((p[1] - 3.0).abs() < 1e-12, "{t}");
    }
}

/// The lowest degree: `k` conditions up to four take one piece of degree `k - 1` (the
/// polynomial through them, met exactly: here `t^(k-1)` from its own derivatives), and more
/// take a cubic spline with `k` control points; a lone value takes degree one.
#[test]
fn the_degree_is_the_lowest_that_meets_the_conditions() {
    for k in 2..=4_usize {
        // The derivatives 0..k-1 of t^(k-1) at 0.5.
        let p = (k - 1) as i32;
        let conds: Vec<Cond> = (0..k).map(|der| cond(0.5, der)).collect();
        let it = Confluent::lowest(&conds, 0.0, 1.0).unwrap();
        assert_eq!(it.knot_vector().degree(), k - 1);
        assert_eq!(it.knot_vector().knots().len(), 2 * k);
        let mono = |t: f64, der: usize| {
            let fall: f64 = (0..der).map(|i| f64::from(p - i as i32)).product();
            fall * fmath::powi(t, p - der as i32)
        };
        let data: Vec<[f64; 1]> = (0..k).map(|der| [mono(0.5, der)]).collect();
        let c = curve(it.fit(&data).unwrap());
        for t in [0.0, 0.3, 1.0] {
            assert!(close(at(&c, t, 0), mono(t, 0)), "k {k} t {t}");
        }
    }
    let five: Vec<Cond> = (0..5).map(|i| cond(i as f64 / 4.0, 0)).collect();
    let it = Confluent::lowest(&five, 0.0, 1.0).unwrap();
    assert_eq!(it.knot_vector().degree(), 3);
    assert_eq!(it.knot_vector().point_count(), 5);
    // eq. 9.8 on the sorted sequence: one interior knot, the mean of t1..t3.
    assert_eq!(it.knot_vector().knots()[4], (0.25 + 0.5 + 0.75) / 3.0);
    assert_eq!(
        Confluent::lowest(&[cond(0.0, 0)], 0.0, 1.0)
            .unwrap()
            .knot_vector()
            .degree(),
        1
    );
}

/// Refusals, the pin's and SolidCraft's hostile cases included: repeated conditions, a
/// parameter outside the interval or not finite, four conditions at one inner parameter
/// (averaged knots meet), a derivative above the degree, no condition, unclamped knots, a
/// count of knots or data other than the conditions', data not finite.
#[test]
fn hostile_conditions_are_refused() {
    let cubic = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    assert!(matches!(
        Confluent::new(cubic(), vec![cond(0.5, 0); 4]),
        Err(FitError::Singular { .. })
    ));
    assert!(matches!(
        Confluent::lowest(&vec![cond(0.5, 0); 2049], 0.0, 1.0),
        Err(FitError::Crowded { .. })
    ));
    assert!(matches!(
        Confluent::lowest(&[cond(2.0, 0)], 0.0, 1.0),
        Err(FitError::Condition { index: 0 })
    ));
    assert!(matches!(
        Confluent::lowest(&[cond(0.0, 0), cond(f64::NAN, 0)], 0.0, 1.0),
        Err(FitError::Condition { index: 1 })
    ));
    let crowded: Vec<Cond> = [cond(0.0, 0), cond(1.0, 0)]
        .into_iter()
        .chain((0..4).map(|der| cond(0.5, der)))
        .collect();
    assert!(matches!(
        Confluent::lowest(&crowded, 0.0, 1.0),
        Err(FitError::Crowded { at }) if at == 0.5
    ));
    assert!(matches!(
        Confluent::lowest(&[cond(0.0, 0), cond(1.0, 2)], 0.0, 1.0),
        Err(FitError::Singular { .. })
    ));
    assert!(matches!(
        Confluent::lowest(&[], 0.0, 1.0),
        Err(FitError::TooFewPoints { count: 0, .. })
    ));
    assert!(matches!(
        Confluent::lowest(&[cond(0.0, 0), cond(0.0, 1)], 0.0, 0.0),
        Err(FitError::Nurbs(_))
    ));
    let unclamped = KnotVector::new(1, vec![0.0, 0.5, 1.0, 1.5]).unwrap();
    assert!(matches!(
        Confluent::new(unclamped, vec![cond(0.6, 0), cond(1.0, 0)]),
        Err(FitError::Unclamped)
    ));
    assert!(matches!(
        Confluent::new(cubic(), vec![cond(0.0, 0), cond(1.0, 0)]),
        Err(FitError::KnotCount {
            points: 4,
            expected: 2
        })
    ));
    assert!(matches!(
        Confluent::new(
            cubic(),
            vec![cond(0.0, 0), cond(0.0, 1), cond(1.0, 0), cond(1.5, 0)]
        ),
        Err(FitError::Condition { index: 3 })
    ));
    let line = Confluent::lowest(&[cond(0.0, 0), cond(1.0, 0)], 0.0, 1.0).unwrap();
    assert!(matches!(
        line.fit(&[[1.0]; 3]),
        Err(FitError::ParameterCount {
            count: 2,
            points: 3
        })
    ));
    assert!(matches!(
        line.fit(&[[1.0], [f64::INFINITY]]),
        Err(FitError::NotFinite { index: 1 })
    ));
}
