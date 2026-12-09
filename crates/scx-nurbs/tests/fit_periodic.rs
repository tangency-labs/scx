// Written for solidcorex. Apache-2.0.
//! Periodic interpolation of a closed point loop ([`interpolate_periodic`]; the pin's
//! `cad_nurbs::interpolation::closed_curve`, #3184): its test
//! `a_closed_fit_continues_itself_across_its_seam`, ported, with refusals typed.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_nurbs::fit::{End, FitError, MAX_PERIODIC_POINTS, interpolate, interpolate_periodic};
use scx_nurbs::{Approach, NurbsCurve};

fn hypot(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

/// The point, first and second derivative of `c` at `t`.
fn jet(c: &NurbsCurve<2>, t: f64) -> [[f64; 2]; 3] {
    let side = if t <= c.domain().min() {
        Approach::Above
    } else {
        Approach::Below
    };
    c.derivs::<3>(t, side).unwrap()
}

/// Nine points round a unit circle at uneven parameters, closed at 1. The closed fit starts
/// and ends on the same control point and holds the first two derivatives equal at its two
/// ends as equations, so they differ only by the rounding of a solve of ten unknowns (held to
/// 1e-9 in the parameter's unit scaled back to [0, 1]), where the open fit of the same ten
/// points (the first repeated) leaves and returns at slopes more than 1e-3 apart. The same
/// points on parameters 4e8 times as long fit the same way. The pin's test, with the second
/// derivative read off the curve.
#[test]
fn a_closed_fit_continues_itself_across_its_seam() {
    let tau = std::f64::consts::TAU;
    let unit = [0.0, 0.09, 0.2, 0.33, 0.41, 0.55, 0.62, 0.78, 0.9, 1.0];
    let points: Vec<[f64; 2]> = unit[..9]
        .iter()
        .map(|t| [(tau * t).cos(), (tau * t).sin()])
        .collect();
    for scale in [1.0, 4e8] {
        let parameters = unit.map(|t| t * scale);
        let fit = interpolate_periodic(&points, &parameters, 3).unwrap();
        assert_eq!(fit.points().len(), 12);
        assert_eq!(fit.points()[0], points[0]);
        assert_eq!(fit.points()[11], points[0]);
        let curve = fit.into_curve().unwrap();
        for (t, p) in parameters.iter().zip(points.iter().chain([&points[0]])) {
            let at = jet(&curve, *t)[0];
            assert!(hypot(at, *p) < 1e-12, "{scale}, {t}: {at:?} not {p:?}");
        }
        let (start, end) = (jet(&curve, 0.0), jet(&curve, scale));
        for k in 1..3 {
            // derivative k, in the parameter's unit: scaled back to [0, 1]
            let gap = hypot(start[k], end[k]) * scale.powi(k as i32);
            assert!(
                gap < 1e-9,
                "{scale}: derivative {k}: {:?} at the start, {:?} at the end",
                start[k],
                end[k]
            );
        }
    }
    let mut repeated = points.clone();
    repeated.push(points[0]);
    let open = interpolate(&repeated, &unit, 3, &End::Point, &End::Point)
        .unwrap()
        .into_curve()
        .unwrap();
    let (a, b) = (jet(&open, 0.0)[1], jet(&open, 1.0)[1]);
    assert!(hypot(a, b) > 1e-3);
}

/// Degree 1 is the closed polygon itself; degree 5 continues four derivatives across the seam.
#[test]
fn degree_one_is_the_polygon_and_degree_five_runs_on() {
    let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let t = [0.0, 1.0, 2.0, 3.0, 4.0];
    let fit = interpolate_periodic(&square, &t, 1).unwrap();
    let mut closed = square.to_vec();
    closed.push(square[0]);
    for (q, p) in fit.points().iter().zip(&closed) {
        assert!(hypot(*q, *p) < 1e-15, "{q:?} {p:?}");
    }
    let tau = std::f64::consts::TAU;
    let points: Vec<[f64; 2]> = (0..12)
        .map(|i| {
            let a = tau * f64::from(i) / 12.0;
            [2.0 * a.cos(), a.sin()]
        })
        .collect();
    let t: Vec<f64> = (0..=12).map(f64::from).collect();
    let curve = interpolate_periodic(&points, &t, 5)
        .unwrap()
        .into_curve()
        .unwrap();
    let start = curve.derivs::<5>(0.0, Approach::Above).unwrap();
    let end = curve.derivs::<5>(12.0, Approach::Below).unwrap();
    for k in 0..5 {
        let size = start[k][0].abs().max(start[k][1].abs()).max(1.0);
        assert!(hypot(start[k], end[k]) < 1e-9 * size, "derivative {k}");
    }
}

/// Refused by name: an even degree, a missing closing parameter, too few or too many points,
/// a degree of 0, data that is not finite, parameters that do not increase.
#[test]
fn refusals_are_typed() {
    let unit = [0.0, 0.25, 0.5, 0.75, 1.0];
    let p = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]];
    assert_eq!(
        interpolate_periodic(&p, &unit, 2),
        Err(FitError::EvenDegree { degree: 2 })
    );
    assert_eq!(
        interpolate_periodic(&p, &unit, 0),
        Err(FitError::Degree { degree: 0 })
    );
    assert_eq!(
        interpolate_periodic(&p, &unit[..4], 3),
        Err(FitError::ParameterCount {
            count: 4,
            points: 5
        })
    );
    assert_eq!(
        interpolate_periodic(&p[..1], &[0.0, 1.0], 3),
        Err(FitError::TooFewPoints {
            count: 1,
            needed: 2
        })
    );
    let many = vec![[0.0, 0.0]; MAX_PERIODIC_POINTS + 1];
    let t: Vec<f64> = (0..=MAX_PERIODIC_POINTS + 1).map(|i| i as f64).collect();
    assert_eq!(
        interpolate_periodic(&many, &t, 3),
        Err(FitError::TooManyPoints {
            count: MAX_PERIODIC_POINTS + 1,
            most: MAX_PERIODIC_POINTS
        })
    );
    let mut bad = p;
    bad[2][1] = f64::NAN;
    assert_eq!(
        interpolate_periodic(&bad, &unit, 3),
        Err(FitError::NotFinite { index: 2 })
    );
    assert_eq!(
        interpolate_periodic(&p, &[0.0, 0.25, 0.25, 0.75, 1.0], 3),
        Err(FitError::ParametersNotIncreasing { index: 2 })
    );
}
