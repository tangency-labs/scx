// Written for solidcorex. Apache-2.0.
//! The circle read-back of a rational quadratic NURBS curve (research 88, curve port slice 8;
//! the pin's `create_analytic_curve`), against exact circles. The pin has no unit tests of
//! it; these are new.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};
use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};

const TOL: f64 = 1e-9;

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// The nine-point rational quadratic circle of radius `r` about `o` in the plane z = o.z,
/// its y coordinates stretched by `sy` (1 for a circle) and its middle weights `w`.
fn rational(r: f64, o: [f64; 3], sy: f64, w: f64, reversed: bool) -> Curve {
    let k = KnotVector::new(
        2,
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
    )
    .unwrap();
    let c = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let sign = if reversed { -1.0 } else { 1.0 };
    let pts = c
        .iter()
        .map(|&(x, y)| [o[0] + r * x, o[1] + sign * sy * r * y, o[2]])
        .collect();
    let ws = (0..9).map(|i| if i % 2 == 0 { 1.0 } else { w }).collect();
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, Some(ws)).unwrap()))
}

fn circle(r: f64, o: [f64; 3]) -> Curve {
    rational(r, o, 1.0, FRAC_1_SQRT_2, false)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-9, "{a} is not {b}");
}

#[test]
fn a_whole_rational_circle_is_a_whole_turn() {
    let c = circle(2.0, [1.0, -3.0, 0.5]);
    let (arc, over) = c.as_arc(ext(0.0, 1.0), TOL).unwrap();
    close(arc.radius().mm(), 2.0);
    let o = arc.frame().origin();
    close(o.x, 1.0);
    close(o.y, -3.0);
    close(o.z, 0.5);
    close(over.min(), 0.0);
    close(over.max(), TAU);
    // the arc starts where the range does and runs the curve's way
    let q = arc.point(over.min() + 0.5 * PI);
    let want = c.point(0.25);
    assert!(q.distance(want) < 1e-9, "{q:?} {want:?}");
}

#[test]
fn a_part_is_its_arc() {
    let c = circle(1.0, [0.0, 0.0, 0.0]);
    // three eighths of the parameter is three of the four quarter spans' halves: 135 degrees
    // ends at (−1/√2, 1/√2); start from a span's middle too
    let (arc, over) = c.as_arc(ext(0.1, 0.375), TOL).unwrap();
    let start = arc.point(over.min());
    let end = arc.point(over.max());
    assert!(start.distance(c.point(0.1)) < 1e-9);
    assert!(end.distance(c.point(0.375)) < 1e-9);
    assert!(end.distance(Point3::new(-FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0)) < 1e-9);
    assert!(over.max() > 0.0 && over.max() < PI);
}

#[test]
fn a_clockwise_circle_turns_about_the_other_axis() {
    let c = rational(1.0, [0.0, 0.0, 0.0], 1.0, FRAC_1_SQRT_2, true);
    let (arc, over) = c.as_arc(ext(0.0, 0.5), TOL).unwrap();
    close(arc.frame().z().as_vec().z, -1.0);
    close(over.max(), PI);
    assert!(arc.point(0.5 * PI).distance(c.point(0.25)) < 1e-9);
}

#[test]
fn other_curves_are_not_arcs() {
    // an ellipse, a wrong middle weight, a line, a cubic
    let ellipse = rational(1.0, [0.0; 3], 2.0, FRAC_1_SQRT_2, false);
    assert!(ellipse.as_arc(ext(0.0, 1.0), TOL).is_none());
    let off = rational(1.0, [0.0; 3], 1.0, 0.9, false);
    assert!(off.as_arc(ext(0.0, 1.0), TOL).is_none());
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let cubic = NurbsCurve::new(
        k,
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 1.0, 0.0],
            [3.0, 0.0, 0.0],
        ],
        Some(vec![1.0; 4]),
    )
    .unwrap();
    assert!(
        Curve::Nurbs(Arc::new(cubic))
            .as_arc(ext(0.0, 1.0), TOL)
            .is_none()
    );
    // a range past the domain, and no tolerance
    let c = circle(1.0, [0.0; 3]);
    assert!(c.as_arc(ext(0.0, 1.5), TOL).is_none());
    assert!(c.as_arc(ext(0.0, 1.0), 0.0).is_none());
}

#[test]
fn an_exact_circle_is_proved_within_the_pins_scaled_zero() {
    // the pin's create_analytic_curve reads the arc within EFF_ZERO (1 + |C|∞)
    let c = circle(2.0, [1.0, -3.0, 0.5]);
    let probe = c.point(0.456_789);
    let scaled_zero = 1e-12 * (1.0 + probe.max_dimension());
    let (arc, over) = c.as_arc(ext(0.0, 1.0), scaled_zero).unwrap();
    close(arc.radius().mm(), 2.0);
    close(over.max(), TAU);
}

/// `as_arc_within` states the distance it proved (SD13): at most the tolerance and at least the
/// curve's sampled distance from the circle read. A
/// middle weight off the circle's moves the curve off it by a measured amount, which the bound
/// holds; asked within less than that, there is no arc.
#[test]
fn the_proved_distance_holds_the_curve() {
    let c = circle(2.0, [1.0, -3.0, 0.5]);
    let (_, _, h) = c.as_arc_within(ext(0.0, 1.0), TOL).unwrap();
    assert!((0.0..=TOL).contains(&h), "{h}");
    let off = rational(
        2.0,
        [1.0, -3.0, 0.5],
        1.0,
        FRAC_1_SQRT_2 * (1.0 + 1e-7),
        false,
    );
    let (arc, over, h) = off.as_arc_within(ext(0.0, 1.0), 1e-3).unwrap();
    assert!(h <= 1e-3);
    close(over.max(), TAU);
    let (o, r) = (arc.frame().origin(), arc.radius().mm());
    let far = (0..=400)
        .map(|i| {
            let p = off.point(f64::from(i) / 400.0);
            let d = p - o;
            let z = d.dot(arc.frame().z().as_vec());
            let rho = (d.length() * d.length() - z * z).sqrt();
            ((rho - r).powi(2) + z * z).sqrt()
        })
        .fold(0.0_f64, f64::max);
    assert!(far > 1e-8 && far <= h, "{far} {h}");
    assert!(off.as_arc_within(ext(0.0, 1.0), 0.5 * far).is_none());
}

/// A quarter circle run by the square of its parameter (degree 4, no speed at its start) runs
/// along the arc, which `as_arc_within` does not ask of it (row PF9133); the parabola of the same
/// points runs along none.
#[test]
fn an_arc_run_by_a_square_runs_along_the_arc() {
    let w = FRAC_1_SQRT_2;
    let along = |w: f64| {
        // `Q(u^2)` in Bernstein values of degree 4, `Q` by its homogeneous points `h`
        let h = [[2.0, 0.0, 1.0], [2.0 * w, 2.0 * w, w], [0.0, 2.0, 1.0]];
        let share = [
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0 / 3.0, 1.0 / 3.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        let at = share.map(|s| [0, 1, 2].map(|k| s[0] * h[0][k] + s[1] * h[1][k] + s[2] * h[2][k]));
        let points = at.map(|p| [p[0] / p[2], p[1] / p[2], 0.5]).to_vec();
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0];
        let knots = KnotVector::new(4, knots).unwrap();
        let n = NurbsCurve::new(knots, points, Some(at.map(|p| p[2]).to_vec())).unwrap();
        Curve::Nurbs(Arc::new(n))
    };
    let c = along(w);
    let (arc, over, h) = c.runs_along_arc(ext(0.0, 1.0), TOL).unwrap();
    assert!((0.0..=TOL).contains(&h), "{h}");
    close(arc.radius().mm(), 2.0);
    close(over.length(), 0.5 * PI);
    close((arc.point(over.min()) - c.point(0.0)).length(), 0.0);
    close((arc.point(over.max()) - c.point(1.0)).length(), 0.0);
    assert!(c.as_arc_within(ext(0.0, 1.0), TOL).is_none());
    assert!(along(1.0).runs_along_arc(ext(0.0, 1.0), TOL).is_none());
}
