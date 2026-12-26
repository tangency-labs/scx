// Written for solidcorex. Apache-2.0.
//! The pin's `support_plan.rs::a_spline_that_bows_between_the_samples_of_a_line_test_is_not_proved_a_line`
//! (SolidCraft `solidcore/crates/solidcore-blend/src/blend/fillet_executive/session/`, row
//! `PF5057`, batch D1) on [`Curve::line_within`], scx's one line test of a curve. The pin's
//! `proven_line` (which reads a B-spline's control points against its chord, within its
//! `CURVE_TOL` 1e-8) is the same test; its sampled `is_line` has no counterpart in scx.

#![allow(clippy::unwrap_used, clippy::float_cmp)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

/// The pin's `CURVE_TOL` in `support_plan.rs`.
const CURVE_TOL: f64 = 1.0e-8;

/// The quintic Bezier from (0, 0, 0) to (1, 0, 0) with `y = bow t (t - 1/2)^2 (t - 1)^2`.
fn quintic(bow: f64) -> Curve {
    let points = [0.0, 0.05, -0.05, 0.025, 0.0, 0.0]
        .iter()
        .zip([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        .map(|(y, x)| [x, bow * y, 0.0])
        .collect();
    let knots = KnotVector::new(
        5,
        vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
    )
    .unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// The bowed quintic is on its chord at both ends and the middle, with the chord's direction
/// at the middle and the ends (all a line test of three samples reads), and 0.0115 off it at
/// `t = 0.2`: it is not a line. The same control points flattened onto the chord, or within
/// the tolerance of it, are; 5e-8 off it is not.
#[test]
fn a_spline_that_bows_between_the_samples_of_a_line_test_is_not_proved_a_line() {
    let bowed = quintic(1.0);
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    for t in [0.0, 0.5, 1.0] {
        let p = bowed.point(t);
        assert!(p.y.abs() < 1e-15 && (p.x - t).abs() < 1e-15, "{t}: {p:?}");
    }
    let off = bowed.point(0.2);
    assert!(
        (off.x - 0.2).abs() < 1e-14 && (off.y - 0.2 * 0.09 * 0.64).abs() < 1e-14,
        "{off:?}"
    );
    assert_eq!(bowed.line_within(whole, CURVE_TOL), None);
    for bow in [0.0, 1.0e-7] {
        let (point, direction) = quintic(bow).line_within(whole, CURVE_TOL).unwrap();
        assert_eq!(point, Point3::new(0.0, 0.0, 0.0), "{bow}");
        assert_eq!(direction, Vec3::new(1.0, 0.0, 0.0), "{bow}");
    }
    assert_eq!(quintic(1.0e-6).line_within(whole, CURVE_TOL), None);
}

/// A quadratic over `[0, 1]` of weights 1, `w`, 1 whose control points are `p`.
fn weighted(p: [[f64; 3]; 3], w: f64) -> Curve {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(knots, p.to_vec(), Some(vec![1.0, w, 1.0])).unwrap();
    Curve::Nurbs(Arc::new(c))
}

/// Row PF7990: control points on the line `z = h`, `h = 2^38 + 2^-14`, whose stored middle
/// numerator `3 h` rounds up by `2^-14`. The curve's middle is the blend `1/4, 1/2, 1/4` of the
/// numerators over that of the weights, 2: `2^-16` off the line, 1.5e-5.
#[test]
fn a_curve_whose_stored_pole_rounds_off_the_line_is_not_on_it() {
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    let h = 274_877_906_944.0 + 1.0 / 16_384.0;
    let at = |h: f64, bow: f64| [[0.0, 0.0, h], [1.0, bow, h], [2.0, 0.0, h]];
    let c = weighted(at(h, 0.0), 3.0);
    let Curve::Nurbs(n) = &c else { unreachable!() };
    assert_eq!(
        n.weighted_points().unwrap()[1][2],
        3.0 * 274_877_906_944.0 + 1.0 / 4096.0
    );
    assert_eq!(c.line_within(whole, 1e-6), None);
    // the pole is `2^-14 / 3` off, 2.03e-5
    assert_eq!(c.line_within(whole, 2.03e-5), None);
    assert!(c.line_within(whole, 2.04e-5).is_some());
    // where the products are exact, at no tolerance, and each side of one
    assert!(
        weighted(at(10.0, 0.0), 3.0)
            .line_within(whole, 0.0)
            .is_some()
    );
    assert!(
        weighted(at(10.0, 0.9e-8), 3.0)
            .line_within(whole, CURVE_TOL)
            .is_some()
    );
    assert_eq!(
        weighted(at(10.0, 1.1e-8), 3.0).line_within(whole, CURVE_TOL),
        None
    );
}

/// Row PF7990, second review: every pole on the x axis, the fourth (weight 3) past the end `h` by
/// `u / 3`, `u = 2^-14`, where its quotient rounds back to `h`. On the last span at 3/4 the curve is
/// `5 u / 28` past its end, 1.09e-5, and it comes back. Read either way it runs one way only
/// within `u / 3`, 2.03e-5.
#[test]
fn a_curve_that_passes_its_end_by_a_rounding_and_returns_is_not_one_way() {
    let u = 1.0 / 16_384.0;
    let h = 274_877_906_944.0 + u;
    let whole = Extent1d::new(0.0, 2.0).unwrap();
    let mut x = [0.0, 0.0, h - u, h, h];
    let mut w = [1.0, 1.0, 1.0, 3.0, 1.0];
    for _ in 0..2 {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let p = x.map(|x| [x, 0.0, 0.0]).to_vec();
        let c = NurbsCurve::new(knots, p, Some(w.to_vec())).unwrap();
        let far = c.weighted_points().unwrap().iter().zip(w);
        let far = far.map(|(p, w)| p[0] - w * 274_877_906_944.0);
        assert_eq!(far.fold(f64::NEG_INFINITY, f64::max), 4.0 * u);
        let c = Curve::Nurbs(Arc::new(c));
        for tol in [0.0, CURVE_TOL, 1e-6, 2.03e-5] {
            assert_eq!(c.line_within(whole, tol), None, "{tol}");
        }
        assert!(c.line_within(whole, 2.04e-5).is_some());
        x.reverse();
        w.reverse();
    }
}

/// A pole back from the farthest before it, not only from the last: each of three steps back is
/// within the tolerance of the pole before it, and the third is past it from the farthest.
#[test]
fn steps_back_that_add_up_past_the_tolerance_are_not_one_way() {
    let steps = |back: f64| {
        let x = [
            0.0,
            2.0,
            2.0 - back,
            2.0 - 2.0 * back,
            2.0 - 3.0 * back,
            3.0,
        ];
        let knots = [vec![0.0; 6], vec![1.0; 6]].concat();
        let p = x.map(|x| [x, 0.0, 0.0]).to_vec();
        let c = NurbsCurve::new(KnotVector::new(5, knots).unwrap(), p, None).unwrap();
        Curve::Nurbs(Arc::new(c)).line_within(Extent1d::new(0.0, 1.0).unwrap(), 1e-6)
    };
    assert!(steps(0.3e-6).is_some());
    assert_eq!(steps(0.4e-6), None);
}

/// Poles that turn back along the line cover part of it twice, weighted or not.
#[test]
fn a_weighted_curve_that_turns_back_on_its_line_is_not_one_way() {
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    let back = [[0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
    assert_eq!(weighted(back, 3.0).line_within(whole, 1e-6), None);
}

/// A slanted line's own two poles are on it at no tolerance, whatever a unit direction rounds to.
#[test]
fn a_slanted_segment_is_its_line_at_no_tolerance() {
    let (p, q) = ([0.1, 0.2, 0.3], [1.7, -0.9, 2.3]);
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, vec![p, q], None).unwrap()));
    assert!(
        c.line_within(Extent1d::new(0.0, 1.0).unwrap(), 0.0)
            .is_some()
    );
}
