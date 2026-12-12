// Written for solidcorex. Apache-2.0.
//! The curve check on a NURBS curve in space (`scx_curve::ShapeCheck`), the pin's
//! `BSplineCurve::assert_valid` tests on a 3D curve: each test on a curve built to fail it
//! (closed forms below), a smooth two-span curve that passes, and one cubic span read the same
//! as [`check_cubic`] on the cases of `cubic_standing.rs`.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_curve::{
    CubicCheck, CubicTest, Curve, EndSupport, ShapeCheck, ShapeTest, ShapeVerdict, check_cubic,
    unsmooth_corners,
};
use scx_num::Resolution;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};

fn curve(degree: usize, knots: &[f64], points: &[[f64; 3]]) -> Arc<NurbsCurve<3>> {
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    Arc::new(NurbsCurve::new(knots, points.to_vec(), None).unwrap())
}

fn run_ends(c: Arc<NurbsCurve<3>>, tangent_ends: [bool; 2]) -> ShapeVerdict {
    run_on(
        c,
        tangent_ends.map(|t| {
            if t {
                EndSupport::FacesTangent
            } else {
                EndSupport::Free
            }
        }),
    )
}

fn run_on(c: Arc<NurbsCurve<3>>, ends: [EndSupport; 2]) -> ShapeVerdict {
    ShapeCheck {
        curve: c,
        ends,
        res: Resolution::DEFAULT,
    }
    .run(&mut Budget::new(1 << 22), &Stop::new())
    .unwrap()
}

fn run(c: Arc<NurbsCurve<3>>) -> ShapeVerdict {
    run_ends(c, [false; 2])
}

fn fails(v: ShapeVerdict) -> Option<ShapeTest> {
    match v {
        ShapeVerdict::Fails { test, .. } => Some(test),
        _ => None,
    }
}

const TWO_CUBIC_SPANS: [f64; 9] = [0., 0., 0., 0., 1., 2., 2., 2., 2.];

/// A gentle `C²` curve of two cubic spans passes every test.
#[test]
fn a_smooth_two_span_curve_passes() {
    let c = curve(
        3,
        &TWO_CUBIC_SPANS,
        &[
            [0., 0., 0.],
            [1., 0.5, 0.],
            [2., 1., 0.3],
            [3., 1., 0.6],
            [4., 0.5, 0.5],
        ],
    );
    assert_eq!(run(c), ShapeVerdict::Passes);
}

/// Test 1: a knot vector that is not clamped (end knots held once).
#[test]
fn an_unclamped_curve_fails_test_1() {
    let c = curve(
        3,
        &[0., 1., 2., 3., 4., 5., 6., 7.],
        &[[0., 0., 0.], [1., 1., 0.], [2., 1., 0.], [3., 0., 0.]],
    );
    let v = run(c);
    assert_eq!(fails(v), Some(ShapeTest::EndKnots), "{v:?}");
    assert_eq!(ShapeTest::EndKnots.pin_test(), 1);
}

/// Tests 6 and 8 at a knot held `degree` times (degree 2, the knot 1 twice: the curve is
/// `C⁰` there, through `P2`). `C'(1⁻) = 2 (P2 - P1)` and `C'(1⁺) = 2 (P3 - P2)`: along x then
/// along y is a right-angle corner (test 8); along x on both sides is smooth; `P1 = P2` has no
/// tangent from below (test 6).
#[test]
fn a_corner_at_a_double_knot_fails_tests_6_or_8() {
    let knots = [0., 0., 0., 1., 1., 2., 2., 2.];
    let corner = curve(
        2,
        &knots,
        &[
            [0., 0., 0.],
            [1., 0., 0.],
            [2., 0., 0.],
            [2., 1., 0.],
            [2., 2., 0.],
        ],
    );
    // (row PF2836: the corners a writer reads to refit are the ones the test fails)
    assert_eq!(unsmooth_corners(&Curve::Nurbs(Arc::clone(&corner))), [1.0]);
    let v = run(corner);
    assert_eq!(
        v,
        ShapeVerdict::Fails {
            test: ShapeTest::Kink,
            at: 1.0
        }
    );
    let smooth = curve(
        2,
        &knots,
        &[
            [0., 0., 0.],
            [1., 0., 0.],
            [2., 0., 0.],
            [3., 0., 0.],
            [4., 1., 0.],
        ],
    );
    assert!(unsmooth_corners(&Curve::Nurbs(Arc::clone(&smooth))).is_empty());
    assert_eq!(run(smooth), ShapeVerdict::Passes);
    let stopped = curve(
        2,
        &knots,
        &[
            [0., 0., 0.],
            [2., 0., 0.],
            [2., 0., 0.],
            [2., 2., 0.],
            [4., 2., 0.],
        ],
    );
    assert_eq!(unsmooth_corners(&Curve::Nurbs(Arc::clone(&stopped))), [1.0]);
    let v = run(stopped);
    assert_eq!(
        v,
        ShapeVerdict::Fails {
            test: ShapeTest::NoTangent,
            at: 1.0
        }
    );
    assert_eq!(ShapeTest::NoTangent.pin_test(), 6);
    assert_eq!(ShapeTest::Kink.pin_test(), 8);
}

/// Tests 3 and 4: coincident end control points, the end pair read at each end (the pin's
/// test 4 reads the start pair: module docs).
#[test]
fn coincident_end_points_fail_tests_3_and_4() {
    let start = curve(
        3,
        &TWO_CUBIC_SPANS,
        &[
            [0., 0., 0.],
            [0., 0., 0.],
            [2., 1., 0.3],
            [3., 1., 0.6],
            [4., 0.5, 0.5],
        ],
    );
    let v = run(start);
    assert_eq!(
        v,
        ShapeVerdict::Fails {
            test: ShapeTest::StartPoles,
            at: 0.0
        }
    );
    let end = curve(
        3,
        &TWO_CUBIC_SPANS,
        &[
            [0., 0., 0.],
            [1., 0.5, 0.],
            [2., 1., 0.3],
            [4., 0.5, 0.5],
            [4., 0.5, 0.5],
        ],
    );
    let v = run(end);
    assert_eq!(
        v,
        ShapeVerdict::Fails {
            test: ShapeTest::EndPoles,
            at: 2.0
        }
    );
}

/// WR-668: at an end where the caller says the edge's faces are tangent, coincident end
/// control points stop the curve by construction. Near it `C(t) ≈ P0 + C''(0) t² / 2`, so the
/// radius grows from 0 as `rate t`; tests 3 (4) and the radius below the tolerance over that
/// growth are passed over, and the curve passes. At the other end the pair still fails.
#[test]
fn a_zero_speed_tangent_end_passes_tests_3_and_14() {
    let pts = [
        [0., 0., 0.],
        [0., 0., 0.],
        [2., 1., 0.3],
        [3., 1., 0.6],
        [4., 0.5, 0.5],
    ];
    let c = curve(3, &TWO_CUBIC_SPANS, &pts);
    assert_eq!(
        run_ends(Arc::clone(&c), [true, false]),
        ShapeVerdict::Passes
    );
    let v = run_ends(c, [false, true]);
    assert_eq!(fails(v), Some(ShapeTest::StartPoles), "{v:?}");
    // the mirror image, stopped at its end
    let mut rev = pts;
    rev.reverse();
    let c = curve(3, &TWO_CUBIC_SPANS, &rev);
    assert_eq!(run_ends(c, [false, true]), ShapeVerdict::Passes);
}

/// A cubic stopped at its start (its first two control points the same point) inside a
/// knot at `5e-5` (the pin's `zero_speed_end_curve`, its point `(0,0) (0,0) (1/3,0) (1,1)`
/// with the knot inserted), and its mirror image stopped at its end.
fn stopped_cubic(at_end: bool) -> Arc<NurbsCurve<3>> {
    let a = 5e-5;
    let p = [[0., 0., 0.], [0., 0., 0.], [1. / 3., 0., 0.], [1., 1., 0.]];
    let lerp = |x: [f64; 3], y: [f64; 3]| {
        [
            (1.0 - a) * x[0] + a * y[0],
            (1.0 - a) * x[1] + a * y[1],
            0.0,
        ]
    };
    let mut pts = vec![
        p[0],
        lerp(p[0], p[1]),
        lerp(p[1], p[2]),
        lerp(p[2], p[3]),
        p[3],
    ];
    let mut knots = vec![0., 0., 0., 0., a, 1., 1., 1., 1.];
    if at_end {
        pts.reverse();
        knots = knots.iter().rev().map(|u| 1.0 - u).collect();
    }
    curve(3, &knots, &pts)
}

/// Solidcore after tangency-labs/solidcraft#26442 (`a_zero_speed_end_bounding_a_plane_is_no_kink`):
/// a zero-speed end at a vertex of an edge bounding a plane is no kink whatever the angle
/// between the edge's faces: tests 3 (4) and 14 pass at the start (the end) of the stopped
/// cubic. At the other end, or with no edge rule there, the pair still fails.
#[test]
fn a_zero_speed_end_bounding_a_plane_passes() {
    use EndSupport::{BoundsPlane, Free};
    let start = stopped_cubic(false);
    assert_eq!(
        run_on(Arc::clone(&start), [BoundsPlane, Free]),
        ShapeVerdict::Passes
    );
    let v = run_on(Arc::clone(&start), [Free, BoundsPlane]);
    assert_eq!(fails(v), Some(ShapeTest::StartPoles), "{v:?}");
    let v = run_on(start, [Free; 2]);
    assert_eq!(fails(v), Some(ShapeTest::StartPoles), "{v:?}");
    let end = stopped_cubic(true);
    assert_eq!(
        run_on(Arc::clone(&end), [Free, BoundsPlane]),
        ShapeVerdict::Passes
    );
    let v = run_on(end, [BoundsPlane, Free]);
    assert_eq!(fails(v), Some(ShapeTest::EndPoles), "{v:?}");
}

/// The planar rule is exact: an end pair that coincides only within the pin's scaled zero
/// (a tangent end's rule) still fails test 3 at a planar end, and so does an end whose next
/// leg is zero too (`C''` vanishes there: no limit tangent from it, a stop, not a handle).
#[test]
fn a_planar_end_needs_a_zero_leg_then_a_non_zero_one() {
    use EndSupport::{BoundsPlane, Free};
    let near = curve(
        3,
        &TWO_CUBIC_SPANS,
        &[
            [0., 0., 0.],
            [1e-17, 0., 0.],
            [2., 1., 0.3],
            [3., 1., 0.6],
            [4., 0.5, 0.5],
        ],
    );
    assert_eq!(
        run_ends(Arc::clone(&near), [true, false]),
        ShapeVerdict::Passes
    );
    let v = run_on(near, [BoundsPlane, Free]);
    assert_eq!(fails(v), Some(ShapeTest::StartPoles), "{v:?}");
    let stopped = curve(
        3,
        &TWO_CUBIC_SPANS,
        &[
            [0., 0., 0.],
            [0., 0., 0.],
            [0., 0., 0.],
            [3., 1., 0.6],
            [4., 0.5, 0.5],
        ],
    );
    let v = run_on(stopped, [BoundsPlane, Free]);
    assert_eq!(fails(v), Some(ShapeTest::StartPoles), "{v:?}");
}

/// Solidcore after tangency-labs/solidcraft#26442
/// (`a_planar_boundary_reports_a_turn_inside_its_zero_speed_stretch`): the quintic
/// `(t^2, t^3 - 2500 t^4 + 1995 t^5, 0)` stops at its start, but turns sharply of its own
/// inside the stretch its zero-speed end would pass; at a planar end that turn is still
/// found (test 14), where a tangent end's stretch, the pin's reading, passes it over.
#[test]
fn a_planar_end_still_finds_a_turn_inside_its_stretch() {
    let c = curve(
        5,
        &[0., 0., 0., 0., 0., 0., 1., 1., 1., 1., 1., 1.],
        &[
            [0., 0., 0.],
            [0., 0., 0.],
            [0.1, 0., 0.],
            [0.3, 0.1, 0.],
            [0.6, -499.6, 0.],
            [1., -504., 0.],
        ],
    );
    let v = run_on(c, [EndSupport::BoundsPlane, EndSupport::Free]);
    assert_eq!(fails(v), Some(ShapeTest::Radius), "{v:?}");
}

/// Solidcore after tangency-labs/solidcraft#26442
/// (`a_translated_collapsed_glyph_handle_clears_its_stretch`): the glyph's cubic into its tip,
/// `(0,0) (6,0) (10,10) (10,10)`, at heights 0 and 3 (a cap's edge each): its stretch is
/// proved far from the origin too, and it passes at a planar end.
#[test]
fn a_collapsed_glyph_handle_passes_at_a_planar_end() {
    for z in [0.0, 3.0] {
        let c = curve(
            3,
            &[0., 0., 0., 0., 1., 1., 1., 1.],
            &[[0., 0., z], [6., 0., z], [10., 10., z], [10., 10., z]],
        );
        let v = run_on(c, [EndSupport::Free, EndSupport::BoundsPlane]);
        assert_eq!(v, ShapeVerdict::Passes, "{z}");
    }
}

/// Test 12 inside a run: the cubic `(0,0) (1,1) (0,1) (1,0)` has `C'(1/2) ∝ P3 + P2 - P1 - P0 =
/// 0`, a cusp, here the second span after a straight one that meets it along its first leg
/// (the knot 1 held three times, no kink there): the speed's least 0 at 1.5 fails test 12.
#[test]
fn a_cusp_inside_the_curve_fails_test_12() {
    let cusp = curve(
        3,
        &[0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 2.],
        &[
            [-3., -3., 0.],
            [-2., -2., 0.],
            [-1., -1., 0.],
            [0., 0., 0.],
            [1., 1., 0.],
            [0., 1., 0.],
            [1., 0., 0.],
        ],
    );
    let v = run(cusp);
    let ShapeVerdict::Fails { test, at } = v else {
        panic!("{v:?}");
    };
    assert_eq!(test, ShapeTest::Speed, "{v:?}");
    assert!((at - 1.5).abs() < 1e-6, "{v:?}");
}

/// One cubic span reads as [`check_cubic`] does (the cases of `cubic_standing.rs`: the tight
/// and the open parabola, the slow ends, the cusp, a line).
#[test]
fn one_cubic_span_reads_as_check_cubic() {
    let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let parabola = |w: f64| {
        let (a, b, c) = (
            p(-w / 2.0, 0.25, 0.),
            p(0., -0.25, 0.),
            p(w / 2.0, 0.25, 0.),
        );
        let third = |x: Point3, y: Point3| p((x.x + 2.0 * y.x) / 3.0, (x.y + 2.0 * y.y) / 3.0, 0.);
        [a, third(a, b), third(c, b), c]
    };
    let cases = [
        parabola(0.001),
        parabola(0.02),
        [
            p(0., 0., 0.),
            p(1e-4, 0., 0.),
            p(5., 3., 0.),
            p(10., 0., 0.),
        ],
        [
            p(0., 0., 0.),
            p(1e-4, 0., 0.),
            p(5., 0., 0.),
            p(10., 0.5, 0.),
        ],
        [p(0., 0., 0.), p(1., 1., 0.), p(0., 1., 0.), p(1., 0., 0.)],
        [
            p(0., 0., 0.),
            p(1. / 3., 0., 0.),
            p(2. / 3., 0., 0.),
            p(1., 0., 0.),
        ],
        [p(0., 0., 0.), p(0., 0., 0.), p(1., 1., 0.), p(2., 0., 1.)],
    ];
    for c in cases {
        let cubic = check_cubic(
            c,
            Resolution::DEFAULT,
            &mut Budget::new(1 << 22),
            &Stop::new(),
        )
        .unwrap();
        let pts: Vec<[f64; 3]> = c.iter().map(|q| [q.x, q.y, q.z]).collect();
        let shape = run(curve(3, &[0., 0., 0., 0., 1., 1., 1., 1.], &pts));
        let want = match cubic {
            CubicCheck::Passes => None,
            CubicCheck::Fails(t) => Some(match t {
                CubicTest::StartPoles => ShapeTest::StartPoles,
                CubicTest::EndPoles => ShapeTest::EndPoles,
                CubicTest::Speed => ShapeTest::Speed,
                CubicTest::Radius => ShapeTest::Radius,
                CubicTest::InnerPoles => ShapeTest::InnerPoles,
                _ => panic!("{t:?}"),
            }),
            CubicCheck::Undecided { .. } => panic!("{c:?}: {cubic:?}"),
        };
        match (want, shape) {
            // the cubic check reads the radius at its ends and middle before the speed
            // search; this one runs the pin's order (12 before 14)
            (None, ShapeVerdict::Passes)
            | (
                Some(ShapeTest::Radius),
                ShapeVerdict::Fails {
                    test: ShapeTest::Speed,
                    ..
                },
            ) => {}
            (Some(w), ShapeVerdict::Fails { test, .. }) if w == test => {}
            _ => panic!("{c:?}: check_cubic {cubic:?}, shape check {shape:?}"),
        }
    }
}

/// The budget and the stop reach the searches.
#[test]
fn the_budget_and_the_stop_end_the_check() {
    let c = curve(
        3,
        &TWO_CUBIC_SPANS,
        &[
            [0., 0., 0.],
            [1., 0.5, 0.],
            [2., 1., 0.3],
            [3., 1., 0.6],
            [4., 0.5, 0.5],
        ],
    );
    let check = ShapeCheck {
        curve: c,
        ends: [EndSupport::Free; 2],
        res: Resolution::DEFAULT,
    };
    assert!(check.run(&mut Budget::new(1), &Stop::new()).is_err());
    let stop = Stop::new();
    stop.set();
    assert!(check.run(&mut Budget::unlimited(), &stop).is_err());
}

/// PF2407: an 11-point planar cubic with a vertical control pair at `x = 10 (1/2 - 1e-6)`,
/// over knots `1e-6` and `2e-7` apart about `1/2`, rising `1e-3` and back. Just past the knot
/// `1/2 - 1e-6` its speed is `3.6e-3` and it inflects `2.2e-11` further on, so its radius
/// crosses the tolerance (`1e-3`) twice `3e-15` apart there (closed forms of the hodographs
/// in exact arithmetic). The basis form's second derivative over a piece one float wide was
/// 900 wide there (its value 120), so the radius search halved that stretch at the floats'
/// resolution and ran on for hours. With the derivatives centred it decides the curve in
/// under `2^16` pieces: test 14 fails where the climb starts (`t = 0.49937`, where the radius
/// first falls below the tolerance).
#[test]
fn a_vertical_pair_over_close_knots_is_decided_in_bounded_work() {
    let (a, b) = (0.5 - 1e-6, 0.5 + 1e-6);
    let c = curve(
        3,
        &[
            0.,
            0.,
            0.,
            0.,
            0.25,
            a,
            0.5 - 2e-7,
            0.5,
            0.5 + 2e-7,
            b,
            0.75,
            1.,
            1.,
            1.,
            1.,
        ],
        &[
            [0., 0., 0.],
            [0.1, 0., 0.],
            [2.5, 0., 0.],
            [10. * a, 0., 0.],
            [10. * a, 3e-4, 0.],
            [5., 1e-3, 0.],
            [10. * b, 3e-4, 0.],
            [10. * b, 0., 0.],
            [7.5, 0., 0.],
            [9., 0., 0.],
            [10., 0., 0.],
        ],
    );
    let mut budget = Budget::new(1 << 16);
    let all = ShapeCheck {
        curve: c,
        ends: [EndSupport::Free; 2],
        res: Resolution::DEFAULT,
    }
    .failures(&mut budget, &Stop::new())
    .unwrap();
    assert_eq!(all.len(), 1, "{all:?}");
    let (test, at) = all[0];
    assert_eq!(test, ShapeTest::Radius);
    assert!((at - 0.499_37).abs() < 1e-5, "{at}");
}

/// Row `PF3293`: a glyph's cubic whose end handle stops `d` short of its end point along its
/// leg (not collapsed, so not a zero-speed end) has a radius that falls far below test 14's
/// tolerance just before the end (minimum 3.0e-5 mm at `d = 1e-6`, 2.1e-13 mm at `d = 1e-9`,
/// read in exact rational arithmetic; the tolerance is 1.4e-3), so it fails there, as the
/// pin's test 14 does (`CurveCusp`). Next to the end the radius is a quotient of
/// near-parallel partials whose enclosure holds the tolerance at every width, and the search
/// split there to the float until the budget ran out; it now ends at the first piece middle
/// read below the tolerance, within a bounded share of the budget. At `d = 1e-3` the least
/// radius is 0.030 mm, above the tolerance: it passes.
#[test]
fn a_handle_stopped_just_short_of_its_end_fails_test_14_in_bounded_work() {
    let tip = [10.0, 10.0, 0.0];
    let leg = 116f64.sqrt();
    let near = |d: f64| {
        let h = [tip[0] - d * 4.0 / leg, tip[1] - d * 10.0 / leg, 0.0];
        curve(
            3,
            &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            &[[0.0, 0.0, 0.0], [6.0, 0.0, 0.0], h, tip],
        )
    };
    for ends in [[EndSupport::Free; 2], [EndSupport::BoundsPlane; 2]] {
        for d in [1e-6, 1e-9] {
            let mut budget = Budget::new(1_000_000);
            let v = ShapeCheck {
                curve: near(d),
                ends,
                res: Resolution::DEFAULT,
            }
            .run(&mut budget, &Stop::new())
            .unwrap();
            assert!(
                matches!(v, ShapeVerdict::Fails { test: ShapeTest::Radius, at } if at > 1.0 - 1e-5 && at < 1.0),
                "{d} {ends:?}: {v:?}"
            );
        }
        assert_eq!(run_on(near(1e-3), ends), ShapeVerdict::Passes, "{ends:?}");
    }
}
