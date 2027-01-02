// Written for solidcorex. Apache-2.0.
//! The curve check on a NURBS curve in space (`scx_curve::ShapeCheck`), the pin's
//! `BSplineCurve::assert_valid` tests on a 3D curve: each test on a curve built to fail it
//! (closed forms below), a smooth two-span curve that passes, and one cubic span read the same
//! as [`check_cubic`] on the cases of `cubic_standing.rs`.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_curve::{
    CubicCheck, CubicTest, Curve, EndSupport, Pass, ShapeCheck, ShapeTest, ShapeVerdict,
    check_cubic, unsmooth_corners,
};
use scx_num::Resolution;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::powi;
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

/// The pin's #33998 test (`coincident_end_control_points_fail_at_the_end_as_at_the_start`):
/// the WR-668 fault curve `(0,0) (0,0) (0,0) (1,0) (1,1)`, quartic on one span, has its
/// coincident control points at its start and fails test 3 there; reversed, they are at its
/// end and it fails test 4 (the pin passed it with no failed test until #33998: docs/12
/// `curve-check-end-pair-reads-start-pair`). A zero-speed end at the end of an edge whose faces
/// are tangent there still passes, as at the start: a cubic whose first two points coincide,
/// with its end knot span squeezed to `a`, reversed.
#[test]
fn a_reversed_wr_668_curve_fails_test_4_at_its_end() {
    let kn = [0., 0., 0., 0., 0., 1., 1., 1., 1., 1.];
    let mut pts = [
        [0., 0., 0.],
        [0., 0., 0.],
        [0., 0., 0.],
        [1., 0., 0.],
        [1., 1., 0.],
    ];
    let v = run(curve(4, &kn, &pts));
    assert_eq!(fails(v), Some(ShapeTest::StartPoles), "{v:?}");
    pts.reverse();
    let v = run(curve(4, &kn, &pts));
    assert_eq!(fails(v), Some(ShapeTest::EndPoles), "{v:?}");

    let a = 5e-5;
    let p = [[0., 0., 0.], [0., 0., 0.], [1. / 3., 0., 0.], [1., 1., 0.]];
    let lerp = |x: [f64; 3], y: [f64; 3]| {
        [
            (1.0 - a) * x[0] + a * y[0],
            (1.0 - a) * x[1] + a * y[1],
            0.0,
        ]
    };
    let mut z = [
        p[0],
        lerp(p[0], p[1]),
        lerp(p[1], p[2]),
        lerp(p[2], p[3]),
        p[3],
    ];
    z.reverse();
    let reversed = curve(3, &[0., 0., 0., 0., 1. - a, 1., 1., 1., 1.], &z);
    assert_eq!(run_ends(reversed, [true, true]), ShapeVerdict::Passes);
}

/// The plane curve of degree `p` (2 or 3) on `[0, 3]` at the speed 10, with the knots `inner` held
/// `p - 1` times: straight but between `inner[bent]` and the next, where it turns by 30 degrees.
/// The curvature jumps at both. Each control point is the one before it and a leg of the speed.
fn corner(p: usize, inner: [f64; 3], bent: usize) -> Arc<NurbsCurve<3>> {
    let mut knots = vec![0.0; p + 1];
    knots.extend(inner.iter().flat_map(|&k| vec![k; p - 1]));
    knots.extend(vec![3.0; p + 1]);
    let (before, after) = ((p - 1) * (bent + 1), (p - 1) * (bent + 2));
    let mut points = vec![[0.0; 3]];
    for i in 0..knots.len() - p - 2 {
        let turned: f64 = match i {
            _ if i <= before => 0.0,
            _ if i >= after => 30.0,
            _ => 15.0,
        };
        let (y, x) = scx_num::fmath::sin_cos(turned.to_radians());
        let leg = 10.0 * (knots[i + p + 1] - knots[i + 1]) / p as f64;
        let [a, b, _] = points[i];
        points.push([a + leg * x, b + leg * y, 0.0]);
    }
    curve(p, &knots, &points)
}

/// The verdict on `curve` with free ends, certified or sampled.
fn run_in(curve: &Arc<NurbsCurve<3>>, proofs: Proofs) -> ShapeVerdict {
    let check = ShapeCheck {
        curve: Arc::clone(curve),
        ends: [EndSupport::Free; 2],
        res: Resolution::DEFAULT,
    };
    let (budget, stop) = (&mut Budget::new(1 << 22), Stop::new());
    let mut pass = |_: ShapeTest, _: f64, _: &mut Budget| Ok(Pass::No);
    let scanned = check.run_passing_in(proofs, &mut pass, budget, &stop);
    scanned.settle_with(|_| {}).unwrap().0
}

/// A corner that fills one knot span, straight on either side: its radius, `1.4e-4`, is a seventh
/// of the tolerance, `9.7e-4`, all over the span, and the curvature gets there by a jump, so
/// `tol k - 1` has no zero. Beside the first inner knot and beside the last, in a quadratic and in a
/// cubic with double knots, and run backwards; certified it fails where the corner begins.
#[test]
fn a_tight_corner_that_fills_a_span_fails_test_14() {
    let h = 1.0 / 131_072.0;
    for p in [2, 3] {
        for (inner, bent) in [([1.0, 1.0 + h, 2.0], 0), ([1.0, 2.0, 2.0 + h], 1)] {
            let forward = corner(p, inner, bent);
            let back = Arc::new(forward.reversed());
            let [from, to] = [inner[bent], inner[bent + 1]];
            for (c, span) in [(forward, [from, to]), (back, [-to, -from])] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("degree {p}, {span:?}, {proofs:?}");
                    let ShapeVerdict::Fails { test, at } = run_in(&c, proofs) else {
                        panic!("{what}: not found");
                    };
                    assert_eq!(test, ShapeTest::Radius, "{what}");
                    assert!(span[0] <= at && at <= span[1], "{what}: at {at}");
                    if proofs == Proofs::Prove {
                        assert_eq!(at, span[0], "{what}");
                    }
                }
            }
        }
    }
}

/// The same corner on a span long enough passes, though the curvature jumps as well: its least
/// radius, `9.8e-4` in the quadratic, is 1 % over the tolerance, too near for the bounds over pieces.
#[test]
fn a_corner_that_fills_a_span_and_clears_the_tolerance_passes() {
    let h = 5.44e-5;
    for p in [2, 3] {
        for (inner, bent) in [([1.0, 1.0 + h, 2.0], 0), ([1.0, 2.0, 2.0 + h], 1)] {
            let c = corner(p, inner, bent);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let v = run_in(&c, proofs);
                assert_eq!(v, ShapeVerdict::Passes, "degree {p}, {inner:?}, {proofs:?}");
            }
        }
    }
}

/// A straight quadratic that slows down from 12 to `least` at its simple knot and speeds up to 6
/// again fails test 12 there below the tolerance, `4.0e-4`, and passes above it. The speed's rate
/// jumps from -12 to 3 and has no zero. Certified and sampled, and run backwards.
#[test]
fn a_least_speed_at_a_simple_knot_is_read() {
    let knots = [0., 0., 0., 1., 3., 3., 3.];
    let mut wrong = Vec::new();
    for (least, slow) in [(2e-4, true), (3.9e-4, true), (4.1e-4, false)] {
        let xs = [0., 6., 6. + 1.5 * least, 12. + 1.5 * least];
        let forward = curve(2, &knots, &xs.map(|x| [x, 0., 0.]));
        let back = Arc::new(forward.reversed());
        for (c, knot) in [(forward, 1.0), (back, -1.0)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let v = run_in(&c, proofs);
                let right = match v {
                    ShapeVerdict::Fails { test, at } => {
                        let off = if proofs == Proofs::Prove { 0.0 } else { 1e-6 };
                        slow && test == ShapeTest::Speed && f64::abs(at - knot) <= off
                    }
                    _ => !slow && v == ShapeVerdict::Passes,
                };
                if !right {
                    wrong.push(format!("{least:e} at {knot}, {proofs:?}: {v:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The same corner far from the parameter 0, where its span holds one number (`2^34`) or none
/// (`2^35`) between its knots and the middle rounds to one of them: to the other one where all knots
/// are a last bit further on, or the curve runs backwards. The shape is the same in all of these, so
/// is the verdict; and with a weight of 1.02 or 0.98 on the control point in the corner.
#[test]
fn a_tight_corner_far_from_the_parameter_0_fails_test_14() {
    let h = 1.0 / 131_072.0;
    let far = 34_359_738_368.0; // 2^35
    let mut wrong = Vec::new();
    for (p, n) in [(2, 2), (3, 3)] {
        for (inner, bent) in [([1.0, 1.0 + h, 2.0], 0), ([1.0, 2.0, 2.0 + h], 1)] {
            let near = corner(p, inner, bent);
            for shift in [0.5 * far, far, far + h] {
                for weight in [None, Some(1.02), Some(0.98)] {
                    let knots = near.knots().iter().map(|k| k + shift);
                    let weights = weight.map(|w| {
                        let mut all = vec![1.0; near.points().len()];
                        all[n] = w;
                        all
                    });
                    let forward = Arc::new(
                        NurbsCurve::new(
                            KnotVector::new(p, knots.collect()).unwrap(),
                            near.points().to_vec(),
                            weights,
                        )
                        .unwrap(),
                    );
                    let back = Arc::new(forward.reversed());
                    let [from, to] = [inner[bent] + shift, inner[bent + 1] + shift];
                    for (c, span) in [(forward, [from, to]), (back, [-to, -from])] {
                        for proofs in [Proofs::Prove, Proofs::Sample] {
                            let v = run_in(&c, proofs);
                            let right = matches!(v, ShapeVerdict::Fails { test: ShapeTest::Radius, at }
                                if span[0] <= at && at <= span[1]);
                            if !right {
                                wrong.push(format!(
                                    "degree {p}, {span:?}, {weight:?}, {proofs:?}: {v:?}"
                                ));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A straight cubic whose speed rises from `5e-5` to `3e-4` at its double knot, falls from there to
/// `1.5e-4` inside the next span and rises to 10: it fails test 12 at that least, below the tolerance
/// of `2.2e-4`, though the rate halfway between the curve's start and it is a rising one. Certified and
/// sampled, and run backwards.
#[test]
fn a_least_speed_past_a_knot_where_the_rate_jumps_is_read() {
    let (start, top, end) = (5e-5, 3e-4, 10.0);
    let dip = -f64::sqrt(0.5 * top * end);
    let legs = [
        start / 3.0,
        1e-4 / 3.0,
        top,
        2.0 * dip / 3.0,
        2.0 * end / 3.0,
    ];
    let mut points = vec![[0.0; 3]];
    for leg in legs {
        let [x, ..] = points[points.len() - 1];
        points.push([x + leg, 0.0, 0.0]);
    }
    let forward = curve(3, &[0., 0., 0., 0., 1., 1., 3., 3., 3., 3.], &points);
    let least = 1.0 + 2.0 * (top - dip) / (top + end - 2.0 * dip);
    let back = Arc::new(forward.reversed());
    for (c, place) in [(forward, least), (back, -least)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let v = run_in(&c, proofs);
            assert!(
                matches!(v, ShapeVerdict::Fails { test: ShapeTest::Speed, at }
                    if f64::abs(at - place) < 1e-6),
                "{place}, {proofs:?}: {v:?}"
            );
        }
    }
}

/// Two straight legs of 10 joined by a parabola with legs `a` at a right angle, over knots `0`,
/// `1`, `1 + 2^-12` and `2` moved by `knot`. The parabola's radius is `2 a` at its two ends and
/// `a / sqrt(2)` in its middle.
fn round_corner(a: f64, knot: impl Fn(f64) -> f64) -> Arc<NurbsCurve<3>> {
    let b = 1.0 + powi(2.0, -12);
    let knots = [0., 0., 0., 1., 1., b, b, 2., 2., 2.].map(knot);
    let legs = [
        [-10., 0., 0.],
        [-5., 0., 0.],
        [0., 0., 0.],
        [a, 0., 0.],
        [a, a, 0.],
        [a, 5., 0.],
        [a, 10., 0.],
    ];
    curve(2, &knots, &legs)
}

fn sampled(c: &Arc<NurbsCurve<3>>) -> ShapeVerdict {
    sampled_on(c, [EndSupport::Free; 2])
}

fn sampled_on(c: &Arc<NurbsCurve<3>>, ends: [EndSupport; 2]) -> ShapeVerdict {
    let check = ShapeCheck {
        curve: Arc::clone(c),
        ends,
        res: Resolution::DEFAULT,
    };
    let (mut budget, stop) = (Budget::new(1 << 22), Stop::new());
    let scanned = check.run_passing_in(
        Proofs::Sample,
        &mut |_, _, _| Ok(Pass::No),
        &mut budget,
        &stop,
    );
    scanned.settle_with(|_| {}).unwrap().0
}

/// Row PF14038 (#4768): the sampled search reads a corner by its shape, wherever its knots lie and
/// however long they make it. The tolerance is the box over 2 over 10^4, 7.07e-4: the corner of
/// legs 6e-4 is below it in its middle (4.2e-4) and above it at its two ends (1.2e-3), the only
/// stored parameters it has at 2^40. Scaled, it is 1.41e-3 over a length of 1 or less. The corner of
/// legs 3e-3 clears both (2.1e-3).
#[test]
fn a_sampled_corner_reads_the_same_with_its_knots_shifted_or_scaled() {
    let shifts = [0.0, 1e3, -1e3, 1e6, 1e9]
        .into_iter()
        .chain([20, 30, 35, 38, 39, 40].map(|e| powi(2.0, e)))
        .map(|by| (1.0, by));
    let scales = [1, 10, 20, 30, 40].map(|e| (powi(2.0, -e), 0.0));
    for (scale, shift) in shifts.chain(scales) {
        for (legs, want) in [(6e-4, Some(ShapeTest::Radius)), (3e-3, None)] {
            let c = round_corner(legs, |k| k * scale + shift);
            let (from, to) = (c.knots()[3], c.knots()[5]);
            let got = sampled(&c);
            assert_eq!(fails(got), want, "{legs} at k * {scale} + {shift}: {got:?}");
            // the place is one the callers read as the corner's own span
            if let ShapeVerdict::Fails { at, .. } = got {
                assert!(from <= at && at < to, "{at} at k * {scale} + {shift}");
            } else {
                assert_eq!(got, ShapeVerdict::Passes);
            }
            let back = sampled(&Arc::new(c.reversed()));
            assert_eq!(
                fails(back),
                want,
                "{legs} back at k * {scale} + {shift}: {back:?}"
            );
        }
    }
}

/// Test 14's tolerance is not free of the parameter (row PF4510, kept on purpose): past a
/// parameter length of 1 it is the box over that length. The corner above, over a length of 2, is
/// held to 7.07e-4; the same shape over a length of 8 is held to 1.77e-4 and passes.
#[test]
fn a_longer_parameter_holds_the_same_corner_to_a_smaller_radius() {
    let at = |scale: f64| fails(sampled(&round_corner(6e-4, |k| k * scale)));
    assert_eq!(at(0.5), Some(ShapeTest::Radius));
    assert_eq!(at(1.0), Some(ShapeTest::Radius));
    assert_eq!(at(4.0), None);
}

/// Row PF14038: a smooth end that stops (its two end points coincide) passes wherever its knots
/// lie. The radius grows from 0 at the stop, at the rate `2 |C''|^3 / |C'' x C'''|` = 60 a unit,
/// so it is below the tolerance (1.1e-3) over 1.9e-5 only, under one spacing of the stored
/// parameter at 2^40 (2.4e-4): read there, the radius would be the stop's.
#[test]
fn a_stopped_end_passes_with_its_knots_shifted() {
    let points = [[0., 0., 0.], [0., 0., 0.], [5., 0., 0.], [10., 5., 0.]];
    for shift in [0.0, 1e6, powi(2.0, 34), powi(2.0, 40)] {
        let knots = [0., 0., 0., 0., 1., 1., 1., 1.].map(|k| k + shift);
        let c = curve(3, &knots, &points);
        for (c, ends) in [
            (Arc::clone(&c), [EndSupport::FacesTangent, EndSupport::Free]),
            (
                Arc::new(c.reversed()),
                [EndSupport::Free, EndSupport::FacesTangent],
            ),
        ] {
            assert_eq!(sampled_on(&c, ends), ShapeVerdict::Passes, "{shift}");
            // the exact search may leave the speed at the stop open there, and says so
            let proved = run_on(c, ends);
            assert_eq!(fails(proved), None, "{shift}: {proved:?}");
            if shift == 0.0 {
                assert_eq!(proved, ShapeVerdict::Passes);
            }
        }
    }
}
