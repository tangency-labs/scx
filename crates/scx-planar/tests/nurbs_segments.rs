// Written for solidcorex. Apache-2.0.
//! A planar NURBS profile curve read as its segments ([`nurbs_segments`], swap-seg1 slice 1):
//! the curves SolidCraft hands the pin's profile sweeps are runs of its sketch pieces joined
//! into one B-spline (the pin's `ops::sweep::join_profile_pieces`), and scx cuts them back
//! into those pieces exactly. The pin has no test for this (it takes the curve as it is).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use scx_num::vector2d::Point2;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_planar::{NurbsSegmentsError, Segment, nurbs_segments};

fn curve(degree: usize, knots: &[f64], pts: &[[f64; 2]], w: Option<&[f64]>) -> NurbsCurve<2> {
    NurbsCurve::new(
        KnotVector::new(degree, knots.to_vec()).unwrap(),
        pts.to_vec(),
        w.map(<[f64]>::to_vec),
    )
    .unwrap()
}

fn at(c: &NurbsCurve<2>, u: f64) -> Point2 {
    let p = c.point(u, Approach::Above).unwrap();
    Point2::new(p[0], p[1])
}

/// Every segment's point at its own parameter `s` against the curve's at the span's parameter.
fn same_along(c: &NurbsCurve<2>, segs: &[Segment], breaks: &[f64], tol: f64) {
    assert_eq!(segs.len() + 1, breaks.len());
    for (i, s) in segs.iter().enumerate() {
        for k in 0..=8 {
            let f = f64::from(k) / 8.0;
            let u = breaks[i] + (breaks[i + 1] - breaks[i]) * f;
            let d = s.point_at(f).distance(at(c, u));
            assert!(d <= tol, "span {i} at {f}: {d}");
        }
    }
}

/// Two cubics joined at full multiplicity (the pin's joined run) come back as those two cubics,
/// their control points exactly, each starting where the one before ends.
#[test]
fn joined_cubics_come_back_exactly() {
    let pts = [
        [0.0, 0.0],
        [1.0, 2.0],
        [3.0, 2.0],
        [4.0, 0.0],
        [5.0, -2.0],
        [7.0, -1.0],
        [8.0, 0.0],
    ];
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.5, 2.5, 2.5, 2.5];
    let c = curve(3, &knots, &pts, None);
    let segs = nurbs_segments(&c).unwrap();
    let p = |i: usize| Point2::new(pts[i][0], pts[i][1]);
    assert_eq!(
        segs,
        vec![
            Segment::cubic(p(0), p(1), p(2), p(3)),
            Segment::cubic(p(3), p(4), p(5), p(6)),
        ]
    );
}

/// A C2 cubic spline on simple knots is cut by knot insertion: the same curve, span by span.
#[test]
fn simple_knots_cut_by_insertion() {
    let pts = [
        [0.0, 0.0],
        [1.0, 3.0],
        [3.0, 4.0],
        [5.0, 1.0],
        [7.0, 2.0],
        [9.0, 0.0],
    ];
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0];
    let c = curve(3, &knots, &pts, None);
    let segs = nurbs_segments(&c).unwrap();
    assert!(segs.iter().all(|s| matches!(s, Segment::Cubic { .. })));
    for w in segs.windows(2) {
        assert_eq!(w[0].end(), w[1].start());
    }
    same_along(&c, &segs, &[0.0, 1.0, 2.0, 3.0], 1e-12);
}

/// The circle as four rational quadratic quarters (the traced form of a whole round profile)
/// is four conic arcs, each on the circle.
#[test]
fn rational_quarters_are_conic_arcs() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let r = 2.5;
    let pts: Vec<[f64; 2]> = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ]
    .iter()
    .map(|p| [p[0] * r, p[1] * r])
    .collect();
    let w = [1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0];
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let c = curve(2, &knots, &pts, Some(&w));
    let segs = nurbs_segments(&c).unwrap();
    assert_eq!(segs.len(), 4);
    for s in &segs {
        assert!(matches!(s, Segment::Ellipse { .. }), "{s:?}");
        for k in 0..=8 {
            let q = s.point_at(f64::from(k) / 8.0);
            assert!((q.to_vec().length() - r).abs() <= 1e-12, "{q:?}");
        }
    }
    assert_eq!(segs[0].start(), Point2::new(r, 0.0));
    assert_eq!(segs[3].end(), Point2::new(r, 0.0));
}

/// A rational quadratic of middle weight past 1 is a hyperbola's arc; a polynomial quadratic
/// the parabola raised to its cubic.
#[test]
fn hyperbola_and_parabola_spans() {
    let pts = [[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]];
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let hyp = curve(2, &knots, &pts, Some(&[1.0, 1.5, 1.0]));
    let segs = nurbs_segments(&hyp).unwrap();
    assert!(matches!(segs.as_slice(), [Segment::Conic { weight, .. }] if *weight == 1.5));
    let par = curve(2, &knots, &pts, None);
    let segs = nurbs_segments(&par).unwrap();
    assert!(matches!(segs.as_slice(), [Segment::Cubic { .. }]));
    same_along(&par, &segs, &[0.0, 1.0], 1e-15);
}

/// Degree 5, 7 and 9 spans (the rig's G2-G4 blend curves) are Béziers; degree 1 pieces lines.
#[test]
fn high_degree_and_linear() {
    for degree in [5usize, 7, 9] {
        let pts: Vec<[f64; 2]> = (0..=degree)
            .map(|i| [i as f64, if i % 2 == 0 { 0.0 } else { 1.0 }])
            .collect();
        let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
        let c = curve(degree, &knots, &pts, None);
        let segs = nurbs_segments(&c).unwrap();
        assert!(matches!(segs.as_slice(), [Segment::Bezier(_)]));
        same_along(&c, &segs, &[0.0, 1.0], 1e-12);
    }
    let poly = curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 2.0],
        &[[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]],
        None,
    );
    let segs = nurbs_segments(&poly).unwrap();
    assert_eq!(
        segs,
        vec![
            Segment::line(Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)),
            Segment::line(Point2::new(1.0, 1.0), Point2::new(2.0, 0.0)),
        ]
    );
}

/// What no segment kind holds is refused by name: a rational cubic, a degree past 9.
#[test]
fn refusals() {
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let pts = [[0.0, 0.0], [1.0, 1.0], [2.0, 1.0], [3.0, 0.0]];
    let c = curve(3, &knots, &pts, Some(&[1.0, 2.0, 1.0, 1.0]));
    assert_eq!(
        nurbs_segments(&c),
        Err(NurbsSegmentsError::Rational { degree: 3 })
    );
    // equal weights are a polynomial curve
    let c = curve(3, &knots, &pts, Some(&[2.0; 4]));
    assert!(matches!(
        nurbs_segments(&c).unwrap().as_slice(),
        [Segment::Cubic { .. }]
    ));
    let pts: Vec<[f64; 2]> = (0..=10).map(|i| [i as f64, 0.0]).collect();
    let knots = [vec![0.0; 11], vec![1.0; 11]].concat();
    let c = curve(10, &knots, &pts, None);
    assert_eq!(
        nurbs_segments(&c),
        Err(NurbsSegmentsError::Degree { degree: 10 })
    );
}

/// A single cubic span whose tangent turns a half turn (a U-turn drawn as one cubic, PF2038):
/// the pin takes it as one curve; a `Region` takes a general segment only turning less, so
/// `nurbs_segments` halves it into two cubics of the same curve, and the D it closes with a
/// line is a region of the exact area: `x = 30 t (1 - t)`, `y' = 60 t (1 - t)`, so
/// `∮ x dy = 1800 ∫ t² (1 - t)² dt = 60`. The raw cubic is refused by name, as before.
#[test]
fn a_cubic_span_turning_a_half_turn_is_halved_into_a_region() {
    let pts = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let c = curve(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &pts, None);
    let segs = nurbs_segments(&c).unwrap();
    assert_eq!(segs.len(), 2);
    same_along(&c, &segs, &[0.0, 0.5, 1.0], 1e-12);
    assert_eq!(segs[1].start(), segs[0].end());
    let res = scx_num::units::Resolution::default();
    let mut outer = segs.clone();
    outer.push(Segment::line(Point2::new(0.0, 10.0), Point2::new(0.0, 0.0)));
    let r = scx_planar::Region::new(outer, vec![], res).unwrap();
    assert!((r.area() - 60.0).abs() <= 1e-12, "{}", r.area());
    let raw = Segment::cubic(
        Point2::new(0.0, 0.0),
        Point2::new(10.0, 0.0),
        Point2::new(10.0, 10.0),
        Point2::new(0.0, 10.0),
    );
    let e = scx_planar::Region::new(
        vec![
            raw,
            Segment::line(Point2::new(0.0, 10.0), Point2::new(0.0, 0.0)),
        ],
        vec![],
        res,
    )
    .unwrap_err();
    assert!(
        matches!(
            e,
            scx_planar::PlanarError::Degenerate {
                why: scx_planar::Degenerate::Turns,
                ..
            }
        ),
        "{e:?}"
    );
}

/// Two rational quadratic spans of one spline, the first straight with its control at the joint,
/// so the spline stands still there: the line and the arc after it, in order, meeting at the
/// joint. A place on the spline is picked on the piece it is on, further along the later it is,
/// and a cut at it leaves two pieces that meet there.
#[test]
fn a_straight_span_with_its_control_at_the_joint_is_the_line_up_to_it() {
    let pts = [[1.0, 2.0], [5.0, 4.0], [5.0, 4.0], [9.0, 6.0], [8.0, 11.0]];
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
    for (middle, back) in [(0.5, false), (0.5, true), (1.8, false), (1.8, true)] {
        let c = curve(2, &knots, &pts, Some(&[1.0, middle, 1.0, 0.7, 1.0]));
        let c = if back { c.reversed() } else { c };
        // Reversed, its knots need not start at 0.
        let low = c.domain().min();
        let segs = nurbs_segments(&c).unwrap();
        let [first, second] = segs[..] else {
            panic!("{segs:?}")
        };
        let joint = Point2::new(5.0, 4.0);
        assert_eq!((first.end(), second.start()), (joint, joint));
        assert_eq!(first.start(), at(&c, low));
        assert_eq!(second.end(), at(&c, low + 2.0));
        let (straight, from) = if back {
            (second, low + 1.0)
        } else {
            (first, low)
        };
        assert_eq!(straight, Segment::line(straight.start(), straight.end()));
        let mut last = 0.0;
        for k in 1..16 {
            let q = at(&c, from + f64::from(k) / 16.0);
            let s = straight.closest_param(q).unwrap();
            assert!(straight.point_at(s).distance(q) <= 1e-14, "{k}");
            assert!(s > last && s < 1.0, "{k}: {s} after {last}");
            last = s;
            let (l, r) = straight.split_at(s).unwrap();
            assert_eq!((l.start(), r.end()), (straight.start(), straight.end()));
            assert_eq!(l.end(), r.start());
            assert!(l.end().distance(q) <= 1e-14);
        }
        assert!(straight.derivative_at(0.0).length() > 4.0);
        assert!(straight.derivative_at(1.0).length() > 4.0);
    }
}

/// One factor of a rational span's three weights changes no point of it: the conic is the same where
/// the product of its end weights is no float with all its digits, is none, or overflows.
#[test]
fn a_factor_of_the_weights_leaves_the_conic() {
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let pts = [[0.0, 0.0], [1.0, 2.0], [3.0, 0.0]];
    for [w0, w1, w2] in [[1.0, 0.5, 1.0], [1.0, 3.0, 2.0], [1.0, 6e8, 1e17]] {
        let weight = |f: f64| {
            let c = curve(2, &knots, &pts, Some(&[f * w0, f * w1, f * w2]));
            let [s] = nurbs_segments(&c).unwrap()[..] else {
                panic!("one span");
            };
            // Half way along the control polygon's middle: where the weight shows most.
            (s.kind(), s.point_at(0.5))
        };
        let (kind, mid) = weight(1.0);
        for f in [1e-300, 1e-168, 1e-162, 1e-160, 1e-155, 1e150, 1e158, 1e280] {
            let (k, m) = weight(f);
            assert!(k == kind && m.distance(mid) < 1e-13, "{w1} by {f:e}: {m:?}");
        }
    }
}
