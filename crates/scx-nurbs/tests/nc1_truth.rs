// Written for solidcorex. Apache-2.0.
//! Truth tests for the curve edits of research 81 §52 (NC1): trim, splits at C0 knots and
//! corners, join within a stated gap, certified knot removal and linear extension. Every
//! expected value is a closed form, an identity or a certificate; none is read from the pin
//! or from an earlier run of scx:
//!
//! - a trim is the curve on its range, and a trim at a C0 knot is the split piece bit for bit;
//! - pieces of a split joined back are the curve within a certified distance near rounding;
//! - a join refuses ends farther apart than the gap with the distance, and moves each end by
//!   at most half the gap otherwise; two rational quarter circles join on the circle;
//! - a knot inserted and removed comes back within rounding (polynomial and rational), and the
//!   reported bound is never below the sampled distance;
//! - a linear extension lies on the end tangent at the end's speed, the curve unchanged;
//! - construction refuses the structural faults the pin's `assert_valid` reports.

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

use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_nurbs::deviation;
use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};

const BELOW: Approach = Approach::Below;
const ABOVE: Approach = Approach::Above;

fn kv(p: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(p, k.to_vec()).unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn dist<const D: usize>(a: [f64; D], b: [f64; D]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

/// The pin test's cubic (`the_removal_certificate_bounds_the_move_and_sees_a_moved_point`),
/// used here only as a shape: no number of the pin's output is expected.
fn cubic() -> NurbsCurve<3> {
    NurbsCurve::new(
        kv(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 2.5, 2.5, 2.5, 2.5]),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.5],
            [3.0, 3.0, -1.0],
            [4.0, 1.0, 2.0],
            [6.0, 0.0, 1.0],
        ],
        None,
    )
    .unwrap()
}

fn quarter(points: Vec<[f64; 2]>) -> NurbsCurve<2> {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    NurbsCurve::new(
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        points,
        Some(vec![1.0, h, 1.0]),
    )
    .unwrap()
}

fn samples(e: Extent1d, n: usize) -> impl Iterator<Item = f64> {
    (0..=n).map(move |i| e.min() + e.length() * i as f64 / n as f64)
}

#[test]
fn a_trim_is_the_curve_on_its_range() {
    let c = cubic();
    let t = c.trimmed(ext(0.3, 2.1)).unwrap();
    assert_eq!(t.domain(), ext(0.3, 2.1));
    for u in samples(t.domain(), 50) {
        let d = dist(c.point(u, BELOW).unwrap(), t.point(u, BELOW).unwrap());
        assert!(d <= 1e-14, "{u}: {d}");
    }
    // At a C0 knot (here the domain's own ends and a full-multiplicity split) the trim is the
    // split's piece, bit for bit.
    let (lo, _) = c.split(1.0).unwrap();
    assert_eq!(c.trimmed(ext(0.0, 1.0)).unwrap(), lo);
    assert_eq!(c.trimmed(c.domain()).unwrap(), c);
}

#[test]
fn a_trim_refuses_bad_ranges() {
    let c = cubic();
    assert!(matches!(
        c.trimmed(ext(-5.0, 0.5)),
        Err(NurbsError::ParameterOutside { .. })
    ));
    assert!(matches!(
        c.trimmed(ext(0.5, 0.5)),
        Err(NurbsError::EmptyDomain { .. })
    ));
}

#[test]
fn split_pieces_join_back_to_the_curve() {
    let c = cubic();
    for u in [0.25, 1.0, 1.7] {
        let (a, b) = c.split(u).unwrap();
        let j = a.joined(&b, 0.0).unwrap();
        assert_eq!(j.domain(), c.domain());
        let d = deviation::distance(&c, &j).unwrap();
        assert!(d <= 1e-12, "{u}: {d}");
    }
}

#[test]
fn a_join_refuses_ends_past_the_gap_and_moves_ends_at_most_half_of_it() {
    let line = |a: [f64; 3], b: [f64; 3]| {
        NurbsCurve::new(kv(1, &[0.0, 0.0, 1.0, 1.0]), vec![a, b], None).unwrap()
    };
    let a = line([0.0, 0.0, 0.0], [4.0, 0.0, 0.0]);
    let far = line([9.0, 0.0, 0.0], [10.0, 0.0, 0.0]);
    match a.joined(&far, 0.01) {
        Err(NurbsError::EndsApart { distance, gap }) => {
            assert_eq!(distance, 5.0);
            assert_eq!(gap, 0.01);
        }
        other => panic!("{other:?}"),
    }
    let near = line([4.0, 0.004, 0.0], [5.0, 0.0, 0.0]);
    let j = a.joined(&near, 0.01).unwrap();
    assert_eq!(j.domain(), ext(0.0, 2.0));
    let joint = j.point(1.0, BELOW).unwrap();
    assert!(dist(joint, [4.0, 0.0, 0.0]) <= 0.005);
    assert!(dist(joint, [4.0, 0.004, 0.0]) <= 0.005);
    assert_eq!(j.point(0.0, ABOVE).unwrap(), [0.0, 0.0, 0.0]);
    assert_eq!(j.point(2.0, BELOW).unwrap(), [5.0, 0.0, 0.0]);
    assert!(matches!(
        a.joined(&near, -1.0),
        Err(NurbsError::Tolerance { .. })
    ));
}

#[test]
fn a_join_of_a_line_and_a_quadratic_elevates_the_line() {
    let l = NurbsCurve::new(
        kv(1, &[0.0, 0.0, 2.0, 2.0]),
        vec![[0.0, 0.0], [2.0, 0.0]],
        None,
    )
    .unwrap();
    let q = NurbsCurve::new(
        kv(2, &[5.0, 5.0, 5.0, 6.0, 6.0, 6.0]),
        vec![[2.0, 0.0], [3.0, 1.0], [4.0, 0.0]],
        None,
    )
    .unwrap();
    let j = l.joined(&q, 0.0).unwrap();
    assert_eq!(j.degree(), 2);
    assert_eq!(j.domain(), ext(0.0, 3.0));
    for u in samples(ext(0.0, 2.0), 8) {
        assert!(dist(j.point(u, BELOW).unwrap(), l.point(u, BELOW).unwrap()) <= 1e-15);
    }
    for u in samples(ext(5.0, 6.0), 8) {
        let d = dist(j.point(u - 3.0, ABOVE).unwrap(), q.point(u, ABOVE).unwrap());
        assert!(d <= 1e-15, "{u}: {d}");
    }
}

#[test]
fn two_rational_quarter_circles_join_on_the_circle() {
    let a = quarter(vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
    // The second written with all weights doubled: the same curve, so the join must rescale.
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let b = NurbsCurve::new(
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        vec![[0.0, 1.0], [-1.0, 1.0], [-1.0, 0.0]],
        Some(vec![2.0, 2.0 * h, 2.0]),
    )
    .unwrap();
    let j = a.joined(&b, 0.0).unwrap();
    assert!(j.is_rational());
    for u in samples(j.domain(), 64) {
        let p = j.point(u, BELOW).unwrap();
        let r = (p[0] * p[0] + p[1] * p[1]).sqrt();
        assert!((r - 1.0).abs() <= 4e-16, "{u}: {r}");
    }
    assert!(dist(j.point(1.5, BELOW).unwrap(), [-h, h]) <= 4e-16);
}

#[test]
fn collinear_lines_joined_then_reduced_are_one_segment() {
    let a = NurbsCurve::new(
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        vec![[0.0, 0.0], [1.0, 0.0]],
        None,
    )
    .unwrap();
    let b = NurbsCurve::new(
        kv(1, &[0.0, 0.0, 1.0, 1.0]),
        vec![[1.0, 0.0], [2.0, 0.0]],
        None,
    )
    .unwrap();
    let j = a.joined(&b, 0.0).unwrap();
    let r = j.remove_knot(1.0, 1, 1e-12).unwrap();
    assert_eq!(r.removed, 1);
    // The certified bound counts rounding, so a zero tolerance would keep even this knot.
    assert!(r.bound <= 1e-12);
    assert_eq!(r.curve.points(), &[[0.0, 0.0], [2.0, 0.0]]);
    assert_eq!(r.curve.knots(), &[0.0, 0.0, 2.0, 2.0]);
}

#[test]
fn an_inserted_knot_removes_within_rounding() {
    let c = cubic();
    let up = c.insert_knot(1.7, 2).unwrap();
    let r = up.remove_knot(1.7, 2, 1e-12).unwrap();
    assert_eq!(r.removed, 2);
    assert_eq!(r.curve.knots(), c.knots());
    assert!(r.bound <= 1e-12);
    for (p, q) in r.curve.points().iter().zip(c.points()) {
        assert!(dist(*p, *q) <= 1e-13);
    }
    let circle = quarter(vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
    let up = circle.insert_knot(0.4, 1).unwrap();
    let r = up.remove_knot(0.4, 1, 1e-12).unwrap();
    assert_eq!(r.removed, 1);
    assert!(r.curve.is_rational());
    assert!(r.bound <= 1e-12);
    for (p, q) in r
        .curve
        .weights()
        .unwrap()
        .iter()
        .zip(circle.weights().unwrap())
    {
        assert!((p - q).abs() <= 1e-14);
    }
}

#[test]
fn the_removal_bound_covers_the_sampled_move_and_a_tighter_tolerance_keeps_the_knot() {
    let c = cubic();
    let r = c.remove_knot(1.0, 1, 10.0).unwrap();
    assert_eq!(r.removed, 1);
    let moved = samples(c.domain(), 400)
        .map(|u| dist(c.point(u, BELOW).unwrap(), r.curve.point(u, BELOW).unwrap()))
        .fold(0.0, f64::max);
    assert!(moved > 1e-3, "the knot is not removable exactly: {moved}");
    assert!(r.bound >= moved, "{} < {moved}", r.bound);
    // A control point of the result nudged by 1e-3 at the curve's start: the certificate sees
    // it (the curve's start is that point, so the move is at least 1e-3).
    let mut pts = r.curve.points().to_vec();
    pts[0][0] += 1e-3;
    let nudged = NurbsCurve::new(
        KnotVector::new(3, r.curve.knots().to_vec()).unwrap(),
        pts,
        None,
    )
    .unwrap();
    let b2 = deviation::distance(&c, &nudged).unwrap();
    assert!(b2 >= 1e-3, "{b2}");
    let kept = c.remove_knot(1.0, 1, moved / 2.0).unwrap();
    assert_eq!(kept.removed, 0);
    assert_eq!(kept.curve, c);
    assert_eq!(kept.bound, 0.0);
    assert!(matches!(
        c.remove_knot(1.0, 1, -1.0),
        Err(NurbsError::Tolerance { .. })
    ));
    assert!(matches!(
        c.remove_knot(1.0, 1, f64::NAN),
        Err(NurbsError::Tolerance { .. })
    ));
    assert!(c.remove_knot(1.0, 2, 1.0).is_err());
    assert!(c.remove_knot(0.0, 1, 1.0).is_err());
}

/// The line `x = u` with a break it does not need at 1/2, held to the same line drawn on its own
/// domain and on longer ones. The curves agree wherever both are drawn, so only the domains tell.
#[test]
fn a_knot_stays_where_the_curve_it_is_held_to_has_another_domain() {
    let line = |k: &[f64]| {
        let at = k[1..k.len() - 1].iter().map(|&u| [u, 0.0, 0.0]).collect();
        NurbsCurve::<3>::new(kv(1, k), at, None).unwrap()
    };
    let c = line(&[0.0, 0.0, 0.5, 1.0, 1.0]);
    let gone = c
        .remove_knot_against(&line(&[0.0, 0.0, 1.0, 1.0]), 0.5, 1, 1e-9)
        .unwrap();
    assert_eq!(gone.removed, 1);
    assert_eq!(gone.curve.knots(), [0.0, 0.0, 1.0, 1.0]);
    for drawn in [
        [0.0, 0.0, 2.0, 2.0],
        [-1.0, -1.0, 1.0, 1.0],
        [-1.0, -1.0, 2.0, 2.0],
    ] {
        let kept = c.remove_knot_against(&line(&drawn), 0.5, 1, 1e-9).unwrap();
        assert_eq!(kept.removed, 0, "{drawn:?}");
        assert_eq!(kept.curve, c, "{drawn:?}");
        assert_eq!(kept.bound, 0.0, "{drawn:?}");
    }
}

#[test]
fn a_linear_extension_runs_along_the_end_tangents_at_the_end_speed() {
    let c = cubic();
    let e = c.extended_linearly(ext(-1.0, 4.0)).unwrap();
    assert_eq!(e.domain(), ext(-1.0, 4.0));
    let [p1, d1] = c.derivs::<2>(2.5, BELOW).unwrap();
    let [p0, d0] = c.derivs::<2>(0.0, ABOVE).unwrap();
    for u in samples(ext(2.5, 4.0), 12) {
        let want: [f64; 3] = std::array::from_fn(|k| p1[k] + (u - 2.5) * d1[k]);
        let d = dist(e.point(u, BELOW).unwrap(), want);
        assert!(d <= 1e-13, "{u}: {d}");
    }
    for u in samples(ext(-1.0, 0.0), 12) {
        let want: [f64; 3] = std::array::from_fn(|k| p0[k] + u * d0[k]);
        let d = dist(e.point(u, ABOVE).unwrap(), want);
        assert!(d <= 1e-13, "{u}: {d}");
    }
    for u in samples(c.domain(), 50) {
        let d = dist(e.point(u, BELOW).unwrap(), c.point(u, BELOW).unwrap());
        assert!(d <= 1e-14, "{u}: {d}");
    }
    // C1 at the old end: the speed matches from both sides.
    let below = e.derivs::<2>(2.5, BELOW).unwrap()[1];
    let above = e.derivs::<2>(2.5, ABOVE).unwrap()[1];
    assert!(dist(below, above) <= 1e-12);
}

#[test]
fn a_linear_extension_refuses_a_zero_end_tangent() {
    let c = NurbsCurve::new(
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        vec![[0.0, 0.0], [1.0, 1.0], [1.0, 1.0]],
        None,
    )
    .unwrap();
    assert!(matches!(
        c.extended_linearly(ext(0.0, 2.0)),
        Err(NurbsError::ZeroTangent { .. })
    ));
}

#[test]
fn splits_at_c0_knots_and_at_corners() {
    let c = NurbsCurve::new(
        kv(1, &[0.0, 0.0, 1.0, 2.0, 3.0, 3.0]),
        vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [1.0, 2.0]],
        None,
    )
    .unwrap();
    assert_eq!(c.c0_knots(), vec![1.0, 2.0]);
    assert_eq!(c.split_at_c0().unwrap().len(), 3);
    let corners = c.split_at_corners(0.1).unwrap();
    assert_eq!(corners.len(), 2);
    assert_eq!(corners[0].domain(), ext(0.0, 1.0));
    assert_eq!(corners[1].domain(), ext(1.0, 3.0));
    assert!(matches!(
        c.split_at_corners(-1.0),
        Err(NurbsError::Tolerance { .. })
    ));
    // A smooth cubic has no C0 knot and splits into itself.
    assert!(cubic().c0_knots().is_empty());
    assert_eq!(cubic().split_at_c0().unwrap(), vec![cubic()]);
}

#[test]
fn construction_refuses_what_assert_valid_reports() {
    assert!(matches!(
        KnotVector::new(1, vec![0.0, 0.0, 2.0, 1.0, 3.0, 3.0]),
        Err(NurbsError::KnotsDecrease { .. })
    ));
    let k = kv(1, &[0.0, 0.0, 1.0, 1.0]);
    assert!(matches!(
        NurbsCurve::new(k.clone(), vec![[0.0, 0.0], [f64::NAN, 0.0]], None),
        Err(NurbsError::PointNotFinite { .. })
    ));
    assert!(matches!(
        NurbsCurve::new(
            k.clone(),
            vec![[0.0, 0.0], [1.0, 0.0]],
            Some(vec![1.0, -1.0])
        ),
        Err(NurbsError::Weight { .. })
    ));
    assert!(matches!(
        NurbsCurve::new(k, vec![[0.0, 0.0]], None),
        Err(NurbsError::PointCount { .. })
    ));
}

fn line3(a: [f64; 3], b: [f64; 3]) -> NurbsCurve<3> {
    NurbsCurve::new(kv(1, &[0.0, 0.0, 1.0, 1.0]), vec![a, b], None).unwrap()
}

/// Two lines at a right angle join into one polyline of three points on `[0, 2]` with the
/// outer ends kept; a line 2 away is refused; a corner 0.005 apart within a gap of 0.01 is
/// joined at the midpoint (the pin's `CreateByJoining` refuses that one: scx joins what the
/// caller's gap allows).
#[test]
fn lines_at_an_angle_join_into_a_polyline() {
    let a = line3([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let b = line3([1.0, 0.0, 0.0], [1.0, 1.0, 0.0]);
    let j = a.joined(&b, 0.01).unwrap();
    assert_eq!(
        j.points(),
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]
    );
    assert_eq!(j.domain(), ext(0.0, 2.0));
    assert_eq!(j.c0_knots(), vec![1.0]);
    let gap = line3([2.0, 0.0, 0.0], [3.0, 0.0, 0.0]);
    assert!(matches!(
        a.joined(&gap, 0.0),
        Err(NurbsError::EndsApart { .. })
    ));
    let near = line3([1.005, 0.0, 0.0], [1.005, 1.0, 0.0]);
    let j = a.joined(&near, 0.01).unwrap();
    assert_eq!(j.points()[1], [1.0025, 0.0, 0.0]);
}

/// A single-span quadratic has no C0 knot: one piece, itself.
#[test]
fn a_single_span_splits_into_itself() {
    let c = NurbsCurve::new(
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        vec![[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [3.0, 2.0, 0.0]],
        None,
    )
    .unwrap();
    assert_eq!(c.split_at_c0().unwrap(), vec![c.clone()]);
    assert_eq!(c.split_at_corners(1e-3).unwrap(), vec![c]);
}

/// An unclamped curve (the pin's `assert_valid` reports a start multiplicity below `p + 1`;
/// scx builds it) clamps to the same curve over the same domain, and joins after clamping.
#[test]
fn an_unclamped_curve_clamps_to_itself() {
    let c = NurbsCurve::new(
        kv(1, &[0.0, 0.5, 0.7, 1.0, 1.0]),
        vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]],
        None,
    )
    .unwrap();
    let k = c.clamped().unwrap();
    assert_eq!(k.domain(), c.domain());
    assert_eq!(k.knots().first(), Some(&0.5));
    assert_eq!(k.knots()[..2], [0.5, 0.5]);
    for u in samples(c.domain(), 20) {
        assert!(dist(k.point(u, ABOVE).unwrap(), c.point(u, ABOVE).unwrap()) <= 1e-15);
    }
}

/// Rational ends whose weight falls to nothing past the domain, though it is at least 1/2 on it. The
/// first has only its unused last knot off the end, so it is clamped with its own points; the second
/// ends by a knot at 2 outside its domain: `f(1, 1)` is 2/3 of the way from `f(-1, 1)`, weight 1, to
/// `f(1, 2)`, weight 1/2, on the homogeneous points. Each also turned round.
#[test]
fn a_rational_end_is_clamped_whatever_its_weight_past_it() {
    let at = vec![[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]];
    let given = |knots: [f64; 6]| {
        NurbsCurve::new(kv(2, &knots), at.clone(), Some(vec![1.0, 1.0, 0.5])).unwrap()
    };
    let clamped = [-1.0, -1.0, -1.0, 1.0, 1.0, 1.0];
    let c = given([-1.0, -1.0, -1.0, 1.0, 1.0, 1.0 + f64::EPSILON]);
    assert_eq!(c.clamped().unwrap(), given(clamped));
    let turned = c.reversed().clamped().unwrap();
    assert_eq!(turned, given(clamped).reversed());
    let c = given([-1.0, -1.0, -1.0, 1.0, 2.0, 3.0]);
    for (k, last) in [
        (c.clamped().unwrap(), 2),
        (c.reversed().clamped().unwrap(), 0),
    ] {
        assert_eq!(k.knots(), clamped);
        assert!((k.weights().unwrap()[last] - 2.0 / 3.0).abs() <= 1e-15);
        assert!(dist(k.points()[last], [1.5, 0.5]) <= 1e-15);
        assert_eq!(k.points()[1], [1.0, 1.0]);
        assert_eq!(k.points()[2 - last], [0.0, 0.0]);
    }
}

/// A last weight of `2^-40` with a knot outside the end by `e = 2^-52`: the end takes `e / (2 + e)`
/// of the point before it, which weighs `2^40` times as much, so it stands at `y = 1 / 8193`, not on
/// the last point. The end evaluated before and after clamping, and turned round.
#[test]
fn a_light_end_keeps_its_heavy_neighbour_s_share_when_clamped() {
    let light = fmath::powi(2.0, -40);
    let knots = [-1.0, -1.0, -1.0, 1.0, 1.0 + f64::EPSILON, 2.0];
    let at = vec![[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]];
    let c = NurbsCurve::new(kv(2, &knots), at, Some(vec![1.0, 1.0, light])).unwrap();
    let want = [16385.0 / 8193.0, 1.0 / 8193.0];
    let k = c.clamped().unwrap();
    assert!(k.knot_vector().is_clamped());
    for c in [&c, &k] {
        assert!(dist(c.point(1.0, BELOW).unwrap(), want) <= 1e-15);
    }
    assert!(dist(*k.points().last().unwrap(), want) <= 1e-15);
    let turned = c.reversed();
    let k = turned.clamped().unwrap();
    assert!(k.knot_vector().is_clamped());
    for c in [&turned, &k] {
        assert!(dist(c.point(-1.0, ABOVE).unwrap(), want) <= 1e-15);
    }
    assert!(dist(k.points()[0], want) <= 1e-15);
}

/// A last span of half a rounding of its end, 1: as long a step past the end comes back to it. The
/// end lies 1/3 of the way from the last point but one to the last, the span's share of it and the
/// one after; so does the start of the curve turned round about 0.
#[test]
fn an_unclamped_end_after_half_a_rounding_is_clamped() {
    let (e, h) = (f64::EPSILON, 1.0 - 0.5 * f64::EPSILON);
    let at = [[0.0, 0.0], [1.0, 1.0], [2.0, 0.0], [3.0, 0.0], [4.0, 0.0]];
    let knots = [0.0, 0.0, 0.0, h, h, 1.0, 1.0 + e, 2.0];
    let c = NurbsCurve::new(kv(2, &knots), at.to_vec(), None).unwrap();
    let k = c.clamped().unwrap();
    assert_eq!(k.knots(), [0.0, 0.0, 0.0, h, h, 1.0, 1.0, 1.0]);
    assert!(dist(*k.points().last().unwrap(), [3.0 + 1.0 / 3.0, 0.0]) <= 4e-15);
    let turned = knots.iter().rev().map(|&k| -k).collect::<Vec<_>>();
    let points = at.iter().rev().copied().collect();
    let k = NurbsCurve::new(kv(2, &turned), points, None)
        .unwrap()
        .clamped()
        .unwrap();
    assert_eq!(k.knots(), [-1.0, -1.0, -1.0, -h, -h, 0.0, 0.0, 0.0]);
    assert!(dist(k.points()[0], [3.0 + 1.0 / 3.0, 0.0]) <= 4e-15);
}

/// A trim `1e-7` beside the middle knot of a radius-16 half circle keeps the short span
/// (`trimmed` removes no span), and the piece stays on the circle.
#[test]
fn a_trim_beside_a_knot_keeps_its_short_span_on_the_circle() {
    let r = 16.0;
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let c = NurbsCurve::new(
        kv(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]),
        vec![[r, 0.0], [r, r], [0.0, r], [-r, r], [-r, 0.0]],
        Some(vec![1.0, h, 1.0, h, 1.0]),
    )
    .unwrap();
    for (lo, hi) in [(0.5 - 1e-7, 0.9), (0.1, 0.5 + 1e-7)] {
        let t = c.trimmed(ext(lo, hi)).unwrap();
        let mut unique: Vec<f64> = t.knots().to_vec();
        unique.dedup();
        assert_eq!(unique, vec![lo, 0.5, hi]);
        for u in samples(t.domain(), 64).chain([0.5]) {
            let p = t.point(u, BELOW).unwrap();
            let off = ((p[0] * p[0] + p[1] * p[1]).sqrt() - r).abs();
            assert!(off < 1e-12 * r, "{u}: {off}");
        }
    }
}

/// The pin's ops `curve_knots::remove_knot` (#23664): one copy removed whatever it moves
/// (`remove_one`: `remove_knot(t, 1, f64::MAX)`), then its certified bound against the curve as
/// it was compared with the caller's tolerance: kept within it, else refused with the bound.
/// Here: at any bound the removal is made and its bound is the one a looser tolerance reports,
/// the curve is the same, and a tolerance below the bound keeps the knot.
#[test]
fn a_removal_at_any_bound_reports_the_bound_a_tolerance_is_held_to() {
    let c = cubic();
    let any = c.remove_knot(1.0, 1, f64::MAX).unwrap();
    assert_eq!(any.removed, 1);
    let within = c.remove_knot(1.0, 1, any.bound).unwrap();
    assert_eq!(within.removed, 1);
    assert_eq!(within.curve, any.curve);
    assert_eq!(within.bound, any.bound);
    let below = c.remove_knot(1.0, 1, any.bound.next_down()).unwrap();
    assert_eq!(below.removed, 0);
    assert_eq!(below.curve, c);
    assert_eq!(deviation::distance(&c, &any.curve).unwrap(), any.bound);
}

/// PF2922: a polynomial curve's removal is bounded over the spans the removals change, not the
/// whole curve. Outside them the curves agree bit for bit, so the bound must be the whole
/// curve's [`deviation::distance`] to the bit: on a long cubic with simple, double and triple
/// knots, clamped and unclamped, for every inner knot and every count of its copies.
#[test]
fn a_removal_is_bounded_on_the_spans_it_changes_as_on_the_whole_curve() {
    let point = |i: usize| {
        let t = i as f64;
        [t, (1.3 * t).sin() * 2.0 + 0.1 * t, (0.7 * t).cos() * 3.0]
    };
    let clamped = NurbsCurve::new(
        kv(
            3,
            &[
                0.0, 0.0, 0.0, 0.0, 0.1, 0.2, 0.3, 0.3, 0.3, 0.45, 0.5, 0.6, 0.6, 0.7, 0.8, 0.9,
                1.0, 1.0, 1.0, 1.0,
            ],
        ),
        (0..16).map(point).collect(),
        None,
    )
    .unwrap();
    let unclamped = NurbsCurve::new(
        kv(3, &(0..15).map(|i| i as f64).collect::<Vec<_>>()),
        (0..11).map(point).collect(),
        None,
    )
    .unwrap();
    let mut checked = 0;
    for c in [clamped, unclamped] {
        let (lo, hi) = c.knot_vector().ends();
        let mut inner: Vec<f64> = c
            .knots()
            .iter()
            .copied()
            .filter(|&u| lo < u && u < hi)
            .collect();
        inner.dedup();
        for u in inner {
            // The largest bound of the removals so far: the tolerance that lets them all go.
            let mut most = 0.0_f64;
            for times in 1..=c.knot_vector().multiplicity(u) {
                let r = c.remove_knot(u, times, f64::MAX).unwrap();
                assert_eq!(r.removed, times, "{u} x{times}");
                let whole = deviation::distance(&c, &r.curve).unwrap();
                assert_eq!(r.bound, whole, "{u} x{times}");
                // The tolerance is held to those bounds: at the largest every copy goes, below
                // it not all.
                most = most.max(whole);
                assert_eq!(c.remove_knot(u, times, most).unwrap().removed, times);
                assert!(c.remove_knot(u, times, most.next_down()).unwrap().removed < times);
                checked += 1;
            }
        }
    }
    assert_eq!(checked, 19);
}
