// Written for solidcorex. Apache-2.0.
//! `intersect_curve` for a NURBS curve that runs across a revolution's axis through its pole
//! (row PF2641: a bent sweep's section edge across the bend's axis): read from the two
//! turned generators, not refused at the pole where the surface's net collapses.
//!
//! The surface is a cone: the line from the apex `(0, 0, 1)` on the `z` axis out to
//! `(0, 2, 0)`, turned about `z`, its points those with `z = 1 - r / 2` for `r` their distance
//! from the axis. Truth is that equation: a curve point is on the cone where it holds.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{
    Contact, CurveSurfaceHit, Procedural, Revolution, Surface, SurfaceError, intersect_curve,
    read_as, reads_exactly_along,
};

const TOL: f64 = 1e-7;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(TOL)).unwrap()
}

/// The cone over its whole generator, its pole at `v = 0`.
fn cone() -> Surface {
    let g: Curve = Line::new(Point3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 2.0, -1.0))
        .unwrap()
        .into();
    let r = Revolution::new(
        &g,
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
}

/// The polyline through `points`, one span a unit of `t`.
fn polyline(points: &[[f64; 3]]) -> Curve {
    let n = points.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None).unwrap(),
    ))
}

/// How far the point is off the cone, along `z`.
fn off(p: Point3) -> f64 {
    (p.z - (1.0 - 0.5 * (p.x * p.x + p.y * p.y).sqrt())).abs()
}

fn hits(c: &Curve, turn: [f64; 2]) -> Vec<CurveSurfaceHit> {
    let Curve::Nurbs(n) = c else { unreachable!() };
    let ce = n.domain();
    let se = Extent2d::from_bounds(turn[0], 0.0, turn[1], 1.0).unwrap();
    assert!(reads_exactly_along(c, &ce, &cone(), res()));
    intersect_curve(
        c,
        &ce,
        &cone(),
        &se,
        Resolution::new(Length::from_mm(TOL)).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn overlaps(h: &[CurveSurfaceHit]) -> Vec<Extent1d> {
    h.iter()
        .filter_map(|x| match x {
            CurveSurfaceHit::Overlap { t } => Some(*t),
            CurveSurfaceHit::Point { .. } => None,
        })
        .collect()
}

/// The section of the cone by the `xz` plane, across its pole: on the cone wherever the
/// face turns through, over the half the generator turns into.
fn across() -> Curve {
    polyline(&[[-2.0, 0.0, 0.0], [0.0, 0.0, 1.0], [2.0, 0.0, 0.0]])
}

#[test]
fn a_section_across_the_pole_lies_on_the_whole_cone() {
    let c = across();
    for t in [0.0, 0.3, 1.0, 1.7, 2.0] {
        assert!(off(c.point(t)) <= 1e-15);
    }
    let h = hits(&c, [0.0, 1.0]);
    let o = overlaps(&h);
    assert_eq!(o.len(), 2, "{h:?}");
    assert!(
        h.iter()
            .all(|x| matches!(x, CurveSurfaceHit::Overlap { .. })),
        "{h:?}"
    );
    let (lo, hi) = (o[0], o[1]);
    assert!(
        lo.min().abs() <= TOL && (lo.max() - 1.0).abs() <= TOL,
        "{lo:?}"
    );
    assert!(
        (hi.min() - 1.0).abs() <= TOL && (hi.max() - 2.0).abs() <= TOL,
        "{hi:?}"
    );
}

/// The generator stands at `+y` at `u = 0`; a face over the first half turn holds the `-x`
/// half (a quarter turn on), not the `+x` half (three quarters on): one overlap, the other
/// half meeting the face only at the pole, inside the overlap.
#[test]
fn a_half_turn_face_holds_one_half_of_the_section() {
    let h = hits(&across(), [0.0, 0.5]);
    let o = overlaps(&h);
    assert_eq!(h.len(), 1, "{h:?}");
    assert!(
        o[0].min().abs() <= TOL && (o[0].max() - 1.0).abs() <= TOL,
        "{o:?}"
    );
}

/// A line across the axis through the pole, square to the axis: it touches the cone at the
/// pole only, from outside on both sides.
#[test]
fn a_line_through_the_pole_touches_it() {
    let c = polyline(&[[-2.0, 0.0, 1.0], [2.0, 0.0, 1.0]]);
    for t in [0.0, 0.25, 0.75, 1.0] {
        assert!(off(c.point(t)) > 0.1);
    }
    let h = hits(&c, [0.0, 1.0]);
    assert_eq!(h.len(), 1, "{h:?}");
    let CurveSurfaceHit::Point {
        t, point, contact, ..
    } = h[0]
    else {
        panic!("{h:?}");
    };
    assert!((t - 0.5).abs() <= 1e-6, "{t}");
    assert!((point - Point3::new(0.0, 0.0, 1.0)).length() <= TOL);
    assert_eq!(contact, Contact::Tangent);
}

/// The same line lifted off the pole: no meeting.
#[test]
fn a_line_across_the_axis_above_the_pole_misses() {
    let c = polyline(&[[-2.0, 0.0, 1.5], [2.0, 0.0, 1.5]]);
    assert!(hits(&c, [0.0, 1.0]).is_empty());
}

// ---------------------------------------------------------------- a circle on a spindle (PF3573)

/// The circle about `(2, 0, 0)` of radius 3 in the `xz` plane, from its lower crossing of the
/// `z` axis `(0, 0, -sqrt 5)` round through `(5, 0, 0)`: the spindle's generator circle.
fn generator_circle() -> Curve {
    moved_circle(0.0)
}

/// The generator circle with its centre moved by `dx` along `x`.
fn moved_circle(dx: f64) -> Curve {
    let o = Point3::new(2.0 + dx, 0.0, 0.0);
    let to_pole = Vec3::new(-2.0, 0.0, -(5.0_f64).sqrt());
    Curve::Circle(
        Circle::new(
            Frame::new(o, Vec3::new(0.0, -1.0, 0.0), to_pole).unwrap(),
            Length::from_mm(3.0),
            Sense::Forward,
        )
        .unwrap(),
    )
}

/// The angle of the generator circle's arc outside the axis, pole to pole: the whole turn
/// less the arc inside, `2 acos(2/3)`.
fn apple_arc() -> f64 {
    TAU - 2.0 * fmath::acos(2.0 / 3.0)
}

/// The spindle torus's outer part (a bent sweep's side past the bend's axis, PF3573): the
/// generator circle's arc outside the axis, as its exact NURBS form, turned about `z`.
fn spindle() -> Surface {
    let form = generator_circle()
        .nurbs_form(Extent1d::new(0.0, apple_arc()).unwrap())
        .unwrap()
        .curve;
    let range = form.domain();
    let r = Revolution::new(
        &Curve::Nurbs(form),
        range,
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
}

/// How far the point is off the spindle's wall: its distance in its meridian half-plane from
/// the generator circle.
fn off_spindle(p: Point3) -> f64 {
    let r = (p.x * p.x + p.y * p.y).sqrt();
    (((r - 2.0) * (r - 2.0) + p.z * p.z).sqrt() - 3.0).abs()
}

/// The half turn of the spindle a bent sweep's side turns through.
fn half_turn(s: &Surface) -> Extent2d {
    let Surface::Procedural(q) = s else {
        unreachable!()
    };
    let range = match q.definition() {
        scx_surface::Definition::Revolution(r) => r.range(),
        _ => unreachable!(),
    };
    Extent2d::from_bounds(0.0, range.min(), 0.5, range.max()).unwrap()
}

fn spindle_hits(c: &Curve, ce: Extent1d) -> Vec<CurveSurfaceHit> {
    let s = spindle();
    assert!(reads_exactly_along(c, &ce, &s, res()));
    intersect_curve(
        c,
        &ce,
        &s,
        &half_turn(&s),
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The circle against the spindle read as stage 2 reads a face no closed form takes against
/// it: through the net, the resolution widened by the net's bound.
fn net_hits(c: &Curve, ce: Extent1d) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let s = spindle();
    assert!(!reads_exactly_along(c, &ce, &s, res()));
    let se = half_turn(&s);
    let (net, gap) = read_as(
        &s,
        &se,
        TOL,
        scx_num::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(matches!(*net, Surface::Nurbs(_)));
    intersect_curve(
        c,
        &ce,
        &net,
        &se,
        Resolution::new(Length::from_mm(TOL + gap)).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// The wall's own rim circle, the whole turn of it (a stretch's end circle where the bent
/// sweep's side starts, tangent to the side's wall along the arc): on the wall over the arc
/// outside the axis, pole to pole, and nowhere else (the arc inside the axis meets the half
/// turned generator only at the poles, the overlap's ends).
#[test]
fn a_circle_on_a_spindle_rim_overlaps_it_over_its_arc() {
    let c = generator_circle();
    let a = apple_arc();
    for t in [0.0, 0.3 * a, 0.7 * a, a] {
        assert!(off_spindle(c.point(t)) <= 1e-14);
    }
    assert!(off_spindle(c.point(0.5 * (a + TAU))) > 0.1);
    let h = spindle_hits(&c, Extent1d::new(0.0, TAU).unwrap());
    let o = overlaps(&h);
    assert_eq!(o.len(), 1, "{h:?}");
    assert!(
        o[0].min().abs() <= 1e-6 && (o[0].max() - a).abs() <= 1e-6,
        "{o:?}"
    );
    for x in &h {
        if let CurveSurfaceHit::Point { point, .. } = x {
            assert!(fmath::hypot(point.x, point.y) <= 1e-6, "{h:?}");
        }
    }
}

/// A circle in the meridian plane crossing the wall's generator: the two crossings of the two
/// circles, `x = 4.6875`, `z = +-sqrt(9 - 2.6875^2)`, at the turn's start. The generator is
/// no arc of it, so the circle keeps the net (edge-review-1).
#[test]
fn a_meridian_circle_crosses_a_spindle_twice() {
    let c = Curve::Circle(
        Circle::new(
            Frame::new(
                Point3::new(4.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            Length::from_mm(1.5),
            Sense::Forward,
        )
        .unwrap(),
    );
    let h = net_hits(&c, Extent1d::new(0.0, TAU).unwrap()).unwrap();
    assert_eq!(h.len(), 2, "{h:?}");
    let z = (9.0 - 2.6875_f64 * 2.6875).sqrt();
    let mut zs: Vec<f64> = h
        .iter()
        .map(|x| match *x {
            CurveSurfaceHit::Point {
                point, contact, uv, ..
            } => {
                assert_eq!(contact, Contact::Crossing);
                assert!(uv.x.abs() <= 1e-12, "{uv:?}");
                assert!((point.x - 4.6875).abs() <= 1e-9, "{point:?}");
                assert!(off_spindle(point) <= 1e-9);
                point.z
            }
            CurveSurfaceHit::Overlap { .. } => panic!("{h:?}"),
        })
        .collect();
    zs.sort_by(f64::total_cmp);
    assert!(
        (zs[0] + z).abs() <= 1e-9 && (zs[1] - z).abs() <= 1e-9,
        "{zs:?}"
    );
}

/// The spindle torus's inner part (PF3147: a tight bend's far side, the section's lens past
/// the bend's axis): the generator circle's arc inside the axis, on the far side of the axis
/// from the circle's centre, as its exact NURBS form, turned about `z`.
fn lemon() -> Surface {
    let form = generator_circle()
        .nurbs_form(Extent1d::new(apple_arc(), TAU).unwrap())
        .unwrap()
        .curve;
    let range = form.domain();
    let r = Revolution::new(
        &Curve::Nurbs(form),
        range,
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
}

/// The generator circle's whole turn against the lemon (PF3147: the section circle at a
/// tight bend's end, read from a seam square to the path's plane, against the bend's far
/// side), whose generator lies in the half of the circle's plane away from its centre: on the
/// wall over the arc inside the axis, pole to pole, and nowhere else (the arc outside meets
/// the lemon's generator turned into its half only at the poles). Before, the route tried
/// only the centre's half and the net left it undecided at a pole.
#[test]
fn a_circle_on_a_lemon_rim_overlaps_it_over_its_arc_past_the_axis() {
    let c = generator_circle();
    let a = apple_arc();
    let off_lemon = |p: Point3| {
        let r = -(p.x * p.x + p.y * p.y).sqrt();
        (((r - 2.0) * (r - 2.0) + p.z * p.z).sqrt() - 3.0).abs()
    };
    for t in [a, 0.3 * a + 0.7 * TAU, 0.7 * a + 0.3 * TAU, TAU] {
        assert!(off_lemon(c.point(t)) <= 1e-14);
    }
    let s = lemon();
    let ce = Extent1d::new(0.0, TAU).unwrap();
    assert!(reads_exactly_along(&c, &ce, &s, res()));
    let h = intersect_curve(
        &c,
        &ce,
        &s,
        &half_turn(&s),
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let o = overlaps(&h);
    assert_eq!(o.len(), 1, "{h:?}");
    assert!(
        (o[0].min() - a).abs() <= 1e-6 && (o[0].max() - TAU).abs() <= 1e-6,
        "{o:?}"
    );
    for x in &h {
        if let CurveSurfaceHit::Point { point, .. } = x {
            assert!(fmath::hypot(point.x, point.y) <= 1e-6, "{h:?}");
        }
    }
}

/// The generator circle with its centre moved off the wall's by under the tolerance: the
/// generator is still proved an arc of it, so the closed form takes it, an overlap from the
/// pole round the arc outside the axis.
#[test]
fn a_circle_within_the_tolerance_of_the_spindle_rim_overlaps_it() {
    let a = apple_arc();
    for dx in [0.4 * TOL, 0.9 * TOL] {
        let h = spindle_hits(&moved_circle(dx), Extent1d::new(0.0, TAU).unwrap());
        let o = overlaps(&h);
        assert!(
            o.iter()
                .any(|o| o.min().abs() <= 1e-6 && (o.max() - a).abs() <= 1e-6),
            "{dx:e}: {h:?}"
        );
    }
}

/// The generator circle with its centre moved off the wall's by 3 and 30 tolerances
/// (edge-review-1): the generator is no arc of it within the tolerance, so the circle keeps
/// the net. Over the two stretches where it runs within the tolerance of the wall the
/// net reads overlaps at 30 tolerances, and leaves it undecided at 3; the meetings read
/// both as two crossings, which no answer here may be.
#[test]
fn a_circle_off_the_spindle_rim_keeps_the_net() {
    let ce = Extent1d::new(0.0, TAU).unwrap();
    let far = net_hits(&moved_circle(30.0 * TOL), ce).unwrap();
    let o = overlaps(&far);
    assert_eq!((o.len(), far.len()), (2, 2), "{far:?}");
    for (o, [lo, hi]) in o.iter().zip([[0.69, 0.77], [3.83, 3.91]]) {
        assert!(o.min() > lo && o.max() < hi, "{far:?}");
    }
    match net_hits(&moved_circle(3.0 * TOL), ce) {
        Err(SurfaceError::Undecided { .. }) => {}
        Ok(h) => assert!(!overlaps(&h).is_empty(), "{h:?}"),
        Err(x) => panic!("{x:?}"),
    }
}

/// PF3544: a line along the cone's axis, through its apex, meets the face at the apex only,
/// whatever turn the face covers: every turned generator stands one distance from an axis
/// point, so the line is read against the generator at the face's first `u`. The surface's
/// net collapses there and cannot place a foot of an axis point. The line crosses the cone
/// there (PF3544 review: it does not pass from the generator to its mirror, as a curve in a
/// half-plane does at the pole, so its tangent and the generator's decide: a crossing).
#[test]
fn a_line_along_the_axis_meets_the_cone_at_its_apex() {
    let c: Curve = Line::new(Point3::new(0.0, 0.0, -1.0), Vec3::new(0.0, 0.0, 3.0))
        .unwrap()
        .into();
    let ce = Extent1d::new(0.0, 1.0).unwrap();
    for turn in [[0.0, 1.0], [0.0, 0.25], [0.6, 0.9]] {
        let se = Extent2d::from_bounds(turn[0], 0.0, turn[1], 1.0).unwrap();
        let h = intersect_curve(
            &c,
            &ce,
            &cone(),
            &se,
            res(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(h.len(), 1, "{turn:?}: {h:?}");
        let CurveSurfaceHit::Point { t, contact, .. } = h[0] else {
            panic!("{turn:?}: {h:?}");
        };
        assert!((t - 2.0 / 3.0).abs() * 3.0 <= TOL, "{turn:?}: {t}");
        assert_eq!(contact, Contact::Crossing, "{turn:?}");
    }
}
