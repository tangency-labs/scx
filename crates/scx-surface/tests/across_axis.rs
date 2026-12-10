// Written for solidcorex. Apache-2.0.
//! `intersect_curve` for a NURBS curve that runs across a revolution's axis through its pole
//! (row PF2641: a bent sweep's section edge across the bend's axis): read from the two
//! turned generators, not refused at the pole where the surface's net collapses.
//!
//! The surface is a cone: the line from the apex `(0, 0, 1)` on the `z` axis out to
//! `(0, 2, 0)`, turned about `z`, its points those with `z = 1 - r / 2` for `r` their distance
//! from the axis. Truth is that equation: a curve point is on the cone where it holds.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{
    Contact, CurveSurfaceHit, Procedural, Revolution, Surface, intersect_curve, reads_exactly_along,
};

const TOL: f64 = 1e-7;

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
    assert!(reads_exactly_along(c, &ce, &cone()));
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
