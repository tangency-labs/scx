// Written for solidcorex. Apache-2.0.
//! `intersect_curve` against a procedural revolution of a line skew to its axis (a one-sheet
//! hyperboloid, the wall an edge sweeps turning about a line it neither meets nor parallels,
//! BB2): read by its closed form, not refused.
//!
//! Truth, independent of the intersector: the generator itself. A point at axial height `h`
//! is on the surface where its distance from the axis is that of the generator's point at
//! the same height, so the sign of the difference along the curve changes at each crossing;
//! the crossings are counted by dense sampling of that sign, and each hit is checked on the
//! surface by the surface's own evaluation at the hit's uv.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_base::hash::Rng;
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    CurveSurfaceHit, Procedural, Revolution, Surface, intersect_curve, reads_exactly,
};

fn range(rng: &mut Rng, lo: f64, hi: f64) -> f64 {
    lo + (hi - lo) * rng.next_f64()
}

const ORIGIN: Point3 = Point3::new(0.3, -0.2, 0.1);
const RANGE: [f64; 2] = [-2.0, 3.0];

fn axis() -> Vec3 {
    Vec3::new(0.2, 0.1, 1.0).normalized().unwrap().as_vec()
}

/// The generator `o + s d`.
fn generator() -> (Point3, Vec3) {
    (Point3::new(2.0, 0.5, -1.0), Vec3::new(0.3, 1.1, 0.8))
}

fn wall() -> Surface {
    let (o, d) = generator();
    let g: Curve = Line::new(o, d).unwrap().into();
    let r = Revolution::new(
        &g,
        Extent1d::new(RANGE[0], RANGE[1]).unwrap(),
        ORIGIN,
        axis(),
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
}

fn se() -> Extent2d {
    Extent2d::from_bounds(0.0, RANGE[0], 1.0, RANGE[1]).unwrap()
}

/// The signed gap from the surface by the generator (positive outside), or `None` above or
/// below the generator's range.
fn gap(p: Point3) -> Option<f64> {
    let a = axis();
    let (o, d) = generator();
    let radial = |v: Vec3| v - a * v.dot(a);
    let h = (p - ORIGIN).dot(a);
    let s = (h - (o - ORIGIN).dot(a)) / d.dot(a);
    (RANGE[0]..=RANGE[1])
        .contains(&s)
        .then(|| radial(p - ORIGIN).length() - radial(o + d * s - ORIGIN).length())
}

fn hits(c: &Curve, ce: Extent1d) -> Vec<CurveSurfaceHit> {
    intersect_curve(
        c,
        &ce,
        &wall(),
        &se(),
        Resolution::new(Length::from_mm(1e-7)).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// Each hit lies on the curve at its `t` and on the surface at its uv; the number of
/// crossings is the number of sign changes of [`gap`] along the curve.
#[track_caller]
fn check(c: &Curve, ce: Extent1d) {
    let s = wall();
    let found = hits(c, ce);
    for h in &found {
        let CurveSurfaceHit::Point { t, uv, point, .. } = h else {
            panic!("an overlap where the curve crosses: {h:?}");
        };
        assert!(
            (c.point(*t) - *point).length() < 1e-9,
            "off the curve: {h:?}"
        );
        assert!(
            (s.point(*uv) - *point).length() < 1e-7,
            "off the surface: {h:?}"
        );
    }
    let n = 20_000;
    let mut changes = 0;
    let mut last: Option<f64> = None;
    for i in 0..=n {
        let t = ce.min() + (ce.max() - ce.min()) * f64::from(i) / f64::from(n);
        let g = gap(c.point(t));
        if let (Some(a), Some(b)) = (last, g)
            && a * b < 0.0
        {
            changes += 1;
        }
        last = g;
    }
    assert_eq!(found.len(), changes, "hits {found:?}");
}

#[test]
fn the_turned_line_is_read_exactly() {
    assert!(reads_exactly(&wall()));
}

/// Lines through the waist region at random, against the generator's sign changes.
#[test]
fn lines_cross_the_wall_where_the_generator_says() {
    let mut rng = Rng::new(7);
    let mut any = 0;
    for _ in 0..60 {
        let p = Point3::new(
            range(&mut rng, -3.0, 3.0),
            range(&mut rng, -3.0, 3.0),
            range(&mut rng, -2.0, 2.0),
        );
        let d = Vec3::new(
            range(&mut rng, -1.0, 1.0),
            range(&mut rng, -1.0, 1.0),
            range(&mut rng, -1.0, 1.0),
        );
        let Ok(l) = Line::new(p, d) else { continue };
        let c: Curve = l.into();
        let ce = Extent1d::new(-4.0, 4.0).unwrap();
        check(&c, ce);
        any += hits(&c, ce).len();
    }
    assert!(any > 20, "too few crossings to test: {any}");
}

/// Circles at random, against the generator's sign changes (a conic meets the quadric at
/// the roots of a quartic).
#[test]
fn circles_cross_the_wall_where_the_generator_says() {
    let mut rng = Rng::new(11);
    let mut any = 0;
    for _ in 0..40 {
        let o = Point3::new(
            range(&mut rng, -1.0, 1.0),
            range(&mut rng, -1.0, 1.0),
            range(&mut rng, -1.0, 1.0),
        );
        let z = Vec3::new(
            range(&mut rng, -1.0, 1.0),
            range(&mut rng, -1.0, 1.0),
            range(&mut rng, -1.0, 1.0),
        );
        let x = Vec3::new(
            range(&mut rng, -1.0, 1.0),
            range(&mut rng, -1.0, 1.0),
            range(&mut rng, -1.0, 1.0),
        );
        let Some(f) = Frame::new(o, z, x) else {
            continue;
        };
        let r = range(&mut rng, 1.0, 4.0);
        let c: Curve = Circle::new(f, Length::from_mm(r), Sense::Forward)
            .unwrap()
            .into();
        let ce = Extent1d::new(0.0, std::f64::consts::TAU).unwrap();
        check(&c, ce);
        any += hits(&c, ce).len();
    }
    assert!(any > 20, "too few crossings to test: {any}");
}

/// The generator turned a quarter lies on the surface: one overlap over its range.
#[test]
fn a_ruling_lies_on_the_wall() {
    let s = wall();
    let (a, b) = (
        s.point(scx_num::vector2d::Point2::new(0.25, -1.0)),
        s.point(scx_num::vector2d::Point2::new(0.25, 2.0)),
    );
    let c: Curve = Line::new(a, b - a).unwrap().into();
    let found = hits(&c, Extent1d::new(0.0, 1.0).unwrap());
    assert!(
        matches!(found.as_slice(), [CurveSurfaceHit::Overlap { t }] if (t.min()).abs() < 1e-9 && (t.max() - 1.0).abs() < 1e-9),
        "{found:?}"
    );
}

/// A face box one period up the turn (a turned wall whose first side sits on the seam, read
/// at `u` just under 1 and past it) is read through the net moved by the period: the same
/// points as the surface's there, with no gap.
#[test]
fn a_box_a_period_up_is_read_through_the_moved_net() {
    let s = wall();
    let uv = Extent2d::from_bounds(1.0 - 1e-15, -1.0, 1.02, 2.0).unwrap();
    let (read, gap) = scx_surface::read_as(
        &s,
        &uv,
        1e-7,
        scx_num::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(
        matches!(&*read, Surface::Nurbs(_)),
        "not read through the net"
    );
    assert!(gap <= 1e-12, "gap {gap}");
    for (u, v) in [(1.0, -1.0), (1.01, 0.5), (1.02, 2.0)] {
        let p = scx_num::vector2d::Point2::new(u, v);
        assert!((read.point(p) - s.point(p)).length() < 1e-9, "at {p:?}");
    }
}
