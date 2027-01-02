// Written for solidcorex. Apache-2.0.
//! SolidCraft's `kernel-solidcore/src/offset_curve_tests.rs` (batch B12 of PF3018): the
//! kernel part of its `offset_on_face`, a curve on a face offset along the face, is
//! [`geodesic_offset`]. Its edge picks and words are the app's; its `offset_curve_refusals`
//! (a distance not above zero, a bad tolerance, an offset leaving the face) are
//! `geodesic_offset.rs`'s `an_offset_off_the_surface_and_bad_inputs_are_refused`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};
use scx_num::fmath;
use std::sync::Arc;

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{
    Cylinder, GeodesicOffset, GeodesicOffsetError, PastSide, Plane, Side, Surface, geodesic_offset,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn offset(
    s: &Surface,
    dom: &Extent2d,
    c: &Curve,
    over: Extent1d,
    d: f64,
    side: Side,
    tol: f64,
) -> Result<GeodesicOffset, GeodesicOffsetError> {
    geodesic_offset(
        s,
        dom,
        c,
        over,
        mm(d),
        side,
        PastSide::Settled,
        mm(tol),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// The offset to the side that stays on the surface, the other leaving it.
fn on_the_face(
    s: &Surface,
    dom: &Extent2d,
    c: &Curve,
    over: Extent1d,
    d: f64,
    tol: f64,
) -> GeodesicOffset {
    let [l, r] = [Side::Left, Side::Right].map(|side| offset(s, dom, c, over, d, side, tol));
    match (l, r) {
        (Ok(o), Err(GeodesicOffsetError::LeavesSurface))
        | (Err(GeodesicOffsetError::LeavesSurface), Ok(o)) => o,
        (l, r) => panic!("{l:?} / {r:?}"),
    }
}

fn along(o: &GeodesicOffset, over: Extent1d, n: u32) -> Vec<Point3> {
    (0..=n)
        .map(|i| o.curve.point(over.evaluate(f64::from(i) / f64::from(n))))
        .collect()
}

/// The arc of radius 29 about (20, -21) from (40, 0) over (20, 8) to (0, 0): its start angle.
fn start() -> f64 {
    fmath::atan2(21.0, 20.0)
}

/// `offset_on_the_scratch_sheet_is_the_unrolled_offset_not_the_projection`: the sheet is that
/// arc extruded 30 up z, a cylinder of radius 29. Its edge at x = 0 offset 10 along it is the
/// line where the angle from the centre has turned by 10/29: x = 8.276, not the projection's
/// 10. Its arc edge at z = 0 offset 12 is the same arc at z = 12, 29 (pi - 2 start) long.
#[test]
fn offset_on_the_scratch_sheet_is_the_unrolled_offset_not_the_projection() {
    let cyl = Cylinder::new(at([20.0, -21.0, 0.0]), mm(29.0), Sense::Forward).unwrap();
    let a0 = start();
    // the cylinder's u is not the angle: its box from STEP's (angle, height)
    let (lo, hi) = (
        cyl.from_step(Point2::new(a0, 0.0)),
        cyl.from_step(Point2::new(PI - a0, 30.0)),
    );
    let s = Surface::Cylinder(cyl);
    let dom = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
    let edge =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 30.0)).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let o = on_the_face(&s, &dom, &edge, over, 10.0, 1e-6);
    let phi = fmath::atan2(21.0, -20.0) - 10.0 / 29.0;
    let (x, y) = (
        20.0 + 29.0 * fmath::cos(phi),
        -21.0 + 29.0 * fmath::sin(phi),
    );
    assert!(
        (x - 8.276).abs() < 1e-3 && (10.0 - x - 1.724).abs() < 1e-3,
        "{x}"
    );
    let pts = along(&o, over, 64);
    for p in &pts {
        assert!(
            (p.x - x).abs() < 1e-6 && (p.y - y).abs() < 1e-6,
            "{p:?} vs {x} {y}"
        );
    }
    assert!(
        pts[0].z.abs() < 1e-6 && (pts[64].z - 30.0).abs() < 1e-6,
        "{pts:?}"
    );

    let sweep = PI - 2.0 * a0;
    let arc = Curve::Circle(Circle::new(at([20.0, -21.0, 0.0]), mm(29.0), Sense::Forward).unwrap());
    let over = Extent1d::new(a0, PI - a0).unwrap();
    let o = on_the_face(&s, &dom, &arc, over, 12.0, 1e-6);
    let pts = along(&o, over, 4000);
    let length: f64 = pts.windows(2).map(|w| (w[1] - w[0]).length()).sum();
    assert!((length - 29.0 * sweep).abs() < 1e-3, "{length}");
    for p in &pts {
        assert!((p.z - 12.0).abs() < 1e-6, "{p:?}");
        assert!(
            (fmath::hypot(p.x - 20.0, p.y + 21.0) - 29.0).abs() < 1e-6,
            "{p:?}"
        );
    }
}

/// `offset_of_a_cylinders_rim_is_the_circle_up_its_side`: an r 5, 20 tall cylinder's bottom rim
/// offset 6 up its side is the circle of radius 5 at z = 6, 2 pi 5 long; the other way leaves
/// the face.
#[test]
fn offset_of_a_cylinders_rim_is_the_circle_up_its_side() {
    let cyl = Cylinder::new(at([0.0; 3]), mm(5.0), Sense::Forward).unwrap();
    let period = cyl.domain().u.period().unwrap();
    let s = Surface::Cylinder(cyl);
    let dom = Extent2d::from_bounds(0.0, 0.0, period, 20.0).unwrap();
    let rim = Curve::Circle(Circle::new(at([0.0; 3]), mm(5.0), Sense::Forward).unwrap());
    let over = Extent1d::new(0.0, TAU).unwrap();
    let o = on_the_face(&s, &dom, &rim, over, 6.0, 1e-6);
    let pts = along(&o, over, 4000);
    let total: f64 = pts.windows(2).map(|w| (w[1] - w[0]).length()).sum();
    assert!((total - TAU * 5.0).abs() < 1e-3, "{total}");
    for p in &pts {
        assert!(
            (p.z - 6.0).abs() < 1e-6 && (fmath::hypot(p.x, p.y) - 5.0).abs() < 1e-6,
            "{p:?}"
        );
    }
}

/// `offset_past_the_radius_inward_folds_and_is_refused`: a disc of radius 10's rim offset 12
/// inward passes the centre and folds: refused. (By 3 inward it is the circle of radius 7.)
#[test]
fn offset_past_the_radius_inward_folds_and_is_refused() {
    let s = Surface::Plane(Plane::new(at([0.0; 3])));
    let dom = Extent2d::from_bounds(-10.0, -10.0, 10.0, 10.0).unwrap();
    let rim = Curve::Circle(Circle::new(at([0.0; 3]), mm(10.0), Sense::Forward).unwrap());
    let over = Extent1d::new(0.0, TAU).unwrap();
    let o = on_the_face(&s, &dom, &rim, over, 3.0, 1e-6);
    let inward = if offset(&s, &dom, &rim, over, 3.0, Side::Left, 1e-6).is_ok() {
        Side::Left
    } else {
        Side::Right
    };
    for p in along(&o, over, 64) {
        assert!((fmath::hypot(p.x, p.y) - 7.0).abs() < 1e-6, "{p:?}");
    }
    assert_eq!(
        offset(&s, &dom, &rim, over, 12.0, inward, 1e-6).unwrap_err(),
        GeodesicOffsetError::Folds
    );
}

/// `offset_on_a_ruled_loft_reports_its_deviation`: the arc at z = 0 ruled to the line from
/// (40, 0, 30) to (0, 0, 30), a surface that twists; the arc offset 8 up it, at a tolerance of
/// 0.01, reports a deviation within it, and every point is 8 along the face from the bottom
/// edge, so straight up no more than 8 (and, the face leaning at most 8 in 30, above 4).
/// (SolidCraft's loft pairs the sections its own way; here the ruling joins the arc's and the
/// line's points at equal rational parameters.)
#[test]
fn offset_on_a_ruled_loft_reports_its_deviation() {
    let a0 = start();
    let w = fmath::sin(a0); // cos of the half sweep, pi/2 - a0
    let top = -21.0 + 29.0 / w;
    let points = vec![
        [40.0, 0.0, 0.0],
        [40.0, 0.0, 30.0],
        [20.0, top, 0.0],
        [20.0, 0.0, 30.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 30.0],
    ];
    let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(ku, kv, Net::new(3, 2, points).unwrap(), Some(weights)).unwrap();
    let dom = n.domain();
    let s = Surface::Nurbs(Arc::new(n));
    let mid = s.point(Point2::new(0.5, 0.0));
    assert!(
        (mid - Point3::new(20.0, 8.0, 0.0)).length() < 1e-9,
        "{mid:?}"
    );
    let arc = Curve::Circle(Circle::new(at([20.0, -21.0, 0.0]), mm(29.0), Sense::Forward).unwrap());
    let over = Extent1d::new(a0, PI - a0).unwrap();
    let o = on_the_face(&s, &dom, &arc, over, 8.0, 0.01);
    assert!(o.worst.mm() <= 0.01, "{o:?}");
    for p in along(&o, over, 32) {
        assert!(p.z <= 8.0 + 1e-6 && p.z > 4.0, "{p:?}");
    }
}
