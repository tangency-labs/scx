// Written for solidcorex. Apache-2.0.
//! `Surface::past_sector` (PF5059): a box at an angle outside a face's sector of a surface of
//! revolution is past that side once its distance `rho sin d` from the side's plane through the
//! axis is above the margin, and not below it; a sector of half a turn or more proves nothing.

#![allow(missing_docs, clippy::unwrap_used)]

use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Surface, Torus};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A box `1e-6` across about `p`.
fn around(p: Point3) -> Extent3d {
    let h = Vec3::new(5e-7, 5e-7, 5e-7);
    Extent3d::from_corners(p - h, p + h).unwrap()
}

/// The distance of `p` from the plane through the frame's z axis and `q`.
fn off_plane(p: Point3, q: Point3) -> f64 {
    let o = frame().origin();
    let (a, b) = (p - o, q - o);
    let r = fmath::hypot(b.x, b.y);
    (a.x * b.y - a.y * b.x).abs() / r
}

/// The extent `[u0, u1]` (as fractions of a turn) by the whole of `v` from `v0` to `v1`.
fn over(s: &Surface, u0: f64, u1: f64, v0: f64, v1: f64) -> Extent2d {
    let t = s.domain().u.period().unwrap();
    Extent2d::from_corners(Point2::new(u0 * t, v0), Point2::new(u1 * t, v1)).unwrap()
}

fn at(s: &Surface, u: f64, v: f64) -> Point3 {
    let t = s.domain().u.period().unwrap();
    s.point(Point2::new(u * t, v))
}

#[test]
fn a_box_outside_a_torus_sector_is_past_the_side_it_lies_beyond_by_rho_sin_d() {
    let s: Surface = Torus::new(frame(), mm(5.0), mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let vt = s.domain().v.period().unwrap();
    let e = over(&s, 0.0, 0.125, 0.0, vt);
    // Below the sector's low side and above its high side, on the outer equator.
    for (u, side, end) in [(-0.03, 1, 0.0), (0.155, 2, 0.125)] {
        let p = at(&s, u, 0.0);
        let d = off_plane(p, at(&s, end, 0.0));
        assert!(d > 0.5, "{d}");
        assert_eq!(s.past_sector(&around(p), 0.0, &e, 0.9 * d), Some(side));
        assert_eq!(s.past_sector(&around(p), 0.0, &e, 1.1 * d), None);
    }
    // A point inside the sector is past nothing.
    assert_eq!(
        s.past_sector(&around(at(&s, 0.06, 0.0)), 0.0, &e, 0.0),
        None
    );
    // Half a turn or more: the sector no longer lies on one side of each end's plane.
    let wide = over(&s, 0.0, 0.6, 0.0, vt);
    assert_eq!(
        s.past_sector(&around(at(&s, -0.03, 0.0)), 0.0, &wide, 0.0),
        None
    );
}

#[test]
fn a_box_outside_a_cylinder_sector_is_past_its_side_and_a_far_one_proves_nothing() {
    let s: Surface = Cylinder::new(frame(), mm(3.0), Sense::Forward)
        .unwrap()
        .into();
    let e = over(&s, 0.25, 0.375, 0.0, 2.0);
    let p = at(&s, 0.2, 1.0);
    let d = off_plane(p, at(&s, 0.25, 1.0));
    assert_eq!(s.past_sector(&around(p), 0.0, &e, 0.9 * d), Some(1));
    assert_eq!(s.past_sector(&around(p), 0.0, &e, 1.1 * d), None);
    // Opposite the sector, across the axis: behind both planes, so past the low side first.
    let q = at(&s, 0.8, 1.0);
    assert!(s.past_sector(&around(q), 0.0, &e, 0.1).is_some());
}

#[test]
fn one_sector_read_answers_every_box_as_past_sector_does() {
    // Row PF6106: a trace reads the face's sector once and asks it of every square. The read
    // sector answers each box and margin as `past_sector` and `reaches_past_sector` do, and
    // a box astride the low side's plane reaches past it without lying past it.
    let s: Surface = Torus::new(frame(), mm(5.0), mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let vt = s.domain().v.period().unwrap();
    let e = over(&s, 0.0, 0.125, 0.0, vt);
    let sector = s.sector(&e).unwrap();
    for u in [-0.2, -0.03, 0.0, 0.06, 0.125, 0.155, 0.3] {
        for v in [0.0, 0.25 * vt, 0.5 * vt] {
            let b = around(at(&s, u, v));
            for margin in [0.0, 0.1, 0.5, 2.0] {
                assert_eq!(
                    sector.past(&b, 0.0, margin),
                    s.past_sector(&b, 0.0, &e, margin)
                );
                assert_eq!(
                    sector.reaches(&b, 0.0, margin),
                    s.reaches_past_sector(&b, 0.0, &e, margin)
                );
            }
        }
    }
    // A box astride the low side's plane, 0.2 each way of it on the outer equator: some of
    // it is past that side, not all of it.
    let (p, q) = (at(&s, -0.006, 0.0), at(&s, 0.006, 0.0));
    let astride = Extent3d::hull([p, q]).unwrap();
    assert_eq!(sector.past(&astride, 0.0, 0.0), None);
    assert_eq!(sector.reaches(&astride, 0.0, 0.0), 1);
    // Half a turn or more: no sector to read.
    assert!(s.sector(&over(&s, 0.0, 0.6, 0.0, vt)).is_none());
}
