// Written for solidcorex. Apache-2.0.
//! The offset of a body whose side is one NURBS face closed smoothly on itself (the pin's
//! `seam_meets` and `close_seam`, `offset::construction::sheets`): the side's offset is fitted
//! closed across its seam, so the offset face keeps the seam edge, its two sides one point and
//! one normal. The body is a cylinder r 5, h 10 with its side put on its NURBS image and the
//! whole stretched by 1.5 along x: an elliptic tube, semi-axes 7.5 and 5. Every face offset by
//! `d` gives the tube whose section is the ellipse's parallel curve, of area
//! `A + P d + pi d^2` (Steiner, the ellipse convex with least radius of curvature 10/3 > |d|),
//! `P` the ellipse's perimeter, over the height `h + 2 d`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// The perimeter of the ellipse of semi-axes `a >= b`: `4 a E(e)`, `E` by the arithmetic-
/// geometric mean (`E = K (1 - sum 2^(n-1) c_n^2)`, `K = pi / (2 AGM(1, b / a))`).
fn perimeter(a: f64, b: f64) -> f64 {
    let (mut x, mut y) = (1.0_f64, b / a);
    let mut c2 = 1.0 - y * y;
    let mut sum = 0.5 * c2;
    let mut weight = 0.5;
    for _ in 0..8 {
        let c = 0.5 * (x - y);
        (x, y) = (0.5 * (x + y), (x * y).sqrt());
        weight *= 2.0;
        c2 = c * c;
        sum += weight * c2;
    }
    4.0 * a * PI / (2.0 * x) * (1.0 - sum)
}

/// How far outside the ellipse of semi-axes `a` and `b` about the z axis `p` lies: from its foot
/// there, found by Newton's method from the ellipse's own angle.
fn past_the_ellipse(a: f64, b: f64, p: Point3) -> f64 {
    let mut t = fmath::atan2(p.y / b, p.x / a);
    for _ in 0..40 {
        let (s, c) = (fmath::sin(t), fmath::cos(t));
        let (x, y) = (p.x - a * c, p.y - b * s);
        t -= (x * a * s - y * b * c) / (a * a * s * s + b * b * c * c + x * a * c + y * b * s);
    }
    let (s, c) = (fmath::sin(t), fmath::cos(t));
    ((p.x - a * c) * b * c + (p.y - b * s) * a * s) / fmath::hypot(b * c, a * s)
}

/// The elliptic tube of the module docs, and its side, top and bottom.
fn tube() -> (Brep, [FaceId; 3]) {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let doc = Document::default();
    let m = scx_make::cylinder(
        &frame,
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let wall = m.faces.wall;
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut d = m.body.edit();
    let face = m.body.face(wall).unwrap();
    let n = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
    d.face_mut(wall).unwrap().surface = Surface::Nurbs(Arc::new(n).with_smooth_periods());
    d.write_pcurves_fitting(wall, &doc, scx_brep::op::Proofs::Prove, &mut budget, &stop)
        .unwrap();
    let stretch = Affine::from_axes(
        Vec3::new(1.5, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::ORIGIN,
    );
    d.transform(&stretch, &doc).unwrap();
    let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    (body, [wall, m.faces.top, m.faces.bottom])
}

#[test]
fn an_elliptic_nurbs_tube_offset_whole_keeps_its_seam_closed_and_smooth() {
    let (body, faces) = tube();
    assert_eq!(class(&body), Class::Solid);
    let (a, b) = (7.5, 5.0);
    assert!((vol(&body) - PI * a * b * 10.0).abs() <= 1e-9 * vol(&body));
    let p = perimeter(a, b);
    let side = [Approach::Above; 2];
    for d in [1.0, -1.0, 2.5] {
        let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, Length::from_mm(d))).collect();
        let done = with_cx(|cx| offset_faces(&body, &asks, Join::Extend, cx)).unwrap();
        assert_eq!(class(&done.body), Class::Solid, "{d}");
        let wall = done.body.face(faces[0]).unwrap();
        // the side's net is fitted within half the body's zone of the true offset: so far over its
        // area may the volume be off. What the face records is less: how far its edges lie from it,
        // without the net's own error (issue #2304)
        let within = 0.5 * done.body.resolution().zone().mm();
        let want = (PI * a * b + p * d + PI * d * d) * (10.0 + 2.0 * d);
        let bar = within * (p + 2.0 * PI * d) * (10.0 + 2.0 * d);
        let got = vol(&done.body);
        assert!(
            (got - want).abs() <= bar,
            "{d}: {got} != {want} (bar {bar})"
        );
        let Surface::Nurbs(n) = wall.surface() else {
            panic!("{d}: the side's offset is its certified net");
        };
        let span = n.domain();
        let (u0, u1) = (span.x_interval().min(), span.x_interval().max());
        assert!(wall.surface().domain().u.period().is_some(), "{d}");
        let s = wall.surface();
        for i in 0..2000 {
            let u = u0 + (u1 - u0) * f64::from(i) / 2000.0;
            let at = s.point(Point2::new(u, span.y_interval().mid()));
            let off = past_the_ellipse(a, b, at) - d;
            assert!(off.abs() <= within, "{d} at {u}: {off:e}");
        }
        for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let v = span.y_interval().min() + t * span.y_interval().length();
            let (lo, hi) = (Point2::new(u0, v), Point2::new(u1, v));
            assert!(s.point(lo).distance(s.point(hi)) <= 1e-12, "{d} {t}");
            let turn = s.normal(lo, side).unwrap().as_vec() - s.normal(hi, side).unwrap().as_vec();
            assert!(turn.length() <= 1e-8, "{d} {t}: {turn:?}");
        }
    }
}
