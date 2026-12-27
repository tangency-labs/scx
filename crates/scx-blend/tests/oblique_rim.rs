// Written for solidcorex. Apache-2.0.
//! Tilt the wall of a clipped cylinder, leaving its base fixed. The
//! base-side rail misses the stop at x = 10. Its closest point is in
//! the symmetry section y = 1. The round ends partly on this section,
//! partly along the stop, and leaves the other arc sharp.

#![allow(clippy::unwrap_used)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Document, op::PlainCx};
use scx_local::Motion;
use scx_num::{
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_surface::{Surface, blend::Section};

#[test]
fn the_crest_on_an_oblique_rim_has_the_rolling_balls_section() {
    let d = Document::default();
    let alpha = 0.04;
    let (s, c) = scx_num::fmath::sin_cos(alpha);
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let mm = Length::from_mm;
    let base = Frame::new(Point3::new(-10., -11.875, -9.5), Vec3::Z, Vec3::X).unwrap();
    let frame = Frame::new(
        Point3::new(-1. + 8.5 * s, 1., 0.4 - 8.5 * c),
        Vec3::new(-s, 0., c),
        Vec3::new(c, 0., s),
    )
    .unwrap();
    let drum = scx_make::cylinder(&frame, mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let block = scx_make::block(&base, [mm(20.), mm(23.75), mm(19.)], cx)
        .unwrap()
        .body;
    let stock = boolean(&block, &drum, BooleanOp::Intersect, cx)
        .unwrap()
        .body;

    let above = |p: Point3| p.x > 0. && p.y > 0. && p.z < -6.;
    let wall = stock
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(_))
                && f.uses().any(|u| above(u.edge().start().point()))
        })
        .unwrap();
    for (angle, r) in [(-0.0001, 0.4), (0.01, 0.5)] {
        let by = Motion::Rotate {
            point: Point3::ORIGIN,
            axis: Vec3::Y.length_and_unit().unwrap().1,
            angle,
        };
        let moved = scx_local::move_faces(&stock, &[wall.id()], by, cx)
            .unwrap()
            .body;
        let arc = moved
            .edges()
            .find(|e| {
                above(e.start().point())
                    && above(e.end().point())
                    && e.fins().any(|f| f.face == wall.id())
            })
            .unwrap();
        let ask = BlendAsk {
            edges: vec![arc.id()],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let out = blend(&moved, &[ask], cx).unwrap().done.body;
        let check = scx_check::check(&out, cx, scx_check::Scope::Full).unwrap();
        assert!(
            check.is_clean() && check.class == scx_check::Class::Solid,
            "{check:?}"
        );
        // In the symmetry section the ball centre lies r above the
        // base and 11-r from the tilted cylinder axis. Intersect the
        // two offset lines, then intersect the circle with the stop.
        let (sin, cos) = scx_num::fmath::sin_cos(angle);
        let (sm, cm) = scx_num::fmath::sin_cos(alpha - angle);
        let o = Point3::new(-cos + 0.4 * sin, 1., sin + 0.4 * cos);
        let m = Vec3::new(cm, 0., sm);
        let n = Vec3::new(-s, 0., c);
        let along = Vec3::new(c, 0., s);
        let start = frame.origin() + n * r;
        let centre = start + along * ((11. - r - m.dot(start - o)) / m.dot(along));
        let foot = centre - n * r;
        let dx = 10. - centre.x;
        let cut = Point3::new(10., 1., centre.z - (r * r - dx * dx).sqrt());
        let corner = frame.origin() + along * ((10. - frame.origin().x) / c);
        let tol = out.resolution().approx().mm();
        let on_cap = |p: Point3| [foot, cut, corner].into_iter().any(|q| q.distance(p) < tol);
        assert!(out.faces().any(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses().count() == 3
                && f.uses()
                    .all(|u| on_cap(u.edge().start().point()) && on_cap(u.edge().end().point()))
        }));
        for v in moved.vertices().filter(|v| !arc.ends().contains(&v.id())) {
            assert!(out.vertices().any(|w| v.point().distance(w.point()) < tol));
        }
    }
}
