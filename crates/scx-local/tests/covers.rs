// Written for solidcorex. Apache-2.0.
//! Which flats lie in the material once a face is carried on over them ([`scx_local::covers`]).
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::common;

use common::{mm, with_cx};
use scx_brep::{Brep, FaceId};
use scx_local::covers;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

fn on(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn round(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id()
}

/// A bar of radius 3 about `z`, up to 10, and a block of 20 with that bar cut out: the bar's
/// round covers what is within 3 of the axis at any height, its end what is under 10, and the
/// hole's wall what is past its tangent plane.
#[test]
fn a_flat_is_covered_behind_a_plane_inside_a_bar_and_past_a_holes_tangent_plane() {
    let (bar, holed) = with_cx(|cx| {
        let frame = Frame::new(on(0., 0., 0.), Vec3::Z, Vec3::X).unwrap();
        let bar = scx_make::cylinder(&frame, mm(3.), mm(10.), cx)
            .unwrap()
            .body;
        let frame = Frame::new(on(-10., -10., 0.), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&frame, [mm(20.), mm(20.), mm(10.)], cx)
            .unwrap()
            .body;
        let cut = scx_boolean::BooleanOp::Subtract;
        let holed = scx_boolean::boolean(&block, &bar, cut, cx).unwrap().body;
        (bar, holed)
    });
    let tip = on(3., 0., 12.);
    let within = [tip, on(2., 0., 12.), on(3., 0., 11.)];
    let past = [tip, on(3.1, 0., 12.), on(3., 0., 11.)];
    let wall = round(&bar);
    assert_eq!(covers(&bar, wall, &within, tip), Some(true));
    assert_eq!(covers(&bar, wall, &past, tip), Some(false));

    let top = bar
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z > 9.))
        .unwrap()
        .id();
    let tip = on(3., 0., 10.);
    let under = [tip, on(2., 0., 10.), on(3., 0., 9.)];
    let over = [tip, on(2., 0., 10.), on(3., 0., 10.1)];
    assert_eq!(covers(&bar, top, &under, tip), Some(true));
    assert_eq!(covers(&bar, top, &over, tip), Some(false));

    let wall = round(&holed);
    let out = [tip, on(4., 1., 10.), on(4., -1., 9.)];
    // both ends of this one are outside the hole, and its middle is in it
    let chord = [on(3., 0., 10.), on(0., 3., 10.), on(4., 4., 10.)];
    assert_eq!(covers(&holed, wall, &out, tip), Some(true));
    assert_eq!(covers(&holed, wall, &chord, tip), Some(false));
}
