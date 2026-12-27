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

fn bar() -> Brep {
    let frame = Frame::new(on(0., 0., 0.), Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| scx_make::cylinder(&frame, mm(3.), mm(10.), cx).unwrap()).body
}

/// A block of 20 with [`bar`] cut out.
fn holed() -> Brep {
    let frame = Frame::new(on(-10., -10., 0.), Vec3::Z, Vec3::X).unwrap();
    let cut = scx_boolean::BooleanOp::Subtract;
    with_cx(|cx| {
        let block = scx_make::block(&frame, [mm(20.), mm(20.), mm(10.)], cx).unwrap();
        scx_boolean::boolean(&block.body, &bar(), cut, cx).unwrap()
    })
    .body
}

/// A bar of radius 3 about `z`, up to 10, and a block of 20 with that bar cut out: the bar's
/// round covers what is within 3 of the axis at any height, its end what is under 10, and the
/// hole's wall what is past its tangent plane.
#[test]
fn a_flat_is_covered_behind_a_plane_inside_a_bar_and_past_a_holes_tangent_plane() {
    let (bar, holed) = (bar(), holed());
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

/// The bar of radius 3 and height 10 about (0.6, 0.8, 0), as built. A flat's corner far along
/// the axis and just past the zone (1e-5) reads as within it where its distance is rounded:
/// 3.0000061 for 3.0000183, 3.000009999998 for 3.000010000002, and 0.99999961e-5 over the
/// cap's plane for 1.0000001e-5. Neither is covered; one within the zone as far out is.
#[test]
fn a_far_corner_just_past_the_zone_is_not_covered() {
    let bar = with_cx(|cx| {
        let axis = Vec3::new(0.6, 0.8, 0.);
        let frame = Frame::new(on(0., 0., 0.), axis, Vec3::Z).unwrap();
        scx_make::cylinder(&frame, mm(3.), mm(10.), cx)
            .unwrap()
            .body
    });
    let wall = round(&bar);
    let tip = on(0., 0., 3.);
    let flat = |far| covers(&bar, wall, &[tip, on(0., 0., 0.), far], tip);
    let far = on(164_926_744_172.759_98, 219_902_325_558.679_96, 0.);
    assert_eq!(flat(far), Some(false));
    let far = on(60_017.580_007_999_997, 80_018.439_994_000_000, 0.);
    assert_eq!(flat(far), Some(false));
    // 3.000005 from the axis
    let far = on(60_017.580_004, 80_018.439_997, 0.);
    assert_eq!(flat(far), Some(true));

    let cap = bar
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().x > 5.))
        .unwrap()
        .id();
    let tip = on(6., 8., 3.);
    let flat = |far| covers(&bar, cap, &[tip, on(6., 8., 0.), far], tip);
    let far = on(-64_231.766_621_138_51, 48_186.324_978_353_88, 0.);
    assert_eq!(flat(far), Some(false));
    // 0.5e-5 over the plane
    let far = on(-64_231.766_624_138_51, 48_186.324_974_353_88, 0.);
    assert_eq!(flat(far), Some(true));
}

/// A flat's corner inside the hole by most of the zone does not move the plane its other
/// corners are held to: that one is a zone inside the hole's own tangent plane.
#[test]
fn a_tip_off_a_holes_wall_does_not_widen_the_zone() {
    let holed = holed();
    let wall = round(&holed);
    let tip = on(3. - 0.9e-5, 0., 10.);
    let flat = |x| covers(&holed, wall, &[tip, on(4., 0., 10.), on(x, 1., 9.)], tip);
    assert_eq!(flat(3. - 0.9e-5), Some(true));
    assert_eq!(flat(3. - 1.8e-5), Some(false));
}
