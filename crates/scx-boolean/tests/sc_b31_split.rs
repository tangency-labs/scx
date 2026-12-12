// Written for solidcorex. Apache-2.0.
//! SolidCraft's `a_face_only_nearly_in_the_plane_is_not_moved`
//! (`crates/kernel-solidcore/src/issue_1510_tests.rs`, PF3018 batch B31), restated on
//! [`split`]: a slab whose bottom rises 0.03 over its 700 length from a line on the plane
//! z = 0, split by that plane. Its bottom's normal is within 1e-9 of the plane's, but the face
//! does not lie in the plane: the slab is whole in front of it, at its own volume.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{Tool, split};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use crate::sc::{near, polygon, prism, volume};

#[test]
fn a_face_only_nearly_in_the_plane_is_not_moved() {
    let rise = Vec3::new(700.0, 0.0, 0.03);
    let length = rise.length();
    let bottom = Frame::new(Point3::ORIGIN, rise.cross(Vec3::Y), rise).unwrap();
    let slab = prism(
        polygon(&[[0.0, 0.0], [length, 0.0], [length, 100.0], [0.0, 100.0]]),
        vec![],
        &bottom,
        0.0,
        10.0,
    );
    let v0 = volume(&slab);
    near(v0, length * 100.0 * 10.0, 1e-9, "the slab");
    let plane = Surface::Plane(Plane::new(
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
    ));
    let sides = split(
        &slab,
        &Tool::Surface(&plane),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    assert!(sides.back.is_empty(), "{:?}", sides.back);
    assert_eq!(sides.front.len(), 1);
    near(volume(&sides.done.body), v0, 1e-9, "the upper side");
}
