// Written for solidcorex. Apache-2.0.
//! SolidCraft's `sphere_has_a_centre_and_no_axis` (`crates/kernel-solidcore/src/datum_tests.rs`,
//! PF3018 batch B31), restated on [`scx_surface::datum`]: a sphere's centre is the centre it
//! was made on, and it has no axis, by name. (The cylinder, plane and torus have such tests
//! in `src/datum/datum_tests.rs`; the sphere had none.)

use scx_algo::geom::datum::DatumError;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::datum::{analytic_of, axis_of, centre_of};
use scx_surface::{Sphere, Surface};

#[test]
fn sphere_has_a_centre_and_no_axis() {
    let at = Point3::new(3.0, -4.0, 5.0);
    let s = Sphere::new(
        Frame::new(at, Vec3::Z, Vec3::X).expect("a frame"),
        Length::from_mm(7.0),
        Sense::Forward,
    )
    .expect("a sphere");
    let a = analytic_of(&Surface::Sphere(s)).expect("a sphere is analytic");
    let c = centre_of(&a).expect("a sphere has a centre");
    assert!(c.distance(at) <= 1e-12, "{c:?}");
    assert!(
        matches!(axis_of(&a), Err(DatumError::NoAxis)),
        "{:?}",
        axis_of(&a)
    );
}
