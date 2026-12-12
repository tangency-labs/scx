// Written for solidcorex. Apache-2.0.
//! SolidCraft's exact-area tests of a cut sphere (#22556,
//! `crates/kernel-solidcore/src/sphere_area_tests.rs`), restated as the faces of a ball of
//! radius 10 cut by blocks, each face's area from scx's face integral and held to Archimedes'
//! closed forms (a zone of height `h` is `2 pi R h`, a lune a share of the sphere):
//!
//! - `a_cap_is_two_pi_r_h`;
//! - `the_big_side_of_one_cut_is_the_sphere_less_its_cap`;
//! - `a_zone_between_two_parallel_cuts_is_two_pi_r_h`;
//! - `a_face_with_a_hole_is_the_zone_around_it`;
//! - `a_face_with_corners_from_two_crossing_cuts_is_exact`;
//! - `a_face_has_the_same_area_on_a_ball_and_on_a_cavity`;
//! - `a_face_area_is_kept_for_the_body_its_clones_and_moved_copies`, its memo half: SolidCraft
//!   kept the area on the body; scx keeps it in the caller's `Scratch`, keyed by the face's
//!   own bits, so what is held here is that a clone of the body and a body that is the same
//!   cut built again read the same bits, and that a rigidly moved copy keeps the area.

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_brep::op::Scratch;
use scx_make::sphere;
use scx_mass::face_area;
use scx_num::budget::{Budget, Stop};
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use super::{acc, cuboid, cut, mm, near, sound, with_cx};

const R: f64 = 10.0;

fn ball() -> Brep {
    with_cx(|cx| sphere(&super::at([0.0; 3]), mm(R), cx))
        .unwrap()
        .body
}

fn block(a: [f64; 3], b: [f64; 3]) -> Brep {
    cuboid(a, b)
}

/// The summed exact area of the body's faces on a sphere, with every one measured.
fn sphere_area(b: &Brep) -> f64 {
    let faces: Vec<_> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .collect();
    assert!(!faces.is_empty(), "no face on a sphere");
    faces.into_iter().map(|f| super::face_area(b, f)).sum()
}

fn close(what: &str, got: f64, want: f64) {
    // the integral's own accuracy is 1e-12 relative; hold a thousand times that
    near(what, got, want, 1e-9);
}

#[test]
fn a_cap_is_two_pi_r_h() {
    let b = cut(&ball(), &block([-20.0, -20.0, -20.0], [20.0, 20.0, 5.0]));
    sound("cap", &b);
    close("cap", sphere_area(&b), 2.0 * PI * R * 5.0);
}

#[test]
fn the_big_side_of_one_cut_is_the_sphere_less_its_cap() {
    let b = cut(&ball(), &block([-20.0, -20.0, 5.0], [20.0, 20.0, 20.0]));
    sound("big side", &b);
    close("big side", sphere_area(&b), 2.0 * PI * R * 15.0);
    // the sphere less the cap above z = 5
    close(
        "big side",
        sphere_area(&b),
        4.0 * PI * R * R - 2.0 * PI * R * 5.0,
    );
}

#[test]
fn a_zone_between_two_parallel_cuts_is_two_pi_r_h() {
    let b = cut(
        &cut(&ball(), &block([-20.0, -20.0, 3.0], [20.0, 20.0, 20.0])),
        &block([-20.0, -20.0, -20.0], [20.0, 20.0, -4.0]),
    );
    sound("zone", &b);
    close("zone", sphere_area(&b), 2.0 * PI * R * 7.0);
}

#[test]
fn a_face_with_a_hole_is_the_zone_around_it() {
    // a band from z = -6 to 8: one face bounded by two loops
    let b = cut(
        &cut(&ball(), &block([-20.0, -20.0, 8.0], [20.0, 20.0, 20.0])),
        &block([-20.0, -20.0, -20.0], [20.0, 20.0, -6.0]),
    );
    sound("band", &b);
    let spheres = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .count();
    assert_eq!(spheres, 1, "one face on the sphere");
    close("band", sphere_area(&b), 2.0 * PI * R * 14.0);
}

#[test]
fn a_face_with_corners_from_two_crossing_cuts_is_exact() {
    // two cuts through the centre leave a quarter of the sphere, a lune with corners where the
    // cuts' circles cross, at (0, +-R, 0)
    let b = cut(
        &cut(&ball(), &block([0.0, -20.0, -20.0], [20.0, 20.0, 20.0])),
        &block([-20.0, -20.0, 0.0], [20.0, 20.0, 20.0]),
    );
    sound("lune", &b);
    close("lune", sphere_area(&b), PI * R * R);
    // cutting out the quarter between the same planes leaves the other three quarters, with
    // the same corners turned the other way
    let b = cut(&ball(), &block([0.0, -20.0, 0.0], [20.0, 20.0, 20.0]));
    sound("three quarters", &b);
    close("three quarters", sphere_area(&b), 3.0 * PI * R * R);
}

#[test]
fn a_face_has_the_same_area_on_a_ball_and_on_a_cavity() {
    // the same piece of sphere below z = 5, once bounding a ball (its normal out of the
    // sphere) and once bounding the hollow it leaves in a block (its normal into it)
    let ball_side = cut(&ball(), &block([-20.0, -20.0, 5.0], [20.0, 20.0, 20.0]));
    let cavity_side = cut(&block([-20.0, -20.0, -20.0], [20.0, 20.0, 5.0]), &ball());
    sound("ball side", &ball_side);
    sound("cavity side", &cavity_side);
    let want = 2.0 * PI * R * 15.0;
    close("ball side", sphere_area(&ball_side), want);
    close("cavity side", sphere_area(&cavity_side), want);
}

/// The memo half of the kept-area test: the face's area is the half sphere's, a clone of the
/// body and a rigidly moved copy read it again, and the same cut built again measures the
/// same bits.
#[test]
fn a_face_area_is_kept_for_the_body_its_clones_and_moved_copies() {
    let notched = || cut(&block([0.0, 0.0, 0.0], [20.0, 20.0, 20.0]), &ball());
    let area_of = |b: &Brep, scratch: &mut Scratch| {
        let f = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap();
        let mut budget = Budget::unlimited();
        let e = face_area(f, acc(), scratch, &mut budget, &Stop::new()).unwrap();
        (e.value, budget.used())
    };
    let body = notched();
    let mut scratch = Scratch::new();
    let (area, work) = area_of(&body, &mut scratch);
    close("octant of the ball", area, PI * R * R / 2.0);
    // a clone reads the kept integral and is charged the same work, and gives the same bits
    let (again, work_again) = area_of(&body.clone(), &mut scratch);
    assert_eq!(again.to_bits(), area.to_bits());
    assert_eq!(work_again, work);
    // a rigidly moved copy: the same area (to the moved body's own rounding)
    let mut moved = body.edit();
    let doc = scx_brep::Document::default();
    moved
        .transform(&Affine::translation(Vec3::new(5.0, -3.0, 2.0)), &doc)
        .unwrap();
    let moved = moved.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let (moved_area, _) = area_of(&moved, &mut scratch);
    close("moved copy", moved_area, PI * R * R / 2.0);
    // another body built the same way measures its own, to the same bits on a cold scratch
    let (other, _) = area_of(&notched(), &mut Scratch::new());
    close("rebuilt", other, area);
}
