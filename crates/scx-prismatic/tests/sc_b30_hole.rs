// Written for solidcorex. Apache-2.0.
//! SolidCraft's holes-from-sketch-points tests of PF3018 batch B30
//! (`crates/engine/tests/unit/hole_face_tests.rs`), restated on [`hole`] with no app session:
//!
//! - `sketch_on_top_face_height_is_unchanged`,
//! - `sketch_under_the_part_drills_up_into_it`,
//! - `sketch_under_the_part_through_all`,
//! - `center_on_an_edge_drills_half_a_hole_from_either_side`,
//! - `center_on_a_corner_drills_a_quarter_of_a_hole_from_either_side`.
//!
//! The part is SolidCraft's `box_part`, a 40 x 40 x 20 box (32000). The hole's datum here is
//! the face the sketch point lies on, its `z` into the material: which way a sketch plane's
//! point drills, and moving a point inside the body back up to the face it is under, are the
//! app's (`sketch_inside_the_body_still_drills_down` is then the top-face case). Each hole is
//! held to the closed form of what it removes (SolidCraft held 1 mm^3), to where material is
//! left, and to the full check.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_bodyq::{PointClass, classify_point};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_prismatic::{Depth, Hole, Shape, hole};

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// SolidCraft's `box_part`: 40 x 40 x 20 from the origin.
fn box_part() -> Brep {
    let at = frame([0.0; 3], [0.0, 0.0, 1.0]);
    run(|cx| block(&at, [40.0, 40.0, 20.0].map(Length::from_mm), cx))
        .unwrap()
        .body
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

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

fn sound(what: &str, b: &Brep) {
    let r = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// Whether `p` lies in `b`'s material.
fn solid_at(b: &Brep, p: [f64; 3]) -> bool {
    match classify_point(b, Point3::from(p), &mut Budget::unlimited(), &Stop::new()).unwrap() {
        PointClass::In(r) => b.lumps().any(|l| l == r),
        other => panic!("{p:?}: {other:?}"),
    }
}

/// The holes `shape`, `depth` at each `(x, y)` on the face at height `z` (20 the top, drilled
/// down; 0 the bottom, drilled up), one after the other; what they removed.
fn drill(z: f64, at: &[[f64; 2]], shape: Shape, depth: Depth) -> (Brep, f64) {
    let into = if z > 10.0 { -1.0 } else { 1.0 };
    let mut b = box_part();
    for &[x, y] in at {
        let h = Hole {
            at: frame([x, y, z], [0.0, 0.0, into]),
            shape,
            depth,
        };
        b = run(|cx| hole(&b, &h, cx))
            .unwrap_or_else(|e| panic!("{x} {y} {z}: {e}"))
            .body
            .body()
            .clone();
    }
    sound(&format!("holes at z {z}"), &b);
    let removed = 32_000.0 - vol(&b);
    (b, removed)
}

const D10: Shape = Shape::Simple { diameter: 10.0 };

/// `sketch_on_top_face_height_is_unchanged`: from the top face a Ø10 hole 8 deep removes
/// `pi 25 8` (z 12 to 20); four counterbores (Ø6 10 deep, Ø12 by 3) each `pi 36 3 + pi 9 7`;
/// a Ø10 through all `pi 25 20`.
#[test]
fn sketch_on_top_face_height_is_unchanged() {
    let (b, removed) = drill(20.0, &[[20.0, 20.0]], D10, Depth::Blind(8.0));
    near(removed, PI * 25.0 * 8.0, "blind");
    assert!(!solid_at(&b, [20.0, 20.0, 16.0]) && solid_at(&b, [20.0, 20.0, 10.0]));
    let cb = Shape::Counterbore {
        diameter: 6.0,
        bore_diameter: 12.0,
        bore_depth: 3.0,
    };
    let corners = [[10.0, 10.0], [30.0, 10.0], [10.0, 30.0], [30.0, 30.0]];
    let (_, removed) = drill(20.0, &corners, cb, Depth::Blind(10.0));
    near(
        removed,
        4.0 * (PI * 36.0 * 3.0 + PI * 9.0 * 7.0),
        "counterbores",
    );
    let (b, removed) = drill(20.0, &[[20.0, 20.0]], D10, Depth::Through);
    near(removed, PI * 25.0 * 20.0, "through");
    assert!(!solid_at(&b, [20.0, 20.0, 1.0]));
}

/// `sketch_under_the_part_drills_up_into_it`: from the bottom face a Ø10 hole 8 deep drills
/// up (z 0 to 8), `pi 25 8`.
#[test]
fn sketch_under_the_part_drills_up_into_it() {
    let (b, removed) = drill(0.0, &[[20.0, 20.0]], D10, Depth::Blind(8.0));
    near(removed, PI * 25.0 * 8.0, "up");
    assert!(!solid_at(&b, [20.0, 20.0, 4.0]) && solid_at(&b, [20.0, 20.0, 10.0]));
}

/// `sketch_under_the_part_through_all`: from the bottom face through all, `pi 25 20`, and
/// nothing left under the top.
#[test]
fn sketch_under_the_part_through_all() {
    let (b, removed) = drill(0.0, &[[20.0, 20.0]], D10, Depth::Through);
    near(removed, PI * 25.0 * 20.0, "up through");
    assert!(!solid_at(&b, [20.0, 20.0, 19.0]));
}

/// `center_on_an_edge_drills_half_a_hole_from_either_side`: a Ø10 hole 8 deep centred on the
/// edge x = 0 of the top or the bottom face removes half of `pi 25 8`.
#[test]
fn center_on_an_edge_drills_half_a_hole_from_either_side() {
    for (z, cut, kept) in [(20.0, 16.0, 6.0), (0.0, 4.0, 14.0)] {
        let (b, removed) = drill(z, &[[0.0, 20.0]], D10, Depth::Blind(8.0));
        near(removed, PI * 25.0 * 8.0 / 2.0, &format!("half at z {z}"));
        assert!(
            !solid_at(&b, [2.0, 20.0, cut]) && solid_at(&b, [2.0, 20.0, kept]),
            "z {z}"
        );
    }
}

/// `center_on_a_corner_drills_a_quarter_of_a_hole_from_either_side`: centred on the corner
/// (0, 0) of the top or the bottom face, a quarter of `pi 25 8`.
#[test]
fn center_on_a_corner_drills_a_quarter_of_a_hole_from_either_side() {
    for (z, cut, kept) in [(20.0, 16.0, 6.0), (0.0, 4.0, 14.0)] {
        let (b, removed) = drill(z, &[[0.0, 0.0]], D10, Depth::Blind(8.0));
        near(removed, PI * 25.0 * 8.0 / 4.0, &format!("quarter at z {z}"));
        assert!(
            !solid_at(&b, [2.0, 2.0, cut]) && solid_at(&b, [2.0, 2.0, kept]),
            "z {z}"
        );
    }
}
