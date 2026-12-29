// Written for solidcorex. Apache-2.0.
//! A block 100 x 60 x 20 less a bore of radius 8, 5 deep, and a bore of radius 3 at (5, 0), 12
//! deep, tangent to the wider one's wall from inside; the narrow bore filled by its own cylinder.
//! The plug stands 5 up into the wide bore, touching its wall along a line: `120000 - 275 pi`.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed form the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// The cylinders' seams, as the recorded operands have them: off the touch line.
const SEAM: f64 = -35.13;

fn cyl(c: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    let (sin, cos) = seam.to_radians().sin_cos();
    let f = Frame::new(
        Point3::new(c[0], c[1], c[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cos, sin, 0.0),
    )
    .unwrap();
    cylinder(
        &f,
        Length::from_mm(r),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap_or_else(|e| panic!("{op:?}: {e}"))
        .body
}

fn slab() -> Brep {
    let f = Frame::new(
        Point3::new(-50.0, -30.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(
        &f,
        [100.0, 60.0, 20.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// `out` a body with its touch line held, of volume `want`.
fn holds(out: &Brep, want: f64) {
    let doc = Document::default();
    scx_check::contract(out, &mut PlainCx::new().cx(&doc), Contacts::Radial).unwrap();
    let v = scx_mass::volume(
        out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
}

/// The bores' and the rod's seams, on the touch line, off it and across from it, each beside
/// each.
fn seams() -> impl Iterator<Item = [f64; 2]> {
    [0.0, SEAM, 180.0]
        .into_iter()
        .flat_map(|bore| [0.0, SEAM, 180.0].map(|rod| [bore, rod]))
}

/// The union either way round, each of volume `want`.
fn joins(a: &Brep, b: &Brep, want: f64) {
    holds(&run(a, b, BooleanOp::Union), want);
    holds(&run(b, a, BooleanOp::Union), want);
}

/// The plug filling a bore tangent inside a wider, shallower one joins into one solid, the
/// touch line kept (radial contacts), the volume the closed form's, whichever operand is first
/// and wherever the seams stand. With the wider bore's seam on the touch line the floor's one
/// loop starts at the touch, where the two rims meet.
#[test]
fn a_plug_filling_a_bore_tangent_inside_a_wider_one_joins() {
    let slab = slab();
    for [wide, narrow] in seams() {
        let part = run(
            &slab,
            &cyl([0.0, 0.0, 15.0], 8.0, 6.0, wide),
            BooleanOp::Subtract,
        );
        let part = run(
            &part,
            &cyl([5.0, 0.0, 8.0], 3.0, 13.0, narrow),
            BooleanOp::Subtract,
        );
        let plug = cyl([5.0, 0.0, 8.0], 3.0, 12.0, narrow);
        joins(&part, &plug, 120_000.0 - 275.0 * PI);
    }
}

/// A closed bore of radius 8, 10 deep inside the block, and a rod of radius 3 as tall standing
/// in it, touching its wall along a line: where both seams are on that line, the rims' long
/// arcs run between the touch's vertices as the short ones do. The cavity round the rod stays,
/// `120000 - (64 - 9) 10 pi`, whichever operand is first and wherever the seams stand.
#[test]
fn a_rod_touching_the_wall_of_a_closed_bore_leaves_the_cavity_round_it() {
    let slab = slab();
    for [wall, rod] in seams() {
        let part = run(
            &slab,
            &cyl([0.0, 0.0, 5.0], 8.0, 10.0, wall),
            BooleanOp::Subtract,
        );
        let rod = cyl([5.0, 0.0, 5.0], 3.0, 10.0, rod);
        joins(&part, &rod, 120_000.0 - 550.0 * PI);
    }
}
