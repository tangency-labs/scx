// Written for solidcorex. Apache-2.0.
//! SolidCraft's hole and To Object measure tests of PF3018 batch B25, restated on [`hole`] and
//! [`extrude_to_next`] with no app session, each held to the closed form of what is removed or
//! kept and to where material is left:
//!
//! - `a_hole_measures_its_depth_from_the_entry_face_by_default`,
//!   `plates_sketch_normal_into_the_gap_drills_the_plate_it_touches`,
//!   `sketch_floating_in_the_gap_touching_neither_still_drills_down` and
//!   `two_separate_bodies_sketch_touching_one_drills_it_not_the_far_one`
//!   (`crates/engine/tests/unit/hole_face_tests.rs`), with
//!   `plates_sketch_normal_away_from_the_gap_drills_the_plate_it_touches` from the same file
//!   and the run-on cases PF3220 adds (a wall beside the hole, a datum inside the plate, and
//!   material no plane can part from the entry);
//! - `extrude_to_a_slanted_face_in_another_moved_component`
//!   (`crates/engine/src/tests/component_frames.rs`).
//!
//! The hole's datum here is the face it enters, its `z` into the material: which face that
//! is (from a sketch point, its normal and `measure_from`), which body a hole drills and where
//! a component's occurrence puts its body are the app's. The ramp is made where the moved
//! occurrence shows it.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, block, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_prismatic::{CutCause, Depth, FeatureError, Hole, Shape, UpTo, extrude_to_next, hole};

fn doc() -> Document {
    Document::default()
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// SolidCraft's `solid.box`: `size` along x, y, z from `corner`.
fn cuboid(corner: [f64; 3], size: [f64; 3]) -> Brep {
    let at = frame(corner, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    run(|cx| block(&at, size.map(Length::from_mm), cx))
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

fn drilled(b: &Brep, h: &Hole) -> Brep {
    run(|cx| hole(b, h, cx))
        .unwrap_or_else(|e| panic!("{e}"))
        .body
        .body()
        .clone()
}

/// Straight down (-z) from `(x, y, z)`.
fn down(x: f64, y: f64, z: f64) -> Frame {
    frame([x, y, z], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0])
}

/// SolidCraft's `slotted_part(6, 14)`: the 40 x 40 x 20 box with a slot cut through it from
/// z = 6 to 14 (a wall stays at x < 5): two plates joined by a wall, an air gap between them.
fn slotted_part() -> Brep {
    let slot = cuboid([5.0, -1.0, 6.0], [40.0, 42.0, 8.0]);
    let b = run(|cx| {
        boolean(
            &cuboid([0.0; 3], [40.0, 40.0, 20.0]),
            &slot,
            BooleanOp::Subtract,
            cx,
        )
    })
    .unwrap()
    .body;
    near(vol(&b), 32_000.0 - 35.0 * 40.0 * 8.0, "slotted part");
    b
}

/// SolidCraft's `a_hole_measures_its_depth_from_the_entry_face_by_default` (#21556): a Ø4 hole
/// 4 deep at (10, 10), drilled down from the top face of a 20 x 20 x 10 plate, takes
/// `pi 2^2 4` out of it (SolidCraft held 0.05 mm^3; whether the depth counts from the face or
/// from a position on it is the app's, and here they are the same plane).
#[test]
fn a_hole_measures_its_depth_from_the_entry_face_by_default() {
    let plate = cuboid([0.0; 3], [20.0, 20.0, 10.0]);
    let h = Hole {
        at: down(10.0, 10.0, 10.0),
        shape: Shape::Simple { diameter: 4.0 },
        depth: Depth::Blind(4.0),
    };
    let b = drilled(&plate, &h);
    sound("plate", &b);
    near(4000.0 - vol(&b), PI * 4.0 * 4.0, "removed");
    assert!(!solid_at(&b, [10.0, 10.0, 7.0]) && solid_at(&b, [10.0, 10.0, 5.0]));
}

/// SolidCraft's `plates_sketch_normal_into_the_gap_drills_the_plate_it_touches`: a counterbore
/// (Ø4, Ø10 by 2, 9 deep) drilled down from the lower plate's top face (z = 6) at (20, 20)
/// takes the counterbore and the Ø4 through the rest of the 6 thick plate, `pi 25 2 + pi 4 4`,
/// and leaves the upper plate across the gap whole.
#[test]
fn plates_sketch_normal_into_the_gap_drills_the_plate_it_touches() {
    let part = slotted_part();
    let h = Hole {
        at: down(20.0, 20.0, 6.0),
        shape: Shape::Counterbore {
            diameter: 4.0,
            bore_diameter: 10.0,
            bore_depth: 2.0,
        },
        depth: Depth::Blind(9.0),
    };
    let b = drilled(&part, &h);
    sound("counterbore", &b);
    near(
        vol(&part) - vol(&b),
        PI * 25.0 * 2.0 + PI * 4.0 * 4.0,
        "removed",
    );
    assert!(!solid_at(&b, [20.0, 20.0, 5.0]) && !solid_at(&b, [20.0, 20.0, 1.0]));
    assert!(solid_at(&b, [20.0, 20.0, 16.0]), "the upper plate is whole");
}

/// SolidCraft's `sketch_floating_in_the_gap_touching_neither_still_drills_down`: a sketch point
/// in the gap (z = 10) drills down into the lower plate, its depth 4 counted from the face it
/// enters (z = 6): a Ø10 hole takes `pi 25 4` and leaves the upper plate whole.
#[test]
fn sketch_floating_in_the_gap_touching_neither_still_drills_down() {
    let part = slotted_part();
    let h = Hole {
        at: down(20.0, 20.0, 6.0),
        shape: Shape::Simple { diameter: 10.0 },
        depth: Depth::Blind(4.0),
    };
    let b = drilled(&part, &h);
    sound("floating", &b);
    near(vol(&part) - vol(&b), PI * 25.0 * 4.0, "removed");
    assert!(!solid_at(&b, [20.0, 20.0, 4.0]) && solid_at(&b, [20.0, 20.0, 16.0]));
}

/// SolidCraft's `plates_sketch_normal_away_from_the_gap_drills_the_plate_it_touches`: with the
/// slot from z = 8 to 14, a Ø10 hole 7 deep drilled up (+z) from the upper plate's lower face
/// (z = 14) goes through that 6 thick plate (`pi 25 6`) and leaves the lower plate across the
/// gap whole.
#[test]
fn plates_sketch_normal_away_from_the_gap_drills_the_plate_it_touches() {
    let slot = cuboid([5.0, -1.0, 8.0], [40.0, 42.0, 6.0]);
    let part = run(|cx| {
        boolean(
            &cuboid([0.0; 3], [40.0, 40.0, 20.0]),
            &slot,
            BooleanOp::Subtract,
            cx,
        )
    })
    .unwrap()
    .body;
    let h = Hole {
        at: frame([20.0, 20.0, 14.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        shape: Shape::Simple { diameter: 10.0 },
        depth: Depth::Blind(7.0),
    };
    let b = drilled(&part, &h);
    sound("up", &b);
    near(vol(&part) - vol(&b), PI * 25.0 * 6.0, "removed");
    assert!(!solid_at(&b, [20.0, 20.0, 17.0]) && solid_at(&b, [20.0, 20.0, 4.0]));
}

/// PF3220: a Ø10 hole 4 deep drilled down from the slot's floor at (7, 20), its run-on column
/// over the wall (x < 5) that stands on that floor: the wall and the upper plate on it are not
/// the hole's, so the tool starts on the floor and takes `pi 25 4` from the lower plate only.
#[test]
fn a_wall_standing_on_the_entry_face_beside_the_hole_is_left() {
    let part = slotted_part();
    let h = Hole {
        at: down(7.0, 20.0, 6.0),
        shape: Shape::Simple { diameter: 10.0 },
        depth: Depth::Blind(4.0),
    };
    let b = drilled(&part, &h);
    sound("beside the wall", &b);
    near(vol(&part) - vol(&b), PI * 25.0 * 4.0, "removed");
    assert!(!solid_at(&b, [7.0, 20.0, 4.0]) && solid_at(&b, [7.0, 20.0, 1.0]));
    assert!(solid_at(&b, [3.0, 20.0, 10.0]) && solid_at(&b, [7.0, 20.0, 17.0]));
}

/// PF3220: a Ø4 hole 2 deep from a datum inside the lower plate (z = 3): the run-on carries
/// its wall up to the plate's top face (z = 6), `pi 4 (3 + 2)` in all, and stops short of the
/// upper plate across the gap.
#[test]
fn a_datum_inside_the_plate_runs_on_to_its_face_and_no_further() {
    let part = slotted_part();
    let h = Hole {
        at: down(20.0, 20.0, 3.0),
        shape: Shape::Simple { diameter: 4.0 },
        depth: Depth::Blind(2.0),
    };
    let b = drilled(&part, &h);
    sound("inside", &b);
    near(vol(&part) - vol(&b), PI * 4.0 * 5.0, "removed");
    assert!(!solid_at(&b, [20.0, 20.0, 4.0]) && solid_at(&b, [20.0, 20.0, 0.5]));
    assert!(solid_at(&b, [20.0, 20.0, 17.0]), "the upper plate is whole");
}

/// PF3220: a datum inside a step's low part (z = 3, the step 10 high at x < 20 and 4 high
/// beyond), with a separate block (z = 6 to 8) floating over the low part inside the run-on's
/// column: the entry material behind the datum rises to z = 10 at the step, above the floating
/// block's floor, so no plane across the axis parts them. Refused, not drilled.
#[test]
fn material_no_plane_parts_from_the_entry_is_refused() {
    let tall = cuboid([0.0; 3], [20.0, 40.0, 10.0]);
    let low = cuboid([20.0, 0.0, 0.0], [20.0, 40.0, 4.0]);
    let float = cuboid([22.0, 10.0, 6.0], [8.0, 20.0, 2.0]);
    let step = run(|cx| boolean(&tall, &low, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let body = run(|cx| boolean(&step, &float, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let h = Hole {
        at: down(21.0, 20.0, 3.0),
        shape: Shape::Simple { diameter: 10.0 },
        depth: Depth::Blind(2.0),
    };
    let e = run(|cx| hole(&body, &h, cx)).expect_err("refused");
    assert!(
        matches!(
            e,
            FeatureError::Op {
                cause: CutCause::RunOnBlocked,
                ..
            }
        ),
        "{e}"
    );
}

/// SolidCraft's `two_separate_bodies_sketch_touching_one_drills_it_not_the_far_one`: two
/// 40 x 40 x 6 boxes, the lower from z = 0 and the upper from z = 14. A Ø10 hole 9 deep down
/// from the lower one's top face drills through it (`pi 25 6`); the upper body is not drilled.
#[test]
fn two_separate_bodies_sketch_touching_one_drills_it_not_the_far_one() {
    let low = cuboid([0.0; 3], [40.0, 40.0, 6.0]);
    let high = cuboid([0.0, 0.0, 14.0], [40.0, 40.0, 6.0]);
    near(
        vol(&low) + vol(&high),
        2.0 * 40.0 * 40.0 * 6.0,
        "two plates",
    );
    let h = Hole {
        at: down(20.0, 20.0, 6.0),
        shape: Shape::Simple { diameter: 10.0 },
        depth: Depth::Blind(9.0),
    };
    let b = drilled(&low, &h);
    sound("low", &b);
    near(vol(&low) - vol(&b), PI * 25.0 * 6.0, "removed");
    assert!(!solid_at(&b, [20.0, 20.0, 3.0]) && !solid_at(&b, [20.0, 20.0, 5.9]));
    assert!(solid_at(&high, [20.0, 20.0, 15.0]) && solid_at(&high, [20.0, 20.0, 19.0]));
}

/// SolidCraft's ramp: the triangle (-20, -30), (20, -30), (20, -10) in its sketch plane's
/// `(u, v)`, extruded 20 along `frame`'s z: its slanted face is `v = -20 + u / 2`.
fn ramp(at: &Frame) -> Brep {
    let p = |u: f64, v: f64| Point2::new(u, v);
    let tri = vec![
        Segment::line(p(-20.0, -30.0), p(20.0, -30.0)),
        Segment::line(p(20.0, -30.0), p(20.0, -10.0)),
        Segment::line(p(20.0, -10.0), p(-20.0, -30.0)),
    ];
    let r = Region::new(tri, Vec::new(), doc().resolution()).unwrap();
    extrude(
        &r,
        at,
        Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// SolidCraft's `extrude_to_a_slanted_face_in_another_moved_component` (#928): the 6 x 6 pad at
/// z = 0 extruded down to the ramp's slanted face, the ramp where its moved occurrence shows
/// it. Moved 5 along +y the face is `z = -20 + (y - 5) / 2`, 22.5 below the pad on average:
/// `36 x 22.5`. Turned a quarter turn about z and moved 4 along +x it is `z = -18 - x / 2`:
/// `36 x 18`.
#[test]
fn extrude_to_a_slanted_face_in_another_moved_component() {
    let p = |u: f64, v: f64| Point2::new(u, v);
    let pad = Region::new(
        vec![
            Segment::line(p(-3.0, -3.0), p(3.0, -3.0)),
            Segment::line(p(3.0, -3.0), p(3.0, 3.0)),
            Segment::line(p(3.0, 3.0), p(-3.0, 3.0)),
            Segment::line(p(-3.0, 3.0), p(-3.0, -3.0)),
        ],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    let cases = [
        // u along +y (moved 5), v along +z, extruded along +x from x = -10.
        (
            frame([-10.0, 5.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            36.0 * 22.5,
        ),
        // Turned a quarter: u along -x (moved 4), v along +z, extruded along +y from -10.
        (
            frame([4.0, -10.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]),
            36.0 * 18.0,
        ),
    ];
    for (at, want) in cases {
        let target = ramp(&at);
        let up = UpTo {
            profile: &pad,
            plane: down(0.0, 0.0, 0.0),
            reach: 100.0,
        };
        let next = run(|cx| extrude_to_next(&up, &[&target], cx)).unwrap_or_else(|e| panic!("{e}"));
        let leg = next.kept.body.body();
        sound("leg", leg);
        near(vol(leg), want, "leg");
    }
}
