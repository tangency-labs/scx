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

/// A Ø3 hole through the 40 x 30 x 20 slab at (20, 15): a pilot already drilled on the axis
/// of the holes below.
fn piloted(body: &Brep, top: f64) -> Brep {
    let pilot = Hole {
        at: down(20.0, 15.0, top),
        shape: Shape::Simple { diameter: 3.0 },
        depth: Depth::Through,
    };
    drilled(body, &pilot)
}

/// PF3220 (hole-gap-2): a Ø6 hole 5 deep from a datum inside the slab (z = 15) on the axis of
/// a Ø3 pilot already through it. The origin is in the pilot's air, and the slab above the
/// datum closes round it on the datum plane, so that ring is the datum's material: the wall
/// runs on to the top face, `pi (9 - 2.25) 10` in all, as without the pilot.
#[test]
fn a_datum_on_a_drilled_holes_axis_runs_on_through_the_material_round_it() {
    let slab = piloted(&cuboid([0.0; 3], [40.0, 30.0, 20.0]), 20.0);
    let h = Hole {
        at: down(20.0, 15.0, 15.0),
        shape: Shape::Simple { diameter: 6.0 },
        depth: Depth::Blind(5.0),
    };
    let b = drilled(&slab, &h);
    sound("piloted", &b);
    near(vol(&slab) - vol(&b), PI * (9.0 - 2.25) * 10.0, "removed");
    assert!(!solid_at(&b, [22.5, 15.0, 18.0]) && !solid_at(&b, [22.5, 15.0, 12.0]));
    assert!(solid_at(&b, [22.5, 15.0, 9.0]));
}

/// PF3220 (hole-gap-2): a Ø10 hole 5 deep at the floor (z = 14) of a Ø6 pocket 6 deep. The
/// origin is on the pocket's floor, on the body, not in its air, so the pocket's wall round
/// the axis is beside the hole, as a slot's walls are: the hole takes `pi 25 5` below the
/// floor and leaves the ring between Ø6 and Ø10 above it.
#[test]
fn a_hole_at_a_narrower_pockets_floor_leaves_the_pockets_wall() {
    let pocket = Hole {
        at: down(20.0, 15.0, 20.0),
        shape: Shape::Simple { diameter: 6.0 },
        depth: Depth::Blind(6.0),
    };
    let body = drilled(&cuboid([0.0; 3], [40.0, 30.0, 20.0]), &pocket);
    let h = Hole {
        at: down(20.0, 15.0, 14.0),
        shape: Shape::Simple { diameter: 10.0 },
        depth: Depth::Blind(5.0),
    };
    let b = drilled(&body, &h);
    sound("pocket", &b);
    near(vol(&body) - vol(&b), PI * 25.0 * 5.0, "removed");
    assert!(!solid_at(&b, [24.0, 15.0, 12.0]) && solid_at(&b, [24.0, 15.0, 17.0]));
}

/// PF3220 "Not done (e)" (hole-gap-2), pinned: a Ø6 hole 8 deep, down from the slope
/// `z = 30 - x / 2` at (20, 15, 20), centred on a Ø3 pilot already through it. The origin is
/// in the pilot's air and the slope's rise above the datum plane (x < 20) does not close round
/// it, so it reads as a wall beside the hole and is kept: the crescent between Ø3 and Ø6 above
/// z = 20 stands, and 161.771 is removed against the closed form `pi (9 - 2.25) 8`
/// (169.646). Without the pilot the rise is drilled (the origin is on the slope).
#[test]
fn a_hole_on_a_slope_centred_on_a_drilled_hole_keeps_the_slopes_rise() {
    let p = |u: f64, v: f64| Point2::new(u, v);
    let pts = [(0.0, 0.0), (40.0, 0.0), (40.0, 10.0), (0.0, 30.0)];
    let segs = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(p(a.0, a.1), p(b.0, b.1)))
        .collect();
    let r = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    let at = frame([0.0, 30.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(30.0));
    let slope = extrude(&r, &at, span, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let body = piloted(&slope, 30.0);
    let h = Hole {
        at: down(20.0, 15.0, 20.0),
        shape: Shape::Simple { diameter: 6.0 },
        depth: Depth::Blind(8.0),
    };
    let b = drilled(&body, &h);
    sound("slope", &b);
    let removed = vol(&body) - vol(&b);
    assert!(removed < PI * (9.0 - 2.25) * 8.0 - 1.0, "removed {removed}");
    near(removed, 161.771_003_293_848, "removed, as built");
    assert!(solid_at(&b, [17.5, 15.0, 20.5]), "the slope's rise stands");
    assert!(!solid_at(&b, [22.5, 15.0, 15.0]));
}

/// A cylinder of radius `r` and height `h` from `(x, y, z)` up.
fn tube_cyl(x: f64, y: f64, z: f64, r: f64, h: f64) -> Brep {
    let at = frame([x, y, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    run(|cx| scx_make::cylinder(&at, Length::from_mm(r), Length::from_mm(h), cx))
        .unwrap()
        .body
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    run(|cx| boolean(a, b, op, cx)).unwrap().body
}

/// A 40 x 30 x 10 plate with a Ø5 tube (bore Ø3, blind at the plate top) standing at (20, 15)
/// from z = 10 to 15; with `pilot`, a Ø3 hole also drilled up from below the plate on the
/// same axis (material ahead of a datum at the plate top, none behind it); with `post`, a
/// post beside the tube, inside a Ø10 column, standing on the plate.
fn tube_on_plate(pilot: bool, post: bool) -> Brep {
    let plate = cuboid([0.0; 3], [40.0, 30.0, 10.0]);
    let tube = combine(
        &plate,
        &tube_cyl(20.0, 15.0, 9.0, 2.5, 6.0),
        BooleanOp::Union,
    );
    let mut b = combine(
        &tube,
        &tube_cyl(20.0, 15.0, 10.0, 1.5, 6.0),
        BooleanOp::Subtract,
    );
    if pilot {
        b = combine(
            &b,
            &tube_cyl(20.0, 15.0, -1.0, 1.5, 12.0),
            BooleanOp::Subtract,
        );
    }
    if post {
        b = combine(
            &b,
            &cuboid([23.5, 14.0, 9.0], [1.0, 2.0, 6.0]),
            BooleanOp::Union,
        );
    }
    b
}

/// PF3220 (hole-gap-3, review 2 E2a, E2b, E3): a Ø10 hole 3 deep from a datum at the plate's
/// top, on the axis of a Ø5 tube standing there. The tube's ring (Ø3 to Ø5) on the datum plane
/// stops short of the first wall (Ø10), so it is not the material the datum would sit in: it
/// is beside the hole and stays. That holds without a pilot below the datum (E2a, `pi 25 3`
/// taken from the plate), with one (E2b, `pi (25 - 2.25) 3`: the pilot's share is already
/// gone), and with a post standing beside the tube (E3, which an entry rule that took the
/// tube as the entry refused as `RunOnBlocked`).
#[test]
fn a_tube_on_the_datum_that_stops_short_of_the_first_wall_is_kept() {
    let h = Hole {
        at: down(20.0, 15.0, 10.0),
        shape: Shape::Simple { diameter: 10.0 },
        depth: Depth::Blind(3.0),
    };
    let plain = tube_on_plate(false, false);
    let b = drilled(&plain, &h);
    sound("E2a", &b);
    near(vol(&plain) - vol(&b), PI * 25.0 * 3.0, "E2a removed");
    assert!(solid_at(&b, [20.0, 17.0, 12.0]), "E2a: the tube stands");

    for (name, post) in [("E2b", false), ("E3", true)] {
        let body = tube_on_plate(true, post);
        let b = drilled(&body, &h);
        sound(name, &b);
        near(
            vol(&body) - vol(&b),
            PI * (25.0 - 2.25) * 3.0,
            &format!("{name} removed"),
        );
        assert!(solid_at(&b, [20.0, 17.0, 12.0]), "{name}: the tube stands");
        assert!(
            !solid_at(&b, [22.0, 18.5, 8.0]),
            "{name}: the plate is drilled"
        );
    }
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
