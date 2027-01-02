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
//!   material no plane can part from the entry, cut out of the tool since PF3183);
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
use scx_boolean::{BooleanOp, boolean, merge};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, block, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_prismatic::{
    CutCause, Depth, FeatureError, Hole, MixedStart, Shape, UpTo, extrude_to_next, hole,
};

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

/// PF3183 (refused `RunOnBlocked` before): a datum inside a step's low part (z = 3, the step
/// 10 high at x < 20 and 4 high beyond), with a separate block (z = 6 to 8) floating over the
/// low part inside the run-on's column. The entry material behind the datum rises to z = 10
/// at the step, above the floating block's floor, so no plane across the axis parts them:
/// the block's piece in the column is cut out of the tool. The hole takes `pi 25 2`, the
/// column up to the low part's top (z = 4) and the step's segment of it (x < 20, `25 acos
/// 0.2 - sqrt 24`) on up to z = 10; the floating block stays whole.
#[test]
fn material_no_plane_parts_from_the_entry_is_cut_out_of_the_tool() {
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
    let b = drilled(&body, &h);
    sound("step", &b);
    let segment = 25.0 * scx_num::fmath::acos(0.2) - 24.0_f64.sqrt();
    near(
        vol(&body) - vol(&b),
        PI * 25.0 * 3.0 + 6.0 * segment,
        "removed",
    );
    near(
        vol(&b),
        vol(&body) - PI * 25.0 * 3.0 - 6.0 * segment,
        "kept",
    );
    assert!(!solid_at(&b, [17.0, 20.0, 9.0]) && !solid_at(&b, [21.0, 20.0, 1.5]));
    assert!(solid_at(&b, [21.0, 20.0, 0.5]) && solid_at(&b, [15.0, 20.0, 9.0]));
    assert!(
        solid_at(&b, [24.0, 20.0, 7.0]) && solid_at(&b, [25.9, 20.0, 6.1]),
        "the floating block stays whole"
    );
}

/// PF3183, SolidCraft's `opposite_bore_wall_sharing_entry_region_stays_uncut` itself: a Ø8
/// hole 4 deep drilled outward (+x) from the Ø8 bore of the tube at (4, 0, 20), its column as
/// wide as the bore. The column's piece of the opposite wall touches the entry's only at the
/// two points on the bore's rim at x = 0, at the entry's own height, so no plane parts them
/// (refused `RunOnBlocked` before): it is cut out of the tool. The hole takes `pi 16 4`
/// ahead and the column from x = 0 to 4 less the bore's share of it, `pi 16 4 - int 2 (16 -
/// y^2) dy` over `|y| < 4` = `pi 64 - 512 / 3`; the opposite wall stays. Both seam places.
#[test]
fn a_bore_wall_across_a_bore_as_wide_as_the_hole_is_left() {
    for seam in SEAMS {
        let body = tube(seam);
        let h = Hole {
            at: frame([4.0, 0.0, 20.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            shape: Shape::Simple { diameter: 8.0 },
            depth: Depth::Blind(4.0),
        };
        let b = drilled(&body, &h);
        sound("bore as wide", &b);
        near(
            vol(&body) - vol(&b),
            PI * 16.0 * 8.0 - 512.0 / 3.0,
            "removed",
        );
        assert!(!solid_at(&b, [6.0, 0.0, 20.0]) && !solid_at(&b, [2.0, 3.9, 20.0]));
        assert!(solid_at(&b, [-4.5, 0.0, 20.0]), "the opposite wall stays");
        assert!(solid_at(&b, [-2.0, 3.9, 20.0]), "its rim stays");
    }
}

/// PF3234 review: a Ø3 pilot drilled through the bore wall at (4, 0, 20), then a Ø6 hole 4
/// deep on its axis, takes what the other order takes (`rises_from` once read the opposite wall
/// of the bore, the same cylinder surface with its material on the same side, as the entry
/// face's rise and drilled it through). Both orders, the seam turned to +y and to -y; and
/// (PF3800) on the datum (+x), where the pilot's opening is a notch across the bore face's
/// seam rather than an opening inside it, and opposite it (-x). A seam is not geometry: every
/// seam and order removes what hole first with the seam at +y removes (171.089).
#[test]
fn a_pilot_on_a_bore_wall_does_not_make_the_opposite_wall_its_rise() {
    let mut reference = None;
    for seam in [
        [0.0, 1.0, 0.0],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
        [-1.0, 0.0, 0.0],
    ] {
        let body = tube(seam);
        let at = frame([4.0, 0.0, 20.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let pilot = Hole {
            at,
            shape: Shape::Simple { diameter: 3.0 },
            depth: Depth::Through,
        };
        let h = Hole {
            at,
            shape: Shape::Simple { diameter: 6.0 },
            depth: Depth::Blind(4.0),
        };
        // Hole first, the pilot then drilling through both walls, seam at +y, is the
        // reference (171.089).
        let first = drilled(&drilled(&body, &h), &pilot);
        let removed = *reference.get_or_insert_with(|| vol(&body) - vol(&first));
        for (tag, b) in [
            ("pilot first", drilled(&drilled(&body, &pilot), &h)),
            ("hole first", first),
        ] {
            sound(tag, &b);
            near(
                vol(&body) - vol(&b),
                removed,
                &format!("{tag}, seam {seam:?}"),
            );
            assert!(
                solid_at(&b, [-5.0, 0.0, 20.0]),
                "{tag}: the opposite wall stays"
            );
            assert!(!solid_at(&b, [6.0, 0.0, 20.0]), "{tag}: the hole is cut");
        }
    }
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

/// The 40 x 30 wedge under the slope `z = 30 - x / 2` (x from 0 to 40), with a Ø3 pilot
/// drilled down through it on the axis x = 20, y = 15.
fn piloted_slope() -> Brep {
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
    piloted(&slope, 30.0)
}

/// PF3234 (was PF3220 "Not done (e)", pinned at 161.771 with the crescent kept): a Ø6 hole
/// 8 deep, down from the slope `z = 30 - x / 2` at (20, 15, 20), centred on a Ø3 pilot
/// already through it. The origin is in the pilot's air, but on the slope's plane inside the
/// slope face's opening: the datum sits on the slope but for the pilot, so the slope's rise
/// about the axis (x < 20, above z = 20) is the entry face's own and is drilled, as without
/// the pilot. The slope is linear over the hole's disc, so it averages z = 20 there: removed
/// `pi (9 - 2.25) 8` (169.646).
#[test]
fn a_hole_on_a_slope_centred_on_a_drilled_hole_drills_the_slopes_rise() {
    let body = piloted_slope();
    let h = Hole {
        at: down(20.0, 15.0, 20.0),
        shape: Shape::Simple { diameter: 6.0 },
        depth: Depth::Blind(8.0),
    };
    let b = drilled(&body, &h);
    sound("slope", &b);
    near(vol(&body) - vol(&b), PI * (9.0 - 2.25) * 8.0, "removed");
    assert!(
        !solid_at(&b, [17.5, 15.0, 20.5]),
        "the slope's rise is drilled"
    );
    assert!(!solid_at(&b, [22.5, 15.0, 15.0]));
    assert!(
        solid_at(&b, [16.5, 15.0, 20.5]),
        "the slope beside the hole stands"
    );
}

/// PF3234: the same slope and pilot under a counterbore (Ø6, Ø10 bore 3 deep, 8 deep in
/// all). The bore's wall runs on through the slope's rise: removed
/// `pi (25 - 2.25) 3 + pi (9 - 2.25) 5`.
#[test]
fn a_counterbore_on_a_slope_centred_on_a_drilled_hole_drills_the_slopes_rise() {
    let body = piloted_slope();
    let h = Hole {
        at: down(20.0, 15.0, 20.0),
        shape: Shape::Counterbore {
            diameter: 6.0,
            bore_diameter: 10.0,
            bore_depth: 3.0,
        },
        depth: Depth::Blind(8.0),
    };
    let b = drilled(&body, &h);
    sound("slope counterbore", &b);
    near(
        vol(&body) - vol(&b),
        PI * ((25.0 - 2.25) * 3.0 + (9.0 - 2.25) * 5.0),
        "removed",
    );
    assert!(
        !solid_at(&b, [15.5, 15.0, 22.0]),
        "the slope's rise is drilled"
    );
    assert!(solid_at(&b, [14.5, 15.0, 22.0]));
}

/// PF3800: the 40 x 30 wedge under a slope `z = 30 - x / 2` for x < 20 meeting the flat
/// `z = 20` for x > 20 along the crease x = 20, z = 20, a Ø3 pilot drilled down through the
/// crease at (20, 15), then a Ø6 hole 8 deep from (20, 15, 20). The pilot's opening is a
/// notch across the crease, cut out of both faces, not an opening inside either; the slope's
/// surface holds the origin and the slope meets the pilot's rim, so its rise about the axis
/// (x < 20, above z = 20) is the entry's own and is drilled, as without the pilot. Over a
/// half disc of radius `r` the slope stands `(20 - x) / 2` above the plane, `r^3 / 3` in all:
/// the hole alone removes `pi 9 8 + 9`; after the pilot `pi (9 - 2.25) 8 + 9 - 1.5^3 / 3`.
/// Drilled the other way round (hole, then pilot) the result is the same body.
#[test]
fn a_hole_centred_on_a_pilot_through_a_crease_drills_the_slopes_rise_in_either_order() {
    let p = |u: f64, v: f64| Point2::new(u, v);
    let pts = [
        (0.0, 0.0),
        (40.0, 0.0),
        (40.0, 20.0),
        (20.0, 20.0),
        (0.0, 30.0),
    ];
    let segs = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(p(a.0, a.1), p(b.0, b.1)))
        .collect();
    let r = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    let at = frame([0.0, 30.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(30.0));
    let body = extrude(&r, &at, span, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let pilot = Hole {
        at: down(20.0, 15.0, 30.0),
        shape: Shape::Simple { diameter: 3.0 },
        depth: Depth::Through,
    };
    let h = Hole {
        at: down(20.0, 15.0, 20.0),
        shape: Shape::Simple { diameter: 6.0 },
        depth: Depth::Blind(8.0),
    };
    let alone = drilled(&body, &h);
    sound("hole alone", &alone);
    near(vol(&body) - vol(&alone), PI * 9.0 * 8.0 + 9.0, "hole alone");
    let piloted = drilled(&body, &pilot);
    let pilot_first = drilled(&piloted, &h);
    sound("pilot first", &pilot_first);
    near(
        vol(&piloted) - vol(&pilot_first),
        PI * (9.0 - 2.25) * 8.0 + 9.0 - 1.125,
        "pilot first",
    );
    let hole_first = drilled(&alone, &pilot);
    sound("hole first", &hole_first);
    near(
        vol(&hole_first),
        vol(&pilot_first),
        "hole first against pilot first",
    );
    for (tag, b) in [("pilot first", &pilot_first), ("hole first", &hole_first)] {
        assert!(
            !solid_at(b, [17.5, 15.0, 20.5]),
            "{tag}: the slope's rise is drilled"
        );
        assert!(!solid_at(b, [22.5, 15.0, 15.0]), "{tag}: the hole is cut");
        assert!(
            solid_at(b, [16.5, 15.0, 20.5]),
            "{tag}: the slope beside the hole stands"
        );
        assert!(
            solid_at(b, [23.5, 15.0, 19.5]),
            "{tag}: the flat beside the hole stands"
        );
    }
}

/// The 30 deep (along y) prism under the profile `pts` in the xz plane.
fn prism_xz(pts: &[(f64, f64)]) -> Brep {
    let p = |u: f64, v: f64| Point2::new(u, v);
    let segs = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(p(a.0, a.1), p(b.0, b.1)))
        .collect();
    let r = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    let at = frame([0.0, 30.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(30.0));
    extrude(&r, &at, span, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// PF3801 (ruled 12-13: a hole clears everything inside its footprint on the start face, even
/// past a slot). The slope `z = 30 - x / 2` (and, with `crease`, the flat `z = 20` for x > 20)
/// with a 0.6 slot through it along y at x 17.7..18.3 from z = 12 up, a Ø3 pilot through at
/// (20, 15) and a Ø6 hole 8 deep down from (20, 15, 20). The strip of slope at x 17..17.7
/// inside the hole's footprint is parted from the datum's material by the slot's air, but it
/// is the start face's own material: the hole drills it, alone and in either order with the
/// pilot. Closed forms: the slot takes `16 (F(-1.7) - F(-2.3)) - (G(-1.7) - G(-2.3))` of the
/// disc's material above z = 12 (`F`, `G` the integrals of `sqrt(9 - u^2)` and
/// `u sqrt(9 - u^2)`, the height there `8 - u / 2`); the hole alone removes `pi 9 8` less that
/// (plus 9 on the crease, its half disc's rise); the pilot adds `pi 2.25 12` below z = 12.
/// Main kept the strip drilling the hole first (284.635 on the slope, 293.635 on the crease)
/// and drilled it with the pilot first (287.017, 296.017).
#[test]
fn a_hole_drills_its_start_faces_strip_past_a_slot_in_either_order() {
    let f = |u: f64| 0.5 * (u * (9.0 - u * u).sqrt() + 9.0 * scx_num::fmath::asin(u / 3.0));
    let g = |u: f64| -(9.0 - u * u) * (9.0 - u * u).sqrt() / 3.0;
    let slot_part = 16.0 * (f(-1.7) - f(-2.3)) - (g(-1.7) - g(-2.3));
    let pilot = Hole {
        at: down(20.0, 15.0, 30.0),
        shape: Shape::Simple { diameter: 3.0 },
        depth: Depth::Through,
    };
    let h = Hole {
        at: down(20.0, 15.0, 20.0),
        shape: Shape::Simple { diameter: 6.0 },
        depth: Depth::Blind(8.0),
    };
    let slot = cuboid([17.7, -1.0, 12.0], [0.6, 32.0, 20.0]);
    for (name, pts, rise) in [
        (
            "slope",
            &[(0.0, 0.0), (40.0, 0.0), (40.0, 10.0), (0.0, 30.0)][..],
            0.0,
        ),
        (
            "crease",
            &[
                (0.0, 0.0),
                (40.0, 0.0),
                (40.0, 20.0),
                (20.0, 20.0),
                (0.0, 30.0),
            ][..],
            9.0,
        ),
    ] {
        let body = combine(&prism_xz(pts), &slot, BooleanOp::Subtract);
        let alone = drilled(&body, &h);
        sound(name, &alone);
        let hole_only = PI * 9.0 * 8.0 + rise - slot_part;
        near(vol(&body) - vol(&alone), hole_only, name);
        let both = hole_only + PI * 2.25 * 12.0;
        let pilot_first = drilled(&drilled(&body, &pilot), &h);
        sound(name, &pilot_first);
        near(vol(&body) - vol(&pilot_first), both, name);
        let hole_first = drilled(&alone, &pilot);
        sound(name, &hole_first);
        near(vol(&body) - vol(&hole_first), both, name);
        for (tag, b) in [
            ("alone", &alone),
            ("pilot first", &pilot_first),
            ("hole first", &hole_first),
        ] {
            assert!(
                !solid_at(b, [17.35, 15.0, 20.8]),
                "{name} {tag}: the strip past the slot is drilled"
            );
            assert!(
                !solid_at(b, [18.4, 14.0, 20.5]),
                "{name} {tag}: the slope's rise is drilled"
            );
            assert!(
                solid_at(b, [16.5, 15.0, 21.5]),
                "{name} {tag}: the slope beside the hole stands"
            );
            assert!(
                solid_at(b, [17.35, 15.0, 11.5]),
                "{name} {tag}: the strip below the hole's floor stands"
            );
        }
    }
}

/// `got` is within 1e-6 of `want` (volumes given to six places).
fn near6(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() <= 1e-6, "{what}: got {got}, want {want}");
}

/// PF3800 fix round: the rim wall may run in any direction through the origin, not only
/// along the pilot's own axis. The plain slope `z = 30 - x / 2` with a Ø2 groove cut along y,
/// its axis on the line x = 20, z = 20 (through the datum, across the hole's axis): the
/// groove's wall is a cylinder about an axis through the origin, so the slope's face meets a
/// rim there and the hole's rise is drilled, whichever order the pilot comes in. Removed
/// volume: the hole alone 216.902677; after the pilot, or before it, 301.725679. Before the
/// fix the pilot-first order read 294.587 (the hole alone 209.257).
#[test]
fn a_groove_across_the_axis_through_the_datum_gives_one_hole_in_either_order() {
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
    let wedge = extrude(&r, &at, span, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let gat = frame([20.0, -1.0, 20.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let groove =
        run(|cx| scx_make::cylinder(&gat, Length::from_mm(1.0), Length::from_mm(32.0), cx))
            .unwrap()
            .body;
    let body = combine(&wedge, &groove, BooleanOp::Subtract);
    let pilot = Hole {
        at: down(20.0, 15.0, 30.0),
        shape: Shape::Simple { diameter: 3.0 },
        depth: Depth::Through,
    };
    let h = Hole {
        at: down(20.0, 15.0, 20.0),
        shape: Shape::Simple { diameter: 6.0 },
        depth: Depth::Blind(8.0),
    };
    let alone = drilled(&body, &h);
    sound("hole alone", &alone);
    near6(vol(&body) - vol(&alone), 216.902677, "hole alone");
    let pilot_first = drilled(&drilled(&body, &pilot), &h);
    sound("pilot first", &pilot_first);
    near6(vol(&body) - vol(&pilot_first), 301.725679, "pilot first");
    let hole_first = drilled(&alone, &pilot);
    sound("hole first", &hole_first);
    near6(vol(&body) - vol(&hole_first), 301.725679, "hole first");
    for (tag, b) in [
        ("hole alone", &alone),
        ("pilot first", &pilot_first),
        ("hole first", &hole_first),
    ] {
        assert!(
            !solid_at(b, [17.5, 15.0, 20.9]),
            "{tag}: the slope's rise is drilled"
        );
    }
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

/// PF3181/PF3736: a Ø10 hole from a datum inside the lower plate (z = 3) at (8, 20), its
/// run-on column over the wall (x < 5) that joins the plates. The column's material is one
/// lump holding the origin, but along the axis it comes back after air at the upper plate's
/// floor (z = 14). The entry's own rise is the lower plate's top face (z = 6): the lump is
/// drilled up to there, and its part above (the wall's strip inside the column, x 3..5,
/// z 6..14, and the upper plate) is kept: the run-on ends there, as SolidCraft keeps
/// everything above the entry's rise. 2 deep it takes the lower plate's `pi 25 5`; through,
/// `pi 25 6`. (Main drilled the upper plate's disc too; PF3181 left the wall's strip gouged
/// up to z = 14, `8 (25 acos 0.6 - 12)` more.)
#[test]
fn an_entry_that_comes_back_after_air_keeps_what_stands_above_its_rise() {
    let part = slotted_part();
    for (depth, removed) in [
        (Depth::Blind(2.0), PI * 25.0 * 5.0),
        (Depth::Through, PI * 25.0 * 6.0),
    ] {
        let h = Hole {
            at: down(8.0, 20.0, 3.0),
            shape: Shape::Simple { diameter: 10.0 },
            depth,
        };
        let b = drilled(&part, &h);
        sound("re-entry", &b);
        near(vol(&part) - vol(&b), removed, "removed");
        assert!(!solid_at(&b, [8.0, 20.0, 2.0]) && !solid_at(&b, [4.0, 20.0, 5.5]));
        assert!(
            solid_at(&b, [4.0, 20.0, 6.5]) && solid_at(&b, [4.0, 20.0, 10.0]),
            "the wall beside the hole stays"
        );
        assert!(solid_at(&b, [8.0, 20.0, 15.0]), "the upper plate is whole");
    }
}

/// A tube about the z axis, radii 4 and 15, from z = 0 to 40, its seams on the side of
/// `seam` (+x in the frame the PF3181 bore test first had, where the datum sits on them).
fn tube(seam: [f64; 3]) -> Brep {
    let cyl = |z: f64, r: f64, h: f64| {
        let at = frame([0.0, 0.0, z], [0.0, 0.0, 1.0], seam);
        run(|cx| scx_make::cylinder(&at, Length::from_mm(r), Length::from_mm(h), cx))
            .unwrap()
            .body
    };
    combine(
        &cyl(0.0, 15.0, 40.0),
        &cyl(-1.0, 4.0, 42.0),
        BooleanOp::Subtract,
    )
}

/// The two seam places of the tube: on the datum (+x) and turned a quarter away (+y).
const SEAMS: [[f64; 3]; 2] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];

/// `n` trapezoid steps over a whole turn of `f(sin t, cos t)`: exact to rounding for a
/// smooth periodic `f`.
fn turn_sum(n: u32, f: impl Fn(f64, f64) -> f64) -> f64 {
    (0..n)
        .map(|k| {
            let (st, ct) = scx_num::fmath::sin_cos(2.0 * PI * f64::from(k) / f64::from(n));
            f(st, ct)
        })
        .sum::<f64>()
        * 2.0
        * PI
        / f64::from(n)
}

/// PF3181, after SolidCraft's `opposite_bore_wall_sharing_entry_region_stays_uncut`: a Ø10
/// hole 4 deep drilled outward (+x) from the Ø8 bore of a tube at (4, 0, 20). Its run-on
/// column, wider than the bore, crosses it to the opposite wall, joined to the entry beside
/// the bore, and comes back after air above the bore's axis (x = 0), the bore's own rise
/// from the datum: the run-on ends there. It takes the column from x = 0 to 8 less the
/// bore's share of it there, `pi 25 8 - int 2 sqrt(16 - y^2) sqrt(25 - y^2) dy` over
/// `|y| < 4` (summed with `y = 4 sin t`, smooth and periodic, so the trapezoid rule is exact
/// to rounding); the opposite wall and the tube's sides above x = 0 stay. The same with the
/// tube's seams on the datum and turned off it (the datum is read by the bore's normal, not
/// by its seam). (SolidCraft's own case, a column as wide as the bore, touches the opposite
/// wall only at two points on the bore's rim: two lumps meeting at the parting height,
/// whose kept one is cut out of the tool since PF3183, below.)
#[test]
fn a_bore_wall_across_the_bore_from_the_entry_is_left() {
    // y = 4 sin t over a whole turn counts each y twice: half of it.
    let bore = turn_sum(4096, |st, ct| {
        0.5 * 2.0 * 16.0 * ct * ct * (25.0 - 16.0 * st * st).sqrt()
    });
    for seam in SEAMS {
        let body = tube(seam);
        let h = Hole {
            at: frame([4.0, 0.0, 20.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            shape: Shape::Simple { diameter: 10.0 },
            depth: Depth::Blind(4.0),
        };
        let b = drilled(&body, &h);
        sound("bore", &b);
        near(vol(&body) - vol(&b), PI * 25.0 * 8.0 - bore, "removed");
        assert!(!solid_at(&b, [6.0, 0.0, 20.0]) && !solid_at(&b, [2.0, 4.5, 20.0]));
        assert!(solid_at(&b, [-4.5, 0.0, 20.0]), "the opposite wall stays");
        assert!(
            solid_at(&b, [-2.0, 4.5, 20.0]),
            "the side above x = 0 stays"
        );
    }
}

/// PF3182 on a seam (hole-review-1 p08): a Ø4 hole 4 deep from the tube's bore wall at
/// (4, 0, 20) pointing into the bore, out of the material. It enters nothing, whether the
/// tube's seams lie on the datum or a quarter turn away, so it takes only the wall's sliver
/// ahead of the datum plane inside its disc, `int (4 - sqrt(16 - y^2)) 2 sqrt(4 - y^2) dy`
/// over `|y| < 2` (main drilled through the wall behind when the seam lay on the datum).
#[test]
fn a_hole_from_a_bore_wall_into_the_bore_takes_only_the_sliver_ahead_whatever_the_seam() {
    // y = 2 sin t: dy = 2 cos t dt, the chord 2 sqrt(4 - y^2) = 4 |cos t|; over a whole turn
    // each y twice, and cos^2 needs no absolute value.
    let sliver = turn_sum(4096, |st, ct| {
        0.5 * 8.0 * ct * ct * (4.0 - (16.0 - 4.0 * st * st).sqrt())
    });
    for seam in SEAMS {
        let body = tube(seam);
        let h = Hole {
            at: frame([4.0, 0.0, 20.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            shape: Shape::Simple { diameter: 4.0 },
            depth: Depth::Blind(4.0),
        };
        let b = drilled(&body, &h);
        sound("into the bore", &b);
        near(vol(&body) - vol(&b), sliver, "removed");
        assert!(solid_at(&b, [6.0, 0.0, 20.0]), "the wall behind stays");
    }
}

/// PF3181 below the entry's rise (hole-review-1 p02): a Ø10 hole 4 deep, its axis 30 degrees
/// off -z, on the top face of a 20 x 20 x 10 block at (10, 10). The top face rises behind
/// the datum plane on the -x side, about `5 tan 30 = 2.9`. A wall on -y stands on the top
/// face with a lip over the hole 0.5 above it; the lip's underside comes back after air but
/// below the entry's rise, so a run-on capped there would leave that rise over the hole's
/// mouth. It is drilled whole, as without the re-entry rule: the point 3 toward the rise and
/// 0.5 behind the plane, and the lip inside the column, are air.
#[test]
fn a_re_entry_below_the_entry_faces_rise_leaves_the_mouth_open() {
    let (s, c) = (0.5_f64, 0.75_f64.sqrt());
    let plain = combine(
        &cuboid([0.0; 3], [20.0, 20.0, 10.0]),
        &cuboid([0.0, 0.0, 10.0], [20.0, 5.5, 8.0]),
        BooleanOp::Union,
    );
    let lipped = combine(
        &plain,
        &cuboid([8.0, 5.5, 10.5], [4.0, 1.5, 1.0]),
        BooleanOp::Union,
    );
    let h = Hole {
        at: frame([10.0, 10.0, 10.0], [s, 0.0, -c], [c, 0.0, s]),
        shape: Shape::Simple { diameter: 10.0 },
        depth: Depth::Blind(4.0),
    };
    let rise = [10.0 - 3.0 * c - 0.5 * s, 10.0, 10.0 - 3.0 * s + 0.5 * c];
    let open = drilled(&plain, &h);
    let b = drilled(&lipped, &h);
    sound("lip", &b);
    assert!(
        !solid_at(&open, rise) && !solid_at(&b, rise),
        "the rise is drilled"
    );
    assert!(
        !solid_at(&b, [10.0, 6.0, 11.0]),
        "the lip in the column is drilled"
    );
    // The lip adds to what is removed; nothing of the block is left.
    assert!(vol(&lipped) - vol(&b) > vol(&plain) - vol(&open));
}

/// PF3181 inside a ball (hole-review-1 p06): a Ø10 hole 0.5 deep down from a datum inside a
/// ball of radius 10 at z = -9. The column, wider than the ball there, holds the ball's lower
/// rim, an underside with air below it, but the material the datum sits in rises to the
/// ball's top along the axis: the ball inside the column is drilled whole down to z = -9.5,
/// `4/3 pi (1000 - 75^1.5)` less the cap below, `pi 0.5^2 (30 - 0.5) / 3` (the cap's rim,
/// radius `sqrt 9.75`, is inside the column).
#[test]
fn a_datum_inside_a_ball_drills_the_column_through_it() {
    let ball = run(|cx| {
        scx_make::sphere(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            Length::from_mm(10.0),
            cx,
        )
    })
    .unwrap()
    .body;
    let h = Hole {
        at: down(0.0, 0.0, -9.0),
        shape: Shape::Simple { diameter: 10.0 },
        depth: Depth::Blind(0.5),
    };
    let b = drilled(&ball, &h);
    sound("ball", &b);
    let want = 4.0 / 3.0 * PI * (1000.0 - 75.0 * 75.0_f64.sqrt()) - PI * 0.25 * 29.5 / 3.0;
    near(vol(&ball) - vol(&b), want, "removed");
    assert!(!solid_at(&b, [0.0, 0.0, -8.8]) && !solid_at(&b, [0.0, 0.0, 5.0]));
}

/// PF3182 on an edge and a corner (hole-review-1 item 3): a Ø4 hole 5 deep straight up from
/// the top edge (10, 0, 10) or the top corner (0, 0, 10) of a 20 x 20 x 10 block points out
/// of the material, as from the face beside them: `Misses`, not the block behind drilled.
#[test]
fn a_hole_pointing_out_from_an_edge_or_a_corner_takes_nothing() {
    let block = cuboid([0.0; 3], [20.0, 20.0, 10.0]);
    for o in [[10.0, 0.0, 10.0], [0.0, 0.0, 10.0]] {
        let h = Hole {
            at: frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            shape: Shape::Simple { diameter: 4.0 },
            depth: Depth::Blind(5.0),
        };
        let e = run(|cx| hole(&block, &h, cx)).expect_err("removes nothing");
        assert!(
            matches!(
                e,
                FeatureError::Op {
                    cause: CutCause::Misses,
                    ..
                }
            ),
            "{o:?}: {e}"
        );
    }
}

/// PF3182 with the axis in the face (hole-review-1 item 4): a Ø4 hole 5 deep at (10, 10, 10)
/// on the top face of a 20 x 20 x 10 block with its axis along the face (+x), and tilted
/// 1e-12 up or down from it. Within the angular resolution the axis lies in the face, which
/// reads as entering (as main): each drills the half disc below the face from the block's
/// far side to 5 ahead, `2 pi 15`.
#[test]
fn an_axis_in_the_entry_face_enters_whatever_its_tilt_within_the_resolution() {
    let block = cuboid([0.0; 3], [20.0, 20.0, 10.0]);
    for tilt in [0.0, 1e-12, -1e-12] {
        let h = Hole {
            at: frame([10.0, 10.0, 10.0], [1.0, 0.0, tilt], [0.0, 1.0, 0.0]),
            shape: Shape::Simple { diameter: 4.0 },
            depth: Depth::Blind(5.0),
        };
        let b = drilled(&block, &h);
        sound("in the face", &b);
        let removed = vol(&block) - vol(&b);
        assert!(
            (removed - 2.0 * PI * 15.0).abs() <= 1e-6,
            "tilt {tilt}: removed {removed}"
        );
    }
}

/// PF3182, SolidCraft's `an_explicit_direction_away_from_the_face_drills_nothing_and_says_so`
/// and `a_tilted_direction_away_from_the_face_removes_only_the_wedge_under_its_start`: a Ø4
/// hole 5 deep on the top face of a 20 x 20 x 10 block at (10, 10), its axis pointing out of
/// the material. It enters nothing there, so the block behind the datum is not its to cut:
/// straight up it removes nothing (`Misses`, where main drilled the block through); tilted
/// 0.3 from the face's normal its disc dips under the face in a wedge, `2/3 2^3 0.3` = 1.6,
/// all it takes.
#[test]
fn a_hole_pointing_out_of_the_material_takes_nothing_behind_its_datum() {
    let block = cuboid([0.0; 3], [20.0, 20.0, 10.0]);
    let up = Hole {
        at: frame([10.0, 10.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        shape: Shape::Simple { diameter: 4.0 },
        depth: Depth::Blind(5.0),
    };
    let e = run(|cx| hole(&block, &up, cx)).expect_err("removes nothing");
    assert!(
        matches!(
            e,
            FeatureError::Op {
                cause: CutCause::Misses,
                ..
            }
        ),
        "{e}"
    );
    let tilted = Hole {
        at: frame([10.0, 10.0, 10.0], [0.3, 0.0, 1.0], [1.0, 0.0, -0.3]),
        ..up
    };
    let b = drilled(&block, &tilted);
    sound("tilted", &b);
    near(4000.0 - vol(&b), 2.0 / 3.0 * 8.0 * 0.3, "wedge");
    assert!(solid_at(&b, [10.0, 10.0, 9.0]));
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
            mixed: MixedStart::Refuse,
        };
        let next = run(|cx| extrude_to_next(&up, &[&target], cx)).unwrap_or_else(|e| panic!("{e}"));
        let leg = next.kept.body.body();
        sound("leg", leg);
        near(vol(leg), want, "leg");
    }
}

/// PF3184: a countersink (Ø4, Ø10 at the datum, 90 degrees) 4 deep from a datum inside the
/// slotted part's lower plate (z = 5, a mm under its top face): its cone's rim runs on as a
/// cylinder up to the plate's top, `pi 25 1`, over the frustum `pi / 3 3 (25 + 10 + 4)` and
/// the hole `pi 4 1`, and stops short of the upper plate across the gap (main started the
/// cone at the datum plane and left the plate's top mm over it).
#[test]
fn a_countersink_from_a_datum_inside_the_plate_runs_on_to_its_face() {
    let part = slotted_part();
    let h = Hole {
        at: down(20.0, 20.0, 5.0),
        shape: Shape::Countersink {
            diameter: 4.0,
            sink_diameter: 10.0,
            angle: PI / 2.0,
        },
        depth: Depth::Blind(4.0),
    };
    let b = drilled(&part, &h);
    sound("countersink inside", &b);
    near(
        vol(&part) - vol(&b),
        PI * 25.0 + PI * 39.0 + PI * 4.0,
        "removed",
    );
    assert!(!solid_at(&b, [24.5, 20.0, 5.5]) && solid_at(&b, [24.5, 20.0, 4.0]));
    assert!(!solid_at(&b, [21.9, 20.0, 1.5]) && solid_at(&b, [20.0, 20.0, 0.5]));
    assert!(solid_at(&b, [20.0, 20.0, 15.0]), "the upper plate is whole");
}

/// PF3184: the same countersink on the slotted part's top face with its axis 30 degrees off
/// -z. The face rises behind the datum plane on one side; the cone's rim, run on as a
/// cylinder, takes that rise, so the face is opened round the cone's rim: a point just under
/// the face over the rim's highest side, 0.5 behind the datum plane, is air (main left it).
#[test]
fn a_tilted_countersink_takes_the_faces_rise_over_its_rim() {
    let part = slotted_part();
    let (s, c) = scx_num::fmath::sin_cos(PI / 6.0);
    let h = Hole {
        at: frame([20.0, 20.0, 20.0], [s, 0.0, -c], [c, 0.0, s]),
        shape: Shape::Countersink {
            diameter: 4.0,
            sink_diameter: 10.0,
            angle: PI / 2.0,
        },
        depth: Depth::Blind(5.0),
    };
    let b = drilled(&part, &h);
    sound("tilted countersink", &b);
    // 4 along the frame's -x (up the rise) and 0.5 behind the datum plane: under the top face.
    let p = [20.0 - 4.0 * c - 0.5 * s, 20.0, 20.0 - 4.0 * s + 0.5 * c];
    assert!(p[2] < 20.0, "{p:?} under the face");
    assert!(!solid_at(&b, p), "the rise over the rim is drilled");
    assert!(
        solid_at(&b, [20.0 - 8.0 * c, 20.0, 19.5]),
        "past the rim stays"
    );
}

/// PF3184 with no run-on (reach 0, hole-review-1): a countersink (Ø4, Ø10 at the datum, 90
/// degrees) at the floor of a Ø6 pocket, kept material on the datum plane and no entry, runs
/// from the datum plane itself (no zero-length wall behind it) and removes the frustum
/// `pi / 3 3 (25 + 10 + 4)` and the hole `pi 4 2`, as main did.
#[test]
fn a_countersink_at_a_narrow_pockets_floor_builds() {
    let pocket = Hole {
        at: down(20.0, 15.0, 20.0),
        shape: Shape::Simple { diameter: 6.0 },
        depth: Depth::Blind(6.0),
    };
    let body = drilled(&cuboid([0.0; 3], [40.0, 30.0, 20.0]), &pocket);
    let h = Hole {
        at: down(20.0, 15.0, 14.0),
        shape: Shape::Countersink {
            diameter: 4.0,
            sink_diameter: 10.0,
            angle: PI / 2.0,
        },
        depth: Depth::Blind(5.0),
    };
    let b = drilled(&body, &h);
    sound("countersink at the pocket floor", &b);
    near(vol(&body) - vol(&b), PI * 39.0 + PI * 8.0, "removed");
}

/// The same countersink pointing out of a block's top face removes nothing: `Misses`, as the
/// plain hole does (hole-review-1).
#[test]
fn a_countersink_pointing_out_of_a_block_takes_nothing() {
    let block = cuboid([0.0; 3], [20.0, 20.0, 10.0]);
    let at = frame([10.0, 10.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for diameter in [4.0, 10.0] {
        let shape = if diameter < 5.0 {
            Shape::Countersink {
                diameter,
                sink_diameter: 10.0,
                angle: PI / 2.0,
            }
        } else {
            Shape::Simple { diameter }
        };
        let h = Hole {
            at,
            shape,
            depth: Depth::Blind(5.0),
        };
        let e = run(|cx| hole(&block, &h, cx)).expect_err("removes nothing");
        assert!(
            matches!(
                e,
                FeatureError::Op {
                    cause: CutCause::Misses,
                    ..
                }
            ),
            "{diameter}: {e}"
        );
    }
}

/// `h` drilled into `body` alone, then with `pilot` after it and before it, each Full clean:
/// `(alone, hole first, pilot first)`.
fn in_both_orders(what: &str, body: &Brep, h: &Hole, pilot: &Hole) -> [Brep; 3] {
    let alone = drilled(body, h);
    let hole_first = drilled(&alone, pilot);
    let pilot_first = drilled(&drilled(body, pilot), h);
    for (tag, b) in [
        ("alone", &alone),
        ("hole first", &hole_first),
        ("pilot first", &pilot_first),
    ] {
        sound(&format!("{what} {tag}"), b);
    }
    [alone, hole_first, pilot_first]
}

/// PF3801 review (P4): a 40 x 30 x 20 plate with fin A (x 20..21, y 0..14.8, 5 high) standing
/// on it, a Ø6 hole 5 deep down from (20, 13, 20) on fin A's foot, and a Ø3 pilot through
/// on the same axis. Fin A's x = 20 wall lies across the axis at the datum: it is no start
/// face, so fin B (x 20..21 or 20.3..21.3, y 15.2..30), whose piece in the column is across
/// a 0.4 gap on that wall's plane or beside it, is kept in either order; fin A's piece
/// inside the column is drilled (the datum's own lump). Closed forms: fin A's piece is 5 high
/// over the disc's strip `0 <= x - 20 <= 1`, `y - 13 <= 1.8`, area `1.8 + F(1) - F(0)` (`F` the
/// integral of `sqrt(9 - u^2)`); the hole alone removes `pi 9 5` and that, the pilot adds
/// `pi 2.25 15` below the hole. With no fin A the datum is on the plate's top only and fin B
/// is kept too.
#[test]
fn a_wall_across_the_axis_at_the_datum_keeps_a_fin_past_a_gap_in_either_order() {
    let f = |u: f64| 0.5 * (u * (9.0 - u * u).sqrt() + 9.0 * scx_num::fmath::asin(u / 3.0));
    let fin_a = 5.0 * (1.8 + f(1.0) - f(0.0));
    let h = Hole {
        at: down(20.0, 13.0, 20.0),
        shape: Shape::Simple { diameter: 6.0 },
        depth: Depth::Blind(5.0),
    };
    let pilot = Hole {
        at: down(20.0, 13.0, 30.0),
        shape: Shape::Simple { diameter: 3.0 },
        depth: Depth::Through,
    };
    let plate = cuboid([0.0; 3], [40.0, 30.0, 20.0]);
    let a = cuboid([20.0, 0.0, 19.0], [1.0, 14.8, 6.0]);
    let with_a = combine(&plate, &a, BooleanOp::Union);
    for (name, body, fin_b, rise) in [
        ("fin A", with_a.clone(), None, fin_a),
        (
            "fin B on fin A's plane",
            combine(
                &with_a,
                &cuboid([20.0, 15.2, 19.0], [1.0, 14.8, 6.0]),
                BooleanOp::Union,
            ),
            Some([20.3, 15.5, 22.0]),
            fin_a,
        ),
        (
            "fin B 0.3 over",
            combine(
                &with_a,
                &cuboid([20.3, 15.2, 19.0], [1.0, 14.8, 6.0]),
                BooleanOp::Union,
            ),
            Some([20.6, 15.5, 22.0]),
            fin_a,
        ),
        (
            "fin B only",
            combine(
                &plate,
                &cuboid([20.0, 15.2, 19.0], [1.0, 14.8, 6.0]),
                BooleanOp::Union,
            ),
            Some([20.3, 15.5, 22.0]),
            0.0,
        ),
    ] {
        let [alone, hole_first, pilot_first] = in_both_orders(name, &body, &h, &pilot);
        let once = PI * 9.0 * 5.0 + rise;
        near(vol(&body) - vol(&alone), once, name);
        for (tag, b) in [("hole first", &hole_first), ("pilot first", &pilot_first)] {
            near(
                vol(&body) - vol(b),
                once + PI * 2.25 * 15.0,
                &format!("{name} {tag}"),
            );
        }
        for (tag, b) in [
            ("alone", &alone),
            ("hole first", &hole_first),
            ("pilot first", &pilot_first),
        ] {
            if rise > 0.0 {
                assert!(
                    !solid_at(b, [20.5, 12.0, 22.0]),
                    "{name} {tag}: fin A's piece is drilled"
                );
            }
            if let Some(p) = fin_b {
                assert!(solid_at(b, p), "{name} {tag}: fin B stays");
            }
        }
    }
}

/// PF3801 review (P1, P5): the slope `z = 30 - x / 2` with a T-slot along y, its stem at
/// x 17.9..18.3 down from the slope to its head, the head at x 14..18.3, 0.2 high, its floor
/// `zh` (20.3, above the datum, or 19.7, below it). A Ø6 hole 8 deep down from (20, 15, 20),
/// with a Ø3 pilot through on the same axis: the slope's lip over the head inside the
/// footprint is the start face's own material, its normal leaning against the axis as the
/// slope's at the datum does, so it is drilled however high the head leaves it, in either
/// order. Closed forms: the slope is linear over the disc, so the hole takes `pi r^2 d` less
/// the T-slot's air in the column, the stem `int 2 sqrt(r^2 - u^2) (20 - u / 2 - zh)` over
/// `u` in -2.1..-1.7 and the head `0.2 int 2 sqrt(r^2 - u^2)` over -r..-2.1 (`u = x - 20`);
/// the pilot adds `pi 2.25 12` below the hole. The same under a counterbore (Ø6, Ø10 bore 3
/// deep, 8 deep in all), the bore's `r = 5` over its 3 and the Ø6 over the 5 below.
#[test]
fn a_hole_drills_the_slopes_lip_over_a_t_slots_head_in_either_order() {
    let f =
        |u: f64, r: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * scx_num::fmath::asin(u / r));
    let g = |u: f64, r: f64| -(r * r - u * u) * (r * r - u * u).sqrt() / 3.0;
    let air = |r: f64, zh: f64| {
        2.0 * ((20.0 - zh) * (f(-1.7, r) - f(-2.1, r)) - 0.5 * (g(-1.7, r) - g(-2.1, r)))
            + 0.4 * (f(-2.1, r) - f(-r, r))
    };
    let t_slot = |zh: f64| {
        prism_xz(&[
            (0.0, 0.0),
            (40.0, 0.0),
            (40.0, 10.0),
            (18.3, 20.85),
            (18.3, zh),
            (14.0, zh),
            (14.0, zh + 0.2),
            (17.9, zh + 0.2),
            (17.9, 21.05),
            (0.0, 30.0),
        ])
    };
    let pilot = Hole {
        at: down(20.0, 15.0, 30.0),
        shape: Shape::Simple { diameter: 3.0 },
        depth: Depth::Through,
    };
    let simple = Hole {
        at: down(20.0, 15.0, 20.0),
        shape: Shape::Simple { diameter: 6.0 },
        depth: Depth::Blind(8.0),
    };
    let counterbore = Hole {
        at: down(20.0, 15.0, 20.0),
        shape: Shape::Counterbore {
            diameter: 6.0,
            bore_diameter: 10.0,
            bore_depth: 3.0,
        },
        depth: Depth::Blind(8.0),
    };
    for (name, zh, h, once, lip) in [
        (
            "head above the datum",
            20.3,
            &simple,
            PI * 72.0 - air(3.0, 20.3),
            [17.5, 15.0, 21.0],
        ),
        (
            "head below the datum",
            19.7,
            &simple,
            PI * 72.0 - air(3.0, 19.7),
            [17.5, 15.0, 21.0],
        ),
        (
            "counterbore",
            20.3,
            &counterbore,
            PI * (75.0 + 45.0) - air(5.0, 20.3),
            [16.0, 15.0, 21.3],
        ),
    ] {
        let body = t_slot(zh);
        let [alone, hole_first, pilot_first] = in_both_orders(name, &body, h, &pilot);
        near(vol(&body) - vol(&alone), once, name);
        for (tag, b) in [
            ("alone", &alone),
            ("hole first", &hole_first),
            ("pilot first", &pilot_first),
        ] {
            if tag != "alone" {
                near(
                    vol(&body) - vol(b),
                    once + PI * 27.0,
                    &format!("{name} {tag}"),
                );
            }
            assert!(
                !solid_at(b, lip),
                "{name} {tag}: the lip over the head is drilled"
            );
            assert!(
                solid_at(b, [13.5, 15.0, 23.0]),
                "{name} {tag}: the slope beside stands"
            );
        }
    }
}

/// PF3801 review (P2, P6): the slope `z = 30 - x / 2` and the 0.6 slot at x 17.7..18.3 of
/// `a_hole_drills_its_start_faces_strip_past_a_slot_in_either_order`, varied: the slot cut
/// through (two separate lumps), and the slope beyond the slot (x < 17.7) lowered 0.05 or
/// 1e-7. A Ø6 hole 8 deep down from (20, 15, 20) and a Ø3 pilot through on the same axis, in
/// either order. Two lumps: the strip past the slot is still on the start face's plane, so it
/// is drilled, as with the slot from z = 12 (the column holds the same material). Lowered
/// 0.05: the strip is on another plane, not the start face, so its part above the datum is
/// kept, `int 2 sqrt(9 - u^2) (-u / 2) du` over -3..-2.3 (`G(-3) - G(-2.3)`) less than with the
/// slot. Lowered 1e-7, within the resolution: the start face, drilled; it takes `1e-7` less
/// over the strip's part of the disc.
#[test]
fn a_lump_past_a_slot_is_drilled_only_where_it_is_the_start_faces_own() {
    let f = |u: f64| 0.5 * (u * (9.0 - u * u).sqrt() + 9.0 * scx_num::fmath::asin(u / 3.0));
    let g = |u: f64| -(9.0 - u * u) * (9.0 - u * u).sqrt() / 3.0;
    let slotted = PI * 72.0 - (16.0 * (f(-1.7) - f(-2.3)) - (g(-1.7) - g(-2.3)));
    let pilot = Hole {
        at: down(20.0, 15.0, 30.0),
        shape: Shape::Simple { diameter: 3.0 },
        depth: Depth::Through,
    };
    let h = Hole {
        at: down(20.0, 15.0, 20.0),
        shape: Shape::Simple { diameter: 6.0 },
        depth: Depth::Blind(8.0),
    };
    let lowered = |d: f64| {
        prism_xz(&[
            (0.0, 0.0),
            (40.0, 0.0),
            (40.0, 10.0),
            (18.3, 20.85),
            (18.3, 12.0),
            (17.7, 12.0),
            (17.7, 21.15 - d),
            (0.0, 30.0 - d),
        ])
    };
    let two = combine(
        &prism_xz(&[(0.0, 0.0), (17.7, 0.0), (17.7, 21.15), (0.0, 30.0)]),
        &prism_xz(&[(18.3, 0.0), (40.0, 0.0), (40.0, 10.0), (18.3, 20.85)]),
        BooleanOp::Union,
    );
    assert_eq!(two.lumps().count(), 2);
    for (name, body, once, strip) in [
        ("two lumps", two, slotted, false),
        (
            "lowered 0.05",
            lowered(0.05),
            slotted + g(-2.3) - g(-3.0),
            true,
        ),
        (
            "lowered 1e-7",
            lowered(1e-7),
            slotted - 1e-7 * 2.0 * (f(-2.3) - f(-3.0)),
            false,
        ),
    ] {
        let [alone, hole_first, pilot_first] = in_both_orders(name, &body, &h, &pilot);
        near(vol(&body) - vol(&alone), once, name);
        for (tag, b) in [("hole first", &hole_first), ("pilot first", &pilot_first)] {
            near(
                vol(&body) - vol(b),
                once + PI * 27.0,
                &format!("{name} {tag}"),
            );
        }
        for (tag, b) in [
            ("alone", &alone),
            ("hole first", &hole_first),
            ("pilot first", &pilot_first),
        ] {
            assert_eq!(
                solid_at(b, [17.35, 15.0, 20.8]),
                strip,
                "{name} {tag}: the strip past the slot"
            );
            assert!(
                !solid_at(b, [17.35, 15.0, 19.0]),
                "{name} {tag}: below the datum"
            );
        }
    }
}

/// PF3801 review (P3): the tube's Ø8 bore with, or without, an inner groove (r 4..5, z
/// 17.7..18.3) across the footprint of a Ø6 hole 4 deep drilled outward (+x) from the bore
/// wall at (4, 0, 20), and a Ø3 pilot through on the same axis, in either order. The bore
/// wall's strip below the groove inside the footprint is the start face's own (leaning
/// against the axis as the wall at the datum does): drilled. The bore's far wall, on the same
/// cylinder, leans with the axis: kept. Closed forms: the hole takes `pi 9 4` ahead and the
/// wall's sliver behind the datum plane, `int 2 sqrt(9 - y^2) (4 - sqrt(16 - y^2)) dy`; the
/// pilot adds `int 2 sqrt(2.25 - y^2) (sqrt(225 - y^2) - 8) dy` out to the tube's outside
/// (both summed with `y = r sin t`, exact to rounding); the groove's air in the column,
/// `int 2 (F5(Y) - F4(Y)) dw` over `w` in -2.3..-1.7, `Y = sqrt(9 - w^2)` (`Fr` the integral
/// of `sqrt(r^2 - y^2)`), by Simpson's rule on a smooth integrand.
#[test]
fn a_bore_walls_strip_past_a_groove_is_drilled_and_its_far_wall_kept_in_either_order() {
    let sliver = turn_sum(4096, |st, ct| {
        0.5 * 2.0 * 9.0 * ct * ct * (4.0 - (16.0 - 9.0 * st * st).sqrt())
    });
    let out = turn_sum(4096, |st, ct| {
        0.5 * 2.0 * 2.25 * ct * ct * ((225.0 - 2.25 * st * st).sqrt() - 8.0)
    });
    let fr =
        |u: f64, r: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * scx_num::fmath::asin(u / r));
    let across = |w: f64| {
        let y = (9.0 - w * w).sqrt();
        2.0 * (fr(y, 5.0) - fr(y, 4.0))
    };
    let n = 2000_u32;
    let step = 0.6 / f64::from(n);
    let groove = (0..=n)
        .map(|k| {
            let c = if k == 0 || k == n {
                1.0
            } else if k % 2 == 1 {
                4.0
            } else {
                2.0
            };
            c * across(-2.3 + step * f64::from(k))
        })
        .sum::<f64>()
        * step
        / 3.0;
    let at = frame([4.0, 0.0, 20.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let h = Hole {
        at,
        shape: Shape::Simple { diameter: 6.0 },
        depth: Depth::Blind(4.0),
    };
    let pilot = Hole {
        at,
        shape: Shape::Simple { diameter: 3.0 },
        depth: Depth::Through,
    };
    let plain = tube([0.0, 1.0, 0.0]);
    let ring = frame([0.0, 0.0, 17.7], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let cut = run(|cx| scx_make::cylinder(&ring, Length::from_mm(5.0), Length::from_mm(0.6), cx))
        .unwrap()
        .body;
    let grooved = combine(&plain, &cut, BooleanOp::Subtract);
    for (name, body, air) in [("no groove", plain, 0.0), ("groove", grooved, groove)] {
        let [alone, hole_first, pilot_first] = in_both_orders(name, &body, &h, &pilot);
        let once = PI * 36.0 + sliver - air;
        near(vol(&body) - vol(&alone), once, name);
        for (tag, b) in [("hole first", &hole_first), ("pilot first", &pilot_first)] {
            near(vol(&body) - vol(b), once + out, &format!("{name} {tag}"));
        }
        for (tag, b) in [
            ("alone", &alone),
            ("hole first", &hole_first),
            ("pilot first", &pilot_first),
        ] {
            assert!(
                !solid_at(b, [3.95, 1.0, 17.35]),
                "{name} {tag}: the strip is drilled"
            );
            assert!(
                solid_at(b, [-5.0, 0.0, 20.0]),
                "{name} {tag}: the far wall stays"
            );
        }
    }
}

/// The part of the tests below, issue #1378: 40 x 30 under the slope `z = 30 - x / 2` for x < 20 and
/// the flat `z = 20` for x > 20, whose crease is the line x = 20, z = 20. A dia 6 hole, 8 deep,
/// goes straight down from (20, 15, 20) on it. With `u = x - 20`, `v = y - 15` the material stands
/// `max(-u, 0) / 2` above the datum plane, so the hole alone removes `72 pi + 9`: over a half disc
/// of radius `r` the slope holds `r^3 / 3`.
const CREASED: [(f64, f64); 5] = [
    (0.0, 0.0),
    (40.0, 0.0),
    (40.0, 20.0),
    (20.0, 20.0),
    (0.0, 30.0),
];

/// The cut of outline `pts`, given in `(u, v)` about the axis, from `z = low` up.
fn cut(pts: &[(f64, f64)], low: f64) -> Brep {
    let p = |(u, v): (f64, f64)| Point2::new(u, v);
    let next = pts.iter().cycle().skip(1);
    let sides = pts
        .iter()
        .zip(next)
        .map(|(&a, &b)| Segment::line(p(a), p(b)));
    outline(sides.collect(), low)
}

fn outline(sides: Vec<Segment>, low: f64) -> Brep {
    let region = Region::new(sides, Vec::new(), doc().resolution());
    let at = frame([20.0, 15.0, low], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(40.0));
    run(|cx| extrude(&region.unwrap(), &at, span, cx))
        .unwrap()
        .body
}

fn bore() -> Hole {
    Hole {
        at: down(20.0, 15.0, 20.0),
        shape: Shape::Simple { diameter: 6.0 },
        depth: Depth::Blind(8.0),
    }
}

/// `h` in `body` alone removes `alone`, and with `pilot` cut before or after it, where the hole's
/// own part of the pilot holds `shared`, removes that less: one body in either order.
fn in_either_order(what: &str, (body, h): (&Brep, &Hole), pilot: &Brep, [alone, shared]: [f64; 2]) {
    let once = drilled(body, h);
    sound(&format!("{what}: alone"), &once);
    near(vol(body) - vol(&once), alone, &format!("{what}: alone"));
    let cut = combine(body, pilot, BooleanOp::Subtract);
    let after = drilled(&cut, h);
    sound(&format!("{what}: pilot first"), &after);
    near(
        vol(&cut) - vol(&after),
        alone - shared,
        &format!("{what}: pilot first"),
    );
    let before = combine(&once, pilot, BooleanOp::Subtract);
    sound(&format!("{what}: hole first"), &before);
    near(vol(&before), vol(&after), &format!("{what}: hole first"));
    assert_eq!(before.faces().len(), after.faces().len(), "{what}");
}

/// Square pilots of side `a`: along the crease, turned by an angle, and through or blind. In the
/// hole a square holds `8 a^2` below the datum plane and `int max(-u, 0) / 2` above it: `a^3 / 16`
/// along the crease, and `a^3 / (12 sqrt 2)` standing on a corner.
#[test]
fn a_hole_centred_on_a_square_pilot_across_a_crease_drills_the_slopes_rise() {
    let body = prism_xz(&CREASED);
    let hole_alone = 72.0 * PI + 9.0;
    for a in [0.5, 2.0, 4.0] {
        let h = 0.5 * a;
        let square = [(-h, -h), (h, -h), (h, h), (-h, h)];
        let d = h * 2.0_f64.sqrt();
        let corner = [(-d, 0.0), (0.0, -d), (d, 0.0), (0.0, d)];
        for low in [-5.0, 11.0] {
            for (name, pts, above) in [
                ("along", square, a * a * a / 16.0),
                ("on a corner", corner, d * d * d / 6.0),
            ] {
                let what = format!("{a} {name} from {low}");
                in_either_order(
                    &what,
                    (&body, &bore()),
                    &cut(&pts, low),
                    [hole_alone, 8.0 * a * a + above],
                );
                let after = drilled(
                    &combine(&body, &cut(&pts, low), BooleanOp::Subtract),
                    &bore(),
                );
                assert!(!solid_at(&after, [17.2, 15.0, 20.9]), "{what}: the rise");
                assert!(
                    solid_at(&after, [16.5, 15.0, 20.5]),
                    "{what}: beside the hole"
                );
                assert!(
                    solid_at(&after, [23.5, 15.0, 19.5]),
                    "{what}: beside the hole"
                );
            }
        }
    }
}

/// The hole's walls over a crease whose square pilot is there first: a counterbore, a countersink,
/// and a square whose corners stand out of the hole. In a disc of radius `r` the slope holds
/// `r^3 / 3` above the datum plane.
#[test]
fn a_counterbore_a_countersink_and_a_wide_square_over_a_crease_take_the_slopes_rise() {
    let body = prism_xz(&CREASED);
    let square = |a: f64| {
        let h = 0.5 * a;
        cut(&[(-h, -h), (h, -h), (h, h), (-h, h)], -5.0)
    };
    let depth = Depth::Blind(8.0);
    let at = down(20.0, 15.0, 20.0);
    let bored = Shape::Counterbore {
        diameter: 6.0,
        bore_diameter: 10.0,
        bore_depth: 3.0,
    };
    let sunk = Shape::Countersink {
        diameter: 6.0,
        sink_diameter: 10.0,
        angle: 0.5 * PI,
    };
    let rise = 125.0 / 3.0;
    let shared = 8.0 * 4.0 + 8.0 / 16.0;
    for (what, shape, alone) in [
        ("counterbore", bored, PI * (25.0 * 3.0 + 9.0 * 5.0) + rise),
        ("countersink", sunk, PI * (98.0 / 3.0 + 9.0 * 6.0) + rise),
    ] {
        let h = Hole { at, shape, depth };
        in_either_order(what, (&body, &h), &square(2.0), [alone, shared]);
    }
    // the disc's part of a square 5 wide: 2.5 each way in v for |u| < c, the disc's chord past it
    let c = (9.0_f64 - 6.25).sqrt();
    let f = |u: f64| 0.5 * (u * (9.0 - u * u).sqrt() + 9.0 * scx_num::fmath::asin(u / 3.0));
    let g = |u: f64| -(9.0 - u * u) * (9.0 - u * u).sqrt() / 3.0;
    let below = 8.0 * (10.0 * c + 4.0 * (f(2.5) - f(c)));
    let above = 0.5 * (2.5 * c * c + 2.0 * (g(2.5) - g(c)));
    let alone = 72.0 * PI + 9.0;
    in_either_order(
        "wide",
        (&body, &bore()),
        &square(5.0),
        [alone, below + above],
    );
}

/// What goes through the crease first may have any outline, its middle off the axis too: a
/// triangle, a slot with round ends along the crease or across it, and a D. The part stands at the
/// origin, and turned and 9,100 out.
#[test]
fn a_hole_over_a_crease_opened_by_any_outline_is_one_hole_in_either_order() {
    let p = |u: f64, v: f64| Point2::new(u, v);
    let line = |a: (f64, f64), b: (f64, f64)| Segment::line(p(a.0, a.1), p(b.0, b.1));
    // from `a` to `b` about `m`, counter-clockwise
    let arc = |a: (f64, f64), m: (f64, f64), b: (f64, f64)| {
        Segment::arc(p(m.0, m.1), p(a.0, a.1), p(b.0, b.1), Sense::Forward)
    };
    let half = 0.5 * PI;
    // each with what it holds of the hole: 8 deep, and half of `max(-u, 0)` over it
    let cases = [
        (
            "triangle",
            vec![
                line((-1.0, -1.0), (2.0, -1.0)),
                line((2.0, -1.0), (-1.0, 2.0)),
                line((-1.0, 2.0), (-1.0, -1.0)),
            ],
            // 4.5 of area; over u in -1..0 the width is 2 - u
            8.0 * 4.5 + 0.5 * (1.0 + 1.0 / 3.0),
        ),
        (
            "slot along the crease",
            vec![
                line((1.0, -1.0), (1.0, 1.0)),
                arc((1.0, 1.0), (0.0, 1.0), (-1.0, 1.0)),
                line((-1.0, 1.0), (-1.0, -1.0)),
                arc((-1.0, -1.0), (0.0, -1.0), (1.0, -1.0)),
            ],
            8.0 * (4.0 + PI) + 0.5 * (1.0 + 2.0 / 3.0),
        ),
        (
            "slot across the crease",
            vec![
                line((-1.0, -1.0), (1.0, -1.0)),
                arc((1.0, -1.0), (1.0, 0.0), (1.0, 1.0)),
                line((1.0, 1.0), (-1.0, 1.0)),
                arc((-1.0, 1.0), (-1.0, 0.0), (-1.0, -1.0)),
            ],
            8.0 * (4.0 + PI) + 0.5 * (1.0 + half + 2.0 / 3.0),
        ),
        (
            "D",
            vec![
                line((-1.0, 2.0), (-1.0, -2.0)),
                line((-1.0, -2.0), (0.0, -2.0)),
                arc((0.0, -2.0), (0.0, 0.0), (0.0, 2.0)),
                line((0.0, 2.0), (-1.0, 2.0)),
            ],
            8.0 * (4.0 + 2.0 * PI) + 0.5 * 2.0,
        ),
    ];
    let body = prism_xz(&CREASED);
    for (name, sides, shared) in cases {
        let pilot = outline(sides, -5.0);
        let alone = 72.0 * PI + 9.0;
        in_either_order(name, (&body, &bore()), &pilot, [alone, shared]);
        // turned and far out
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
        let to = Affine::translation(Vec3::new(5000.0, -3000.0, 7000.0)) * turn;
        let moved = |b: &Brep| {
            let mut d = b.edit();
            d.transform(&to, &doc()).unwrap();
            d.finish(&doc()).unwrap().0
        };
        let (at, z, x) = (bore().at.origin(), bore().at.z(), bore().at.x());
        let at = Frame::new(to.apply(at), to.apply_vec(*z), to.apply_vec(*x)).unwrap();
        let h = Hole { at, ..bore() };
        let cut = combine(&moved(&body), &moved(&pilot), BooleanOp::Subtract);
        let after = drilled(&cut, &h);
        sound(&format!("{name}, moved"), &after);
        near6(
            vol(&cut) - vol(&after),
            alone - shared,
            &format!("{name}, moved"),
        );
    }
}

/// A valley, and the bottom of a square pit, where the material rises on all sides of the axis:
/// `|u| / 2`, and `max(|u|, |v|) / 2`. A square pilot goes through the crease, or through the
/// corner where the pit's four meet. In a disc of radius `r` they hold `2 r^3 / 3` and
/// `4 r^3 sin(45 deg) / 3` above the datum plane, in a square of side `a` `a^3 / 8` and `a^3 / 6`.
#[test]
fn a_hole_in_a_valley_and_in_a_pit_takes_all_the_rise_about_a_square_pilot() {
    let valley = [
        (0.0, 0.0),
        (40.0, 0.0),
        (40.0, 30.0),
        (20.0, 20.0),
        (0.0, 30.0),
    ];
    let along_y = prism_xz(&valley);
    // the same about the axis of the hole, a quarter turn on
    let quarter = Affine::rotation(Point3::new(20.0, 15.0, 0.0), Vec3::Z, 0.5 * PI).unwrap();
    let mut d = along_y.edit();
    d.transform(&quarter, &doc()).unwrap();
    let pit = combine(&along_y, &d.finish(&doc()).unwrap().0, BooleanOp::Union);
    let pilot = cut(&[(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)], -5.0);
    for (what, body, rises) in [
        ("valley", &along_y, [18.0, 1.0]),
        ("pit", &pit, [36.0 * 0.5_f64.sqrt(), 8.0 / 6.0]),
    ] {
        let removed = [72.0 * PI + rises[0], 32.0 + rises[1]];
        in_either_order(what, (body, &bore()), &pilot, removed);
    }
}

/// A tube's wall drilled from outside through a square pilot, the tube's seam at the axis, beside
/// it inside the pilot, and far from it: the same volume, and the same in either order.
#[test]
fn a_square_pilot_through_a_tubes_seam_leaves_the_hole_the_same() {
    let pilot = cuboid([5.0, -1.0, 19.0], [20.0, 2.0, 2.0]);
    let mut all = Vec::new();
    for turn in [0.0, 0.05, 1.0, PI] {
        let (sin, cos) = scx_num::fmath::sin_cos(turn);
        let body = tube([cos, sin, 0.0]);
        // from a datum 0.5 under the wall, whose rise is the hole's
        for x in [15.0, 14.5] {
            let h = Hole {
                at: frame([x, 0.0, 20.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                shape: Shape::Simple { diameter: 6.0 },
                depth: Depth::Blind(3.0),
            };
            let what = format!("seam at {turn}, from {x}");
            let before = combine(&drilled(&body, &h), &pilot, BooleanOp::Subtract);
            let after = drilled(&combine(&body, &pilot, BooleanOp::Subtract), &h);
            sound(&format!("{what}: hole first"), &before);
            sound(&format!("{what}: pilot first"), &after);
            near6(vol(&after), vol(&before), &what);
            all.push((x, vol(&after), what));
        }
    }
    for (x, v, what) in &all {
        let first = all.iter().find(|a| a.0 == *x).unwrap();
        near6(*v, first.1, what);
    }
}

/// A slot that runs out of the part's side closes round nothing: the datum in its air sits on no
/// face, and what rises beside it is kept, as beside any hole (PF3220).
#[test]
fn a_slot_that_runs_out_of_the_side_across_a_crease_is_no_pilot() {
    let body = prism_xz(&CREASED);
    let slot = cut(
        &[(-1.0, -40.0), (1.0, -40.0), (1.0, 1.0), (-1.0, 1.0)],
        -5.0,
    );
    let cut = combine(&body, &slot, BooleanOp::Subtract);
    let b = drilled(&cut, &bore());
    sound("open slot", &b);
    assert!(
        solid_at(&b, [17.5, 15.0, 20.5]),
        "the slope beside the slot"
    );
    assert!(!solid_at(&b, [17.5, 15.0, 19.0]), "the hole is cut");
}

/// A part of two cells, a small one all inside the hole's footprint, drilled over the crease with no
/// pilot, a square one and a round one. The small cell's walls have material on both sides: one in a
/// plane through the axis, or in the datum plane, bounds nothing the datum could sit on. The hole
/// takes the cell away, and leaves the body it leaves of the part in one.
#[test]
fn a_wall_between_two_cells_in_line_with_the_datum_does_not_stop_the_hole() {
    let square = cut(&[(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)], -5.0);
    let round = tube_cyl(20.0, 15.0, -5.0, 1.5, 50.0);
    let body = prism_xz(&CREASED);
    for (name, corner, size) in [
        ("a side in y = 15", [21.5, 15.0, 15.0], [0.5; 3]),
        ("a side in x = 20", [20.0, 16.5, 15.0], [0.5; 3]),
        ("the top at the datum", [18.0, 14.5, 19.0], [0.3, 1.0, 1.0]),
        // the pilot goes through this cell
        ("about the pilot", [18.0, 13.5, 14.0], [3.5, 3.0, 6.0]),
    ] {
        let cell = cuboid(corner, size);
        let two = run(|cx| {
            merge(&[&body, &cell], cx)
                .unwrap()
                .cells(cx)
                .map(|c| c.done.body)
        });
        let two = two.unwrap();
        assert_eq!(two.lumps().count(), 2, "{name}");
        for (with, pilot) in [
            ("no pilot", None),
            ("a square pilot", Some(&square)),
            ("a round pilot", Some(&round)),
        ] {
            let what = format!("{name}, {with}");
            if name == "about the pilot" && pilot.is_none() {
                // the datum itself lies on that wall's edge: refused, as it was
                let e = run(|cx| hole(&two, &bore(), cx)).unwrap_err().to_string();
                assert!(e.contains("no_material_side"), "{what}: {e}");
                continue;
            }
            let of = |b: &Brep| {
                let b = pilot.map_or_else(|| b.clone(), |p| combine(b, p, BooleanOp::Subtract));
                drilled(&b, &bore())
            };
            let (got, want) = (of(&two), of(&body));
            sound(&what, &got);
            near(vol(&got), vol(&want), &what);
            assert_eq!(got.faces().len(), want.faces().len(), "{what}");
        }
    }
}
