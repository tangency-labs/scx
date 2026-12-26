// Written for solidcorex. Apache-2.0.
//! A sub-resolution lens left out along a whole ring of contact, or along a cone's generator, is
//! recorded with a bound that holds it (PF6507).
//!
//! Each tool is a lump kept whole and a second one dipping `h` into the part along a line, so
//! that the intersection is the first lump and the lens is left out ([`Removal::Opened`]). The
//! lens is known in closed form: a plane segment of sagitta `h` turned about the axis, or a
//! cone's segments stacked along its axis. The record's area must cover the lens's smaller side,
//! and may not pass it by more than the axis's own turn or the cone's taper gives; its bound must
//! cover the lens's volume.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder, sphere, torus};

const DEPTHS: [f64; 2] = [1e-6, 5e-6];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: Vec3) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), z, Vec3::Y).unwrap()
}

fn plate(o: [f64; 3], size: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    block(&at, size.map(mm), &Document::default()).unwrap().body
}

fn ball(c: [f64; 3], r: f64) -> Brep {
    sphere(&frame(c, Vec3::Z), mm(r), &Document::default())
        .unwrap()
        .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Done<NoItems> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new(),
        Scratch::new(),
        scx_num::budget::Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
    // A union of two solids along a touch line keeps an edge of four fins there.
    let contacts = if op == BooleanOp::Union {
        Contacts::Radial
    } else {
        Contacts::Refused
    };
    scx_check::contract(&done.body, &mut cx, contacts)
        .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    done
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let mut budget = scx_num::budget::Budget::unlimited();
    let stop = scx_num::budget::Stop::new();
    scx_mass::volume(b, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// `part` against `dipping` (with `kept`, a lump wholly inside it, where they intersect), every
/// operation in both orders: one lens of volume `lens` is left out, whose smaller side is
/// `side`, its record's area no more than `loose` times that.
fn bounded(part: &Brep, kept: &Brep, dipping: &Brep, side: f64, lens: f64, loose: f64, tag: &str) {
    let tool = run(kept, dipping, BooleanOp::Union).body;
    // The intersection leaves the lens out, the part less the tool keeps it (its groove
    // unmade), and the union meets along the line without the neck.
    for (a, b, op, how) in [
        (part, &tool, BooleanOp::Intersect, Removal::Opened),
        (&tool, part, BooleanOp::Intersect, Removal::Opened),
        (part, dipping, BooleanOp::Subtract, Removal::Closed),
        (dipping, part, BooleanOp::Subtract, Removal::Closed),
        (part, dipping, BooleanOp::Union, Removal::Collapsed),
        (dipping, part, BooleanOp::Union, Removal::Collapsed),
    ] {
        let tag = format!("{tag} {op:?}");
        let done = run(a, b, op);
        let [r] = done.body.removed() else {
            panic!("{tag}: removed {:?}", done.body.removed());
        };
        assert_eq!(r.how, how, "{tag}");
        assert!(
            side <= r.area && r.area <= loose * side,
            "{tag}: area {} for a side of {side}",
            r.area
        );
        assert!(lens <= r.bound, "{tag}: bound {} under {lens}", r.bound);
        assert!(
            done.report
                .warnings
                .iter()
                .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { how } if how == r.how)),
            "{tag}: not named"
        );
    }
}

/// The chord and the area a circle of radius `r` loses to a line `h` inside it.
fn segment(r: f64, h: f64) -> (f64, f64) {
    let c = 2.0 * (h * (2.0 * r - h)).sqrt();
    // To second order in `h / r`, past what the test reads.
    (c, 2.0 / 3.0 * c * h)
}

#[test]
fn a_torus_sunk_a_hair_into_a_plate_is_bounded_round_its_ring() {
    let part = plate([0.0; 3], [40.0, 20.0, 5.0]);
    let (major, minor) = (4.0, 1.0);
    for h in DEPTHS {
        let ring = torus(
            &frame([30.0, 10.0, 5.0 + minor - h], Vec3::Z),
            mm(major),
            mm(minor),
            &Document::default(),
        )
        .unwrap()
        .body;
        let (chord, area) = segment(minor, h);
        let round = 2.0 * PI * major;
        bounded(
            &part,
            &ball([8.0, 10.0, 2.5], 2.0),
            &ring,
            round * chord,
            round * area,
            1.01,
            &format!("torus {h}"),
        );
    }
}

/// A plate with a bore of radius `BORE` through it, along `z` at (30, 10).
const BORE: f64 = 4.0;

fn bored() -> Brep {
    run(
        &plate([0.0; 3], [40.0, 20.0, 20.0]),
        &cylinder(
            &frame([30.0, 10.0, -1.0], Vec3::Z),
            mm(BORE),
            mm(22.0),
            &Document::default(),
        )
        .unwrap()
        .body,
        BooleanOp::Subtract,
    )
    .body
}

#[test]
fn a_ring_a_hair_wider_than_its_bore_is_bounded_round_its_equator() {
    let bored = bored();
    let minor = 1.0;
    for h in DEPTHS {
        let ring = torus(
            &frame([30.0, 10.0, 10.0], Vec3::Z),
            mm(BORE - minor + h),
            mm(minor),
            &Document::default(),
        )
        .unwrap()
        .body;
        let (chord, area) = segment(minor, h);
        let round = 2.0 * PI * BORE;
        bounded(
            &bored,
            &ball([8.0, 10.0, 10.0], 2.0),
            &ring,
            round * chord,
            round * area,
            1.01,
            &format!("ring {h}"),
        );
    }
}

/// A ball standing out of a bore crosses its wall in two circles, `2 sqrt(2 r h)` apart, and
/// is read so however shallow (PF3112, as the pin reads it): the ring between them is no
/// touch's lens but part of the result, so nothing is recorded as left out.
#[test]
fn a_ball_a_hair_wider_than_its_bore_keeps_its_ring() {
    let bored = bored();
    for h in DEPTHS {
        let kept = ball([8.0, 10.0, 10.0], 2.0);
        let tool = run(&kept, &ball([30.0, 10.0, 10.0], BORE + h), BooleanOp::Union).body;
        let (_, area) = segment(BORE + h, h);
        let ring = 2.0 * PI * BORE * area;
        for (a, b) in [(&bored, &tool), (&tool, &bored)] {
            let done = run(a, b, BooleanOp::Intersect);
            assert!(
                done.body.removed().is_empty(),
                "{h}: {:?}",
                done.body.removed()
            );
            let extra = volume(&done.body) - 32.0 / 3.0 * PI;
            assert!(
                (extra - ring).abs() <= 2e-3 * ring,
                "{h}: {extra} for {ring}"
            );
        }
    }
}

#[test]
fn a_cone_lying_a_hair_into_a_plate_is_bounded_along_its_generator() {
    let part = plate([0.0; 3], [40.0, 20.0, 5.0]);
    // From radius 1 to 2 over a height of 8, lying along `x` on its side: its axis climbs from
    // the plate as its radius grows.
    let (small, big, height) = (1.0, 2.0, 8.0);
    let half = f64::atan2(big - small, height);
    let axis = Vec3::new(half.cos(), 0.0, half.sin());
    // The seam clear of the plate, then along the touch itself.
    let down = Vec3::new(half.sin(), 0.0, -half.cos());
    for (h, seam) in DEPTHS.into_iter().flat_map(|h| [(h, Vec3::Y), (h, down)]) {
        // The small end's centre stands `small cos(half)` over the plate's top, less `h`.
        let lying = cone(
            &Frame::new(
                Point3::new(20.0, 10.0, 5.0 + small * half.cos() - h),
                axis,
                seam,
            )
            .unwrap(),
            [mm(small), mm(big)],
            mm(height),
            &Document::default(),
        )
        .unwrap()
        .body;
        // Square to the axis the plate's top is a line `h / cos(half)` inside the circle at every
        // height; the plate's side climbs `cos(half)` along the axis a unit.
        let steps = 1000_u32;
        let (mut side, mut lens) = (0.0, 0.0);
        for k in 0..steps {
            let r = small + (big - small) * (f64::from(k) + 0.5) / f64::from(steps);
            let (chord, area) = segment(r, h / half.cos());
            side += chord * height / f64::from(steps) / half.cos();
            lens += area * height / f64::from(steps);
        }
        bounded(
            &part,
            &ball([8.0, 10.0, 2.5], 2.0),
            &lying,
            side * (1.0 - 1e-6),
            lens,
            // Its widest chord stands for them all: sqrt(2) over the mean of sqrt(r), 1.22.
            1.2,
            &format!("cone {h} seam {seam:?}"),
        );
    }
}

/// A plate and a ring joined at a hair keep one record of their neck when the joined body is
/// united again with a bar through the ring, which takes the touch circle apart: in either
/// order the neck is neither lost nor counted twice.
#[test]
fn a_ring_neck_is_recorded_once_through_a_second_union() {
    let part = plate([0.0; 3], [40.0, 20.0, 5.0]);
    let (major, minor, h) = (4.0, 1.0, 5e-6);
    let ring = torus(
        &frame([30.0, 10.0, 5.0 + minor - h], Vec3::Z),
        mm(major),
        mm(minor),
        &Document::default(),
    )
    .unwrap()
    .body;
    let (chord, area) = segment(minor, h);
    let round = 2.0 * PI * major;
    let clear = plate([2.0, 2.0, 4.0], [3.0, 3.0, 4.0]);
    let across = plate([25.0, 9.0, 4.0], [10.0, 2.0, 1.5]);
    // The bar covers the circle over the two arcs within 1 of its middle line.
    let covered = 4.0 * f64::asin(1.0 / major) / (2.0 * PI);
    for (bar, left) in [(&clear, 1.0), (&across, 1.0 - covered)] {
        for (first, second) in [(&part, &ring), (&ring, &part)] {
            let joined = run(first, second, BooleanOp::Union).body;
            assert_eq!(joined.removed().len(), 1, "{:?}", joined.removed());
            for (a, b) in [(&joined, bar), (bar, &joined)] {
                let again = run(a, b, BooleanOp::Union).body;
                let [r] = again.removed() else {
                    panic!("removed {:?}", again.removed());
                };
                assert_eq!(r.how, Removal::Collapsed);
                assert!(round * chord * left <= r.area && r.area <= 1.01 * round * chord);
                assert!(round * area * left <= r.bound);
            }
        }
    }
}

/// Two rings alike, sunk alike into one plate: a bar over the first one's neck changes that
/// neck's record at most, and a slab over the whole of it leaves the second one's alone.
#[test]
fn a_solid_over_one_neck_leaves_an_equal_neck_its_record() {
    let part = plate([0.0; 3], [40.0, 20.0, 5.0]);
    let (major, minor, h) = (4.0, 1.0, 5e-6);
    let ring = |x: f64| {
        torus(
            &frame([x, 10.0, 5.0 + minor - h], Vec3::Z),
            mm(major),
            mm(minor),
            &Document::default(),
        )
        .unwrap()
        .body
    };
    let one = run(&part, &ring(30.0), BooleanOp::Union).body;
    let both = run(&one, &ring(10.0), BooleanOp::Union).body;
    assert_eq!(both.removed().len(), 2, "{:?}", both.removed());
    let (chord, area) = segment(minor, h);
    let round = 2.0 * PI * major;
    let across = plate([25.0, 9.0, 4.0], [10.0, 2.0, 1.5]);
    let over = plate([22.0, 2.0, 4.0], [16.0, 16.0, 1.5]);
    for (tool, least) in [(&across, 2), (&over, 1)] {
        for (a, b) in [(&both, tool), (tool, &both)] {
            let again = run(a, b, BooleanOp::Union).body;
            let left = again.removed();
            assert!(left.len() >= least && left.len() <= 2, "{left:?}");
            let whole = (left.iter())
                .filter(|r| r.area >= round * chord && r.bound >= round * area)
                .count();
            assert!(whole >= 1, "{left:?}");
        }
    }
}

/// A slot through the plate's top parts the ring's touch into two arcs on one pair of faces:
/// each stretch has its record (the ring's seam parts one arc in two), each with the bound of the
/// whole ring.
#[test]
fn a_ring_over_a_slot_is_recorded_for_both_its_arcs() {
    let part = run(
        &plate([0.0; 3], [40.0, 20.0, 5.0]),
        &plate([24.0, 9.0, 3.0], [12.0, 2.0, 4.0]),
        BooleanOp::Subtract,
    )
    .body;
    let (major, minor) = (4.0, 1.0);
    let on = 1.0 - 4.0 * f64::asin(1.0 / major) / (2.0 * PI);
    for h in DEPTHS {
        let ring = torus(
            &frame([30.0, 10.0, 5.0 + minor - h], Vec3::Z),
            mm(major),
            mm(minor),
            &Document::default(),
        )
        .unwrap()
        .body;
        let (chord, area) = segment(minor, h);
        let round = 2.0 * PI * major * on;
        // With a ball kept inside the plate, so that the common part is not empty.
        let tool = run(&ball([8.0, 10.0, 2.5], 2.0), &ring, BooleanOp::Union).body;
        for (a, b, op) in [
            (&part, &ring, BooleanOp::Subtract),
            (&ring, &part, BooleanOp::Subtract),
            (&part, &tool, BooleanOp::Intersect),
            (&tool, &part, BooleanOp::Intersect),
        ] {
            let done = run(a, b, op);
            let left = done.body.removed();
            assert!(matches!(left.len(), 2 | 3), "{h} {op:?}: {left:?}");
            for r in left {
                assert!(round * chord <= r.area, "{h} {op:?}: {left:?}");
                assert!(round * area <= r.bound, "{h} {op:?}: {left:?}");
            }
        }
    }
}

/// United, the ring meets the slotted plate along both arcs, at an exact touch and sunk under the
/// zone, wherever its seam lies (PF7624): over the slot, or across an arc, which the seam parts in
/// two. Each piece ends inside the ring's face at the slot's rim and on its seam at the other end,
/// where the face's boundary passes twice. The same for one arc of a ring reaching past the
/// plate's end.
#[test]
fn a_ring_over_a_slot_or_an_end_is_united_wherever_its_seam_is() {
    let whole = plate([0.0; 3], [40.0, 20.0, 5.0]);
    let slotted = run(
        &whole,
        &plate([24.0, 9.0, 3.0], [12.0, 2.0, 4.0]),
        BooleanOp::Subtract,
    )
    .body;
    let (major, minor) = (4.0, 1.0);
    // The part, its volume and faces, the ring's centre and its seam's direction, and the pieces
    // of the touch.
    let over_slot = (&slotted, 3952.0, 11, 30.0);
    let over_end = (&whole, 4000.0, 6, 1.0);
    for ((part, solid, faces, x), seam, pieces) in [
        (over_slot, Vec3::X, 2),
        (over_slot, Vec3::Y, 3),
        (over_slot, Vec3::new(0.6, 0.8, 0.0), 3),
        (over_end, -Vec3::X, 1),
        (over_end, Vec3::X, 2),
    ] {
        for h in [0.0, 1e-6, 5e-6] {
            let at = Frame::new(Point3::new(x, 10.0, 5.0 + minor - h), Vec3::Z, seam).unwrap();
            let ring = torus(&at, mm(major), mm(minor), &Document::default())
                .unwrap()
                .body;
            for (a, b) in [(part, &ring), (&ring, part)] {
                let tag = format!("x {x} seam {seam:?} h {h}");
                let done = run(a, b, BooleanOp::Union);
                let four = done.body.edges().filter(|e| e.fins().len() == 4).count();
                assert_eq!(four, pieces, "{tag}");
                // The slot's floor and walls, or the plate's, and the ring; the ring's face whole.
                let extra = done.body.faces().count() - faces;
                assert!((1..=3).contains(&extra), "{tag}: {extra}");
                let sum = solid + 2.0 * PI * PI * major * minor * minor;
                let v = volume(&done.body);
                let (chord, lens) = segment(minor, h);
                let ring_round = 2.0 * PI * major;
                assert!(
                    (v - sum).abs() <= ring_round * lens + 1e-9 * sum,
                    "{tag}: {v}"
                );
                let left = done.body.removed();
                assert_eq!(
                    left.len(),
                    if h == 0.0 { 0 } else { pieces },
                    "{tag}: {left:?}"
                );
                for r in left {
                    assert_eq!(r.how, Removal::Collapsed, "{tag}");
                    assert!(ring_round * chord <= r.area, "{tag}: {left:?}");
                    assert!(ring_round * lens <= r.bound, "{tag}: {left:?}");
                }
            }
        }
    }
}

/// A ring a little off its bore's axis stands deeper on one side: its record holds the lens at
/// its deepest, all the way round.
#[test]
fn a_ring_off_its_bore_s_axis_is_bounded_at_its_deepest() {
    let bored = bored();
    let (minor, h, off) = (1.0, 5e-6, 1e-6);
    let ring = torus(
        &frame([30.0 + off, 10.0, 10.0], Vec3::Z),
        mm(BORE - minor + h),
        mm(minor),
        &Document::default(),
    )
    .unwrap()
    .body;
    let steps = 1000_u32;
    let (mut side, mut lens) = (0.0, 0.0);
    for k in 0..steps {
        let turn = 2.0 * PI * f64::from(k) / f64::from(steps);
        let (chord, area) = segment(minor, h + off * turn.cos());
        side += chord * 2.0 * PI * BORE / f64::from(steps);
        lens += area * 2.0 * PI * BORE / f64::from(steps);
    }
    bounded(
        &bored,
        &ball([8.0, 10.0, 10.0], 2.0),
        &ring,
        side,
        lens,
        1.2,
        "off axis",
    );
}

/// A cone tilted along its generator, sunk 5e-6 at its wide end: its narrow end on the plate, just
/// under it, half as deep, and clear of it by a hair, by half that
/// depth, and by more than it, the middle of the contact clear too (PF7624). One lens, one
/// record.
#[test]
fn a_tilted_cone_is_recorded_once_from_its_far_rim_s_touch_on() {
    let part = plate([0.0; 3], [40.0, 20.0, 5.0]);
    let (small, big, height, h) = (1.0, 2.0, 8.0, 5e-6);
    let half = f64::atan2(big - small, height);
    let long = f64::hypot(big - small, height);
    for near in [0.0, 1e-7, 2.5e-6, -1e-7, -2.5e-6, -7.5e-6] {
        // The generator falls by `h - near` over its length.
        let lean = half - (h - near) / long;
        let axis = Vec3::new(lean.cos(), 0.0, lean.sin());
        let lying = cone(
            &Frame::new(
                Point3::new(20.0, 10.0, 5.0 + small * lean.cos() - near),
                axis,
                Vec3::Y,
            )
            .unwrap(),
            [mm(small), mm(big)],
            mm(height),
            &Document::default(),
        )
        .unwrap()
        .body;
        let steps = 1000_u32;
        let (mut side, mut lens) = (0.0, 0.0);
        for k in 0..steps {
            let along = (f64::from(k) + 0.5) / f64::from(steps);
            let r = small + (big - small) * along;
            let (chord, area) = segment(r, ((near + (h - near) * along) / half.cos()).max(0.0));
            side += chord * height / f64::from(steps) / half.cos();
            lens += area * height / f64::from(steps);
        }
        bounded(
            &part,
            &ball([8.0, 10.0, 2.5], 2.0),
            &lying,
            side * (1.0 - 1e-6),
            lens,
            // The deepest, widest chord stands for them all, at the whole height: `(h - near) / h`
            // times 1.5 times 1.2.
            1.8 * (h - near.min(0.0)) / h,
            &format!("near end {near}"),
        );
    }
}

/// A rod leaning along a plate, one end 5e-6 in it and the other clear of its plane (PF7624): the
/// contact's middle is clear, or the clear end reaches past the plate's side and what lies on the
/// plate overlaps all along. One lens, one record, of the line's own bound.
#[test]
fn a_leaning_rod_s_lens_is_recorded_where_an_end_is_clear() {
    let part = plate([0.0; 3], [40.0, 20.0, 5.0]);
    let (r, height, h) = (1.0_f64, 8.0_f64, 5e-6_f64);
    for (past, clear) in [
        (0.0_f64, 7.5e-6_f64),
        (4.0, 0.0),
        (4.0, 1e-9),
        (4.0, 1e-7),
        (4.0, 3e-6),
        (1.0, 1e-7),
        (1.0, 1e-6),
    ] {
        let lean = -(h + clear) / height;
        let start = if past > 0.0 { -past } else { 20.0 };
        let rod = cylinder(
            &Frame::new(
                Point3::new(start, 10.0, 5.0 + r * lean.cos() + clear),
                Vec3::new(lean.cos(), 0.0, lean.sin()),
                Vec3::Y,
            )
            .unwrap(),
            mm(r),
            mm(height),
            &Document::default(),
        )
        .unwrap()
        .body;
        let on = height - past;
        let steps = 1000_u32;
        let (mut side, mut lens) = (0.0, 0.0);
        for k in 0..steps {
            let along = (past + on * (f64::from(k) + 0.5) / f64::from(steps)) / height;
            let (chord, area) = segment(r, ((h + clear) * along - clear).max(0.0));
            side += chord * on / f64::from(steps);
            lens += area * on / f64::from(steps);
        }
        bounded(
            &part,
            &ball([8.0, 10.0, 2.5], 2.0),
            &rod,
            side * (1.0 - 1e-6),
            lens,
            // The deepest chord at the whole height: 1.5 (h + clear) / h, and the rod's part past
            // the plate.
            1.51 * (h + clear) / h * height / on * 1.2,
            &format!("rod past {past} clear {clear}"),
        );
    }
}
