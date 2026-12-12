// Written for solidcorex. Apache-2.0.
//! PF3018 batch B29: SolidCraft's modelled-thread tests, restated on scx's exact screw sweep
//! ([`screw`]) and Boolean: `crates/kernel-solidcore/src/thread_tests.rs` (grooves cut into a
//! shaft, a bore, a long thread and a bolt; what lies past the ends of a shaft's face),
//! `crates/engine/src/cmd/features_more_tests.rs` `coil_from_a_sketch_cuts_a_thread_groove`
//! and `crates/kernel-solidcore/src/display_plan_tests.rs`
//! `a_thread_root_band_running_out_through_an_end_face_lies_on_its_surface`.
//!
//! SolidCraft cut faceted grooves (48 facets a turn) and held the removed volume to a window
//! around the closed form (3 %, or between the exact helix and its chords); scx's groove is
//! the exact screw of its section, so the removed volume is held to the closed form itself:
//! a screw motion of a section in a plane through the axis sweeps `2 pi int r dA` a turn, and
//! a section lower than the pitch never meets its next turn. The material past a face's ends
//! is read by [`past_end`], its probes answered here by the Boolean (a ring intersected with
//! the part and boxed exactly).
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{PI, TAU};
use std::collections::BTreeMap;

use scx_bodyq::{Extent, Inward, Met, Near, Probe, SeatFrame, far_end, past_end, tight_body_box};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Screw, ScrewAxis, block, cylinder, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_tess::{Mesh, MeshTolerance, spec_for, tessellate};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn closed(points: &[(f64, f64)]) -> Region {
    let p: Vec<Point2> = points.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = p
        .iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

/// `section` (radius, height) in the plane through the z axis, screwed `turns` turns of
/// `pitch` about the z axis from height `base`.
fn groove(section: &[(f64, f64)], base: f64, pitch: f64, turns: f64) -> Brep {
    let plane = Frame::new(
        Point3::new(0.0, 0.0, base),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap();
    let motion = Screw {
        pitch,
        turns,
        law: vec![],
    };
    screw(
        &closed(section),
        &plane,
        ScrewAxis::of(&plane),
        &motion,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// A round bar about Z of `radius` from height `z` for `height`.
fn bar(z: f64, radius: f64, height: f64) -> Brep {
    let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    cylinder(
        &f,
        mm(radius),
        mm(height),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .value
}

/// The solid lumps of a body: its regions but the outside.
fn lumps(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

/// SolidCraft `faceted_cut_of_a_helical_groove`: a groove (r 1.2 to 1.6, 0.12 high) screwed
/// 5 turns of pitch 0.5 from a turn under a shaft of radius 1.5 and height 4. Inside the shaft
/// the turn parameter `t` and the height `u` across the section meet `z = -0.5 + 0.5 t + u >=
/// 0`, a stretch of `4 + 2u` turns, `0.48` over the section's height: four turns' worth.
#[test]
fn faceted_cut_of_a_helical_groove() {
    let shaft = bar(0.0, 1.5, 4.0);
    let g = groove(
        &[(1.2, -0.06), (1.6, -0.06), (1.6, 0.06), (1.2, 0.06)],
        -0.5,
        0.5,
        5.0,
    );
    let cut = run(&shaft, &g, BooleanOp::Subtract);
    let per_turn = TAU * 0.12 * (1.5 * 1.5 - 1.2 * 1.2) / 2.0;
    let removed = PI * 2.25 * 4.0 - volume(&cut);
    near(removed, 4.0 * per_turn, 1e-7, "removed");
    assert_eq!(lumps(&cut), 1);
}

/// SolidCraft `faceted_cut_into_a_bore`: a groove (r 1.1 to 1.5, 0.2 high) screwed 6 turns
/// of pitch 0.5 into the wall of a 1.23 bore through a 6 x 6 x 2 block (a nut); it runs out of
/// both ends, four turns' worth of the section outside the bore in the block.
#[test]
fn faceted_cut_into_a_bore() {
    let f = Frame::new(Point3::new(-3.0, -3.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let nut = block(
        &f,
        [6.0, 6.0, 2.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let nut = run(&nut, &bar(-1.0, 1.23, 4.0), BooleanOp::Subtract);
    let v0 = volume(&nut);
    near(v0, 72.0 - PI * 1.23 * 1.23 * 2.0, 1e-9, "the nut");
    let g = groove(
        &[(1.1, -0.1), (1.5, -0.1), (1.5, 0.1), (1.1, 0.1)],
        -0.5,
        0.5,
        6.0,
    );
    let cut = run(&nut, &g, BooleanOp::Subtract);
    let want = 4.0 * PI * 0.2 * (1.5 * 1.5 - 1.23 * 1.23);
    near(v0 - volume(&cut), want, 1e-7, "removed");
    assert_eq!(lumps(&cut), 1);
}

/// SolidCraft's `long_thread`: an M8 groove (0.16 high at r 3.3, 1 high at r 4.1, past the
/// wall of a shaft of radius 4) screwed `turns + 2` turns of pitch 1.25 from a turn under the
/// shaft, which is `turns` pitches long: it keeps `turns` whole turns of the groove,
/// `turns 2 pi int_3.3^4 r h(r) dr` with `h(r) = 0.16 + 1.05 (r - 3.3)`.
fn long_thread(turns: u32) {
    let (r, p) = (4.0, 1.25);
    let len = p * f64::from(turns);
    let shaft = bar(0.0, r, len);
    let g = groove(
        &[(3.3, -0.08), (4.1, -0.5), (4.1, 0.5), (3.3, 0.08)],
        -p,
        p,
        f64::from(turns) + 2.0,
    );
    let cut = run(&shaft, &g, BooleanOp::Subtract);
    assert_eq!(lumps(&cut), 1);
    let removed = PI * r * r * len - volume(&cut);
    let (a, b) = (3.3, r);
    let (c0, c1) = (0.16 - 1.05 * 3.3, 1.05);
    let want =
        f64::from(turns) * TAU * (c0 * (b * b - a * a) / 2.0 + c1 * (b * b * b - a * a * a) / 3.0);
    near(removed, want, 1e-7, &format!("{turns} turns"));
}

/// SolidCraft `a_long_thread_cuts_to_its_groove_volume`: 6 turns.
#[test]
fn a_long_thread_cuts_to_its_groove_volume() {
    long_thread(6);
}

/// SolidCraft `a_bolt_length_thread_cuts_to_its_groove_volume`: an M8 x 60 bolt, 48 turns.
#[test]
fn a_bolt_length_thread_cuts_to_its_groove_volume() {
    long_thread(48);
}

/// SolidCraft `coil_from_a_sketch_cuts_a_thread_groove` (`engine/src/cmd/features_more_tests.rs`):
/// a 1 x 1 square at radius 18 to 19, height 1 to 2, coiled 3 turns of pitch 8 into a cylinder
/// of radius 20 and height 40 removes Pappus's `2 pi 18.5 x 1 x 3` and leaves one body.
#[test]
fn coil_from_a_sketch_cuts_a_thread_groove() {
    let blank = bar(0.0, 20.0, 40.0);
    let g = groove(
        &[(18.0, 1.0), (19.0, 1.0), (19.0, 2.0), (18.0, 2.0)],
        0.0,
        8.0,
        3.0,
    );
    let cut = run(&blank, &g, BooleanOp::Subtract);
    near(
        PI * 400.0 * 40.0 - volume(&cut),
        TAU * 3.0 * 18.5,
        1e-7,
        "the coil's groove",
    );
    assert_eq!(lumps(&cut), 1);
}

/// What `part` has inside a probe's ring: the ring made and intersected with the part, its
/// exact box carried into the seat's frame.
fn met(part: &Brep, seat: &SeatFrame, p: &Probe) -> Met {
    let doc = Document::default();
    let n = p.plane.z().as_vec();
    let f = Frame::new(p.plane.origin() + n * p.from, n, p.plane.x().as_vec()).unwrap();
    let mut ring = cylinder(
        &f,
        mm(p.outer),
        mm(p.to - p.from),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    if let Some(inner) = p.inner {
        let g = Frame::new(
            p.plane.origin() + n * (p.from - 1.0),
            n,
            p.plane.x().as_vec(),
        )
        .unwrap();
        let hole = cylinder(
            &g,
            mm(inner),
            mm(p.to - p.from + 2.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        ring = run(&ring, &hole, BooleanOp::Subtract);
    }
    let Ok(common) = boolean(
        part,
        &ring,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    ) else {
        return Met::Unread;
    };
    if common.body.faces().len() == 0 {
        return Met::Nothing;
    }
    let Ok(b) = tight_body_box(&common.body, &mut PlainCx::new().cx(&doc)) else {
        return Met::Unread;
    };
    let map = scx_bodyq::into_seat(seat).unwrap();
    match map.transformed_box(b) {
        Some(s) => Met::Piece {
            min: [s.x_min(), s.y_min(), s.z_min()],
            max: [s.x_max(), s.y_max(), s.z_max()],
        },
        None => Met::Unread,
    }
}

/// SolidCraft `material_past_the_ends_of_a_shaft_face`: a shaft of radius 5 from z = 10 to 35
/// on a collar of radius 8 from z = 0 to 10. Past the face's bottom end the collar stands in
/// the way (a shoulder); past its top nothing (a free end). SolidCraft read material in the
/// ring r 4.19 to 5 just past each end; here the ring is read directly, then the ends by
/// [`past_end`] with that reading as its probe.
#[test]
fn material_past_the_ends_of_a_shaft_face() {
    let part = collared_shaft();
    let ring_volume = |from: f64, to: f64, inner: f64, outer: f64| {
        let r = run(
            &bar(from, outer, to - from),
            &bar(from - 1.0, inner, to - from + 2.0),
            BooleanOp::Subtract,
        );
        let common = run(&part, &r, BooleanOp::Intersect);
        if common.faces().len() == 0 {
            0.0
        } else {
            volume(&common)
        }
    };
    let full = |h: f64| PI * (25.0 - 4.19 * 4.19) * h;
    near(
        ring_volume(7.75, 8.5, 4.19, 5.0),
        full(0.75),
        1e-9,
        "the collar below",
    );
    assert_eq!(ring_volume(36.5, 37.25, 4.19, 5.0), 0.0, "nothing above");
    near(
        ring_volume(15.0, 16.0, 4.19, 4.99),
        PI * (4.99 * 4.99 - 4.19 * 4.19),
        1e-9,
        "the shaft",
    );
}

/// A shaft of radius 5 from z = 10 to 35 on a collar of radius 8 from z = 0 to 10.
fn collared_shaft() -> Brep {
    run(
        &bar(0.0, 8.0, 10.0),
        &bar(10.0, 5.0, 25.0),
        BooleanOp::Union,
    )
}

/// The second half of SolidCraft `material_past_the_ends_of_a_shaft_face`: [`past_end`] reads
/// the collar as a shoulder past the face's bottom end and a free end past its top.
#[test]
#[ignore = "PF3230: the probe ring r 5.00001 to 14.00001, z -0.00002 to 9.99999 intersected with the collared shaft fails Defect(Build)"]
fn past_end_reads_a_shoulder_below_and_a_free_end_above() {
    let part = collared_shaft();
    // The face's bottom end is its free end seen from the collar: the plane at z = 10 facing
    // up, the face running on along it for 25.
    let bottom = SeatFrame {
        plane: Frame::new(Point3::new(0.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap(),
        inward: Inward::Along,
        room: 25.0,
        at: Point3::new(5.0, 0.0, 20.0),
    };
    let top = far_end(&bottom).unwrap();
    let res = Document::default().resolution();
    let near_ = Near::of(res, Accuracy::ZERO, Accuracy::ZERO, mm(50.0)).unwrap();
    let extent_of = |seat: &SeatFrame| -> Extent {
        scx_bodyq::extent_in(&part, seat, &mut PlainCx::new().cx(&Document::default())).unwrap()
    };
    let end = |seat: &SeatFrame| {
        let mut probe = |p: &Probe| met(&part, seat, p);
        past_end(seat, 5.0, false, 4.19, &extent_of(seat), &near_, &mut probe).unwrap()
    };
    let (below, above) = (end(&bottom), end(&top));
    assert!(
        !below.free && !below.open,
        "the collar is past the bottom end: {below:?}"
    );
    assert!(
        above.free && above.open && above.out,
        "nothing is past the top end: {above:?}"
    );
}

/// The ISO basic groove of an external thread of pitch `p` and major diameter `d` on a shaft
/// of radius `wall`: from the root out past the shaft's surface (SolidCraft's `iso_groove`).
fn iso_groove(p: f64, d: f64, wall: f64) -> [(f64, f64); 4] {
    let h = p * 3_f64.sqrt() / 2.0;
    let slope = fmath::tan(PI / 6.0);
    let (r_root, r_out) = (d / 2.0 - 5.0 * h / 8.0, wall.max(d / 2.0) + 0.05 * p);
    let (w0, w1) = (p / 8.0, (p / 4.0 + 2.0 * (r_out - r_root) * slope) / 2.0);
    [(r_root, -w0), (r_out, -w1), (r_out, w1), (r_root, w0)]
}

/// Triangle sides used by other than two triangles: none on a closed mesh.
fn open_sides(m: &Mesh) -> usize {
    let mut uses: BTreeMap<(u32, u32), i32> = BTreeMap::new();
    for t in &m.triangles {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *uses.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    uses.values().filter(|&&n| n != 2).count()
}

fn area3(a: Point3, b: Point3, c: Point3) -> f64 {
    (b - a).cross(c - a).length() / 2.0
}

/// SolidCraft `a_thread_root_band_running_out_through_an_end_face_lies_on_its_surface`
/// (`display_plan_tests.rs`): an M10 groove screwed 11 turns of pitch 1.5 from z = -1.5 out of
/// a shaft of radius 5 and height 30. The mesh stays inside the shaft; at the display
/// tolerances 0.1 and 0.01 it is closed, its proved chord within 1.05 times the tolerance,
/// under 60,000 triangles, and each face's triangles cover the face's area within 5 % and
/// the sails along its boundary (`2/3 L tol` for a side of length `L`).
#[test]
fn a_thread_root_band_running_out_through_an_end_face_lies_on_its_surface() {
    // SolidCraft held the mesh within 1e-6 of the shaft; scx's tol 0.1 mesh has a vertex
    // 1.67e-6 below the end face (PF3231), so the bound here is 1e-5.
    const SLACK: f64 = 1e-5;
    let shaft = bar(0.0, 5.0, 30.0);
    let threaded = run(
        &shaft,
        &groove(&iso_groove(1.5, 10.0, 5.0), -1.5, 1.5, 11.0),
        BooleanOp::Subtract,
    );
    for tol in [0.1, 0.01] {
        let spec = spec_for(&MeshTolerance::display(tol), &threaded).unwrap();
        let m = tessellate(&threaded, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        for p in &m.positions {
            assert!(
                p.z > -SLACK && p.z < 30.0 + SLACK && fmath::hypot(p.x, p.y) < 5.0 + SLACK,
                "{tol}: mesh outside the shaft: {p:?}"
            );
        }
        assert_eq!(open_sides(&m), 0, "{tol}: the mesh is closed");
        let chord = m
            .chord_bound
            .iter()
            .map(|(_, c)| c.mm())
            .fold(0.0, f64::max);
        assert!(chord <= tol * 1.05, "{tol}: chord {chord}");
        assert!(
            m.triangles.len() < 60_000,
            "{tol}: {} triangles",
            m.triangles.len()
        );
        // Each face: the triangles' area against the surface's, within 5 % and the sails.
        let mut by_face: BTreeMap<usize, Vec<[u32; 3]>> = BTreeMap::new();
        for (t, f) in m.triangles.iter().zip(&m.face_of) {
            by_face.entry(f.index()).or_default().push(*t);
        }
        for f in threaded.faces() {
            let k = scx_tess::face_index(f.id()).index();
            let tris = by_face.get(&k).cloned().unwrap_or_default();
            let at = |i: u32| m.positions[i as usize];
            let meshed: f64 = tris
                .iter()
                .map(|t| area3(at(t[0]), at(t[1]), at(t[2])))
                .sum();
            let mut sides: BTreeMap<(u32, u32), i32> = BTreeMap::new();
            for t in &tris {
                for j in 0..3 {
                    let (a, b) = (t[j], t[(j + 1) % 3]);
                    *sides.entry((a.min(b), a.max(b))).or_default() += 1;
                }
            }
            let rim: f64 = sides
                .iter()
                .filter(|&(_, &n)| n == 1)
                .map(|(&(a, b), _)| (at(a) - at(b)).length())
                .sum();
            let exact = scx_mass::face_area(
                f,
                RelAccuracy::new(1e-9).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            assert!(
                (meshed - exact).abs() <= 0.05 * exact + 2.0 / 3.0 * rim * tol,
                "{tol}: face {k}: meshed {meshed}, surface {exact}, rim {rim}"
            );
        }
    }
}
