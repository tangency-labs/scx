// Written for solidcorex. Apache-2.0.
//! SolidCraft's finger joint across a stepped overlap (PF3018 batch B17; SolidCraft
//! `crates/engine/tests/unit/cmd/finger_joint_tests.rs::finger_joint_handles_stepped_overlap_without_cutting_the_gap`
//! at 3ca17ff6e4), restated on [`finger_joint`]: the plates given in place, judged by
//! closed-form volumes, where points lie after, and the two plates no longer overlapping.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_fabrication::{FingerJoint, Jointed, finger_joint};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The box of `size` with its corner at `o`, square to the axes.
fn upright(o: [f64; 3], size: [f64; 3]) -> Brep {
    let at = Frame::new(
        Point3::from(o),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(&at, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Whether `p` is inside `b`'s material (not on its boundary, not outside).
fn inside(b: &Brep, p: [f64; 3]) -> bool {
    match classify_point(b, Point3::from(p), &mut Budget::unlimited(), &Stop::new()).unwrap() {
        PointClass::In(r) => b.lumps().any(|l| l == r),
        other => panic!("{p:?} is {other:?}"),
    }
}

/// The two plates share no volume (SolidCraft's `no_overlap_after`).
fn apart(j: &Jointed, what: &str) {
    let (a, b) = (j.first.body.body(), j.second.body.body());
    let both = run(|cx| boolean(a, b, BooleanOp::Intersect, cx)).unwrap();
    let solids = both.body.regions().filter(|r| r.is_solid()).count();
    assert_eq!(solids, 0, "{what}: the plates still overlap");
}

/// SolidCraft's `finger_joint_handles_stepped_overlap_without_cutting_the_gap`: plate A
/// (x 0..100, y 0..3, z 0..50) crossed square by plate B (x 48.5..51.5, y -48.5..51.5), B
/// notched by the box x 48..52, y -2..1.5, z 20..30, so the overlap (3 x 3 x 50) lacks
/// y 0..1.5 over z 20..30. Two fingers make five 10 high slots of `3 x 3 x 10 = 90` each; the
/// plate that keeps the ends loses the two odd ones (180), the other the three even ones less
/// the notch's `3 x 1.5 x 10 = 45` already gone from the middle one (225). Taken in either
/// order, inverted or not, with clearance 0 (volumes) and 0.2: A keeps (50, 0.75, 25) under
/// the notch unless it gave up the middle slot with clearance; B never has it; the overlap's
/// (50, 2.25, 25) is the middle slot's keeper's alone; and the plates share nothing.
#[test]
fn finger_joint_handles_stepped_overlap_without_cutting_the_gap() {
    let a = upright([0.0; 3], [100.0, 3.0, 50.0]);
    let b = upright([48.5, -48.5, 0.0], [3.0, 100.0, 50.0]);
    let notch = upright([48.0, -2.0, 20.0], [4.0, 3.5, 10.0]);
    let b = run(|cx| boolean(&b, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    for (a_first, inverted, a_retains_ends) in [
        (true, false, true),
        (true, true, false),
        (false, false, false),
        (false, true, true),
    ] {
        for clearance in [0.0, 0.2] {
            let what = format!("A first {a_first}, inverted {inverted}, clearance {clearance}");
            let p = FingerJoint {
                count: 2,
                clearance,
                edge_offset: 0.0,
                inverted,
            };
            let (first, second) = if a_first { (&a, &b) } else { (&b, &a) };
            let j = run(|cx| finger_joint(first, second, &p, cx)).unwrap();
            let (ja, jb) = if a_first {
                (j.first.body.body(), j.second.body.body())
            } else {
                (j.second.body.body(), j.first.body.body())
            };
            if clearance == 0.0 {
                let want = if a_retains_ends {
                    (180.0, 225.0)
                } else {
                    (225.0, 180.0)
                };
                let lost = (volume(&a) - volume(ja), volume(&b) - volume(jb));
                assert!(
                    (lost.0 - want.0).abs() < 1e-6 && (lost.1 - want.1).abs() < 1e-6,
                    "{what}: lost {lost:?}, want {want:?}"
                );
            }
            let footprint = [50.0, 0.75, 25.0];
            assert_eq!(
                inside(ja, footprint),
                clearance == 0.0 || a_retains_ends,
                "{what}: A under the notch"
            );
            assert!(!inside(jb, footprint), "{what}: B under the notch");
            let overlap = [50.0, 2.25, 25.0];
            assert_eq!(
                inside(ja, overlap),
                a_retains_ends,
                "{what}: A in the overlap"
            );
            assert_eq!(
                inside(jb, overlap),
                !a_retains_ends,
                "{what}: B in the overlap"
            );
            apart(&j, &what);
        }
    }
}
