// Written for solidcorex. Apache-2.0.
//! SolidCraft's `finger_joint_leaves_both_bodies_intact_when_it_cannot_apply` (PF3018 batch
//! B25; `crates/engine/tests/unit/cmd/finger_joint_tests.rs`), restated on [`finger_joint`]:
//! two plates that cannot be jointed (parallel, or square to each other but apart) are refused
//! by name, and the plates, which the joint only reads, keep their closed-form volumes.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_fabrication::{FingerCause, FingerJoint, finger_joint};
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

/// SolidCraft's `solid.box`: `size` (length along x, width along y, height along z) from
/// `corner`.
fn plate(corner: [f64; 3], size: [f64; 3]) -> Brep {
    let at = Frame::new(
        Point3::from(corner),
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

#[test]
fn finger_joint_leaves_both_bodies_intact_when_it_cannot_apply() {
    let a = plate([0.0; 3], [100.0, 3.0, 50.0]);
    let cases = [
        // Parallel plates 17 apart: no joint line.
        (
            plate([0.0, 20.0, 0.0], [100.0, 3.0, 50.0]),
            FingerCause::Parallel,
        ),
        // Square to the first, 100 past its end: no overlap.
        (
            plate([200.0, -48.5, 0.0], [3.0, 100.0, 50.0]),
            FingerCause::Apart,
        ),
    ];
    let params = FingerJoint {
        count: 3,
        clearance: 0.0,
        edge_offset: 0.0,
        inverted: false,
    };
    for (b, cause) in cases {
        let got = run(|cx| finger_joint(&a, &b, &params, cx));
        match got {
            Err(e) => assert_eq!(e.cause, cause, "{e}"),
            Ok(_) => panic!("jointed {cause:?}"),
        }
        assert!((volume(&a) - 15_000.0).abs() <= 1e-9 * 15_000.0);
        assert!((volume(&b) - 15_000.0).abs() <= 1e-9 * 15_000.0);
    }
}
