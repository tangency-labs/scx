// Written for solidcorex. Apache-2.0.
//! A round foot on a plate, its rim recorded looser than the plate's and a hair over the plate's side
//! (PF11935). The rim's one vertex stands within the two edges' coincidence of the plate's own edge, and
//! farther off it than the merge holds a vertex on an edge: the rim's run from there to where it leaves
//! the plate had no matching piece on the plate's edge, and nothing was built. The plate's edge covers
//! that run, so it is a touch there. The volumes are those of the stored geometry.
#![allow(clippy::unwrap_used, clippy::panic)]
// The operands' geometry, not code under test.
#![allow(clippy::disallowed_methods)]

use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `body` with every edge recorded to `held` mm.
fn loose(body: &Brep, held: f64) -> Brep {
    let mut d = body.edit();
    for e in body.edges().map(scx_brep::Edge::id).collect::<Vec<_>>() {
        d.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(mm(held)).unwrap(),
            basis: Basis::Measured,
        }));
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `a op b`, Full clean: its volume, zero where nothing is left.
fn run(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<f64, BooleanError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)?.body;
    if body.faces().count() == 0 {
        return Ok(0.0);
    }
    let full = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        full.list.is_empty() && full.undecided.is_empty(),
        "{op:?} {proofs:?}: {:?} open {:?}",
        full.list,
        full.undecided
    );
    Ok(volume(&body))
}

/// A foot of height 2 on a plate's top, a hair over its side, its seam that short of the side or
/// shorter: cut from the plate, the plate cut from it, and what they share, in both orders.
#[test]
fn a_foot_whose_seam_is_beside_the_plates_side_shares_nothing_with_it() {
    let doc = Document::default();
    for (r, over, along, held) in [
        (5.0_f64, 3.379e-4_f64, 9.76e-2_f64, 9.41e-4),
        (100.0, 3.167e-4, 2.647e-1, 3.05e-4),
    ] {
        let turn = along / r;
        let plate = block(
            &Frame::new(Point3::new(-3.0 * r, -3.0 * r, -3.0), Vec3::Z, Vec3::X).unwrap(),
            [mm(6.0 * r), mm(3.0 * r), mm(3.0)],
            &doc,
        )
        .unwrap()
        .body;
        for side in [1.0, -1.0] {
            let x = Vec3::new(side * turn.sin(), turn.cos(), 0.0);
            let f = Frame::new(Point3::new(0.0, over - r, 0.0), Vec3::Z, x).unwrap();
            let foot = loose(&cylinder(&f, mm(r), mm(2.0), &doc).unwrap().body, held);
            let (vp, vf) = (volume(&plate), volume(&foot));
            for proofs in [Proofs::Sample, Proofs::Prove] {
                for (a, b, op, want) in [
                    (&plate, &foot, BooleanOp::Subtract, vp),
                    (&foot, &plate, BooleanOp::Subtract, vf),
                    (&plate, &foot, BooleanOp::Intersect, 0.0),
                    (&foot, &plate, BooleanOp::Intersect, 0.0),
                ] {
                    let what = format!("{r} {side} {op:?} {proofs:?}");
                    let v = run(a, b, op, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert!((v - want).abs() <= 1e-12 * vp, "{what}: {v} for {want}");
                }
            }
        }
    }
}

/// The same run beside a pocket's wall that goes down along the plate's side, 1.2e-4 behind it at the
/// pocket's corner and through it 0.75 mm on. The strip between the two walls is no touch: with it
/// dropped the pocket opened the side at its floor from the corner on, and at the top only from the
/// crossing, two faces through each other. Built, it is right; now it is refused.
#[test]
fn a_pocket_whose_wall_goes_down_beside_the_side_is_never_built_through_it() {
    let doc = Document::default();
    let plate = block(
        &Frame::new(Point3::new(-5.0, -20.0, -3.0), Vec3::Z, Vec3::X).unwrap(),
        [mm(30.0), mm(20.0), mm(3.0)],
        &doc,
    )
    .unwrap()
    .body;
    let (behind, run_out, long) = (1.2e-4_f64, 0.75_f64, 4.0);
    let turn = (behind / run_out).asin();
    let f = Frame::new(
        Point3::new(-5.0, -behind, 0.0),
        -Vec3::Z,
        Vec3::new(turn.cos(), turn.sin(), 0.0),
    )
    .unwrap();
    let made = block(&f, [mm(long), mm(7.0), mm(2.0)], &doc).unwrap().body;
    // over the side: the triangle past the crossing, 2 deep
    let past = long - run_out;
    let shared = 7.0 * long * 2.0 - past * past * turn.tan();
    let tool = loose(&made, 1.4e-4);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        if let Ok(v) = run(&plate, &tool, BooleanOp::Subtract, proofs) {
            assert!((v - (1800.0 - shared)).abs() <= 1e-6, "{proofs:?}: {v}");
        }
    }
}
