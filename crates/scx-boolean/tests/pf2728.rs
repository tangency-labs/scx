// Written for solidcorex. Apache-2.0.
//! A speck branch at a vertex both operands share (row `PF2728`), with SolidCraft's
//! operands for its `extrude_cut_into_a_face_beside_rounds` test (the app's public model,
//! written by `scx_record::write_text`).
//!
//! The stock is a bar with both top edges rounded r 3.8 and its end cut back by a 45°
//! chamfer; the tool is a prism on the chamfer face's outline, its wall two quarter
//! ellipses where the rounds meet the chamfer plane. Where a round's tangent
//! line meets the chamfer (16.2, 0, 4.685), a vertex of both bodies, tracing the round's
//! cylinder against the tool's elliptic NURBS wall gives a branch 8.4e-8 long whose
//! certificate (6.1e-6) misses the bar. A refit was tried, failed, and every op refused
//! (`Uncertified`). Every control point of that branch lies within the bar of its first and
//! its weights are positive, so the branch lies in their hull, within the bar of that point:
//! a speck. It goes on unrefit, stating its certificate, and the sections drop it at the
//! merged point it lies at. The pin builds all three ops to the same volumes. A hand-built
//! stock did not give the speck: its frames differ from the app's, and the branch is a
//! matter of the exact frames.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};

fn read(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap_or_else(|e| panic!("{op:?}: {e}"))
        .body
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

fn clean(b: &Brep, op: BooleanOp) {
    let found =
        scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{op:?}: {:?} {:?}",
        found.list,
        found.undecided
    );
}

/// All three ops build Full clean through the speck, and their volumes agree: cut and
/// common make the stock, union and common make both.
#[test]
fn a_speck_branch_at_a_shared_vertex_goes_on_unrefit() {
    let stock = read(include_str!("data/pf2728/stock.txt"));
    let tool = read(include_str!("data/pf2728/tool.txt"));
    let (a, b) = (vol(&stock), vol(&tool));
    let cut = run(&stock, &tool, BooleanOp::Subtract);
    let common = run(&stock, &tool, BooleanOp::Intersect);
    let joined = run(&stock, &tool, BooleanOp::Union);
    for (body, op) in [
        (&cut, BooleanOp::Subtract),
        (&common, BooleanOp::Intersect),
        (&joined, BooleanOp::Union),
    ] {
        clean(body, op);
    }
    let (vc, vi, vu) = (vol(&cut), vol(&common), vol(&joined));
    let rel = 1e-8 * a;
    // The pin's volumes for the three ops (the same operands through STEP, mass at 1e-10).
    for (got, pin) in [
        (vc, 929.657_469_919_018_9),
        (vi, 288.705_381_396_505_46),
        (vu, 1_263.362_851_315_524),
    ] {
        assert!((got - pin).abs() <= rel, "{got} vs the pin's {pin}");
    }
    assert!((vc + vi - a).abs() <= rel, "cut {vc} + common {vi} vs {a}");
    assert!(
        (vu + vi - a - b).abs() <= rel,
        "union {vu} + common {vi} vs {a} + {b}"
    );
}
