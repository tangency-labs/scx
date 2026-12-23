// Written for solidcorex. Apache-2.0.
//! PT63: an empty result is refuted by a vertex that shows material remains. Every case is
//! worked by hand on unit blocks. The witness is the function under test, asked the empty
//! answer a faulty pipeline would give; the public `boolean` is asked only for the empty
//! results that are right.

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::{Budget, Stop};

use super::{cuboid, unit};
use crate::witness::refute_empty;
use crate::{BooleanDefect, BooleanError, BooleanOp, boolean};

fn ask(a: &scx_brep::Brep, b: &scx_brep::Brep, op: BooleanOp) -> Result<(), BooleanError> {
    refute_empty(
        a,
        b,
        op,
        false,
        scx_num::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn refuted(r: Result<(), BooleanError>) -> bool {
    matches!(
        r,
        Err(BooleanError::Defect(BooleanDefect::EmptyRefuted { .. }))
    )
}

#[test]
fn a_subtraction_is_refuted_by_a_vertex_of_a_outside_b() {
    let doc = Document::default();
    // [0,1]^3 less [0.5,1.5]^3: the corner (0,0,0) is outside b.
    let (a, b) = (unit(doc), cuboid([0.5; 3], [1.5; 3], doc));
    assert!(refuted(ask(&a, &b, BooleanOp::Subtract)));
}

#[test]
fn a_subtraction_by_a_cover_may_be_empty() {
    let doc = Document::default();
    // every vertex of a is strictly inside b: a - b is empty.
    let (a, b) = (unit(doc), cuboid([-1.0; 3], [2.0; 3], doc));
    assert!(ask(&a, &b, BooleanOp::Subtract).is_ok());
}

#[test]
fn an_intersection_is_refuted_by_a_vertex_of_either_inside_the_other() {
    let doc = Document::default();
    let (a, b) = (unit(doc), cuboid([0.5; 3], [1.5; 3], doc));
    assert!(refuted(ask(&a, &b, BooleanOp::Intersect)));
    // b's corner (0.5,0.5,0.5) is inside a, and a's corner (0,0,0) is not inside b:
    // the first pair (a against b) has no witness, the second finds one.
    assert!(refuted(ask(&b, &a, BooleanOp::Intersect)));
}

#[test]
fn apart_blocks_have_an_empty_intersection() {
    let doc = Document::default();
    let (a, b) = (unit(doc), cuboid([3.0; 3], [4.0; 3], doc));
    assert!(ask(&a, &b, BooleanOp::Intersect).is_ok());
    assert!(refuted(ask(&a, &b, BooleanOp::Subtract))); // a is not covered: a - b is a
    assert!(ask(&a, &b, BooleanOp::Union).is_ok());
}

#[test]
fn a_vertex_on_the_boundary_decides_nothing() {
    let doc = Document::default();
    // two blocks sharing the face x = 1: every vertex is on the other's boundary or outside.
    let (a, b) = (unit(doc), cuboid([1.0, 0.0, 0.0], [2.0, 1.0, 1.0], doc));
    assert!(ask(&a, &b, BooleanOp::Intersect).is_ok());
}

#[test]
fn the_empty_results_that_are_right_still_build() {
    let doc = Document::default();
    let settings = Settings::new();
    let run = |a: &scx_brep::Brep, b: &scx_brep::Brep, op| {
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(a, b, op, &mut cx)
    };
    let a = unit(doc);
    let copy = unit(doc);
    let apart = cuboid([3.0; 3], [4.0; 3], doc);
    let cover = cuboid([-1.0; 3], [2.0; 3], doc);
    let touching = cuboid([1.0, 0.0, 0.0], [2.0, 1.0, 1.0], doc);
    for (x, y, op) in [
        (&a, &copy, BooleanOp::Subtract),
        (&a, &apart, BooleanOp::Intersect),
        (&a, &cover, BooleanOp::Subtract),
        (&a, &touching, BooleanOp::Intersect),
    ] {
        let done = run(x, y, op).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
        assert!(done.body.faces().next().is_none(), "{op:?}");
    }
}
