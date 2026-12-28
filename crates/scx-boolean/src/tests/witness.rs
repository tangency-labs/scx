// Written for solidcorex. Apache-2.0.
//! PT63: an empty result is refuted by a vertex that shows material remains. Every case is
//! worked by hand on unit blocks. The witness is the function under test, asked the empty
//! answer a faulty pipeline would give; the public `boolean` is asked only for the empty
//! results that are right.

use std::f64::consts::TAU;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made;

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

/// The upright prism over the regular `n`-gon of radius `1 + by` about `x = off`, from `-by` to
/// `1 + by`, with the accuracy `mm(corner)` recorded at each corner.
fn loose(n: u32, off: f64, by: f64, mm: impl Fn(Point3) -> f64) -> scx_brep::Brep {
    let doc = Document::default();
    let at = |i: u32| {
        let (s, c) = fmath::sin_cos(TAU * f64::from(i % n) / f64::from(n));
        Point2::new(off + (1.0 + by) * c, (1.0 + by) * s)
    };
    let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = made::Span::new(Length::from_mm(-by), Length::from_mm(1.0 + by));
    let body = made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body;
    let mut draft = body.edit();
    for v in body.vertices() {
        draft.vertex_mut(v.id()).unwrap().accuracy = Some(std::sync::Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm(v.point()))).unwrap(),
            basis: Basis::Measured,
        }));
    }
    draft.finish(&doc).unwrap().0
}

/// A corner decides nothing up to its reach from a corner of the other, by the accuracies of those
/// two alone, wherever the prisms stand and whether the corners are few enough to be asked all (8)
/// or are found by the grid (32): a prism 0.01 larger every way than the one taken from it has its
/// corners 0.01 sqrt(2) = 0.014142 off.
#[test]
fn a_corner_within_the_reach_of_another_decides_nothing() {
    for (n, off) in [(4, 0.0), (4, 1e3), (16, 0.0), (16, 1e3), (16, -1e5)] {
        let larger = |mm: f64| loose(n, off, 0.01, move |_| mm);
        let inner = |mm: f64| loose(n, off, 0.0, move |_| mm);
        let less = |a: &scx_brep::Brep, b: &scx_brep::Brep| refuted(ask(a, b, BooleanOp::Subtract));
        let b = inner(1e-4);
        assert!(less(&larger(1e-4), &b), "{n} {off}");
        assert!(less(&larger(0.0141), &b), "{n} {off}");
        assert!(!less(&larger(0.0142), &b), "{n} {off}");
        assert!(!less(&larger(1e-4), &inner(0.0142)), "{n} {off}");
        // one loose corner widens the search, not the reach of the others
        let one = |p: Point3| {
            if p.x > off + 1.005 && p.z > 0.5 {
                0.5
            } else {
                1e-4
            }
        };
        assert!(less(&loose(n, off, 0.01, one), &b), "{n} {off}");
    }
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
