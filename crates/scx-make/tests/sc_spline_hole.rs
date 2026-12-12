// Written for solidcorex. Apache-2.0.
//! SolidCraft's `crates/kernel-solidcore/src/issue_1038_tests.rs` (#1038, PF3018 batch B8):
//! a small hole cut through a large B-spline face. Here, not in scx-boolean, as the block's
//! spline wall is an extruded cubic.

#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, cylinder, extrude};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(Point3::from(o), Vec3::from(z), Vec3::from(x)).unwrap()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `a_small_hole_in_a_large_spline_face_cuts_cleanly`: a 200 by 200 block whose top is one
/// cubic wave across x (one B-spline face), a 1 mm hole through it at the middle. The hole
/// adds its wall and splits nothing, the result checks clean, and it removes the volume of
/// the wave over the disc: `pi r^2 z(100)` to within the wave's curvature times `r^4` (its
/// slope term integrates to nothing), the cubic's middle being `z = 40` at `x = 100`.
#[test]
fn a_small_hole_in_a_large_spline_face_cuts_cleanly() {
    let doc = Document::default();
    let p2 = Point2::new;
    // The profile in the plane y = 200 (x along x, y along z), extruded along -y.
    let f = frame([0.0, 200.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let (a, b, c, d) = (p2(0.0, 0.0), p2(200.0, 0.0), p2(200.0, 40.0), p2(0.0, 40.0));
    let top = Segment::Cubic {
        start: c,
        c1: p2(133.0, 70.0),
        c2: p2(67.0, 10.0),
        end: d,
    };
    let outline = vec![
        Segment::line(a, b),
        Segment::line(b, c),
        top,
        Segment::line(d, a),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let cx = &mut PlainCx::new();
    let block = extrude(&region, &f, Span::new(mm(0.0), mm(200.0)), &mut cx.cx(&doc))
        .unwrap()
        .body;
    let axis = frame([100.0, 100.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let tool = cylinder(&axis, mm(0.5), mm(100.0), &mut cx.cx(&doc))
        .unwrap()
        .body;
    let cut = boolean(&block, &tool, BooleanOp::Subtract, &mut cx.cx(&doc))
        .unwrap()
        .body;
    let r = scx_check::check(&cut, &mut cx.cx(&doc), Scope::Full).unwrap();
    assert!(
        r.class == Class::Solid && r.list.is_empty() && r.undecided.is_empty(),
        "{r:?}"
    );
    assert_eq!(cut.faces().count(), block.faces().count() + 1);
    let removed = volume(&block) - volume(&cut);
    let want = PI * 0.25 * 40.0;
    assert!(
        (removed - want).abs() < 1e-4 * want,
        "removed {removed} of {want}"
    );
}
