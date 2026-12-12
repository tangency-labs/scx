// Written for solidcorex. Apache-2.0.
//! SolidCraft `kernel-solidcore/src/display_plan_tests.rs::matched_face_replacement_qualifies_half_spaces_and_keeps_history`
//! (batch B11 of row PF3018), its kernel half as an scx library test. SolidCraft's
//! `replace_matched_face` is a fast path that puts a skin in place of a face it covers, and
//! declines where the general boolean must decide; which inputs it takes, and the history it
//! keeps, are the app's. What the kernel answers:
//!
//! - the 2 x 2 x 2 box's top replaced by a bicubic patch over it whose four inner control
//!   points stand at `+1` or `-1`: each inner Bernstein product integrates to a sixteenth of
//!   the square, so the box gains or loses exactly 1 (9 or 7);
//! - the box less a box of half its height on its top (the skin with coincident walls): 4,
//!   six faces.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_local::replace_faces;
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn sound(b: &Brep, what: &str) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
}

/// The bicubic Bezier patch over `[-1, 1]^2` at `z = 0` whose four inner control points
/// stand at `z = lift`: on the square's sides it is the square's edges.
fn bump(lift: f64) -> Surface {
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..4_u8 {
        for j in 0..4_u8 {
            let inner = (1..3).contains(&i) && (1..3).contains(&j);
            pts.push([
                -1.0 + 2.0 * f64::from(i) / 3.0,
                -1.0 + 2.0 * f64::from(j) / 3.0,
                if inner { lift } else { 0.0 },
            ]);
        }
    }
    let net = Net::new(4, 4, pts).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

fn box_down(depth: f64) -> scx_make::Made<scx_make::BlockFaces> {
    let f = Frame::new(
        Point3::new(-1.0, -1.0, -depth),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| block(&f, [2.0, 2.0, depth].map(Length::from_mm), cx).unwrap())
}

#[test]
fn matched_face_replacement_qualifies_half_spaces_and_keeps_history() {
    let base = box_down(2.0);
    for (lift, want) in [(1.0, 9.0), (-1.0, 7.0)] {
        let done = with_cx(|cx| replace_faces(&base.body, &[(base.faces.top, bump(lift))], cx))
            .unwrap_or_else(|e| panic!("lift {lift}: {e:?}"));
        sound(&done.body, &format!("lift {lift}"));
        let v = vol(&done.body);
        assert!((v - want).abs() < 1e-9 * want, "lift {lift}: {v} vs {want}");
    }
    let tool = box_down(1.0);
    let cut = with_cx(|cx| boolean(&base.body, &tool.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    sound(&cut, "coincident walls");
    assert_eq!(cut.faces().count(), 6);
    assert!((vol(&cut) - 4.0).abs() < 1e-12, "{}", vol(&cut));
    assert!(
        (vol(&base.body) - 8.0).abs() < 1e-12,
        "the base is as it was"
    );
}
