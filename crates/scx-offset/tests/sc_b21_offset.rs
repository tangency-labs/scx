// Written for solidcorex. Apache-2.0.
//! SolidCraft's Offset Face tests on a sphere and a torus (row PF3018, batch B21; SolidCraft
//! `crates/engine/tests/unit/cmd/kernel_heal_tests.rs`), restated on [`offset_faces`] with no
//! app session: each body held to its closed-form volume and the full check.
//!
//! `offset_cone_and_sphere_faces` (a ball of radius 10, its face out by 2: `4/3 pi 12^3`) is
//! already held by `offset_executive.rs`'s
//! `a_sphere_past_its_radius_collapses_and_grows_past_its_seam`.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_offset::{Join, offset_faces};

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

fn close(what: &str, got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} != {want}");
}

/// `offset_torus_face`: a torus of major radius 20 and minor 5, `2 pi^2 20 5^2`, its face out
/// by 1: the tube grows to radius 6 about the same centre circle, `2 pi^2 20 6^2`.
#[test]
fn a_torus_face_out_by_one_grows_its_tube_and_keeps_its_major_radius() {
    let made = scx_make::torus(
        &Frame::WORLD,
        Length::from_mm(20.0),
        Length::from_mm(5.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    close("torus", vol(&made.body), 2.0 * PI * PI * 20.0 * 25.0);
    let done = with_cx(|cx| {
        offset_faces(
            &made.body,
            &[(made.faces.face, Length::from_mm(1.0))],
            Join::Extend,
            cx,
        )
    })
    .unwrap();
    close("offset torus", vol(&done.body), 2.0 * PI * PI * 20.0 * 36.0);
    let r = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
    assert!(r.is_clean() && r.class == Class::Solid, "{r:?}");
}
