// Written for solidcorex. Apache-2.0.
//! Thin bored walls (brep-bench `tangent/cylinder-bored-to-a-*-wall` and
//! `tangent/cone-hollowed-to-a-thousandth-wall`, CO7, 74 CO7 as built).
//!
//! A cylinder of radius 5 and height 10 less a coaxial one of radius `5 - w`, and a cone of
//! base radius 5 to its apex at height 10 less one of base radius `5 - w` to the same apex,
//! under the default 1e-5 resolution. Each wall above the resolution is built and holds its
//! closed forms. A wall below it does not exist (Brett 12-12, PF3173: "sub-resolution
//! geometry is gone"): the result is empty, named by a removal warning and recorded with a
//! bound covering the wall's closed-form volume, never built thin or returned empty unnamed.
//! The cone's wall is not yet proved under the resolution (the guard bounds a coincident
//! pair's film for planes, cylinders and balls only), so it stays refused by name (the
//! 12-10 ruling's (e): what is not shown under the resolution is not removed), an open site
//! of PF3173.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cone, cylinder};

fn doc() -> Document {
    Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap())
}

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn cyl(r: f64, doc: Document) -> Brep {
    cylinder(&world(), Length::from_mm(r), Length::from_mm(10.0), &doc)
        .unwrap()
        .body
}

fn cone_r(r: f64, doc: Document) -> Brep {
    cone(
        &world(),
        [Length::from_mm(r), Length::from_mm(0.0)],
        Length::from_mm(10.0),
        &doc,
    )
    .unwrap()
    .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Result<Brep, BooleanError> {
    run_done(a, b, op, doc).map(|d| d.body)
}

/// The result with its report; a non-empty body held to the contract.
fn run_done(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    doc: Document,
) -> Result<Done<NoItems>, BooleanError> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx)?;
    if done.body.faces().next().is_some() {
        scx_check::contract(&done.body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    }
    Ok(done)
}

fn measure(b: &Brep) -> (f64, f64) {
    let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
    let v = scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let a = scx_mass::area(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (v, a)
}

const H: f64 = 10.0;

fn close(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} against {want}"
    );
}

/// The bored cylinder's volume `πH(5² − r²)` and area `2πH(5 + r) + 2π(5² − r²)`.
fn bored(r: f64) -> (f64, f64) {
    (
        PI * H * (25.0 - r * r),
        2.0 * PI * H * (5.0 + r) + 2.0 * PI * (25.0 - r * r),
    )
}

/// The hollowed cone's volume `πH(5² − r²)/3` and area: both lateral faces `πρ√(ρ² + H²)`
/// and the base ring `π(5² − r²)`.
fn hollowed(r: f64) -> (f64, f64) {
    let side = |rho: f64| PI * rho * (rho * rho + H * H).sqrt();
    (
        PI * H * (25.0 - r * r) / 3.0,
        side(5.0) + side(r) + PI * (25.0 - r * r),
    )
}

#[test]
fn cylinders_bored_to_walls_above_the_resolution_hold_their_closed_forms() {
    let doc = doc();
    // The bench's thousandth, ten-thousandth and thirty-thousandth walls, and two nearer
    // the resolution.
    for w in [1e-3, 1e-4, 3e-5, 2e-5, 1.2e-5] {
        let r = 5.0 - w;
        let got = run(&cyl(5.0, doc), &cyl(r, doc), BooleanOp::Subtract, doc)
            .unwrap_or_else(|e| panic!("wall {w:e}: {e:?}"));
        let (v, a) = measure(&got);
        let (tv, ta) = bored(r);
        close(v, tv, 1e-9, &format!("wall {w:e} volume"));
        close(a, ta, 1e-9, &format!("wall {w:e} area"));
    }
}

#[test]
fn cones_hollowed_to_walls_above_the_resolution_hold_their_closed_forms() {
    let doc = doc();
    // The bench's thousandth wall; 2e-5 to 1.2e-5 were `classify_point` defects before CO7
    // (the middle of the wall is within the resolution of the outer cone, its base is not).
    for w in [1e-3, 2e-5, 1.5e-5, 1.2e-5] {
        let r = 5.0 - w;
        let got = run(&cone_r(5.0, doc), &cone_r(r, doc), BooleanOp::Subtract, doc)
            .unwrap_or_else(|e| panic!("wall {w:e}: {e:?}"));
        let (v, a) = measure(&got);
        let (tv, ta) = hollowed(r);
        close(v, tv, 1e-9, &format!("wall {w:e} volume"));
        close(a, ta, 1e-9, &format!("wall {w:e} area"));
    }
}

#[test]
fn a_cylinder_wall_well_below_the_resolution_is_gone_and_a_cone_wall_refused() {
    let doc = doc();
    let r = 5.0 - 1e-6;
    let got = run_done(&cyl(5.0, doc), &cyl(r, doc), BooleanOp::Subtract, doc)
        .unwrap_or_else(|e| panic!("cylinder: {e:?}"));
    crate::x::gone(&got, bored(r).0, "cylinder");
    // The cones' film has no bound yet: refused, not removed.
    let got = run(&cone_r(5.0, doc), &cone_r(r, doc), BooleanOp::Subtract, doc);
    assert!(
        matches!(
            got,
            Err(BooleanError::Refused(
                BooleanRefusal::ThinnerThanResolution { .. }
            ))
        ),
        "cone: {got:?}"
    );
}
