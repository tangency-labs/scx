// Written for solidcorex. Apache-2.0.
//! A ball given as a net met with a narrow ring of the same ball (rows `PF6508`, `PF6194`). With
//! geometry promotion on, the net is read as the ball it is proved to be and the two faces are
//! one surface; with it off the net is a net and the general intersection answers.
//!
//! **Truth.** The part of the ball of radius `r` between the heights `a` and `b` is
//! `pi (r^2 (b - a) - (b^3 - a^3) / 3)`.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, sphere};

const R: f64 = 14.2;

fn run(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, off: bool) -> Result<Brep, BooleanError> {
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(off);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|d| d.body)
}

/// The part of the ball about the origin between two heights.
fn ring([low, high]: [f64; 2]) -> Brep {
    let (doc, mm) = (Document::default(), Length::from_mm);
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&frame, mm(R), &doc).unwrap().body;
    let at = Frame::new(Point3::new(-20.0, -20.0, low), Vec3::Z, Vec3::X).unwrap();
    let slab = block(&at, [mm(40.0), mm(40.0), mm(high - low)], &doc)
        .unwrap()
        .body;
    run(&ball, &slab, BooleanOp::Intersect, Proofs::Prove, false).unwrap()
}

fn between([a, b]: [f64; 2]) -> f64 {
    PI * (R * R * (b - a) - (b * b * b - a * a * a) / 3.0)
}

/// `got`'s volume and Full check are right.
fn holds(got: &Brep, truth: f64, what: &str) {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let full = scx_check::check(got, &mut cx, Scope::Full).unwrap();
    assert!(full.list.is_empty(), "{what}: {:?}", full.list);
    let v = scx_mass::volume(
        got,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - truth).abs() <= 1e-8, "{what}: {v} against {truth}");
}

/// The net between the heights -12 and 12 and an analytic ring of the same ball. Read as the ball
/// (promotion on) every pair is built. As a net (promotion off) the general intersection answers:
/// it builds two rings and refuses the other two by its own errors, in both modes, never a body of
/// the ball's reading.
#[test]
fn a_net_is_its_ball_only_where_the_operation_promotes() {
    let whole = [-12.0, 12.0];
    let net = scx_bodyq::nurbs_twin(&ring(whole), &[]).unwrap().body;
    for (at, general) in [
        ([4.6, 5.4], false),
        ([9.9, 10.0], false),
        ([5.0, 5.2], true),
        ([-1.0, 6.0], true),
    ] {
        let part = ring(at);
        for (op, truth) in [
            (BooleanOp::Intersect, between(at)),
            (BooleanOp::Union, between(whole)),
            (BooleanOp::Subtract, between(whole) - between(at)),
        ] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("{at:?} {op:?} {proofs:?}");
                let on =
                    run(&net, &part, op, proofs, false).unwrap_or_else(|e| panic!("{what}: {e}"));
                holds(&on, truth, &what);
                match run(&net, &part, op, proofs, true) {
                    Ok(off) => {
                        assert!(general, "{what}: built with promotion off");
                        holds(&off, truth, &format!("{what}, not promoted"));
                    }
                    Err(e) => assert!(
                        !general
                            && matches!(e, BooleanError::Refused(_) | BooleanError::Unsupported(_)),
                        "{what}, not promoted: {e}"
                    ),
                }
            }
        }
    }
}
