// Written for solidcorex. Apache-2.0.
//! Two balls of radius 5 whose centres are a little apart (PF2882).
//!
//! Centres `d` apart square to the balls' axes: each pole stands `d^2 / 2r` from the other
//! ball, within the resolution for `d` up to `sqrt(2 r res)` (0.01 at the default 1e-5),
//! while the crossing circle passes `d / 2` from it. The poles lie in the band of a shallow
//! crossing (the balls part by 2e-3 rad at `d` 0.01), not on the other ball: the seam's
//! crossing is a hit of its own beside the run's end at the pole, and the pole is apart
//! from the other ball, its face and its seam. Union, intersection and subtraction built
//! from 3.2e-5 to 0.01 (they failed `classify_seeds`, `imprint_loops` or `build`), each
//! checked against the closed-form lens; the pin builds them all. Along the axes (through
//! the poles) and aslant they were built before and still are.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::sphere;

const R: f64 = 5.0;

fn ball(c: Point3, doc: Document) -> Brep {
    let at = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    sphere(&at, Length::from_mm(R), &doc).unwrap().body
}

/// The volume of `op` on two balls of radius `R` whose centres are `d` apart: the lens is
/// `pi (4R + d) (2R - d)^2 / 12`.
fn want(op: BooleanOp, d: f64) -> f64 {
    let h = 2.0 * R - d;
    let lens = PI * (4.0 * R + d) * h * h / 12.0;
    let ball = 4.0 / 3.0 * PI * R * R * R;
    match op {
        BooleanOp::Union => 2.0 * ball - lens,
        BooleanOp::Intersect => lens,
        BooleanOp::Subtract => ball - lens,
    }
}

fn check(dir: Vec3, d: f64) {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let c = Point3::new(0.0, 0.0, R);
    for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
        let (a, b) = (ball(c, doc), ball(c + dir * d, doc));
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(&a, &b, op, &mut cx)
            .unwrap_or_else(|e| panic!("{dir:?} d {d} {op:?}: {}", e.name()));
        scx_check::contract(&done.body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{dir:?} d {d} {op:?}: contract {e:?}"));
        let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
        let v = scx_mass::volume(
            &done.body,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        // Well inside the resolution's sliver over the balls' area (314 * 1e-5).
        let w = want(op, d);
        assert!(
            (v - w).abs() <= 1e-7,
            "{dir:?} d {d} {op:?}: {v} against {w}"
        );
    }
}

#[test]
fn balls_a_little_apart_square_to_their_axes_are_built() {
    for d in [3.162e-5, 1e-4, 1e-3, 4e-3, 1e-2, 0.1] {
        check(Vec3::new(1.0, 0.0, 0.0), d);
    }
}

#[test]
fn balls_a_little_apart_along_and_aslant_their_axes_are_built() {
    let s = 1.0 / 3f64.sqrt();
    for d in [1e-3, 1e-2] {
        check(Vec3::new(0.0, 0.0, 1.0), d);
        check(Vec3::new(s, s, s), d);
    }
}

/// PF2915 (ball-review-1): B rests on A's north pole, 1e-11 into it and 1e-6 aside (centres
/// `10 - 1e-11` apart along z), and B exactly touching A (centres 10 apart along z).
///
/// Exactly touching, the intersection is the empty result (no face, no shell: a correct
/// answer, which `scx_check::contract` does not take, as it takes no empty body).
///
/// At 1e-11 the lens the balls share is 9.95e-12 deep and about 1.4e-5 wide, the same object
/// as the 3e-11 lens PF2748 refuses: the intersection is refused `ThinnerThanResolution`.
/// The feet are closed forms, exact to about 5e-14 here (PF2924); the guard's old numeric
/// zero, `EPS_REL` of the faces' size (the pin's `SM_EFF_ZERO`, 1e-11 at size 10), read the
/// lens as a touch and returned the empty result.
///
/// The union and the difference are built, contract-clean, at the closed-form volumes (the
/// lens adds nothing at 1e-7); the union 1e-11 in is one solid, welded (PF2785), and
/// Full-clean. The pin refuses all three (`triangle_decomposition`: legs
/// shorter than the base).
#[test]
fn a_ball_resting_a_hair_into_a_pole_is_refused_and_touching_it_is_empty() {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let c = Point3::new(0.0, 0.0, R);
    for (at, d, exact) in [
        (
            Point3::new(1e-6, 0.0, 15.0 - 1e-11),
            (1e-12_f64 + (10.0 - 1e-11) * (10.0 - 1e-11)).sqrt(),
            false,
        ),
        (Point3::new(0.0, 0.0, 15.0), 10.0, true),
    ] {
        for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
            let (a, b) = (ball(c, doc), ball(at, doc));
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(&a, &b, op, &mut cx);
            if op == BooleanOp::Intersect && !exact {
                assert!(
                    matches!(
                        got,
                        Err(BooleanError::Refused(
                            BooleanRefusal::ThinnerThanResolution { .. }
                        ))
                    ),
                    "{at:?} {op:?}: {:?}",
                    got.as_ref().err().map(BooleanError::name)
                );
                continue;
            }
            let done = got.unwrap_or_else(|e| panic!("{at:?} {op:?}: {}", e.name()));
            let body = &done.body;
            if op == BooleanOp::Intersect {
                assert_eq!(
                    [body.faces().len(), body.shells().len()],
                    [0, 0],
                    "{at:?} {op:?}"
                );
                continue;
            }
            scx_check::contract(body, &mut cx, Contacts::Refused)
                .unwrap_or_else(|e| panic!("{at:?} {op:?}: contract {e:?}"));
            // PF2785 W2-1: the union 1e-11 in is welded into one solid round both poles (the
            // two seams cross the weld at one point), Full-clean; touching, it is two.
            if op == BooleanOp::Union {
                let solids = body.regions().filter(|r| r.is_solid()).count();
                assert_eq!(solids, if exact { 2 } else { 1 }, "{at:?} {op:?}: solids");
                if !exact {
                    let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
                    assert!(
                        found.is_clean(),
                        "{at:?} {op:?}: {:?} {:?}",
                        found.list,
                        found.undecided
                    );
                }
            }
            let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
            let v = scx_mass::volume(
                body,
                acc,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let w = want(op, d);
            assert!((v - w).abs() <= 1e-7, "{at:?} {op:?}: {v} against {w}");
        }
    }
}

/// PF2899: centres 5.623e-6 apart aslant the axes, under the resolution (1e-5): the balls are
/// one surface within the tolerance (`scx_ssi` reads them coincident), so the union and the
/// intersection are one ball, as from 1e-6 to 9.9e-6 along and square to the axes, and the
/// difference, a crescent at most 5.623e-6 thick, is refused `ThinnerThanResolution` as there.
/// The pin builds the union and the intersection as one ball too.
///
/// A's seam stands within the tolerance of B at every sample (4.6e-6) but 5.623e-6 off B's
/// nearest meridian at the same parameter (the centres' distance), past the tolerance and
/// past `NEAR` of the radius: no exact form, and its fit ran into B's pole
/// (`no_exact_pcurve`). Its pcurve is now that meridian, its certified gap within the
/// edge's reach and the zone, as for the seam 7e-6 off.
#[test]
fn balls_a_hair_apart_aslant_build_as_one_ball() {
    let s = 1.0 / 3f64.sqrt();
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let c = Point3::new(0.0, 0.0, R);
    let ball_volume = 4.0 / 3.0 * PI * R * R * R;
    for dir in [Vec3::new(s, s, s), Vec3::new(s, -s, s)] {
        let d = 5.623e-6;
        for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
            let (a, b) = (ball(c, doc), ball(c + dir * d, doc));
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = boolean(&a, &b, op, &mut cx);
            if op == BooleanOp::Subtract {
                assert!(
                    matches!(
                        got,
                        Err(BooleanError::Refused(
                            BooleanRefusal::ThinnerThanResolution { .. }
                        ))
                    ),
                    "{dir:?} {op:?}: {:?}",
                    got.as_ref().err().map(BooleanError::name)
                );
                continue;
            }
            let done = got.unwrap_or_else(|e| panic!("{dir:?} {op:?}: {}", e.name()));
            let body = &done.body;
            assert_eq!(body.faces().len(), 1, "{dir:?} {op:?}");
            scx_check::contract(body, &mut cx, Contacts::Refused)
                .unwrap_or_else(|e| panic!("{dir:?} {op:?}: contract {e:?}"));
            let found = scx_check::check(body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(
                found.is_clean(),
                "{dir:?} {op:?}: {:?} {:?}",
                found.list,
                found.undecided
            );
            let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
            let v = scx_mass::volume(
                body,
                acc,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            // One ball; the closed-form lens differs by the sub-resolution crescent,
            // `pi R^2 d - pi d^3 / 12` (4.4e-4), within the rounding of the two closed forms.
            assert!((v - ball_volume).abs() <= 1e-9, "{dir:?} {op:?}: {v}");
            let crescent = PI * R * R * d - PI * d * d * d / 12.0;
            let off = (v - want(op, d)).abs();
            assert!((off - crescent).abs() <= 1e-9, "{dir:?} {op:?}: {v}");
        }
    }
}
