// Written for solidcorex. Apache-2.0.
//! Two rods 20 long on nearly one axis whose end planes part by a hair more than the resolution
//! at the rims (PF8346): a rim runs along the other rod's end between points merged there, up to
//! 1.0044e-5 off its plane. Its crest lies between the pcurve writer's samples, so nothing
//! recorded the distance and the Full check found the edge off the face.
//!
//! The volumes are an integral outside the kernel (rays from the common centre, composite Gauss).
#![allow(clippy::unwrap_used, clippy::panic)]
// The operands' geometry, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::FRAC_PI_4;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

/// The rod of radius `r` about the origin, its axis leaning `lean` from z towards `turn`, its seam
/// `spin` round from there.
fn rod(lean: f64, turn: f64, spin: f64, r: f64, doc: Document) -> Brep {
    let z = Vec3::new(lean.sin() * turn.cos(), lean.sin() * turn.sin(), lean.cos());
    let x = Vec3::new((turn + spin).cos(), (turn + spin).sin(), 0.0);
    let f = Frame::new(Point3::ORIGIN - z * 10.0, z, x).unwrap();
    cylinder(&f, Length::from_mm(r), Length::from_mm(20.0), &doc)
        .unwrap()
        .body
}

/// The common part of rods of radius 3 and `3 + dr`, both leaning `lean`, 45 degrees apart, in
/// either order: Full clean with nothing left open, and of the volume `common`.
fn meets(lean: f64, dr: f64, spin: f64, common: f64) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for swapped in [false, true] {
            let doc = Document::default();
            let mut rods = [
                rod(lean, 0.0, spin, 3.0, doc),
                rod(lean, FRAC_PI_4, spin, 3.0 + dr, doc),
            ];
            if swapped {
                rods.reverse();
            }
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let [a, b] = &rods;
            let body = boolean(a, b, BooleanOp::Intersect, &mut cx)
                .unwrap_or_else(|e| panic!("{proofs:?} swapped {swapped}: {e:?}"))
                .body;
            let full = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(
                full.list.is_empty() && full.undecided.is_empty(),
                "{proofs:?} swapped {swapped}: {:?} open {:?}",
                full.list,
                full.undecided
            );
            let v = scx_mass::volume(
                &body,
                scx_mass::RelAccuracy::new(1e-11).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            // the integral is written to 1e-9
            let off = (v.value - common).abs();
            assert!(
                off <= 2e-9 + v.error,
                "{proofs:?} swapped {swapped}: {off:e}"
            );
        }
    }
}

/// A rim 1.0003e-5 off the other rod's end, the seams well away from the walls' crossing.
#[test]
fn a_rim_a_hair_past_the_resolution_off_an_end_records_it() {
    meets(4.356711e-6, -1.7381e-6, 0.3510287, 565.484_201_316);
}

/// 1.0007e-5 off, the seams 9e-3 mm from the walls' crossing.
#[test]
fn a_rim_past_the_resolution_by_the_walls_crossing_records_it() {
    meets(4.359509e-6, -1.9044e-6, 0.3897222, 565.484_163_610);
}

/// 1.0044e-5 off, the most of the cases found.
#[test]
fn a_rim_four_thousandths_past_the_resolution_records_it() {
    meets(4.374253e-6, 2.2260e-7, -0.3923846, 565.484_589_699);
}

/// PF8569: the thinner rod's rim is 1.0006e-5 off the other's end at its middle, and its crossing with
/// that end is a merged point 1.8e-7 wide. Its half turn does not lie on the end, whichever rod is first.
#[test]
fn a_thinner_rods_rim_past_the_resolution_does_not_lie_on_the_end_in_either_order() {
    meets(4.357931e-6, -3.5892e-7, 0.3941047, 565.484_487_112);
    meets(4.358625e-6, -4.2224e-8, 0.3937292, 565.484_547_999);
}
