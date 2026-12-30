// Written for solidcorex. Apache-2.0.
//! Two crossing rods of nearly one radius that touch along no more than a point meet in two lobes from that
//! point round both rods and back, each a rational quartic whose control points beside the point stand far off.
//! The rods' seams divide a lobe: the pieces meet there, and the body is right (rows `PF12464`, #2660).
//!
//! The rods are 80 long and lie under the plane `y = 0`, tangent to it, their axes 45 degrees apart. At the
//! depth `s` under it each is a strip `2 sqrt(2 r s - s^2)` wide, so the common part is a parallelogram there, and
//! its volume is the integral of the two widths' product over the sine of 45 degrees. A midpoint sum in the
//! angle that carries `s` gives the numbers below.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

/// A rod of radius `r`, its axis turned by `lean` about `y`, its seam `turn` round from the line it touches the plane on.
fn rod(r: f64, lean: f64, turn: f64) -> Brep {
    let z = Vec3::new(fmath::sin(lean), 0.0, fmath::cos(lean));
    let x = Vec3::Y * fmath::cos(turn) + Vec3::Y.cross(z) * fmath::sin(turn);
    let from = Point3::new(0.0, -r, 0.0) - z * 40.0;
    let frame = Frame::new(from, z, x).unwrap();
    let [r, h] = [r, 80.0].map(Length::from_mm);
    made::cylinder(&frame, r, h, &Document::default())
        .unwrap()
        .body
}

#[test]
fn rods_whose_seams_divide_their_lobes_are_clean() {
    for (b, common) in [
        (6.000_2, 1_629.255_468_713_213),
        (6.01, 1_633.225_610_456_837),
    ] {
        let rods = 80.0 * PI * (36.0 + b * b);
        for (op, want) in [
            (BooleanOp::Intersect, common),
            (BooleanOp::Union, rods - common),
        ] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = format!("{b} {op:?} {proofs:?}");
                let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let (upright, leaning) = (rod(6.0, 0.0, 0.05), rod(b, FRAC_PI_4, 3.0));
                let body = boolean(&upright, &leaning, op, &mut cx).unwrap().body;
                let said = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
                assert!(
                    said.is_clean() && said.class == Class::Solid,
                    "{what}: {said:?}"
                );
                let accuracy = RelAccuracy::new(1e-10).unwrap();
                let mut budget = Budget::unlimited();
                let got = scx_mass::volume(&body, accuracy, &mut scratch, &mut budget, &stop);
                let got = got.unwrap().value;
                assert!((got - want).abs() < 1e-9 * want, "{what}: {got} for {want}");
            }
        }
    }
}
