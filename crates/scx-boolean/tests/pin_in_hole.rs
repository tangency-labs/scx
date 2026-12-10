// Written for solidcorex. Apache-2.0.
//! A pin through a hole of its own radius whose axis is `e` off the hole's (PF2681, after
//! SolidCraft's `interference_of_a_pin_a_hair_off_its_hole`): a 20 x 20 x 5 plate with a
//! radius 3 hole, and a radius 3 pin through it. The walls meet along two lines and the pin
//! shares with the plate a crescent `e` wide at most, of area `pi r^2` less the lens of two
//! circles `e` apart, five deep. Everything is judged against that closed form; nothing is read
//! from the pin.
//!
//! - **Whether they interfere** is [`interference`]'s question: below the zone the walls are
//!   one wall and the bodies touch; from one zone on they overlap.
//! - **The common part** thinner than the resolution is refused (`ThinnerThanResolution`,
//!   docs/12 `thin-lens-intersection-empty`): the crescent is real, so the empty answer the pin
//!   gives is not proved. At one zone the crescent is one zone wide and still refused; from
//!   twice the zone it is built.
//! - **The rest and the union** are built at every offset, within the walls' area times the
//!   zone of the closed form. At one zone the hole's rim circle lies a zone, to the float, off
//!   the pin's wall: it was refused `Pcurve` for all three operations until its gap search was
//!   carried on until it decided (PF2681).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, Interference, boolean, interference};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

const R: f64 = 3.0;
const DEEP: f64 = 5.0;
const ZONE: f64 = 1e-5;
const OFFSETS: [f64; 8] = [0.0, 1e-7, 1e-6, 5e-6, 1e-5, 2e-5, 5.9e-4, 1e-2];

fn at(c: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(c[0], c[1], c[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn pin(e: f64) -> Brep {
    cylinder(
        &at([e, 0.0, -2.0]),
        Length::from_mm(R),
        Length::from_mm(9.0),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx)?;
    if done.body.faces().next().is_some() {
        scx_check::contract(&done.body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    }
    Ok(done.body)
}

fn plate() -> Brep {
    let doc = Document::default();
    let solid = block(
        &at([-10.0, -10.0, 0.0]),
        [20.0, 20.0, DEEP].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    run(&solid, &pin(0.0), BooleanOp::Subtract).unwrap()
}

fn measure(b: &Brep) -> (f64, f64) {
    let acc = RelAccuracy::new(1e-9).unwrap();
    let read = |area: bool| {
        let (mut s, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
        if area {
            scx_mass::area(b, acc, &mut s, &mut budget, &stop)
                .unwrap()
                .value
        } else {
            scx_mass::volume(b, acc, &mut s, &mut budget, &stop)
                .unwrap()
                .value
        }
    };
    (read(false), read(true))
}

/// The crescent's area: the pin's disc less the lens it shares with the hole's.
fn crescent(e: f64) -> f64 {
    PI * R * R - (2.0 * R * R * (e / (2.0 * R)).acos() - e / 2.0 * (4.0 * R * R - e * e).sqrt())
}

#[test]
fn a_pin_a_hair_off_its_hole_touches_it_below_the_zone_and_overlaps_from_it() {
    let (plate, doc) = (plate(), Document::default());
    for e in OFFSETS {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = interference(&plate, &pin(e), &mut cx).unwrap();
        if e < ZONE {
            assert!(matches!(got, Interference::Touch { .. }), "{e}: {got:?}");
        } else {
            assert!(matches!(got, Interference::Overlap { .. }), "{e}: {got:?}");
        }
    }
}

#[test]
fn a_pin_a_hair_off_its_hole_meets_it_in_the_crescent_or_is_refused() {
    let plate = plate();
    let (plate_v, _) = measure(&plate);
    let pin_v = PI * R * R * 9.0;
    for e in OFFSETS {
        let common = DEEP * crescent(e);
        let band = |area: f64| ZONE * area;
        // The rest and the union, in both orders where they differ.
        for (op, want) in [
            (BooleanOp::Subtract, plate_v - common),
            (BooleanOp::Union, plate_v + pin_v - common),
        ] {
            let body = run(&plate, &pin(e), op).unwrap_or_else(|x| panic!("{e} {op:?}: {x:?}"));
            let (v, a) = measure(&body);
            assert!(
                (v - want).abs() <= band(a),
                "{e} {op:?}: {v} against {want}"
            );
        }
        let got = run(&plate, &pin(e), BooleanOp::Intersect);
        match e {
            0.0 => assert_eq!(got.unwrap().faces().count(), 0, "a pin in its own hole"),
            e if e <= ZONE => assert!(
                matches!(
                    got,
                    Err(BooleanError::Refused(
                        BooleanRefusal::ThinnerThanResolution { .. }
                    ))
                ),
                "{e}: {:?}",
                got.map(|b| b.faces().count())
            ),
            e => {
                let (v, a) = measure(&got.unwrap());
                // Twice the zone: the crescent's tips, past where it is a zone wide, are one
                // place with the walls (3 sqrt 3 e r of 2 e r: the pin's 6 faces keep them).
                let tol = if e < 1e-4 { band(a) } else { 1e-6 * common };
                assert!((v - common).abs() <= tol, "{e}: {v} against {common}");
            }
        }
    }
}
