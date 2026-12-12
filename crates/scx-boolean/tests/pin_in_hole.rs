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
//! - **The common part** thinner than the resolution is gone (Brett 12-12, PF3173: "if the
//!   geometry being generated is less than the document resolution, it should not exist"):
//!   empty, as the pin answers, but named by a removal warning and recorded with a bound
//!   covering the crescent's closed form. At one zone the crescent is one zone wide, not
//!   proved under the resolution (the 12-10 ruling's (e)), and still refused
//!   `ThinnerThanResolution`; from twice the zone it is built.
//! - **The rest and the union** are built at every offset, within the walls' area times the
//!   zone of the closed form. At one zone the hole's rim circle lies a zone, to the float, off
//!   the pin's wall: it was refused `Pcurve` for all three operations until its gap search was
//!   carried on until it decided (PF2681).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, Interference, NoItems, boolean, interference,
};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder};

const R: f64 = 3.0;
const DEEP: f64 = 5.0;
const ZONE: f64 = 1e-5;
const OFFSETS: [f64; 8] = [0.0, 1e-7, 1e-6, 5e-6, 1e-5, 2e-5, 5.9e-4, 1e-2];

fn at(c: [f64; 3]) -> Frame {
    turned(c, [1.0, 0.0])
}

/// A frame at `c` up z, its x axis along `x` in the xy plane.
fn turned(c: [f64; 3], x: [f64; 2]) -> Frame {
    Frame::new(
        Point3::new(c[0], c[1], c[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(x[0], x[1], 0.0),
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
    run_done(a, b, op).map(|d| d.body)
}

/// The result with its report; a non-empty body held to the contract.
fn run_done(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Done<NoItems>, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx)?;
    if done.body.faces().next().is_some() {
        scx_check::contract(&done.body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    }
    Ok(done)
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

/// SolidCraft's pin: its seam turned 35 degrees off x, 8.5 long from 2 under the plate,
/// its top edge chamfered 0.5 (a cone from radius 3 to 2.5 over its last 0.5).
fn chamfered_pin(e: f64) -> Brep {
    const X: [f64; 2] = [0.8178681931579773, 0.5754056122601738];
    let doc = Document::default();
    let shank = cylinder(
        &turned([e, 0.0, -2.0], X),
        Length::from_mm(R),
        Length::from_mm(8.5),
        &doc,
    )
    .unwrap()
    .body;
    let top = cone(
        &turned([e, 0.0, 6.5], X),
        [Length::from_mm(R), Length::from_mm(2.5)],
        Length::from_mm(0.5),
        &doc,
    )
    .unwrap()
    .body;
    run(&shank, &top, BooleanOp::Union).unwrap()
}

/// SolidCraft's plate: its hole cut by a cylinder with the chamfered pin's seam.
fn turned_plate() -> Brep {
    const X: [f64; 2] = [0.8178681931579773, 0.5754056122601738];
    let doc = Document::default();
    let solid = block(
        &at([-10.0, -10.0, 0.0]),
        [20.0, 20.0, DEEP].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let tool = cylinder(
        &turned([0.0, 0.0, -2.0], X),
        Length::from_mm(R),
        Length::from_mm(9.0),
        &doc,
    )
    .unwrap()
    .body;
    run(&solid, &tool, BooleanOp::Subtract).unwrap()
}

/// Touch below the zone, overlap from it, for `plate` and each offset's `pin`.
fn touches_below_the_zone(plate: &Brep, pin: impl Fn(f64) -> Brep) {
    let doc = Document::default();
    for e in OFFSETS {
        let settings = Settings::new().with_proofs(scx_brep::op::Proofs::Prove);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let got = interference(plate, &pin(e), &mut cx);
        if e < ZONE {
            assert!(
                matches!(got, Ok(Interference::Touch { .. })),
                "{e}: {got:?}"
            );
        } else if e == ZONE {
            // One zone wide to the float: the contact search calls it an overlap, the
            // intersection (where the search cannot decide) a crescent within the zone.
            assert!(
                matches!(
                    got,
                    Ok(Interference::Touch { .. } | Interference::Overlap { .. })
                ),
                "{e}: {got:?}"
            );
        } else {
            assert!(
                matches!(got, Ok(Interference::Overlap { .. })),
                "{e}: {got:?}"
            );
        }
    }
}

#[test]
fn a_pin_a_hair_off_its_hole_touches_it_below_the_zone_and_overlaps_from_it() {
    touches_below_the_zone(&plate(), pin);
}

/// The same with SolidCraft's chamfered pin (PF2681, gate 722): the contact search cannot
/// decide the interiors past the chamfer, so the intersection does, and its crescent below the
/// zone is gone (PF3173), which is no material. In line, the pin's wall
/// closes its loop in the chart 6.7e-16 off where it starts, within the coincidence.
#[test]
fn a_chamfered_pin_a_hair_off_its_hole_touches_it_below_the_zone_and_overlaps_from_it() {
    touches_below_the_zone(&turned_plate(), chamfered_pin);
}

#[test]
fn a_pin_a_hair_off_its_hole_meets_it_in_the_crescent_or_loses_it() {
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
        let got = run_done(&plate, &pin(e), BooleanOp::Intersect);
        match e {
            0.0 => {
                let got = got.unwrap();
                assert_eq!(got.body.faces().count(), 0, "a pin in its own hole");
                assert_eq!(crate::x::removed_named(&got), 0, "a pin in its own hole");
            }
            // Under the zone the crescent is gone, named and recorded (PF3173).
            e if e < ZONE => {
                let got = got.unwrap_or_else(|x| panic!("{e}: {x:?}"));
                crate::x::gone(&got, common, &format!("{e}"));
            }
            e if e <= ZONE => assert!(
                matches!(
                    got,
                    Err(BooleanError::Refused(
                        BooleanRefusal::ThinnerThanResolution { .. }
                    ))
                ),
                "{e}: {:?}",
                got.map(|b| b.body.faces().count())
            ),
            e => {
                let (v, a) = measure(&got.unwrap().body);
                // Twice the zone: the crescent's tips, past where it is a zone wide, are one
                // place with the walls (3 sqrt 3 e r of 2 e r: the pin's 6 faces keep them).
                let tol = if e < 1e-4 { band(a) } else { 1e-6 * common };
                assert!((v - common).abs() <= tol, "{e}: {v} against {common}");
            }
        }
    }
}
