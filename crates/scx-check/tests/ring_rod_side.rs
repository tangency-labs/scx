// Written for solidcorex. Apache-2.0.
//! A ring and a rod that stand in one body as two solids, the rod's lowest line along the ring's top
//! circle (PF5039). The check reads the two walls by the rule the Boolean reads them by: in each other by
//! less than the resolution they are one touch, and that no side of either face cuts the lens
//! between them is asked at five places of it, so both faces owe [`Owed::RingRodSide`]. At the contact
//! itself, or clear of it, nothing is owed; past the resolution the walls are not read as a touch.
#![allow(clippy::unwrap_used)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Document, Draft, Entity};
use scx_check::{Finding, Findings, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, torus};

/// The ring of radii 20 and 5 about `z` and the rod of radius 3 along `x` over its top, `up` clear of
/// it, checked as one body.
fn checked(up: f64) -> Findings {
    let doc = Document::default();
    let mm = Length::from_mm;
    let flat = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(0.8, 0.6, 0.0)).unwrap();
    let on = Point3::new(-40.0, 20.0, 8.0 + up);
    let lying = Frame::new(on, Vec3::X, Vec3::new(0.0, 0.8, 0.6)).unwrap();
    let mut both = Draft::new();
    for part in [
        torus(&flat, mm(20.0), mm(5.0), &doc).unwrap().body,
        cylinder(&lying, mm(3.0), mm(80.0), &doc).unwrap().body,
    ] {
        both.append(&part).unwrap();
    }
    let body = both.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(&body, &mut cx, Scope::Full).unwrap()
}

#[test]
fn a_thin_lens_of_a_ring_and_a_rod_owes_its_sides_in_the_check() {
    for (up, touch, owing) in [
        (1e-3, false, 0),
        (0.0, true, 0),
        (-1e-7, true, 2),
        (-5e-6, true, 2),
    ] {
        let got = checked(up);
        let owed = (got.unchecked.iter())
            .filter(|(at, owed)| matches!(at, Entity::Face(_)) && *owed == Owed::RingRodSide)
            .count();
        assert_eq!(owed, owing, "{up}: {:?}", got.unchecked);
        let met = |f: &Finding| matches!(f, Finding::ShellsTouch { .. });
        assert_eq!(got.list.iter().any(met), touch, "{up}: {:?}", got.list);
    }
}
