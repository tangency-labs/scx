// Written for solidcorex. Apache-2.0.
//! A pin's end tilted under the resolution against a block's face (PF3191).
//!
//! A cylinder of radius 0.07 and height 0.14 hangs from the bottom face `z = 0` of the block
//! `[-2, 2]^2 x [0, 1]`, its axis tilted `t` about x through its foot, so its end cap leans
//! `t` against the face: the cap crosses the face along a chord through its middle, at most
//! `0.07 sin t` off it. For `t` up to 1e-4 that is under the resolution over the whole cap,
//! so the cap and the face are one place there (Brett's 12-10 sub-resolution ruling, (a)):
//! the union is one solid, the pin joined to the block along its rim. The two planes were
//! read as one only from the block's face's extent, where they part by up to `2 sin t`, so
//! stage 4 cut the cap along the chord and kept two sub-resolution wedges, a lens shell the
//! build could not link (`Defect(Build)`). The pin builds the same one solid.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

const R: f64 = 0.07;
const H: f64 = 0.14;

/// A frame at `o` whose z is `z`, its x the world's x made square to it.
fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let zz = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let x = x - zz * (x.dot(zz) / zz.dot(zz));
    Frame::new(Point3::new(o[0], o[1], o[2]), zz, x).unwrap()
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body
}

fn contract(body: &Brep, contacts: Contacts) -> Result<(), String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(body, &mut cx, contacts)
        .map(|_| ())
        .map_err(|e| format!("{e:?}"))
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-13).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn block() -> Brep {
    let mm = Length::from_mm;
    made::block(
        &frame([-2.0, -2.0, 0.0], [0.0, 0.0, 1.0]),
        [4.0, 4.0, 1.0].map(mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// A pin of radius `R` and height `H` from its foot at `(1.5, y, -H)`, its axis tilted `t`
/// about x.
fn pin(y: f64, t: f64) -> Brep {
    made::cylinder(
        &frame([1.5, y, -H], [0.0, fmath::sin(t), fmath::cos(t)]),
        Length::from_mm(R),
        Length::from_mm(H),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// How far the union's volume may stand from the block's and the pin's summed: the two
/// wedges between the cap and the face, each the half disc's first moment times `sin t`.
fn wedges(t: f64) -> f64 {
    2.0 * (2.0 * R * R * R / 3.0) * fmath::sin(t)
}

/// The block and one tilted pin, in both orders: one manifold solid, no edge of four fins,
/// the summed volume within the wedges the face and the cap close over.
#[test]
fn a_pin_end_tilted_under_the_resolution_joins_the_face() {
    for t in [1e-5, 3e-5, 1e-4] {
        let (a, b) = (block(), pin(0.07, t));
        for (x, y, order) in [(&a, &b, "block pin"), (&b, &a, "pin block")] {
            let what = format!("t {t:e} {order}");
            let body = union(x, y);
            assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
            contract(&body, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_eq!(body.faces().count(), 8, "{what}");
            let (got, want) = (volume(&body), 16.0 + PI * R * R * H);
            assert!(
                (got - want).abs() <= wedges(t) + 1e-12,
                "{what}: volume {got} against {want}"
            );
        }
    }
}

/// Past the resolution the cap crosses the face: the chord is cut, the cap's half above
/// the face goes, and the union is one solid. Near the chord's ends a short arc of the rim
/// (7e-5 long at 1e-3) lies within the resolution of the face and keeps an edge of four
/// fins, valid only under `Contacts::Radial` (PF3238, as on main before PF3191).
#[test]
fn a_pin_end_tilted_past_the_resolution_crosses_the_face() {
    let t = 1e-3;
    let body = union(&block(), &pin(0.07, t));
    assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1);
    contract(&body, Contacts::Radial).unwrap();
    let got = volume(&body);
    let want = 16.0 + PI * R * R * H - wedges(t) / 2.0;
    // within the sub-resolution slivers by the chord (5.4e-10 measured)
    assert!((got - want).abs() <= 1e-9, "{got} against {want}");
}

/// The case PF3191 was found on: two pins touching along a line, the second tilted 1e-5 or
/// 3e-5 rad about x, united with the block one after the other. One solid, its volume the
/// block's and the pins' (the pin builds the same: 16.004310265120832 at 1e-5).
#[test]
fn two_touching_pins_one_tilted_under_the_resolution_unite_with_a_block() {
    for t in [1e-5, 3e-5] {
        let body = union(&union(&block(), &pin(-0.07, 0.0)), &pin(0.07, t));
        assert_eq!(
            body.regions().filter(|r| r.is_solid()).count(),
            1,
            "t {t:e}"
        );
        contract(&body, Contacts::Radial).unwrap_or_else(|e| panic!("t {t:e}: {e}"));
        let (got, want) = (volume(&body), 16.0 + 2.0 * PI * R * R * H);
        assert!(
            (got - want).abs() <= wedges(t) + 1e-9,
            "t {t:e}: volume {got} against {want}"
        );
    }
}
