// Written for solidcorex. Apache-2.0.
//! Row `PF8722`: bodies the pin's tests saved, hollowed 0.1 with no face open, which the pin
//! builds and scx refused.
use std::io::Read as _;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::units::Length;

/// The shell of body `b0` of `file`: its volume, its faces and the body's.
fn hollowed(file: &str) -> (f64, usize, usize) {
    let gz = std::fs::File::open(super::pin_cases::dir().join(file)).unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, serde_json::Value> = serde_json::from_str(&text).unwrap();
    let tree = super::pin_record::tree(&all["b0"]).unwrap();
    let r = scx_import_sc::record::Brep::from_value(&tree).unwrap();
    let doc = Document::default();
    let body = scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let wall = Length::from_mm(-0.1);
    let made = scx_offset::shell(&body, &[], wall, scx_offset::Join::Extend, &mut cx)
        .unwrap()
        .body;
    let found = scx_check::check(&made, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{file}: {:?}", found.list);
    let volume = scx_mass::volume(
        &made,
        scx_mass::RelAccuracy::new(1e-8).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (volume, made.faces().count(), body.faces().count())
}

/// A hexagonal prism of side 36, 40 high, every edge rounded 4, with a hexagonal socket 31 up
/// its foot on the lines where the foot's rounds turn level. The volume is worked out from the
/// two prisms and the strip of round under the grown socket.
#[test]
fn a_socket_on_the_foots_corner_balls() {
    let (v, faces, before) =
        hollowed("kernel_cases/fillets/22186-inside-round-in-a-hexagonal-socket.bodies.json.gz");
    assert!((v - 2_031.659_795_81).abs() < 1e-3, "{v}");
    assert_eq!((faces, before), (88, 44));
}

/// A block with two bosses, one outlined by rounds of radius 1 and 6 that touch to 5e-13. The
/// volume is the pin's own, 788.4239454.
#[test]
fn rounds_of_one_outline_that_touch_to_a_rounding() {
    let (v, faces, before) = hollowed("pin_tests/booleans/bodies/3c22d65739d8992e.bodies.json.gz");
    assert!((v - 788.423_945_4).abs() < 1e-3, "{v}");
    assert_eq!((faces, before), (82, 41));
}
