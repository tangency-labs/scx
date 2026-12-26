// Written for solidcorex. Apache-2.0.
//! Row PF8525: a saved body whose corner ball is a net with its pole a rounding apart is moved out,
//! and shelled. The block of 35.7 x 14.7 x 4.3 has the three edges at one corner rounded 0.7; its record
//! keeps the ball's homogeneous points, whose quotients on the pole's side are points a rounding
//! apart. Moved by `d` it is the block `2 d` larger each way, its rounds of radius `0.7 + d`, in closed
//! form. The file does not say that the side is a point, so what is made owes `Owed::LegacyPole`.

use core::f64::consts::PI;
use std::io::Read as _;

use serde_json::Value as Json;

use super::pin_record::tree;
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::units::Length;
use scx_offset::Join;
use scx_surface::Surface;

fn opened() -> Brep {
    let path = super::pin_cases::pin_tests().join("fillets/bodies/c19cc33a3ec48177.bodies.json.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, Json> = serde_json::from_str(&text).unwrap();
    let r = scx_import_sc::record::Brep::from_value(&tree(&all["b0"]).unwrap()).unwrap();
    let doc = Document::default();
    scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// Whether `b` says that it rests on a pole its file does not state.
fn owes(b: &Brep) -> bool {
    let of = |n: &Basis| matches!(n, Basis::Sampled { owed } if *owed == Owed::LegacyPole);
    b.noted().iter().any(of)
}

/// The block's volume with every face moved out by `d`: the box less, along each round, its square
/// corner past the quarter disc, and at the corner the cube past the ball's octant.
fn moved_by(d: f64) -> f64 {
    let [a, b, c] = [35.7, 14.7, 4.3].map(|x| x + 2.0 * d);
    let r = 0.7 + d;
    a * b * c - (1.0 - PI / 4.0) * r * r * (a + b + c - 3.0 * r) - (1.0 - PI / 6.0) * r * r * r
}

fn holds(what: &str, body: &Brep, faces: usize, want: f64) {
    let accuracy = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    let got = scx_mass::volume(body, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value;
    // the record's vertices stand within 8e-5 of its curves; the volume is read far closer
    assert!((got - want).abs() < 1e-5, "{what}: {got} for {want}");
    assert_eq!(body.faces().len(), faces, "{what}");
    let doc = Document::default();
    let report = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    assert!(report.list.is_empty(), "{what}: {report:?}");
}

#[test]
fn a_saved_block_whose_corner_ball_has_a_rounded_pole_is_moved_and_shelled() {
    let body = opened();
    let nets: Vec<_> = body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some((n.pole_factors().len(), n.smooth_poles().len())),
            _ => None,
        })
        .collect();
    assert_eq!(nets, [(0, 1)], "the ball is a net, its pole an estimate");
    assert!(!owes(&body), "the net itself is no estimate");
    holds("as saved", &body, 10, moved_by(0.0));
    let doc = Document::default();
    let all: Vec<_> = body
        .faces()
        .map(|f| (f.id(), Length::from_mm(0.05)))
        .collect();
    let out = scx_offset::offset_faces(&body, &all, Join::Extend, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    holds("moved out", &out, 10, moved_by(0.05));
    assert!(owes(&out), "moved out");
    let shell = scx_offset::shell(
        &body,
        &[],
        Length::from_mm(-0.1),
        Join::Extend,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    holds("shelled", &shell, 20, moved_by(0.0) - moved_by(-0.1));
    assert!(owes(&shell), "shelled");
}
