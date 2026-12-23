// Written for solidcorex. Apache-2.0.
//! Row PF6664: Booleans on the two recorded bodies whose balls are nets with a pole that is one point by
//! rounding only. A ball's face that reaches such a pole keeps its net in the result, since the net's
//! side is not proved there; one that stops short of it is written as its sphere. Either way the
//! Boolean builds, clean, and its two parts are the body.

use std::io::Read as _;

use serde_json::Value as Json;

use super::pin_record::tree;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn opened(record: &str) -> Brep {
    let doc = Document::default();
    let path =
        super::pin_cases::pin_tests().join(format!("fillets/bodies/{record}.bodies.json.gz"));
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, Json> = serde_json::from_str(&text).unwrap();
    let r = scx_import_sc::record::Brep::from_value(&tree(&all["b0"]).unwrap()).unwrap();
    let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut cx)
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `record`'s body cut by the block over the lower `share` of its box across `axis`: both parts build,
/// are clean solids, and together are the body.
fn halved(record: &str, axis: usize, share: f64, scope: Scope) {
    let doc = Document::default();
    let body = opened(record);
    let b = body.bounding_box().unwrap();
    let at = |p: Point3| [p.x, p.y, p.z];
    let (lo, hi) = (at(b.min()), at(b.max()));
    let (from, mut to) = (lo.map(|x| x - 1.0), hi.map(|x| x + 1.0));
    to[axis] = lo[axis] + share * (hi[axis] - lo[axis]);
    let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let origin = Point3::new(from[0], from[1], from[2]);
    let frame = Frame::new(origin, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let size = [0, 1, 2].map(|k: usize| Length::from_mm(to[k] - from[k]));
    let tool = scx_make::block(&frame, size, &mut cx).unwrap().body;
    let whole = volume(&body);
    let parts = [BooleanOp::Intersect, BooleanOp::Subtract].map(|op| {
        let part = boolean(&body, &tool, op, &mut cx).unwrap().body;
        let report = scx_check::check(&part, &mut cx, scope).unwrap();
        assert_eq!(
            report.class,
            Class::Solid,
            "{record} {axis} {op:?}: {report:?}"
        );
        assert!(report.list.is_empty(), "{record} {axis} {op:?}: {report:?}");
        part
    });
    let sum: f64 = parts.iter().map(volume).sum();
    assert!(
        (sum - whole).abs() <= 1e-9 * whole,
        "{record} {axis}: {sum} {whole}"
    );
}

#[test]
fn a_housing_whose_corner_balls_have_rounded_poles_is_cut_in_two() {
    for axis in 0..3 {
        halved("38b885776a5d1f5e", axis, 0.47, Scope::Import);
    }
}

#[test]
fn a_ball_slice_with_a_rounded_pole_is_cut_in_two() {
    for axis in 0..3 {
        halved("58b9c54f205c22ec", axis, 0.47, Scope::Full);
    }
}
