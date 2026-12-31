// Written for solidcorex. Apache-2.0.
//! The pin's #38532 (`boolean_after_measuring.rs`, row PF8063): a prism read from a file whose straight edges are
//! written bowed off their faces, up to 0.0082 mm, combined with a box. The result is the same whether or not the
//! prism was measured before. Truth: closed forms of the prism of the corners.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::{ReadOptions, import};
use scx_testkit::bodies::made::block;

mod prisms;
use prisms::prism;

/// The one body of `text`, read anew.
fn read(text: &str, doc: Document) -> Brep {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let read = import(&ex, &ReadOptions::default(), &mut PlainCx::new().cx(&doc)).unwrap();
    let [built] = read.built.as_slice() else {
        panic!("one body: {:?}", read.built.len());
    };
    built.body.clone()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `op` of the box `lo` to `hi` and the prism builds at `want`, and is one body whether or not the prism was measured.
fn same_either_way(text: &str, [lo, hi]: [[f64; 3]; 2], op: BooleanOp, want: f64) {
    let doc = Document::default();
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(Length::from_mm);
    let tool = block(&at, size, &doc).unwrap().body;
    let made = [false, true].map(|measured| {
        let part = read(text, doc);
        if measured {
            assert!(volume(&part) > 0.0);
        }
        let mut plain = PlainCx::new();
        let made = boolean(&tool, &part, op, &mut plain.cx(&doc)).unwrap().body;
        let v = volume(&made);
        assert!((v - want).abs() < 1e-5 * want, "{v} for {want}");
        let found = scx_check::check(&made, &mut plain.cx(&doc), Scope::Full).unwrap();
        assert!(
            found.list.is_empty() && found.class == Class::Solid,
            "{found:?}"
        );
        let wide = made
            .edges()
            .filter_map(scx_brep::Edge::accuracy)
            .map(|a| a.acc.length().mm())
            .fold(0.0, f64::max);
        [v, wide].map(f64::to_bits)
    });
    assert_eq!(made[0], made[1]);
}

/// All but one of its eight edges bowed 0.00819 mm off the faces; the box holds the whole base and ends 9.187 up it.
#[test]
fn an_intersection_is_the_same_whether_or_not_the_part_was_measured_before() {
    let base = [
        [0.0, 0.0],
        [4.177_784, 19.558_786],
        [-3.773_758, 21.257_247],
        [-7.951_541, 1.698_46],
    ];
    let bow = 0.016_38;
    let text = prism(base, 14.9434, [0.0, bow, bow, bow], [bow; 4]);
    let want = (4.177_784 * 1.698_46 + 19.558_786 * 7.951_541) * 9.187;
    let tool = [[-13.952, -6.0, -8.0], [10.177, 27.257, 9.187]];
    same_either_way(&text, tool, BooleanOp::Intersect, want);
}

/// Four of its edges bowed up to 0.0035 mm off the faces. The two volumes are the prism's and that of its part in the
/// box, from its outline clipped by the box's.
#[test]
fn a_join_is_the_same_whether_or_not_the_part_was_measured_before() {
    let base = [
        [-11.809_548, -5.017_024],
        [8.086_037, -7.327_296],
        [11.809_548, 5.017_024],
        [-8.086_037, 7.327_296],
    ];
    let up = [0.0, 0.003_445, 0.006_97, 0.003_244];
    let text = prism(base, 19.1981, up, [0.006_97, 0.0, 0.0, 0.0]);
    let (lo, hi) = ([-6.87, -16.576, -5.0], [22.71, -0.824, 10.023]);
    let (whole, shared) = (4_880.153_008, 908.635_816);
    let want = (hi[0] - lo[0]) * (hi[1] - lo[1]) * (hi[2] - lo[2]) + whole - shared;
    same_either_way(&text, [lo, hi], BooleanOp::Union, want);
}
