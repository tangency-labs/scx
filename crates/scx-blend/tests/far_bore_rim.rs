// Written for solidcorex. Apache-2.0.
//! A block cut in two at a partition, each part drilled by the same drill, and joined again, far
//! from the origin: one pick on the bore's rim chamfers or rounds the whole rim, as it does near
//! the origin (row PF9599, #607). While a vertex was left where the parts met, the pick was one
//! piece of the rim, and only that piece was blended, without a word. The pin blends the piece at
//! every place (`bug:rejoined-bore-rims-left-in-pieces`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const SIZE: f64 = 0.05;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The 10 x 10 x 4 block at `f`, cut at x = 9.75, drilled 1 in radius at (8.9, 5), joined again.
fn rejoined(f: &Frame) -> Brep {
    let doc = Document::default();
    let sub = |o: [f64; 3]| {
        let at = f.origin() + f.x().as_vec() * o[0] + f.y().as_vec() * o[1] + f.z().as_vec() * o[2];
        Frame::new(at, f.z().as_vec(), f.x().as_vec()).unwrap()
    };
    let drill = made::cylinder(&sub([8.9, 5.0, -1.0]), mm(1.0), mm(6.0), &doc)
        .unwrap()
        .body;
    let part = |a: f64, b: f64| {
        let block = made::block(&sub([a, 0.0, 0.0]), [b - a, 10.0, 4.0].map(mm), &doc)
            .unwrap()
            .body;
        joined(&block, &drill, BooleanOp::Subtract)
    };
    joined(&part(0.0, 9.75), &part(9.75, 10.0), BooleanOp::Union)
}

/// The edges on the rim in the block's top.
fn top_rim(body: &Brep, f: &Frame) -> Vec<EdgeId> {
    let height = |q: Point3| (q - f.origin()).dot(f.z().as_vec());
    body.edges()
        .filter(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                if (height(c.frame().origin()) - 4.0).abs() < 1e-3)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

#[test]
fn one_pick_blends_a_rejoined_bores_whole_rim() {
    let block = 400.0 - 4.0 * PI;
    // The cone frustum from the rim out to the chamfer, less the bore in it.
    let wide = 1.0 + SIZE;
    let chamfer = PI * SIZE * ((wide * wide + wide + 1.0) / 3.0 - 1.0);
    // The spandrel between the walls and the quarter circle, turned about the bore's axis
    // (Pappus): the square to the quarter circle's centre, less the quarter disc.
    let quarter = PI * SIZE * SIZE / 4.0;
    let first = SIZE * SIZE * SIZE / 2.0 - quarter * (SIZE - 4.0 * SIZE / (3.0 * PI));
    let round = 2.0 * PI * ((SIZE * SIZE - quarter) + first);
    let frames = [
        (Vec3::Z, Vec3::X),
        (Vec3::new(0.36, 0.48, 0.8), Vec3::new(0.8, -0.6, 0.0)),
    ];
    for at in [Point3::ORIGIN, Point3::new(630000.0, -220500.0, 693000.0)] {
        for (z, x) in frames {
            let f = Frame::new(at, z, x).unwrap();
            let body = rejoined(&f);
            let pick = top_rim(&body, &f)[0];
            for (size, section, taken) in [
                (
                    Size::Chamfer(Chamfer::Equal(mm(SIZE))),
                    Section::Chord,
                    chamfer,
                ),
                (Size::Radius(mm(SIZE)), Section::Circle, round),
            ] {
                let ask = BlendAsk {
                    edges: vec![pick],
                    size,
                    section,
                };
                let doc = Document::default();
                let done = blend_with(
                    &body,
                    &[ask],
                    &BlendOptions::default(),
                    &mut PlainCx::new().cx(&doc),
                )
                .unwrap()
                .done;
                let got = volume(
                    &done.body,
                    RelAccuracy::new(1e-10).unwrap(),
                    &mut scx_brep::op::Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                let want = block - taken;
                assert!((got - want).abs() < 1e-6, "{at:?} {z:?}: {got} for {want}");
            }
        }
    }
}
