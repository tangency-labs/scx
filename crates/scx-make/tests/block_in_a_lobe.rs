// Written for solidcorex. Apache-2.0.
//! Row PF10772: a small block wholly inside a user's lobe, one closed spline pulled up 10, is
//! cut out of it and joined into it. Which side the block is on is read by a ray that may cross
//! the lobe's one wall three times, the first time close to the wall's own end. Under Sample
//! that crossing was missed for blocks 0.7 to 1.8 along from the corner: read as outside, the
//! block was not cut out, and joined it stayed a second solid.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_make::{Span, block, extrude_drawn};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::hash::Rng;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The outline's control points, the last the first again; its area is 400 / 7.
const LOBE: [[f64; 2]; 5] = [
    [0.0, 0.0],
    [0.0, -10.0],
    [30.0, 30.0],
    [-10.0, 0.0],
    [0.0, 0.0],
];

/// The outline's point at `u` and its unit normal into the material.
fn inward(u: f64) -> (Point2, Vec2) {
    let mut c = LOBE.map(|[x, y]| Vec2::new(x, y)).to_vec();
    while c.len() > 2 {
        c = c.windows(2).map(|w| w[0] * (1.0 - u) + w[1] * u).collect();
    }
    let along = c[1] - c[0];
    (
        Point2::ORIGIN + c[0] * (1.0 - u) + c[1] * u,
        Vec2::new(-along.y, along.x) * (1.0 / along.length()),
    )
}

#[test]
fn a_block_inside_a_lobe_is_cut_out_and_joined_in() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let outline = Segment::bezier(&LOBE.map(|[x, y]| Point2::new(x, y))).unwrap();
    let drawn = Region::drawn(vec![outline], vec![], doc.resolution()).unwrap();
    let whole = 4000.0 / 7.0;
    let mut wrong = Vec::new();
    for (proofs, blocks) in [(Proofs::Prove, 5), (Proofs::Sample, 60)] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let span = Span::new(mm(0.0), mm(10.0));
        let part = extrude_drawn(&drawn, &Frame::WORLD, span, &mut cx)
            .unwrap()
            .body;
        let mut rng = Rng::new(0x10772);
        for _ in 0..blocks {
            let mut r = |lo: f64, hi: f64| lo + (hi - lo) * rng.next_f64();
            let (u, deep, z) = (r(0.02, 0.07), r(0.02, 0.3), r(0.1, 6.0));
            let (at, into) = inward(u);
            let (p, side) = (at + into * deep, 0.4 * deep);
            let origin = Point3::new(p.x - side / 2.0, p.y - side / 2.0, z);
            let frame = Frame::new(origin, Vec3::Z, Vec3::X).unwrap();
            let small = block(&frame, [mm(side); 3], &mut cx).unwrap().body;
            let bite = side * side * side;
            for (op, want) in [
                (BooleanOp::Subtract, whole - bite),
                (BooleanOp::Union, whole),
            ] {
                let made = boolean(&part, &small, op, &mut cx).unwrap().body;
                let mut budget = Budget::unlimited();
                let asked = RelAccuracy::new(1e-12).unwrap();
                let got = volume(&made, asked, &mut Scratch::new(), &mut budget, &stop);
                let got = got.unwrap().value;
                if (got - want).abs() > 0.1 * bite {
                    wrong.push(format!("{proofs:?} {op:?} u {u} deep {deep} z {z}: {got}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}: {wrong:#?}", wrong.len());
}
