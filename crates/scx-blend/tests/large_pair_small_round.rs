// Written for solidcorex. Apache-2.0.
//! Two large rounds and a small one at a corner of a cube (issue 704): 20, 20 and 2 on the three edges of one
//! corner of a cube of side 100, the small one on each of the three edges and the three picks in every order.
//! One test for each edge and each mode: the full check takes most of the time.
//!
//! The rounds of 20 meet in a mitre, and the small ball rolls down its own edge and on along the crease of the
//! two until that ends in the third face. What is left, worked out without the kernel:
//!
//! - each round of 20 takes `(1 - π/4) 20² 100`, and both take the same `20³ (2 - π/2 - 1/3)` at the corner:
//!   16401.184209;
//! - the round of 2 takes `(1 - π/4) 2² 80` down to where the crease begins: 68.672588;
//! - along the crease the centre of the ball goes down `(20 - 18 cos a, 20 - 18 cos a, 20 - 18 sin a)`. The
//!   section square to that path, between the ball's two feet, the ball and the rounds' cylinders, swept with the
//!   path's own bend by Gauss quadrature (60 points each way): 10.879216.
//!
//! The rest of the cube is 983519.263987.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

const LEFT: f64 = 983_519.263_987;

const ORDERS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The edge of `b` along the axis `axis` from the origin.
fn along(b: &Brep, axis: usize) -> EdgeId {
    let on = |p: Point3| {
        let mut c = p.to_array();
        c[axis] = 0.0;
        c.iter().all(|x| x.abs() < 1e-9)
    };
    let found = b
        .edges()
        .find(|e| [e.start(), e.end()].iter().all(|v| on(v.point())));
    found.unwrap().id()
}

fn left(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let budget = &mut Budget::unlimited();
    let v = volume(b, accuracy, &mut scratch, budget, &stop);
    v.unwrap().value
}

/// The round of 2 on the edge along the axis `small`, the three picked in every order.
fn in_every_order(small: usize, proofs: Proofs) {
    let size = [Length::from_mm(100.0); 3];
    let cube = with(proofs, |cx| scx_make::block(&Frame::WORLD, size, cx));
    let cube = cube.unwrap().body;
    let asks = [0, 1, 2].map(|axis| BlendAsk {
        edges: vec![along(&cube, axis)],
        size: Size::Radius(Length::from_mm(if axis == small { 2.0 } else { 20.0 })),
        section: Section::Circle,
    });
    for order in ORDERS {
        let what = format!("2 on the axis {small}, picked {order:?}, {proofs:?}");
        let picked = order.map(|i| asks[i].clone());
        let made = with(proofs, |cx| blend(&cube, &picked, cx));
        let body = made.unwrap_or_else(|e| panic!("{what}: {e:?}")).done.body;
        let v = left(&body);
        assert!((v - LEFT).abs() <= 1e-5, "{what}: {v}");
        let found = with(proofs, |cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
        assert!(found.is_clean(), "{what}: {found:?}");
        assert_eq!(found.class, Class::Solid, "{what}");
    }
}

#[test]
fn a_small_round_along_x_runs_on_down_the_crease_of_two_large_ones_sampled() {
    in_every_order(0, Proofs::Sample);
}

#[test]
fn a_small_round_along_y_runs_on_down_the_crease_of_two_large_ones_sampled() {
    in_every_order(1, Proofs::Sample);
}

#[test]
fn a_small_round_along_z_runs_on_down_the_crease_of_two_large_ones_sampled() {
    in_every_order(2, Proofs::Sample);
}

#[test]
fn a_small_round_along_x_runs_on_down_the_crease_of_two_large_ones_proved() {
    in_every_order(0, Proofs::Prove);
}

#[test]
fn a_small_round_along_y_runs_on_down_the_crease_of_two_large_ones_proved() {
    in_every_order(1, Proofs::Prove);
}

#[test]
fn a_small_round_along_z_runs_on_down_the_crease_of_two_large_ones_proved() {
    in_every_order(2, Proofs::Prove);
}
