// Written for solidcorex. Apache-2.0.
//! A ball cut by a plane, and the same ball cut a little farther out (row PF9820).
//!
//! Both are the unit ball about the origin, the one kept where y > -1e-3, the other where y > 0,
//! so the smaller lies in the larger and the volumes are the ball segment's closed form,
//! `pi (2/3 + h - h^3/3)` for the plane at `-h`. The ball's poles lie along x, y or z in each, so
//! the middle of the one's round face falls on the other's seam in some.
#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The unit ball with its poles along `z`, kept where y is over `-h`.
fn cut(z: Vec3, h: f64) -> Brep {
    let doc = Document::default();
    let x = if z == Vec3::X { Vec3::Y } else { Vec3::X };
    let ball = made::sphere(
        &Frame::new(Point3::ORIGIN, z, x).unwrap(),
        Length::from_mm(1.0),
        &doc,
    );
    let at = Frame::new(Point3::new(-3.0, -h, -3.0), Vec3::Z, Vec3::X).unwrap();
    let half = made::block(&at, [6.0; 3].map(Length::from_mm), &doc);
    run(
        &ball.unwrap().body,
        &half.unwrap().body,
        BooleanOp::Intersect,
    )
}

fn volume(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let tight = RelAccuracy::new(1e-10).unwrap();
    scx_mass::volume(b, tight, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

#[test]
fn a_ball_less_a_copy_cut_farther_in_leaves_the_slice_between() {
    let h = 1e-3;
    let slice = PI * (h - h * h * h / 3.0);
    let half = 2.0 / 3.0 * PI;
    let axes = [Vec3::X, Vec3::Y, Vec3::Z];
    for (p, q) in axes.iter().flat_map(|p| axes.iter().map(move |q| (*p, *q))) {
        let (large, small) = (cut(p, h), cut(q, 0.0));
        for (got, want) in [
            (run(&large, &small, BooleanOp::Subtract), slice),
            (run(&large, &small, BooleanOp::Intersect), half),
        ] {
            let v = volume(&got);
            assert!((v - want).abs() < 1e-8, "poles {p:?} {q:?}: {v} for {want}");
            let doc = Document::default();
            let found = check(&got, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(found.is_clean(), "poles {p:?} {q:?}: {found:?}");
        }
        let doc = Document::default();
        let none = boolean(
            &small,
            &large,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        );
        assert_eq!(none.unwrap().body.faces().count(), 0);
    }
}
