// Written for solidcorex. Apache-2.0.
//! Two rods of radius 25 and length 100 that cross at right angles about one middle (issue #704): what they
//! share and the two together, with the edges between them rounded by 2. The edges run out into two points at
//! the poles, where the rods touch and the angle between them is none.
//!
//! Each volume is worked out beforehand, in two ways that agree to 1e-7:
//!
//! - What the rods share, rounded, is all that a ball of 2 reaches inside it: the same shape at the radius
//!   q = 23, grown by 2. Steiner's formula for a convex body gives
//!   `16 q^3 / 3 + 16 q^2 2 + M 4 + 4 pi 8 / 3` with `M = 8 q + 4 q ∫ acos(sin^2 t) sqrt(1 + sin^2 t) dt` over a
//!   quarter turn.
//! - The integral of `p . n / 3` over the boundary: the rods up to where the ball touches them, the rounds as
//!   canals about the ellipses that its middle runs on, at 23 inside and 27 outside, and the rods' ends.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

/// What the rods share, sharp: `16 r^3 / 3`.
const SHARED: f64 = 16. * 25. * 25. * 25. / 3.;
/// The same, rounded.
const SHARED_ROUND: f64 = 83_224.666_998;
/// The two together, sharp.
const TOGETHER: f64 = 2. * PI * 625. * 100. - SHARED;
/// The two together, rounded.
const TOGETHER_ROUND: f64 = 309_473.408_096;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn run<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `b` passes the full check and has the volume `want` to within `off`.
fn is(b: &Brep, want: f64, off: f64, name: &str) {
    let checked = run(Proofs::Sample, |cx| {
        scx_check::check(b, cx, scx_check::Scope::Full)
    });
    let checked = checked.unwrap();
    assert!(checked.list.is_empty(), "{name}: {:?}", checked.list);
    let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let v = scx_mass::volume(b, acc, &mut scratch, &mut budget, &Stop::new());
    let v = v.unwrap().value;
    assert!((v - want).abs() < off, "{name}: {v} not {want}");
}

/// The rods along x and y, each with its seam at the angle 0 of `seams`, put together by `op`.
fn crossed(op: BooleanOp, seams: [Vec3; 2]) -> Brep {
    let rod = |axis: Vec3, seam: Vec3| {
        let at = Frame::new(Point3::ORIGIN - axis * 50., axis, seam).unwrap();
        run(Proofs::Sample, |cx| {
            scx_make::cylinder(&at, mm(25.), mm(100.), cx)
        })
        .unwrap()
        .body
    };
    let [a, b] = [rod(Vec3::X, seams[0]), rod(Vec3::Y, seams[1])];
    run(Proofs::Sample, |cx| boolean(&a, &b, op, cx))
        .unwrap()
        .body
}

/// The edges of `b` between the rods: all along x = y or x = -y.
fn between(b: &Brep) -> Vec<EdgeId> {
    let on = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        (1..8).all(|k| {
            let p =
                curve.point(interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.);
            (p.x.abs() - p.y.abs()).abs() < 1e-6
        })
    };
    b.edges().filter(on).map(scx_brep::Edge::id).collect()
}

fn rounded(b: &Brep, edges: Vec<EdgeId>, proofs: Proofs) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(2.)),
        section: Section::Circle,
    };
    run(proofs, |cx| blend(b, &[ask], cx)).unwrap().done.body
}

/// The seams through the poles, where the edges run out.
const POLES: [Vec3; 2] = [Vec3::Z, Vec3::Z];
/// The seams in the plane of the axes, where they cut the edges of the two together.
const ACROSS: [Vec3; 2] = [Vec3::Y, Vec3::X];

/// All the edges between the rods rounded, by samples: `sharp` before and `round` after. One body a test, as
/// its full check takes the longest.
fn all_rounded(op: BooleanOp, seams: [Vec3; 2], sharp: f64, round: f64) {
    let b = crossed(op, seams);
    is(&b, sharp, 1e-6, "sharp");
    let edges = between(&b);
    assert!(edges.len() >= 4, "{edges:?}");
    is(&rounded(&b, edges, Proofs::Sample), round, 1e-3, "rounded");
}

/// One edge of the four, proved: a quarter of what all four take off or fill.
fn one_proved(op: BooleanOp, sharp: f64, round: f64) {
    let b = crossed(op, POLES);
    let mut edges = between(&b);
    assert_eq!(edges.len(), 4);
    edges.truncate(1);
    let b = rounded(&b, edges, Proofs::Prove);
    is(&b, sharp + (round - sharp) / 4., 1e-5, "one edge");
}

#[test]
fn what_two_crossed_rods_share_is_rounded() {
    all_rounded(BooleanOp::Intersect, POLES, SHARED, SHARED_ROUND);
}

#[test]
fn what_two_crossed_rods_share_is_rounded_with_the_seams_across() {
    all_rounded(BooleanOp::Intersect, ACROSS, SHARED, SHARED_ROUND);
}

#[test]
fn one_edge_of_what_two_crossed_rods_share_is_rounded_with_proof() {
    one_proved(BooleanOp::Intersect, SHARED, SHARED_ROUND);
}

#[test]
fn two_crossed_rods_together_are_rounded() {
    all_rounded(BooleanOp::Union, POLES, TOGETHER, TOGETHER_ROUND);
}

#[test]
fn two_crossed_rods_together_are_rounded_with_the_seams_across() {
    all_rounded(BooleanOp::Union, ACROSS, TOGETHER, TOGETHER_ROUND);
}

#[test]
fn one_edge_of_two_crossed_rods_together_is_rounded_with_proof() {
    one_proved(BooleanOp::Union, TOGETHER, TOGETHER_ROUND);
}
