// Written for solidcorex. Apache-2.0.
//! A round of varying radius on the open edge of two crossing cylinders, cut in half by the plane
//! through both axes. The edge meets the end face at a right angle, so any radius that fits
//! beside the edge ends there.
//!
//! The curve of such an edge is cut off at a knot, which may lie a few floats off the edge's end.
//! The law's table of lengths had a piece of its own between the two, and the round was refused at
//! that end with a constant radius it can have.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_blend::{BlendAsk, EdgeLaw, Size};
use scx_boolean::BooleanOp;
use scx_brep::{Brep, EdgeId, VertexId};
use scx_num::vector3d::Vec3;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc::b3::{
    blend, block, close, edge_near, frame, full_clean, mm, op, p3, round_ask, vol, with_cx,
};

/// The half at `y > 0` of a cylinder of radius `a` along z and one of radius `b` out of it
/// along x, joined or, as a bore, taken away.
fn half(a: f64, b: f64, bore: bool) -> Brep {
    let cylinder = |base, z, x, r, h| {
        with_cx(|cx| scx_make::cylinder(&frame(base, z, x), mm(r), mm(h), cx))
            .unwrap()
            .body
    };
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let large = cylinder(p3(0.0, 0.0, -2.0 * a), z, -x, a, 4.0 * a);
    let small = cylinder(p3(0.0, 0.0, 0.0), x, z, b, 2.5 * a);
    let how = if bore {
        BooleanOp::Subtract
    } else {
        BooleanOp::Union
    };
    let front = block([-10.0 * a, 0.0, -10.0 * a], [10.0 * a, 20.0 * a, 10.0 * a]);
    op(&op(&large, &small, how), &front, BooleanOp::Intersect)
}

/// The edge between the two walls, and its end below.
fn joint(body: &Brep, a: f64, b: f64) -> (EdgeId, VertexId) {
    let foot = p3((a * a - b * b).sqrt(), b, 0.0);
    let edge = edge_near(body, foot, 1e-4);
    let ends = body.edge(edge).unwrap().ends();
    let low = ends.map(|v| (v, body.vertex(v).unwrap().point().z));
    let [(first, z0), (second, z1)] = low;
    (edge, if z0 < z1 { first } else { second })
}

/// A radius from `r[0]` at `from` to `r[1]`, level at both ends.
fn level(r: [f64; 2], round: LawRound, from: VertexId) -> Size {
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let radii = [r[0], r[0], r[1], r[1]].map(mm);
    let law = EdgeLaw::bspline(Measure::Radius, round, 3, &knots, &radii, from).unwrap();
    Size::Law(Arc::new(law))
}

/// The change of volume lies between those of the two constant radii, and is the same with the
/// law the other way round, the body its own mirror image.
fn built(a: f64, b: f64, bore: bool, round: LawRound) {
    let what = format!("{a} {b} {bore} {round:?}");
    let body = half(a, b, bore);
    let (edge, from) = joint(&body, a, b);
    let change = |ask: BlendAsk| {
        let out = blend(&body, &[ask]).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        full_clean(&out, &what);
        (vol(&out) - vol(&body)).abs()
    };
    let varying = |r| {
        change(BlendAsk {
            edges: vec![edge],
            size: level(r, round, from),
            section: Section::Circle,
        })
    };
    let [least, most] = [0.5, 0.55].map(|r| change(round_ask(vec![edge], r)));
    let (up, down) = (varying([0.5, 0.55]), varying([0.55, 0.5]));
    assert!(least < up && up < most, "{what}: {least} {up} {most}");
    close(up, down, 1e-6, &what);
}

#[test]
fn half_tees() {
    for (a, b) in [
        (10.0, 3.0),
        (10.0, 6.0),
        (12.0, 3.6),
        (20.0, 6.0),
        (20.0, 6.1),
    ] {
        built(a, b, false, LawRound::RollingBall);
    }
    built(10.0, 3.0, false, LawRound::CrossSection);
}

#[test]
fn half_bores() {
    for (a, b) in [(10.0, 3.0), (20.0, 6.0)] {
        built(a, b, true, LawRound::RollingBall);
    }
}
