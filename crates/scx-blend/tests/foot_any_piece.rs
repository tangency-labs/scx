// Written for solidcorex. Apache-2.0.
//! Row `PF14546`: seams part a pipe's foot into pieces, and a round asked on any one of them is the
//! one asked on all. Where a seam stood nearer the asked piece's end than the round reaches, it was
//! turned away, and the round stopped at the vertex it left, with no message.
//!
//! - A post under a ball of its own radius: the foot below the smooth rim, an open chain over two
//!   seams, the piece between them shorter than the round. Each pick is held against all the pieces
//!   picked together, whose round was whole before this row too: 21.92449 at 3.1, 24.75282 at 3.3
//!   and 35.91359 at 4.
//! - A plain post, where the foot closes: the round and the chamfer over its chord are held against
//!   the space between the rolling ball (or its chord) and the two walls, integrated along the path
//!   of the ball's centre apart from the kernel.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Proofs, Scratch, Settings};
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_make::{cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::b5::{full_clean_sampled, with_settings};
use crate::sc::mm;

const fn sampled() -> Settings {
    Settings::new().with_proofs(Proofs::Sample)
}

/// A post of radius 10 up z, its seam towards `post`, and a pipe of radius 5 from its middle along
/// x at height `z`, its seam towards `pipe`.
fn joined(post: Vec3, z: f64, pipe: Vec3, domed: bool) -> Brep {
    with_settings(&sampled(), |cx| {
        let up = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, post).unwrap();
        let height = if domed { 20.0 } else { 30.0 };
        let mut body = cylinder(&up(0.0), mm(10.0), mm(height), cx).unwrap().body;
        if domed {
            let ball = sphere(&up(20.0), mm(10.0), cx).unwrap().body;
            body = boolean(&body, &ball, BooleanOp::Union, cx).unwrap().body;
        }
        let along = Frame::new(Point3::new(0.0, 0.0, z), Vec3::X, pipe).unwrap();
        let pipe = cylinder(&along, mm(5.0), mm(30.0), cx).unwrap().body;
        boolean(&body, &pipe, BooleanOp::Union, cx).unwrap().body
    })
}

/// The edges all on both the post's wall and the pipe's.
fn foot(body: &Brep, z: f64) -> Vec<EdgeId> {
    let on = |p: Point3| {
        p.x > 0.0
            && (fmath::hypot(p.x, p.y) - 10.0).abs() < 1e-4
            && (fmath::hypot(p.y, p.z - z) - 5.0).abs() < 1e-4
    };
    let all_on = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=8).all(|i| {
            let t = f64::from(i) / 8.0;
            on(curve.point(interval.min() + interval.length() * t))
        }),
        EdgeShape::Collapsed => false,
    };
    body.edges()
        .filter(all_on)
        .map(scx_brep::Edge::id)
        .collect()
}

fn volume_of(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// What the blend of `edges` adds and its faces, the body checked.
fn adds(
    body: &Brep,
    edges: &[EdgeId],
    size: f64,
    section: Section,
    proofs: Proofs,
) -> (f64, usize) {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(size)),
        section,
    };
    let made = with_settings(&Settings::new().with_proofs(proofs), |cx| {
        blend_with(body, &[ask], &BlendOptions::default(), cx)
    });
    let made = made.unwrap_or_else(|e| panic!("{size}, {edges:?}: {e:?}"));
    let made = made.done.body;
    full_clean_sampled(&made, "the foot");
    (volume_of(&made) - volume_of(body), made.faces().count())
}

/// Each of `picks` adds `want`, on as many faces as all of `edges` picked together.
fn any_pick(
    body: &Brep,
    (edges, picks): (&[EdgeId], &[Vec<EdgeId>]),
    size: f64,
    section: Section,
    want: f64,
) {
    let (whole, faces) = adds(body, edges, size, section, Proofs::Sample);
    assert!((whole - want).abs() <= 1e-4, "{size}: {whole}, not {want}");
    for pick in picks {
        let (got, n) = adds(body, pick, size, section, Proofs::Sample);
        assert!((got - want).abs() <= 1e-4, "{size}, {pick:?}: {got}");
        assert_eq!(n, faces, "{size}, {pick:?}");
    }
}

/// Each piece of `edges` alone.
fn alone(edges: &[EdgeId]) -> Vec<Vec<EdgeId>> {
    edges.iter().map(|&e| vec![e]).collect()
}

#[test]
fn a_closed_foot_is_blended_whole_from_any_piece() {
    let pipe = Vec3::new(0.0, 0.6, -0.8);
    let body = joined(Vec3::X, 15.0, pipe, false);
    let edges = foot(&body, 15.0);
    assert_eq!(edges.len(), 3);
    for (r, section, want) in [
        (3.1, Section::Circle, 37.441_34),
        (3.3, Section::Circle, 42.366_74),
        (3.1, Section::Chord, 94.816_84),
        (3.3, Section::Chord, 107.490_02),
    ] {
        any_pick(&body, (&edges, &alone(&edges)), r, section, want);
    }
}

/// The post of radius 10 under its ball, and the three pieces of the foot below the rim.
fn under_a_ball(pipe: Vec3) -> (Brep, Vec<EdgeId>) {
    let body = joined(Vec3::X, 17.0, pipe, true);
    let mut edges = foot(&body, 17.0);
    edges.retain(|&e| {
        let low = |v| body.vertex(v).unwrap().point().z < 20.0 + 1e-6;
        body.edge(e).unwrap().ends().into_iter().all(low)
    });
    assert_eq!(edges.len(), 3);
    (body, edges)
}

#[test]
fn a_foot_under_a_ball_is_rounded_whole_from_any_piece() {
    let (body, edges) = under_a_ball(Vec3::new(0.0, 0.6, -0.8));
    for (r, want) in [(3.1, 21.924_49), (3.3, 24.752_82), (4.0, 35.913_59)] {
        any_pick(&body, (&edges, &alone(&edges)), r, Section::Circle, want);
    }
}

/// The pipe's seam on the other side of the middle, in both modes.
#[test]
fn a_foot_under_a_ball_is_rounded_whole_with_the_seam_on_the_other_side() {
    let (body, edges) = under_a_ball(Vec3::new(0.0, -0.6, -0.8));
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for &e in &edges {
            let (got, _) = adds(&body, &[e], 3.3, Section::Circle, proofs);
            assert!((got - 24.752_82).abs() <= 1e-4, "{proofs:?}, {e:?}: {got}");
        }
    }
}
