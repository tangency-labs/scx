// Written for solidcorex. Apache-2.0.
//! Row `PF7289`: the rails of a round beside a closed net's seam, read as their edges are:
//! every use's pcurve lifted onto its face against its edge's curve. A box out of the side of a
//! post over the post's seam: on its NURBS twin, which closes on itself without a period, the
//! round's rail crosses the twin's own seam and is parted there. A box on a ball, its seam near
//! a corner: the blend turns the ball's seam to the corner's mitre first
//! (`crate::seam_pieces`), so its rails are named a length off and end on the seam. The
//! analytic bodies are the control. These bodies built right before the row too: they hold
//! that it costs none of them. The fault itself is held in `trace::tests`
//! (`a_rail_across_a_closed_net_s_seam_is_the_exact_wall_s_from_either_side_and_way`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_check::Scope;
use scx_make::{block, cylinder, sphere};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A box on top of a ball of 10 (`ball`), or out of the side of a post of 10 whose seam is
/// the line through (10, 0): `w` by `d`, turned, its middle at `mid` across the wall.
fn body(ball: bool, w: f64, d: f64, turn: f64, mid: [f64; 2]) -> Brep {
    with_cx(Proofs::Prove, |cx| {
        let (s, c) = fmath::sin_cos(turn);
        let a = -0.5 * w * c + 0.5 * d * s + mid[0];
        let b = -0.5 * w * s - 0.5 * d * c + mid[1];
        if ball {
            let base = sphere(&Frame::WORLD, mm(10.0), cx).unwrap().body;
            let f = Frame::new(Point3::new(a, b, 1.0), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
            let tool = block(&f, [mm(w), mm(d), mm(14.0)], cx).unwrap().body;
            boolean(&base, &tool, BooleanOp::Union, cx).unwrap().body
        } else {
            let f = Frame::new(Point3::new(0.0, 0.0, -20.0), Vec3::Z, Vec3::X).unwrap();
            let base = cylinder(&f, mm(10.0), mm(40.0), cx).unwrap().body;
            let f = Frame::new(Point3::new(1.0, a, b), Vec3::X, Vec3::new(0.0, c, s)).unwrap();
            let tool = block(&f, [mm(w), mm(d), mm(14.0)], cx).unwrap().body;
            boolean(&base, &tool, BooleanOp::Union, cx).unwrap().body
        }
    })
}

/// The loop where the box leaves the ball or post.
fn junction(b: &Brep, ball: bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let faces: Vec<_> = e.fins().map(|f| f.face).collect();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let on = (0..=8).all(|k| {
                let p = curve.point(interval.evaluate(f64::from(k) / 8.0));
                let z = if ball { p.z } else { 0.0 };
                (Vec3::new(p.x, p.y, z).length() - 10.0).abs() < 1e-6 && (ball || p.z.abs() < 19.0)
            });
            faces.len() == 2 && faces[0] != faces[1] && on
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// How far the pcurves of `b`'s uses, lifted onto their faces, lie off their edges at most,
/// read at 129 parameters of each; the use where they do.
fn off(b: &Brep) -> (f64, String) {
    let mut worst = (0.0, String::new());
    for f in b.faces() {
        for u in f.uses() {
            let (UseGeom::Pcurve { curve: pc, .. }, EdgeShape::Curve { curve, interval }) =
                (u.geom(), u.edge().shape())
            else {
                continue;
            };
            for k in 0..=128 {
                let t = interval.evaluate(f64::from(k) / 128.0);
                let gap = (f.surface().point(pc.point(t)) - curve.point(t)).length();
                if gap > worst.0 {
                    worst = (gap, format!("{:?} on {:?} at {t}", u.edge().id(), f.id()));
                }
            }
        }
    }
    worst
}

/// The vertices on the ball's or post's seam (the half plane `y = 0`, `x > 0`) away from the
/// post's rims, each with how many of its edges are the seam's own (one face on both sides)
/// and how many are not: a rail crossing the seam is parted there, so it has one or more of
/// the first and two or more of the second (a third where the round is parted there too).
fn on_seam(b: &Brep) -> Vec<(Point3, usize, usize)> {
    b.vertices()
        .filter(|v| {
            let p = v.point();
            p.x > 1.0 && p.y.abs() < 1e-5 && p.z.abs() < 19.0
        })
        .map(|v| {
            let own = v
                .edges()
                .filter(|e| {
                    let faces: Vec<_> = e.fins().map(|f| f.face).collect();
                    faces.len() == 2 && faces[0] == faces[1]
                })
                .count();
            (v.point(), own, v.edges().count() - own)
        })
        .collect()
}

/// The junction of `body` rounded `r`, its analytic form and its NURBS twin: built, nothing
/// found, on the post's net a rail crossing its seam (the analytic face is periodic and need not
/// be parted there; a ball's seam is turned to a mitre), and every pcurve on its edge within the
/// body's resolution (1e-5).
fn holds(ball: bool, [w, d]: [f64; 2], turn: f64, mid: [f64; 2], r: f64, proofs: Proofs) {
    let base = body(ball, w, d, turn, mid);
    let twin = scx_bodyq::nurbs_twin(&base, &[]).unwrap().body;
    for (form, b) in [("analytic", &base), ("net", &twin)] {
        let what =
            format!("ball {ball} {w} x {d} turned {turn} at {mid:?} r {r} {form} {proofs:?}");
        let asks = [BlendAsk {
            edges: junction(b, ball),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let (out, found) = with_cx(proofs, |cx| {
            let out = blend_with(b, &asks, &BlendOptions::default(), cx)
                .unwrap_or_else(|e| panic!("{what}: {e}"))
                .done
                .body;
            let found = scx_check::check(&out, cx, Scope::Full).unwrap();
            (out, found)
        });
        assert!(found.list.is_empty(), "{what}: {found:?}");
        let met = on_seam(&out);
        assert!(
            ball || form == "analytic"
                || met.iter().any(|&(_, own, others)| own >= 1 && others >= 2),
            "{what}: no rail meets the seam: {met:?}"
        );
        let (gap, at) = off(&out);
        assert!(gap <= 1e-5, "{what}: {gap} off, {at}");
    }
}

const QUARTER: f64 = std::f64::consts::FRAC_PI_4;

/// A box on a ball, the seam a little either side of a corner's bisector and on it, and the
/// box turned half round.
#[test]
fn a_box_on_a_ball_beside_its_seam_keeps_its_rails_on_their_edges() {
    for turn in [-0.05, 0.0, 0.05] {
        for half in [0.0, 4.0 * QUARTER] {
            holds(
                true,
                [13.0, 10.0],
                QUARTER + turn + half,
                [0.0, 0.0],
                3.0,
                Proofs::Sample,
            );
        }
    }
    holds(true, [13.0, 10.0], QUARTER, [0.0, 0.0], 3.0, Proofs::Prove);
}

/// A box out of a post's side over its seam, in the middle and off it either way.
#[test]
fn a_box_out_of_a_post_over_its_seam_keeps_its_rails_on_their_edges() {
    for (turn, mid, r, proofs) in [
        (0.0, 0.0, 2.0, Proofs::Prove),
        (0.0, 0.0, 0.5, Proofs::Sample),
        (0.0, 1.5, 2.0, Proofs::Sample),
        (0.0, -2.5, 0.5, Proofs::Sample),
    ] {
        holds(false, [8.0, 6.0], turn, [mid, 0.0], r, proofs);
    }
}
