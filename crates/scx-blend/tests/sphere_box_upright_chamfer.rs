// Written for solidcorex. Apache-2.0.
//! Row `PF6102` (case-lab `sphere_box`, point `edges_vertical_chamfer_nurbs`): a box standing
//! out of the top of a sphere, united with it, its four upright edges chamfered, every face
//! its exact NURBS image and geometry promotion disabled. Each chamfer's plane ends on the
//! sphere's rational net, in a circle's arc no closed form reads there.
//!
//! Truth: the sphere, `4 pi R^3 / 3`, and over the box's square less its four corner
//! triangles (legs the chamfer) the height from the sphere up to the box's top, integrated
//! (`15 - sqrt(100 - x^2 - y^2)`, 20 digits).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_make::{block, cone, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const R: f64 = 10.0;
const TOP: f64 = 15.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, promotes: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promotes);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `floor` united with the `w` by `d` box on its axis, turned `turn` about it, from `bottom`
/// up to `z = TOP`.
fn posted(floor: &Brep, [w, d]: [f64; 2], turn: f64, bottom: f64, cx: &mut Cx<'_>) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(turn);
    let at = Point3::new(0.5 * (d * s - w * c), -0.5 * (w * s + d * c), bottom);
    let f = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let post = block(&f, [mm(w), mm(d), mm(TOP - bottom)], cx)
        .unwrap()
        .body;
    boolean(floor, &post, BooleanOp::Union, cx).unwrap().body
}

/// The sphere united with the `w` by `d` box, sunk 2 below the junction's lowest point, its
/// corners on the sphere.
fn on_a_sphere([w, d]: [f64; 2], turn: f64, proofs: Proofs) -> Brep {
    with_cx(proofs, true, |cx| {
        let ball = sphere(&Frame::WORLD, mm(R), cx).unwrap().body;
        let bottom = (R * R - (w * w + d * d) / 4.0).sqrt() - 2.0;
        posted(&ball, [w, d], turn, bottom, cx)
    })
}

/// The post's upright edges: both ends on one vertical line within 8 of the axis.
fn uprights(body: &Brep) -> Vec<EdgeId> {
    let found: Vec<_> = body
        .edges()
        .filter(|e| {
            // the sphere's seam between two junctions on it is no corner of the post
            let faces: Vec<_> = e.fins().map(|f| f.face).collect();
            let [a, b] = [e.start().point(), e.end().point()];
            faces.len() == 2
                && faces[0] != faces[1]
                && (a.x - b.x).abs() < 1e-9
                && (a.y - b.y).abs() < 1e-9
                && (a.z - b.z).abs() > 1.0
                && scx_num::fmath::hypot(a.x, a.y) < 8.0
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 4);
    found
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn chamfer(
    body: &Brep,
    edges: Vec<EdgeId>,
    size: f64,
    (proofs, promotes): (Proofs, bool),
) -> Result<Brep, InsertError> {
    let asks = [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(size))),
        section: Section::Chord,
    }];
    with_cx(proofs, promotes, |cx| {
        let out = blend_with(body, &asks, &BlendOptions::default(), cx)?
            .done
            .body;
        let found = scx_check::check(&out, cx, Scope::Full).unwrap();
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{proofs:?} promotes {promotes}: {found:?}"
        );
        Ok(out)
    })
}

fn chamfered(body: &Brep, size: f64, proofs: Proofs, promotes: bool) -> Brep {
    chamfer(body, uprights(body), size, (proofs, promotes))
        .unwrap_or_else(|e| panic!("{proofs:?} promotes {promotes}: {e:?}"))
}

/// Every upright of `body(proofs)`'s post chamfered `size`, on the body and on its net twin
/// (promotion disabled), in both modes: the truth, and ten faces (the floor's one or `floor`
/// of them, the post's four sides, its top and the four chamfers).
fn both_forms(what: &str, body: impl Fn(Proofs) -> Brep, size: f64, floor: usize, truth: f64) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let body = body(proofs);
        let net = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        for (b, promotes) in [(&body, true), (&net, false)] {
            let out = chamfered(b, size, proofs, promotes);
            let v = vol(&out);
            assert_eq!(out.faces().count(), 9 + floor, "{what}, {proofs:?}");
            assert!(
                (v - truth).abs() < 1e-6,
                "{what}, {proofs:?} promotes {promotes}: {v}, not {truth}"
            );
        }
    }
}

/// The lab's point: each chamfer's arc bows to `z = sqrt(75.5)` = 8.689, above the junction's
/// top, `sqrt(75)` = 8.660 at the sides' middles, where the sphere's face stopped before.
#[test]
fn a_square_box_s_uprights_whose_chamfers_uncover_the_sphere_above_its_face() {
    let body = |proofs| on_a_sphere([10.0; 2], 0.0, proofs);
    both_forms("square", body, 3.0, 1, 4_655.035_041_363_9);
}

/// The same solid turned an eighth of a turn: the sphere's seam runs through a corner, so
/// through the chamfer's arc there.
#[test]
fn a_square_box_turned_onto_the_sphere_s_seam() {
    let body = |proofs| on_a_sphere([10.0; 2], core::f64::consts::FRAC_PI_4, proofs);
    both_forms("on the seam", body, 3.0, 1, 4_655.035_041_363_9);
}

/// Chamfers whose arcs stay below the sides' middles, in the face's old box.
#[test]
fn a_smaller_box_s_uprights() {
    let body = |proofs| on_a_sphere([6.0, 4.0], 0.0, proofs);
    both_forms("6 x 4", body, 1.0, 1, 4_303.049_008_486_6);
}

/// The square box on a cone `z = 12 - r` cut off at `z = 10`: the arcs are hyperbolas, bowing
/// above the sides' own by `5 - 7 / sqrt(2)`. The volume is the cone's and, over the box's
/// octagon, `15 - (12 - r)`, with `2 - r` more inside `r = 2`: `r` over a triangle from the
/// axis to an edge at distance `d`, half `h` long, is `d^3 / 3 (sec tan + asinh tan)` at
/// `tan = h / d`. The cone's net twin ends at the face's edge, below the arcs, and is run
/// on for them.
#[test]
fn a_square_box_on_a_cone() {
    both_forms(
        "cone",
        |proofs| on_a_cone(0.0, proofs),
        3.0,
        2,
        cone_truth(),
    );
}

/// The same solid turned an eighth of a turn: the cone's seam runs through one upright. The
/// cone's net twin closes there and repeats (row `PF6060`), so that chamfer's arc runs on over
/// the next copy; the trace of the rib there is not resolved, and the four together are refused
/// by it, in the uprights' order and the other way round, never built wrong (row `PF7113`). The other
/// three uprights, clear of the seam, build on both forms, the net's volume the cone's.
#[test]
fn a_square_box_turned_onto_the_cone_s_seam() {
    let truth = cone_truth();
    let part = 3.0 * 8.0 * 4.5;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let body = on_a_cone(core::f64::consts::FRAC_PI_4, proofs);
        let v = vol(&chamfered(&body, 3.0, proofs, true));
        assert!((v - truth).abs() < 1e-6, "{proofs:?}: {v}, not {truth}");
        let net = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let mut edges = uprights(&net);
        for _ in 0..2 {
            match chamfer(&net, edges.clone(), 3.0, (proofs, false)) {
                Ok(made) => {
                    let v = vol(&made);
                    assert!((v - truth).abs() < 1e-6, "{proofs:?}: {v}, not {truth}");
                }
                Err(e) => {
                    let said = format!("{e:?}");
                    let rib = said.contains("RibTrace") && said.contains("Unresolved");
                    assert!(rib, "{proofs:?}: {said}");
                }
            }
            edges.reverse();
        }
        // the seam runs along the cone at x > 0, y = 0
        let clear = |b: &Brep| -> Vec<EdgeId> {
            let on = |e: &EdgeId| b.edge(*e).unwrap().start().point().x < 5.0;
            uprights(b).into_iter().filter(on).collect()
        };
        assert_eq!(clear(&net).len(), 3);
        let [a, b] = [(&body, true), (&net, false)]
            .map(|(b, promotes)| vol(&chamfer(b, clear(b), 3.0, (proofs, promotes)).unwrap()));
        assert!((a - b).abs() < 1e-6, "{proofs:?}: {a}, {b}");
        assert!(a > truth && a < truth + part, "{proofs:?}: {a}");
    }
}

/// [`a_square_box_on_a_cone`]'s body, the box turned `turn` about the axis.
fn on_a_cone(turn: f64, proofs: Proofs) -> Brep {
    with_cx(proofs, true, |cx| {
        let cone = cone(&Frame::WORLD, [mm(12.0), mm(2.0)], mm(10.0), cx)
            .unwrap()
            .body;
        posted(&cone, [10.0; 2], turn, 2.0, cx)
    })
}

/// [`a_square_box_on_a_cone`]'s volume.
fn cone_truth() -> f64 {
    let over = |d: f64, h: f64| {
        let t = h / d;
        d * d * d / 3.0 * (t * (1.0 + t * t).sqrt() + scx_num::fmath::asinh(t))
    };
    let root = 2.0_f64.sqrt();
    let octagon = 4.0 * (over(5.0, 2.0) + over(7.0 / root, 3.0 / root));
    let pi = core::f64::consts::PI;
    pi * 10.0 / 3.0 * 172.0 + 3.0 * 82.0 + octagon + 8.0 * pi / 3.0
}

/// Two branches in one box: a post across a ball's cavity in a cube of 30, both its ends on
/// the one cavity face, so each chamfer meets that face in two arcs, at `z = 8.689` and
/// `-8.689`, both off the face's old box and both in the strip the chamfer runs in. Each end
/// takes the arc between its own rail ends. The volume is the cube's less the ball's, and the
/// octagon's `2 sqrt(100 - x^2 - y^2)` integrated.
#[test]
fn a_post_across_a_ball_s_cavity_takes_each_end_s_own_arc() {
    let body = |proofs| {
        with_cx(proofs, true, |cx| {
            let ball = sphere(&Frame::WORLD, mm(R), cx).unwrap().body;
            let corner = Point3::new(-15.0, -15.0, -15.0);
            let f = Frame::new(corner, Vec3::Z, Vec3::X).unwrap();
            let cube = block(&f, [mm(30.0); 3], cx).unwrap().body;
            let hollow = boolean(&cube, &ball, BooleanOp::Subtract, cx).unwrap().body;
            let corner = Point3::new(-5.0, -5.0, -12.0);
            let f = Frame::new(corner, Vec3::Z, Vec3::X).unwrap();
            let post = block(&f, [mm(10.0), mm(10.0), mm(24.0)], cx).unwrap().body;
            boolean(&hollow, &post, BooleanOp::Union, cx).unwrap().body
        })
    };
    // the cavity and the cube's six faces, the post without its top
    both_forms("cavity", body, 3.0, 6, 24_338.720_122_058_64);
}

/// A 6 x 6 post off the axis with one corner at `(b, b) side` (`side` 1 or -1), that corner's
/// upright alone chamfered 3, so its arc passes the sphere's pole at `(2 b - 3) / sqrt(2)`.
/// The sphere's seam, on the half plane `y = 0, x > 0`, crosses the arc at `side` 1 and not
/// at -1. What each build gives, each held to `truth` and a clean check where it builds.
fn past_the_pole(b: f64, side: f64, truth: f64) -> Vec<(bool, Result<(), InsertError>)> {
    let mut out = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let body = with_cx(proofs, true, |cx| {
            let ball = sphere(&Frame::WORLD, mm(R), cx).unwrap().body;
            let low = if side > 0.0 { b - 6.0 } else { -b };
            let f = Frame::new(Point3::new(low, low, 4.0), Vec3::Z, Vec3::X).unwrap();
            let post = block(&f, [mm(6.0), mm(6.0), mm(TOP - 4.0)], cx)
                .unwrap()
                .body;
            boolean(&ball, &post, BooleanOp::Union, cx).unwrap().body
        });
        let net = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        for (s, promotes) in [(&body, true), (&net, false)] {
            let at = side * b;
            let edge = uprights(s)
                .into_iter()
                .find(|&e| {
                    let p = s.edge(e).unwrap().start().point();
                    (p.x - at).abs() < 1e-9 && (p.y - at).abs() < 1e-9
                })
                .unwrap();
            let made = chamfer(s, vec![edge], 3.0, (proofs, promotes)).map(|made| {
                let v = vol(&made);
                assert!(
                    (v - truth).abs() < 1e-6,
                    "{b}, {proofs:?} promotes {promotes}: {v}, not {truth}"
                );
            });
            out.push((promotes, made));
        }
    }
    out
}

/// An arc 0.354 from the pole, bowing far over the sides' own: both forms at the truth clear
/// of the seam; across it the net is not claimed, only never wrong.
#[test]
fn an_arc_beside_the_pole() {
    for (promotes, r) in past_the_pole(1.75, -1.0, 4_362.906_394_111_29) {
        r.unwrap_or_else(|e| panic!("clear of the seam, promotes {promotes}: {e:?}"));
    }
    for (promotes, r) in past_the_pole(1.75, 1.0, 4_362.906_394_111_29) {
        if promotes {
            r.unwrap_or_else(|e| panic!("across the seam: {e:?}"));
        }
    }
}

/// An arc through the pole itself, where no box of the face holds it in one piece: whatever
/// is built is at the truth and clean; else it is refused.
#[test]
fn an_arc_through_the_pole_is_never_another_arc() {
    for side in [1.0, -1.0] {
        assert_eq!(past_the_pole(1.5, side, 4_365.753_968_787_11).len(), 4);
    }
}
