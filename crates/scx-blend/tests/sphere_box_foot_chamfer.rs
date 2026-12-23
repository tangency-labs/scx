// Written for solidcorex. Apache-2.0.
//! Rows `PF6101` and `PF7089`: two blends turning at a corner whose third edge bends the other
//! way, where the shallower blend's side rail is a circle that stops on the deeper one past its
//! own end. Both were refused (`blend_corner_solve`, the side rails apart); solidcore builds
//! both.
//!
//! - A 6 x 4 box standing out of a ball of radius 10, the junction loop chamfered 1. A chamfer
//!   of distance `d` reaches `d` along each face (row `PF1992`): on the box's side at `x = a`
//!   from the junction circle of radius `s = sqrt(R^2 - a^2)` to the circle `s + d`, on the ball
//!   `d` of arc on, to the angle `atan2(a, s) + d / R` from the x axis' plane. The cone between
//!   the two circles is the height `z = sqrt(rho(x)^2 - y^2)`, `rho` linear in x. Past the box's
//!   upright edge each cone runs on, and the fill is under both. Truth: the ball, the box over
//!   it, and the fill's height over the ball, integrated over the plan in Gauss-Legendre panels
//!   split where the two cones cross: 4276.811306892513. solidcore gives 4276.816053852446, the
//!   same integral with a chord of `d` on the ball (4276.816053852362), the pin's chamfer law.
//! - A post of radius 10, 20 high, less a slot 6 wide from its axis outwards, its floor at 14,
//!   the slot's whole mouth rounded 1. Truth: what the rounds take, integrated over z slices.
//!   Mitred at the back's two upright edges it is 5915.430786018301 (solidcore:
//!   5915.430786018324). By default the ball rolls round those edges instead
//!   (`TurnChoice::Auto`), taking a quarter disc of radius `w = 1 - cos t` in place of a square
//!   of side `w` at each: `2 (1 - pi/4) (5/3 - pi/2)` less taken, 5915.471933920325.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, TurnChoice, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_make::{block, cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The ball of radius 10 with its poles along `pole` and its seam towards `seam`, united with
/// the 6 x 4 box about z, 1 below the junction's lowest point to 13.
fn foot(pole: Vec3, seam: Vec3, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), pole, seam).unwrap();
        let ball = sphere(&f, mm(10.0), cx).unwrap().body;
        let bottom = 87.0_f64.sqrt() - 1.0;
        let f = Frame::new(Point3::new(-3.0, -2.0, bottom), Vec3::Z, Vec3::X).unwrap();
        let b = block(&f, [mm(6.0), mm(4.0), mm(13.0 - bottom)], cx)
            .unwrap()
            .body;
        boolean(&ball, &b, BooleanOp::Union, cx).unwrap().body
    })
}

/// The edges between a face `a` takes and one it does not.
fn between(body: &Brep, a: impl Fn(&Surface) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let on: Vec<_> = e
                .fins()
                .map(|f| a(body.face(f.face).unwrap().surface()))
                .collect();
            on.len() == 2 && on[0] != on[1]
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// `edges` blended by 1, a chamfer or a round turning as `turn`, Full-clean.
fn blended(
    body: &Brep,
    edges: Vec<EdgeId>,
    chamfer: bool,
    turn: TurnChoice,
    proofs: Proofs,
) -> Brep {
    with_cx(proofs, |cx| {
        let out =
            asked(body, edges, chamfer, turn, cx).unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        let found = scx_check::check(&out, cx, Scope::Full).unwrap();
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{proofs:?}: {found:?}"
        );
        out
    })
}

/// [`blended`]'s blend, unchecked.
fn asked(
    body: &Brep,
    edges: Vec<EdgeId>,
    chamfer: bool,
    turn: TurnChoice,
    cx: &mut Cx<'_>,
) -> Result<Brep, scx_blend::InsertError> {
    let (size, section) = if chamfer {
        (Size::Chamfer(Chamfer::Equal(mm(1.0))), Section::Chord)
    } else {
        (Size::Radius(mm(1.0)), Section::Circle)
    };
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    blend_with(body, &asks, &opts, cx).map(|d| d.done.body)
}

/// The seam in the middle of the box's +x side, inside it near a corner, through that corner,
/// and (poles on y) clear of the junction: one solid, so one volume.
#[test]
fn a_box_foot_on_a_ball_chamfers_wherever_the_seam_lies() {
    let corner = fmath::atan2(2.0, 3.0);
    let at = |a: f64| {
        let (s, c) = fmath::sin_cos(a);
        (Vec3::Z, Vec3::new(c, s, 0.0))
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (pole, seam) in [
            at(0.0),
            at(fmath::atan2(1.8, 3.0)),
            at(corner),
            (Vec3::Y, Vec3::X),
        ] {
            let body = foot(pole, seam, proofs);
            let edges = between(&body, |s| matches!(s, Surface::Sphere(_)));
            let out = blended(&body, edges, true, TurnChoice::Auto, proofs);
            let v = vol(&out);
            // the box's top and sides, the ball, four cones
            assert_eq!(out.faces().count(), 10, "{proofs:?} {seam:?}");
            assert!((v - 4_276.811_306_892_5).abs() < 1e-6, "{seam:?}: {v}");
        }
    }
}

/// The post of radius 10, 20 high, its axis at `x`, its seam at `seam` degrees, less a slot
/// 6 wide along +x from its axis, its floor at 14.
fn slotted(x: f64, seam: f64, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let (s, c) = fmath::sin_cos(seam.to_radians());
        let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let post = cylinder(&f, mm(10.0), mm(20.0), cx).unwrap().body;
        let f = Frame::new(Point3::new(x, -3.0, 14.0), Vec3::Z, Vec3::X).unwrap();
        let slot = block(&f, [mm(40.0), mm(6.0), mm(20.0)], cx).unwrap().body;
        boolean(&post, &slot, BooleanOp::Subtract, cx).unwrap().body
    })
}

#[test]
fn a_slot_s_whole_mouth_rounds() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for seam in [45.0, 180.0, 0.0, 10.0, 19.0] {
            let body = slotted(0.0, seam, proofs);
            let mouth: Vec<_> = body
                .edges()
                .filter(|e| {
                    // between a face of the slot and one of the post
                    let slot: Vec<_> = e
                        .fins()
                        .map(|f| match body.face(f.face).unwrap().surface() {
                            Surface::Plane(p) => {
                                let (n, o) = (p.frame().z(), p.frame().origin());
                                n.z.abs() < 0.5 || (o.z - 14.0).abs() < 1e-9
                            }
                            _ => false,
                        })
                        .collect();
                    slot.len() == 2 && slot[0] != slot[1]
                })
                .map(scx_brep::Edge::id)
                .collect();
            for (turn, faces, truth) in [
                (TurnChoice::Auto, 15, 5_915.471_933_920_3),
                (TurnChoice::Mitre, 13, 5_915.430_786_018_3),
            ] {
                let out = blended(&body, mouth.clone(), false, turn, proofs);
                let v = vol(&out);
                // a seam ending on the floor's arc may part that arc's round in two
                let parted = usize::from(seam < 15.0);
                let n = out.faces().count();
                assert!(
                    (faces..=faces + parted).contains(&n),
                    "{proofs:?} {seam} {turn:?}: {n} faces"
                );
                assert!((v - truth).abs() < 1e-6, "{proofs:?} {seam} {turn:?}: {v}");
            }
        }
    }
}

/// Whether a face of `b` is on a cylinder of 10, the post's wall.
fn on_the_post(b: &Brep) -> bool {
    b.faces().any(
        |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 10.0).abs() < 1e-6),
    )
}

/// Which part of the mouth of the slot in the post at `x` the edge `e` is, by its ends: the
/// floor's arc, an upright, one of the top's straight sides or its back.
fn part(e: &scx_brep::Edge<'_>, x: f64) -> Option<&'static str> {
    let (a, b) = (e.start().point(), e.end().point());
    let out = |q: Point3| (fmath::hypot(q.x - x, q.y) - 10.0).abs() < 1e-6;
    let slot = |q: Point3| q.y.abs() < 3.0 + 1e-6 && q.x > x - 1e-6;
    if !(slot(a) && slot(b)) || a.z.min(b.z) < 14.0 - 1e-6 {
        return None;
    }
    let low = |q: Point3| (q.z - 14.0).abs() < 1e-6;
    let top = |q: Point3| (q.z - 20.0).abs() < 1e-6;
    match (low(a) && low(b), top(a) && top(b), out(a) && out(b)) {
        (true, _, true) => Some("floor"),
        (false, false, true) => Some("upright"),
        (_, true, false) if (a.y - b.y).abs() < 1e-6 => Some("side"),
        (_, true, false) => Some("back"),
        _ => None,
    }
}

/// Row `PF7233`: the slot's mouth on the post's NURBS twin is the analytic post's, the whole of
/// it and the two parts of it that turn at two corners each, near the origin and at x 2000. The
/// ball rolled round the back's uprights was a filled patch on the twin (0.611 over), and the
/// floor's round missed the uprights' by 0.081 on the post's wall (a volume error of 0.26).
/// Truths: the whole mouth as above; the parts are the analytic post's.
/// With geometry promotion disabled no wall is put on its cylinder, so this does not reach the twin there.
#[test]
fn a_slot_s_mouth_rounds_on_the_nurbs_twin_as_on_the_post() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (x, seam) in [(0.0, 45.0), (0.0, 0.0), (2000.0, 45.0)] {
            let post = slotted(x, seam, proofs);
            let twin = scx_bodyq::nurbs_twin(&post, &[]).unwrap().body;
            for (parts, truth) in [
                (
                    &["floor", "upright", "side", "back"][..],
                    5_915.471_933_920_3,
                ),
                (&["floor", "upright"], 5_920.607_951_351_0),
                (&["side", "back"], 5_923.160_401_286_7),
            ] {
                for (form, body) in [("analytic", &post), ("NURBS", &twin)] {
                    let edges: Vec<_> = body
                        .edges()
                        .filter(|e| part(e, x).is_some_and(|p| parts.contains(&p)))
                        .map(scx_brep::Edge::id)
                        .collect();
                    let out = blended(body, edges, false, TurnChoice::Auto, proofs);
                    let v = vol(&out);
                    let case = format!("{form} {proofs:?} x {x} seam {seam} {parts:?}");
                    assert!((v - truth).abs() < 1e-6, "{case}: {v}");
                    assert!(on_the_post(&out), "{case}: the wall is no cylinder");
                }
            }
        }
    }
}
