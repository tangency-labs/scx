// Written for solidcorex. Apache-2.0.
//! Mitred rounds deleted together heal past their own rails only (row PF9433): what stands in the
//! middle of the face they go round is inside a box over the run, and clear of the heal.
#![allow(clippy::unwrap_used)]
use scx_blend::{BlendAsk, Size};
use scx_boolean::BooleanOp;
use scx_brep::{
    Brep, Document, FaceId,
    op::{Cx, PlainCx, Scratch},
};
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    units::Length,
    vector3d::{Point3 as P, Vec3 as V},
};
use scx_surface::{Surface, blend::Section};

fn boxed(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(P::new(at[0], at[1], at[2]), V::Z, V::X).unwrap();
    scx_make::block(&at, size.map(Length::from_mm), cx)
        .unwrap()
        .body
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp, cx: &mut Cx<'_>) -> Brep {
    let made = scx_boolean::boolean(a, b, op, cx).unwrap();
    made.body.compact().0
}

/// The block of 20 with its upper edges towards -X, +Y and -Y rounded by 4.
fn rounded(cx: &mut Cx<'_>) -> Brep {
    let b = boxed([-10.; 3], [20.; 3], cx);
    let on = |p: P| (p.z - 10.).abs() < 1e-9;
    let edges: Vec<_> = b
        .edges()
        .filter(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            on(p) && on(q) && (p.x + q.x) < 10.
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 3);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(4.)),
        section: Section::Circle,
    };
    let made = scx_blend::blend(&b, &[ask], cx).unwrap();
    made.done.body.compact().0
}

fn rounds(b: &Brep) -> Vec<FaceId> {
    let round = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 4.).abs() < 1e-9);
    let ids: Vec<_> = b.faces().filter(round).map(scx_brep::Face::id).collect();
    assert_eq!(ids.len(), 3);
    ids
}

fn volume(b: &Brep) -> f64 {
    let to = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut free) = (Scratch::new(), Budget::unlimited());
    let read = scx_mass::volume(b, to, &mut scratch, &mut free, &Stop::new());
    read.unwrap().value
}

/// A pocket and a pin in the middle, and a bore through the block: the sharp block comes back round each.
#[test]
fn a_run_comes_off_round_what_stands_in_the_middle() {
    for (at, size, op, more) in [
        ([-1., -1., 8.], [2., 2., 20.], BooleanOp::Subtract, -8.),
        ([-1., -1., 5.], [2., 2., 20.], BooleanOp::Union, 60.),
        ([-1., -1., -20.], [2., 2., 40.], BooleanOp::Subtract, -80.),
    ] {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let tool = boxed(at, size, cx);
        let b = joined(&rounded(cx), &tool, op, cx);
        assert!(!scx_local::stands_in_reach(&b, &rounds(&b)), "{more}");
        let out = scx_local::delete_faces(&b, &rounds(&b), cx).unwrap();
        let full = scx_check::check(&out.body, cx, scx_check::Scope::Full).unwrap();
        assert!(full.is_clean(), "{full:?}");
        assert!((volume(&out.body) - 8000. - more).abs() < 1e-7);
        assert_eq!(out.body.faces().count(), b.faces().count() - 3);
    }
}

/// The control: an arm over the edge ends in a finger that hangs into the corner the round towards -Y
/// left, touching nothing. The block's sharp edge would run through it, so no body comes back
/// with the finger in the material.
#[test]
fn a_finger_in_the_corner_a_round_left_is_in_the_way() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let mut b = rounded(cx);
    for (at, size) in [
        ([-1., -2., 9.], [2., 4., 3.]),
        ([-1., -12., 11.], [2., 12., 1.]),
        ([-1., -9.9, 9.], [2., 0.3, 2.5]),
    ] {
        let part = boxed(at, size, cx);
        b = joined(&b, &part, BooleanOp::Union, cx);
    }
    let before = scx_check::check(&b, cx, scx_check::Scope::Full).unwrap();
    assert!(before.is_clean(), "{before:?}");
    assert!(scx_local::stands_in_reach(&b, &rounds(&b)));
    assert!(scx_local::delete_faces(&b, &rounds(&b), cx).is_err());
}

/// Two mitred rounds of 1, the side of the one moved in by 0.3 with it, to the middle of a ball
/// pocket of 0.08 that stood clear of both (row PF9820): the run is made again over the pocket.
/// The volume is that of the block drawn there, rounded first and the ball taken out after.
#[test]
fn a_side_moves_with_its_round_to_the_middle_of_a_ball_pocket() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let block = boxed([-10.; 3], [20.; 3], cx);
    let on = |p: P, n: V| (p.to_vec().dot(n) - 10.).abs() < 1e-9;
    let edge = |n: V| {
        let ends = |e: &scx_brep::Edge<'_>| [e.start().point(), e.end().point()];
        let mut all = block.edges();
        let found = all.find(|e| ends(e).iter().all(|&p| on(p, V::Z) && on(p, n)));
        found.unwrap().id()
    };
    let ask = BlendAsk {
        edges: vec![edge(-V::X), edge(-V::Y)],
        size: Size::Radius(Length::from_mm(1.)),
        section: Section::Circle,
    };
    let made = scx_blend::blend(&block, &[ask], cx).unwrap().done.body;
    let at = Frame::new(P::new(0., -9.7, 9.2), V::Z, V::X).unwrap();
    let ball = scx_make::sphere(&at, Length::from_mm(0.08), cx).unwrap();
    let b = joined(&made, &ball.body, BooleanOp::Subtract, cx);
    let side = |f: &scx_brep::Face<'_>| match f.surface() {
        Surface::Plane(_) => f.uses().all(|u| on(u.start().point(), -V::Y)),
        Surface::Cylinder(c) => c.frame().z().as_vec().x.abs() > 0.9,
        _ => false,
    };
    let to = scx_num::math::Affine::translation(V::Y * 0.3);
    let with: Vec<_> = b
        .faces()
        .filter(side)
        .map(|f| (f.id(), f.surface().transformed(&to).unwrap().0))
        .collect();
    assert_eq!(with.len(), 2);
    let out = scx_offset::direct::replace_faces(&b, &with, cx).unwrap();
    let full = scx_check::check(&out.body, cx, scx_check::Scope::Full).unwrap();
    assert!(full.is_clean(), "{full:?}");
    let v = volume(&out.body);
    assert!((v - 7_871.575_509).abs() < 2e-6, "{v}");
}
