// Written for solidcorex. Apache-2.0.
//! What the reading of a tip ([`super::at_tip`]) says of a post on a slab and of a pocket, and what it
//! takes.

#![allow(clippy::unwrap_used)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use super::{TraceError, at_tip};

/// A slab 20 x 20 x 5 under z 0 with a post 6 x 6 on it, or a pocket 6 x 6 and 3 deep in it; and the
/// corner of the small block at (3, 3) on the face that its foot runs on.
fn part(post: bool) -> (Brep, VertexId) {
    let doc = Document::default();
    let mut cx = PlainCx::new();
    let mut made = |low: f64, half: f64, height: f64| {
        let at = Frame::new(Point3::new(-half, -half, low), Vec3::Z, Vec3::X).unwrap();
        let size = [2.0 * half, 2.0 * half, height].map(Length::from_mm);
        scx_make::block(&at, size, &mut cx.cx(&doc)).unwrap().body
    };
    let slab = made(-5.0, 10.0, 5.0);
    let (small, op, z) = if post {
        (made(-1.0, 3.0, 8.0), BooleanOp::Union, 0.0)
    } else {
        (made(-3.0, 3.0, 9.0), BooleanOp::Subtract, -3.0)
    };
    let body = boolean(&slab, &small, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let corner = Point3::new(3.0, 3.0, z);
    let v = body
        .vertices()
        .find(|v| (v.point() - corner).length() < 1e-9);
    let v = v.unwrap().id();
    (body, v)
}

/// The two edges of the foot at the corner, and the upright.
fn edges(body: &Brep, v: VertexId) -> ([EdgeId; 2], EdgeId) {
    let level = |e: EdgeId| {
        let [a, b] = body
            .edge(e)
            .unwrap()
            .ends()
            .map(|v| body.vertex(v).unwrap().point().z);
        (a - b).abs() < 1e-9
    };
    let all = body.vertex(v).unwrap().edges().map(scx_brep::Edge::id);
    let (foot, up): (Vec<_>, Vec<_>) = all.partition(|&e| level(e));
    (foot.try_into().unwrap(), up[0])
}

/// The foot of a post turns at a tip, read from either of its edges, and the two walls are those of the
/// upright. The foot of a pocket does not, nor does a corner read from the upright, nor one where the other
/// edge is not picked.
#[test]
fn a_post_s_foot_turns_at_a_tip_and_a_pocket_s_does_not() {
    let stop = Stop::new();
    let read = |body: &Brep, own, v, picks: &[EdgeId]| {
        let other = |x: EdgeId| x != own && picks.contains(&x);
        at_tip(
            body,
            (own, v),
            (&other, picks.len()),
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
    };
    let (body, v) = part(true);
    let (foot, up) = edges(&body, v);
    let mut walls: Vec<_> = body.edge(up).unwrap().fins().map(|f| f.face).collect();
    walls.sort_unstable();
    for own in foot {
        let mut got = read(&body, own, v, &[foot[0], foot[1], up]).unwrap();
        got.sort_unstable();
        assert_eq!(got.to_vec(), walls);
        assert_eq!(read(&body, own, v, &[own, up]), None);
    }
    assert_eq!(read(&body, up, v, &[foot[0], foot[1], up]), None);
    let (body, v) = part(false);
    let (foot, _) = edges(&body, v);
    for own in foot {
        assert_eq!(read(&body, own, v, &foot), None);
    }
}

/// The reading gets through on exactly what it takes, and on less it says that the budget is spent, at
/// every grant; stopped, it says so.
#[test]
fn a_tip_is_read_on_its_budget() {
    let (body, v) = part(true);
    let (foot, _) = edges(&body, v);
    let read = |grant: u64, stop: &Stop| {
        let mut left = Budget::new(grant);
        let other = |x: EdgeId| x == foot[1];
        let got = at_tip(&body, (foot[0], v), (&other, 2), &mut left, stop);
        (got, left.used())
    };
    let stop = Stop::new();
    let (got, all) = read(u64::MAX, &stop);
    assert!(got.unwrap().is_some());
    assert!(read(all, &stop).0.unwrap().is_some());
    for grant in 0..all {
        let got = read(grant, &stop).0;
        assert!(
            matches!(got, Err(TraceError::Exhausted(_))),
            "{grant}: {got:?}"
        );
    }
    stop.set();
    assert!(matches!(read(all, &stop).0, Err(TraceError::Stopped)));
}
