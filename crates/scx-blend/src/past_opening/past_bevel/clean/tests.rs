// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_boolean::{Tool, split_faces};
use scx_brep::op::PlainCx;
use scx_brep::{EdgeShape, EntityKind};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_surface::Plane;

use super::*;

/// A plate 20 wide, 10 high, its front bowed out where `bowed`, with `holes` rows of 20 round holes left of
/// the middle, and `spare` edge slots left empty.
fn plate(bowed: bool, holes: usize, spare: u32) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let front = if bowed {
        Segment::bezier(&[
            p(10.0, 0.0),
            p(5.0, 3.0),
            p(0.0, 4.0),
            p(-6.0, 3.0),
            p(-10.0, 0.0),
        ])
        .unwrap()
    } else {
        Segment::line(p(10.0, 0.0), p(-10.0, 0.0))
    };
    let outer = vec![
        front,
        Segment::line(p(-10.0, 0.0), p(-10.0, -10.0)),
        Segment::line(p(-10.0, -10.0), p(10.0, -10.0)),
        Segment::line(p(10.0, -10.0), p(10.0, 0.0)),
    ];
    let holes = (0..holes * 20)
        .map(|k| {
            let at = p(-9.5 + 0.4 * (k % 20) as f64, -9.5 + 0.4 * (k / 20) as f64);
            vec![Segment::circle(at, 0.1, Sense::Reversed)]
        })
        .collect();
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    let span = Span::new(Length::ZERO, Length::from_mm(10.0));
    let body = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let mut draft = body.edit();
    draft.skip(EntityKind::Edge, spare).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The faces of `body` on the plane z = 10.
fn top(body: &Brep) -> Vec<FaceId> {
    let on = |f: &scx_brep::Face<'_>| f.uses().all(|u| (u.start().point().z - 10.0).abs() < 1e-9);
    body.faces().filter(on).map(scx_brep::Face::id).collect()
}

/// `body` with its top split at x = 0, and what that did.
fn split(body: &Brep) -> (Brep, Changes) {
    let doc = Document::default();
    let at = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let by = Surface::Plane(Plane::new(at));
    let done = split_faces(
        body,
        &top(body),
        &[Tool::Surface(&by)],
        &mut PlainCx::new().cx(&doc),
    );
    let done = done.unwrap();
    assert_eq!(top(&done.body).len(), 2);
    (done.body, done.changes)
}

/// What [`pieces_joined`] makes of the two parts of the top, with every payment: the balance is `grant`
/// units, and the stop is set as the payment after the first `calls` is asked.
fn joined(
    (out, changes): &(Brep, Changes),
    grant: u64,
    calls: usize,
) -> (Result<Option<Brep>, InsertError>, Vec<u64>) {
    let (mut budget, mut paid) = (Budget::new(grant), Vec::new());
    let way = (Point3::new(0.0, -11.0, 10.0), Vec3::Y * 16.0);
    let pay = &mut |n| {
        if paid.len() == calls {
            return Err(InsertError::Stopped);
        }
        paid.push(n);
        budget.charge(n).map_err(InsertError::Exhausted)?;
        Ok(budget.remaining())
    };
    let made = pieces_joined(out, &top(out), [way; 2], changes, Document::default(), pay);
    (made.map(|m| m.map(|m| m.0)), paid)
}

/// The passes of a run, each over all the tables of `out`, and where in the payments they stand.
fn passes(out: &Brep, paid: &[u64]) -> Vec<usize> {
    let whole = (out.face_slots() + out.edge_slots() + out.vertex_slots()) as u64;
    (0..paid.len()).filter(|&k| paid[k] >= whole).collect()
}

/// A body with few edges in a long table is walked by its slots, empty or not: every merge, join and the
/// finish is paid that much before it is made, and a stop is heard before each.
#[test]
fn every_pass_over_a_sparse_table_is_paid_and_can_be_stopped() {
    const SPARE: u32 = 40_000;
    for bowed in [false, true] {
        let body = plate(bowed, 0, SPARE);
        let cut = split(&body);
        assert!(cut.0.edges().count() < 20 && cut.0.edge_slots() > SPARE as usize);
        let (made, paid) = joined(&cut, u64::MAX, usize::MAX);
        let made = made.unwrap().unwrap();
        assert_eq!(made.faces().count(), body.faces().count());
        assert_eq!(made.edges().count(), body.edges().count());
        assert_eq!(made.vertices().count(), body.vertices().count());
        // one merge, a join at each end of the line, and the finish
        let at = passes(&cut.0, &paid);
        assert_eq!(at.len(), 4, "{paid:?}");
        for k in 0..paid.len() {
            let (stopped, until) = joined(&cut, u64::MAX, k);
            assert!(matches!(stopped, Err(InsertError::Stopped)), "{k}");
            assert_eq!(until, paid[..k]);
        }
        let all: u64 = paid.iter().sum();
        for grant in [all / 4, all / 2, all - 1] {
            let (short, _) = joined(&cut, grant, usize::MAX);
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{grant}");
        }
        assert!(joined(&cut, all, usize::MAX).0.unwrap().is_some());
    }
}

/// Whether `body` has made its table of the edges at each vertex.
fn warm(body: &Brep) -> bool {
    let told = format!("{body:?}");
    let [yes, no] = ["adjacency: true", "adjacency: false"].map(|t| told.contains(t));
    assert_ne!(yes, no);
    yes
}

/// A body that has just been made is not asked for its table of the edges at each vertex, which it would
/// build whole at once: what is wanted of it is read in runs, each paid first. A short balance and a stop
/// end within a run, and a body with the table is paid for alike.
#[test]
fn a_fresh_body_is_read_in_paid_runs() {
    for spare in [0, 8192, 65_536] {
        let cut = split(&plate(false, 0, spare));
        assert!(!warm(&cut.0), "{spare}");
        let (short, few) = joined(&cut, 10, usize::MAX);
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{spare}");
        assert!(few.iter().all(|n| *n <= u64::from(RUN)), "{few:?}");
        assert!(!warm(&cut.0), "{spare}");
        let (made, cold) = joined(&cut, u64::MAX, usize::MAX);
        assert!(made.unwrap().is_some());
        assert!(!warm(&cut.0), "{spare}");
        // the runs before the first pass hold every slot
        let first = passes(&cut.0, &cold)[0];
        let walked: u64 = cold[..first].iter().sum();
        assert!(walked > cut.0.edge_slots() as u64, "{walked}");
        let (stopped, until) = joined(&cut, u64::MAX, first / 2);
        assert!(matches!(stopped, Err(InsertError::Stopped)));
        assert_eq!(until, cold[..first / 2]);
        assert!(cut.0.vertices().any(|v| v.edges().next().is_some()) && warm(&cut.0));
        assert_eq!(joined(&cut, u64::MAX, usize::MAX).1, cold);
    }
}

/// Two pieces of one straight edge, each stored as a spline of its own, are joined on what is left of the
/// balance, not on an allowance of their own.
#[test]
fn two_splines_are_joined_on_what_is_left() {
    let body = plate(false, 0, 0);
    let (out, changes) = split(&body);
    let mut draft = out.edit();
    let mut pieces = 0;
    for e in out.edges() {
        let ends = [e.start().point(), e.end().point()];
        let front = ends.iter().all(|p| p.y.abs() < 1e-9 && p.z > 9.0);
        if let (true, EdgeShape::Curve { curve, interval }) = (front, e.shape()) {
            let (a, b) = (interval.min(), interval.max());
            let knots = KnotVector::new(1, vec![a, a, b, b]).unwrap();
            let points = [a, b].map(|t| curve.point(t).to_array()).to_vec();
            draft.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap())),
                interval: *interval,
            };
            pieces += 1;
        }
    }
    assert_eq!(pieces, 2);
    let cut = (draft.finish(&Document::default()).unwrap().0, changes);
    let (made, paid) = joined(&cut, u64::MAX, usize::MAX);
    let made = made.unwrap().unwrap();
    assert_eq!(made.edges().count(), body.edges().count(), "{paid:?}");
    // the join on one curve is refused, then the two curves' own
    let at = passes(&cut.0, &paid);
    assert_eq!(at.len(), 5, "{paid:?}");
    let own = (at[0] + 2..paid.len())
        .find(|k| at.contains(&(k - 2)) && at.contains(&(k - 1)) && !at.contains(k))
        .unwrap();
    assert!(paid[own] > 0, "{paid:?}");
    let before: u64 = paid[..own].iter().sum();
    for left in [0, paid[own] - 1] {
        let (short, until) = joined(&cut, before + left, usize::MAX);
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{left}");
        assert!(until.len() <= own + 1);
    }
}

/// A plane with many loops is read loop by loop, each paid first: a short balance ends the walk where it
/// is spent, and a loop off the plane asked about ends it at once.
#[test]
fn a_plane_of_many_loops_is_paid_loop_by_loop() {
    let body = plate(false, 15, 0);
    let loops = body.face(top(&body)[0]).unwrap().loops().len();
    assert_eq!(loops, 301);
    let cut = split(&body);
    let other = body.faces().find(|f| f.id() != top(&body)[0]).unwrap().id();
    let read = |z: f64, grant: u64| {
        let (mut budget, mut calls, mut most) = (Budget::new(grant), 0, 0);
        let pay = &mut |n: u64| {
            (calls, most) = (calls + 1, most.max(n));
            budget.charge(n).map_err(InsertError::Exhausted)?;
            Ok(budget.remaining())
        };
        let below = (other, Point3::new(0.0, 0.0, z), Vec3::Z);
        (alone_below(&body, below, &cut.1, pay), calls, most)
    };
    let (alone, calls, most) = read(10.0, u64::MAX);
    assert!(!alone.unwrap());
    assert!(calls > loops && most <= 5, "{calls}, {most}");
    let (alone, few, _) = read(9.0, u64::MAX);
    assert!(alone.unwrap() && few < 20, "{few}");
    let (short, few, _) = read(10.0, 50);
    assert!(
        matches!(short, Err(InsertError::Exhausted(_))) && few <= 50,
        "{few}"
    );
    // the clean-up reads the pieces' loops the same way before its first pass
    let (_, paid) = joined(&cut, u64::MAX, usize::MAX);
    let first = passes(&cut.0, &paid)[0];
    assert!(
        first > loops && paid[..first].iter().all(|n| *n <= u64::from(RUN)),
        "{first}"
    );
    let (short, until) = joined(&cut, 100, usize::MAX);
    assert!(matches!(short, Err(InsertError::Exhausted(_))) && until.len() <= 100);
}
