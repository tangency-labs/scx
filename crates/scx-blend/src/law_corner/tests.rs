// Written for solidcorex. Apache-2.0.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_ssi::SsiError;
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::bodies::made;

use super::{passes, pay, unmarched, used_up};
use crate::corner::CornerError;
use crate::plan::Plan;
use crate::{BlendAsk, EdgeLaw, Rib, Size};

/// The rib through `(x, 0, z)` in turn, straight between them, from the rail at `z = 0` to the one at
/// `z = 10`, or back where `turned`.
fn rib(through: &[(f64, f64)], turned: bool) -> Rib {
    let mut at: Vec<[f64; 3]> = through.iter().map(|&(x, z)| [x, 0.0, z]).collect();
    let mut knots: Vec<f64> = through.iter().map(|&(_, z)| z).collect();
    if turned {
        at.reverse();
        knots = knots.iter().rev().map(|z| 10.0 - z).collect();
    }
    knots.insert(0, 0.0);
    knots.push(10.0);
    let curve = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), at, None).unwrap();
    Rib {
        curve: Curve::Nurbs(Arc::new(curve)),
        over: Extent1d::new(0.0, 10.0).unwrap(),
        on_blend: Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
        on_face: None,
        sampled: None,
        grown: None,
        stands: None,
        standoff: None,
        corner: None,
    }
}

/// Whether `b` passes the straight rib at `x = 0`, the face lying towards `+x`, and what the answer
/// owes; the same whichever way each rib runs.
fn read(b: &[(f64, f64)]) -> (bool, Vec<Owed>) {
    let mut all = [(false, false), (false, true), (true, false), (true, true)].map(|(s, t)| {
        let (mut owes, mut free) = (Vec::new(), Budget::unlimited());
        let (a, b) = (rib(&[(0.0, 0.0), (0.0, 10.0)], s), rib(b, t));
        let res = Resolution::default();
        let past = passes(&a, &b, Vec3::X, res, &mut owes, &mut free, &Stop::new()).unwrap();
        (past, owes)
    });
    let first = core::mem::take(&mut all[0]);
    assert!(
        all[1..].iter().all(|x| *x == first),
        "{b:?}: {first:?} {all:?}"
    );
    first
}

/// Two ribs within the reach of each other from a rail on: the rail's order says nothing of the
/// stretch, so its middle is read, and the answer owes it.
#[test]
fn a_stretch_that_reaches_a_rail_is_read_and_owed() {
    let owed = vec![Owed::MeetingOverlapSampled, Owed::SplitMeetingsUnproved];
    // 2e-6 past the rib from the rail to z = 4, from z = 6 to the other rail, and all along
    let near = 2e-6;
    for x in [near, -near] {
        for b in [
            [(x, 0.0), (x, 4.0), (1.0, 10.0)],
            [(1.0, 0.0), (x, 6.0), (x, 10.0)],
            [(x, 0.0), (x, 5.0), (x, 10.0)],
        ] {
            let (past, owes) = read(&b);
            assert_eq!(past, x < 0.0, "{b:?}");
            assert_eq!(owes, if past { vec![] } else { owed.clone() }, "{b:?}");
        }
    }
    // in order at the rail, past the rib along the rest of the stretch
    assert!(read(&[(near, 0.0), (-near, 1.0), (-near, 4.0), (1.0, 10.0)]).0);
    // one curve: nothing between them
    assert!(read(&[(0.0, 0.0), (0.0, 5.0), (0.0, 10.0)]).0);
}

/// Ribs apart, and ribs that end together on a rail at a clear angle, are proved in order.
#[test]
fn ribs_apart_or_ending_together_owe_nothing() {
    assert_eq!(read(&[(1.0, 0.0), (1.0, 10.0)]), (false, vec![]));
    assert_eq!(read(&[(0.0, 0.0), (1.0, 10.0)]), (false, vec![]));
    assert_eq!(read(&[(1.0, 0.0), (0.0, 10.0)]), (false, vec![]));
    // across each other
    assert!(read(&[(-1.0, 0.0), (1.0, 10.0)]).0);
}

/// The block 50 x 30 x 20 with its edge at `x = 0, z = 20` cut where the radius changes its slope,
/// at 15 and 15.3, planned after the rounds of the other edges along `y`, one chain each, `others`
/// of them (the edge at `x = 0, z = 0` last); and the corner at 15.
fn planned(others: usize) -> (Brep, Plan, VertexId) {
    let mm = Length::from_mm;
    let size = [mm(50.0), mm(30.0), mm(20.0)];
    let doc = Document::default();
    let body = made::block(&Frame::WORLD, size, &doc).unwrap().body;
    let along = |x: f64, z: f64| -> EdgeId {
        let at = |e: &scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - Point3::new(x, 15.0, z)).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        };
        body.edges().find(at).unwrap().id()
    };
    let round = |e, size| BlendAsk {
        edges: vec![e],
        size,
        section: Section::Circle,
    };
    let mut asks: Vec<BlendAsk> = [(50.0, 20.0), (50.0, 0.0), (0.0, 0.0)][..others]
        .iter()
        .map(|&(x, z)| round(along(x, z), Size::Radius(mm(2.0))))
        .collect();
    let from = vertex(&body, Point3::new(0.0, 0.0, 20.0));
    let knots = [0.0, 0.0, 0.5, 0.51, 1.0, 1.0];
    let radii = [3.5, 3.5, 3.3, 3.0].map(mm);
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        1,
        &knots,
        &radii,
        from,
    );
    asks.push(round(along(0.0, 20.0), Size::law(law.unwrap())));
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cut = crate::law_split::cut(&body, &asks, &mut cx)
        .unwrap()
        .unwrap();
    let plan = crate::plan::plan(
        &cut.body,
        &cut.asks,
        mm(1e-5),
        &mut Budget::unlimited(),
        &stop,
    );
    let v = vertex(&cut.body, Point3::new(0.0, 15.0, 20.0));
    (cut.body, plan.unwrap(), v)
}

fn vertex(body: &Brep, at: Point3) -> VertexId {
    let near = |v: &scx_brep::Vertex<'_>| (v.point() - at).length() < 1e-9;
    body.vertices().find(near).unwrap().id()
}

fn untraced() -> CornerError {
    CornerError::Trace(SsiError::Untraced {
        at: Point3::new(0.0, 15.0, 20.0),
    })
}

/// A crossing that wasn't marched is named from the touch circles behind every other chain of the
/// plan, on the exact grant; a unit less runs out and says so, and so does a stop set before any
/// one of the payments.
#[test]
fn naming_an_unmarched_crossing_is_paid_and_stops_where_it_is_told() {
    let mut costs = Vec::new();
    for others in [0, 1, 3] {
        let (body, plan, v) = planned(others);
        let res = body.resolution();
        let on = |budget: &mut Budget, stop: &Stop| {
            unmarched(&body, &plan, v, res, untraced(), budget, stop)
        };
        let mut all = Budget::new(1 << 20);
        let named = on(&mut all, &Stop::new());
        assert!(
            matches!(named, CornerError::LawCornersCross { .. }),
            "{others}: {named:?}"
        );
        let cost = all.used();
        let named = on(&mut Budget::new(cost), &Stop::new());
        assert!(matches!(named, CornerError::LawCornersCross { .. }));
        for short in 0..cost {
            let got = on(&mut Budget::new(short), &Stop::new());
            assert!(matches!(got, CornerError::Exhausted(_)), "{short}: {got:?}");
        }
        let set = Stop::new();
        set.set();
        let mut none = Budget::new(1 << 20);
        assert!(matches!(on(&mut none, &set), CornerError::Stopped));
        assert_eq!(none.used(), 0);
        // the stop set before payment `k`
        let mut payments = 0;
        let ends = used_up(&body, &plan, v, res, &mut |_| {
            payments += 1;
            Ok(())
        });
        assert!(matches!(ends, Ok(Some(_))));
        for k in 0..payments {
            let (stop, mut free, mut seen) = (Stop::new(), Budget::unlimited(), 0);
            let got = used_up(&body, &plan, v, res, &mut |n| {
                if seen == k {
                    stop.set();
                }
                seen += 1;
                pay(n, &mut free, &stop)
            });
            assert!(matches!(got, Err(CornerError::Stopped)), "{k}: {got:?}");
            assert_eq!(seen, k + 1);
        }
        costs.push(cost);
    }
    // each chain more in front is paid for: two corners, and a chain and its run, at each look
    assert!(costs[0] < costs[1] && costs[1] < costs[2], "{costs:?}");
}

/// A vertex that is no corner of the plan: every corner was looked at and paid for, the cause stays,
/// and a grant one short runs out.
#[test]
fn a_miss_pays_for_every_corner_looked_at() {
    let (body, plan, _) = planned(2);
    let at = vertex(&body, Point3::new(0.0, 0.0, 0.0));
    assert!(plan.corner(at).is_none());
    let on = |budget: &mut Budget| {
        unmarched(
            &body,
            &plan,
            at,
            body.resolution(),
            untraced(),
            budget,
            &Stop::new(),
        )
    };
    let corners = plan.corners().len() as u64;
    let mut exact = Budget::new(corners);
    assert!(matches!(on(&mut exact), CornerError::Trace(_)));
    assert_eq!(exact.used(), corners);
    let short = on(&mut Budget::new(corners - 1));
    assert!(matches!(short, CornerError::Exhausted(_)), "{short:?}");
}
