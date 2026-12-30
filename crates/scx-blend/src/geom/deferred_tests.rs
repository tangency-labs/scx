// Written for solidcorex. Apache-2.0.
//! A single crossing to the chain's next link is traced with the chain's faces, not in the plan
//! ([`super::roll_on_run`]): its ball is judged there, once (row `PF10674`).
//!
//! The part is `case_33`'s (`tests/notch_wall_rim.rs`, row `PF5770`): a disc notched by a hexagon and
//! grooved round its axis, the groove's bottom rounded 2 and its rims 3. The notch wall's rim runs
//! from the groove's cone over the round of 3 to the cylinder. Its round of 1 crosses the cone's seam
//! before the join, and one piece on the wall and the face past the seam leads on to it.

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_make::{Path, PathFrame, Piece, Shape, Turn, sweep};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::{Fullness, LeadIn, Section, SmoothOrder};

use super::{GeomError, roll_on_run};
use crate::{BlendAsk, InsertError, Plan, PlanError, Size, SizeError, TraceError, blend, plan};

fn with_cx<T>(f: impl FnOnce(&mut scx_brep::op::Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn part() -> Brep {
    let (doc, s3) = (Document::default(), 3.0_f64.sqrt());
    // where the hexagon's lower sides cross the circle: x^2 + (9 + x / sqrt 3)^2 = 12.5^2
    let (a, b, c) = (1.0 + 1.0 / 3.0, 18.0 / s3, 81.0 - 156.25);
    let x = (-b + (b * b - 4.0 * a * c).sqrt()) / (2.0 * a);
    let y = 9.0 + x / s3;
    let line =
        |p: [f64; 2], q: [f64; 2]| Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]));
    let segs = vec![
        line([0.0, 9.0], [x, y]),
        Segment::Arc {
            centre: Point2::new(0.0, 0.0),
            start: Point2::new(x, y),
            end: Point2::new(-x, y),
            sense: Sense::Reversed,
        },
        line([-x, y], [0.0, 9.0]),
    ];
    let disc = Region::new(segs, vec![], doc.resolution()).unwrap();
    let up = Piece::Line {
        from: Point3::ORIGIN,
        to: Point3::new(0.0, 0.0, 20.0),
    };
    let path = Path::new(&[up], doc.resolution()).unwrap();
    let shaped = PathFrame::Shaped(Shape::PLAIN);
    let disc = with_cx(|cx| sweep(&disc, &Frame::WORLD, &path, &shaped, cx))
        .unwrap()
        .body;
    let h = s3 * 3.0;
    let ring = [
        [10.0, 10.0],
        [13.0, 10.0 - h],
        [19.0, 10.0 - h],
        [22.0, 10.0],
        [19.0, 10.0 + h],
        [13.0, 10.0 + h],
    ];
    let next = ring.iter().cycle().skip(1);
    let ring = ring.iter().zip(next).map(|(p, q)| line(*p, *q)).collect();
    let ring = Region::new(ring, vec![], doc.resolution()).unwrap();
    let at = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let ring = with_cx(|cx| scx_make::revolve(&ring, &at, Turn::Full, cx))
        .unwrap()
        .body;
    let part = with_cx(|cx| boolean(&disc, &ring, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let part = rounded(&part, &[Point3::new(0.0, 10.0, 10.0)], 2.0);
    let q = s3 / 2.0 * 12.5;
    let rims = [
        Point3::new(-6.25, q, 5.669_872_981_077_808),
        Point3::new(-6.25, q, 14.330_127_018_922_191),
    ];
    rounded(&part, &rims, 3.0)
}

/// The edge that runs nearest `q`.
fn edge_near(body: &Brep, q: Point3) -> EdgeId {
    let off = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=400)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 400.0)
            .map(|t| curve.point(t).distance(q))
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    let near = body.edges().min_by(|a, b| off(a).total_cmp(&off(b)));
    near.unwrap().id()
}

fn ask(body: &Brep, picks: &[Point3], r: f64) -> BlendAsk {
    BlendAsk {
        edges: picks.iter().map(|&q| edge_near(body, q)).collect(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }
}

fn rounded(body: &Brep, picks: &[Point3], r: f64) -> Brep {
    let ask = ask(body, picks, r);
    with_cx(|cx| blend(body, &[ask], cx)).unwrap().done.body
}

/// `body` with face `f`'s surface given as a net.
fn as_net(body: &Brep, f: FaceId) -> Brep {
    let face = body.face(f).unwrap();
    let b = face.uv_box().unwrap();
    let (u, v) = (b.x_interval(), b.y_interval());
    let over = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()).unwrap();
    let net = face.surface().to_nurbs(&over).unwrap();
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    let made = draft.finish(&Document::default()).map_err(|u| u.cause);
    made.unwrap().0
}

const TOL: f64 = 1e-4;

/// The notch wall's rim chain above the groove, asked a round of 1.
fn planned(body: &Brep) -> Plan {
    let wall = |z: f64, rho: f64| {
        // on the wall y = 9 - x / sqrt 3 at `rho` from the axis
        let (a, b, c) = (4.0 / 3.0, 18.0 / 3.0_f64.sqrt(), 81.0 - rho * rho);
        let x = (-b + (b * b - 4.0 * a * c).sqrt()) / (2.0 * a);
        Point3::new(x, 9.0 + x / 3.0_f64.sqrt(), z)
    };
    let picks = [wall(12.0, 11.155), wall(14.3, 12.45), wall(18.0, 12.5)];
    let asks = [ask(body, &picks, 1.0)];
    let mut budget = Budget::unlimited();
    plan(body, &asks, Length::from_mm(TOL), &mut budget, &Stop::new()).unwrap()
}

/// The faces of each piece traced with the chain's faces, each judged on the way: what it is
/// charged is its march and the judgement of its ball, once each. With whether the ball rolls on a
/// net there.
fn judged(body: &Brep, plan: &Plan) -> Vec<([FaceId; 2], bool)> {
    let (chain, stop) = (&plan.chains()[0], Stop::new());
    let runs = chain.trace().unwrap().runs();
    let mut out = Vec::new();
    for s in chain.seams() {
        let mut spent = Budget::unlimited();
        let piece = roll_on_run(body, runs, chain.rolled(), s, TOL, &mut spent, &stop).unwrap();
        if s.traced.is_some() {
            assert_eq!(spent.used(), 0, "a piece the plan traced is judged there");
            continue;
        }
        let (run, next) = (&runs[s.run], &runs[s.next.unwrap()]);
        let mut march = Budget::unlimited();
        let (at, scale) = (s.at, s.scale);
        crate::trace::roll_on_piece(body, run, next, at, TOL, scale, &mut march, &stop)
            .unwrap()
            .unwrap();
        let mut scan = Budget::unlimited();
        let folds = crate::trace::piece_folds(&piece, TOL, &mut scan, &stop);
        assert_eq!(folds, Ok(None));
        assert!(scan.used() >= 3, "{}", scan.used());
        assert_eq!(spent.used(), march.used() + scan.used());
        let [[a0, b0], [a1, b1]] = piece.rails();
        assert!(b0.min(b1) - a0.max(a1) > 0.1, "{:?}", piece.rails());
        let supports = piece.blend().supports();
        let net = supports
            .iter()
            .any(|s| matches!(s.surface(), Surface::Nurbs(_)));
        out.push((piece.faces(), net));
    }
    out
}

/// A piece of positive length to the next link is judged, on the part's own faces and with the
/// face it rolls onto given as a net.
#[test]
fn a_piece_traced_with_the_faces_is_judged_once() {
    let body = part();
    let plan = planned(&body);
    let pieces = judged(&body, &plan);
    let [(on, false)] = pieces[..] else {
        panic!("one crossing to the next link: {pieces:?}");
    };
    let onto = plan.chains()[0]
        .seams()
        .iter()
        .find(|s| s.traced.is_none())
        .unwrap()
        .at
        .onto;
    assert!(on.contains(&onto));
    let net = as_net(&body, onto);
    assert!(matches!(
        net.face(onto).unwrap().surface(),
        Surface::Nurbs(_)
    ));
    assert_eq!(judged(&net, &planned(&net)), [(on, true)]);
}

/// A ball that folds on such a piece is refused as on one the plan traced, so its size is named and
/// tried the same way.
#[test]
fn a_fold_on_such_a_piece_is_refused_as_the_plans_is() {
    let body = part();
    let plan = planned(&body);
    let cause = TraceError::BallFolds {
        edge: plan.chains()[0].trace().unwrap().runs()[0].lead(),
        radius: 1.0,
        fits: Some(0.5),
    };
    let got = crate::insert::faces_refused(&plan, 0, GeomError::RollOn { cause });
    let want = InsertError::Plan(PlanError::Trace { ask: 0, cause });
    assert_eq!(got, want);
}

/// A lead-in on such a piece is held to straight sections there too: the plan has not seen its faces.
/// It has the ball of the round planned, so it crosses the seam at the same place.
#[test]
fn a_lead_in_on_such_a_piece_is_refused_beside_a_face_that_bends() {
    let body = part();
    let plan = planned(&body);
    let (chain, stop) = (&plan.chains()[0], Stop::new());
    let seam = chain.seams().iter().find(|s| s.traced.is_none()).unwrap();
    let lead_in = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::LeadIn(LeadIn::USUAL),
    };
    let traced = crate::trace::trace_on_rims(
        &body,
        chain.chain(),
        &Size::Radius(Length::from_mm(1.0)),
        lead_in,
        Length::from_mm(TOL),
        &crate::closed::Rims::new(&body),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    let mut budget = Budget::unlimited();
    let got = roll_on_run(&body, traced.runs(), &[], seam, TOL, &mut budget, &stop);
    let Err(GeomError::RollOn {
        cause: TraceError::Size { cause, .. },
    }) = got
    else {
        panic!("{:?}", got.map(|r| r.faces()));
    };
    assert!(matches!(cause, SizeError::LeadInBesideBend { .. }));
}
