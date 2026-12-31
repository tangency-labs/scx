// Written for solidcorex. Apache-2.0.
//! [`under_dished_top`]: all it reads of the picked edge and of the size asked is on the caller's budget
//! and stop (scx issue 1189).

#![allow(clippy::panic)] // test

use scx_num::budget::Budget;
use scx_num::error::ErrorKind;

use super::*;
use crate::EdgeLaw;
use crate::trace::stops_after;

/// A plate 20 x 20 x 2 with a wall 2 thick on it, 12 high, a cylinder of 26 cut from its top down to 10 in
/// the middle; the wall's foot, and the wall's face beside it.
fn dipped(doc: Document) -> (Brep, EdgeId, FaceId) {
    let mm = Length::from_mm;
    let mut own = scx_brep::op::PlainCx::new();
    let cx = &mut own.cx(&doc);
    let wall = scx_make::block(&Frame::WORLD, [2.0, 20.0, 12.0].map(mm), cx).unwrap();
    let plate = scx_make::block(&Frame::WORLD, [20.0, 20.0, 2.0].map(mm), cx).unwrap();
    let axis = Frame::new(Point3::new(-1.0, 10.0, 36.0), Vec3::X, Vec3::Z).unwrap();
    let rod = scx_make::cylinder(&axis, mm(26.0), mm(4.0), cx).unwrap();
    let wall = boolean(&wall.body, &rod.body, BooleanOp::Subtract, cx).unwrap();
    let body = boolean(&wall.body, &plate.body, BooleanOp::Union, cx)
        .unwrap()
        .body;
    let at = |p: Point3| (p - Point3::new(2.0, p.y, 2.0)).length() < 1e-9;
    let foot = body
        .edges()
        .find(|e| at(e.start().point()) && at(e.end().point()))
        .unwrap();
    let face = foot
        .fins()
        .map(|x| x.face)
        .find(|f| crate::runout::outward(&body, *f).unwrap().x > 0.5)
        .unwrap();
    let foot = foot.id();
    (body, foot, face)
}

/// `body` with `edge`'s line written as a clamped spline of degree one with `n` poles, the parameters kept.
fn splined(body: &Brep, edge: EdgeId, n: u32, doc: Document) -> Brep {
    let EdgeShape::Curve { curve, interval } = body.edge(edge).unwrap().shape().clone() else {
        panic!("the foot is a line");
    };
    let (lo, hi) = (interval.min(), interval.max());
    let at = |i: u32| {
        if i + 1 == n {
            hi
        } else {
            lo + (hi - lo) * (f64::from(i) / f64::from(n - 1))
        }
    };
    let mut knots = vec![lo];
    knots.extend((0..n).map(at));
    knots.push(hi);
    let poles = (0..n).map(|i| curve.point(at(i))).map(|p| [p.x, p.y, p.z]);
    let knots = KnotVector::new(1, knots).unwrap();
    let spline = NurbsCurve::new(knots, poles.collect(), None).unwrap();
    let mut draft = body.edit();
    draft.edge_mut(edge).unwrap().shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(spline)),
        interval,
    };
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The answer for a blend of 9 past the dip, 8 over the plate.
fn asked(
    body: &Brep,
    (edge, face): (EdgeId, FaceId),
    size: Size,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let doc = Document::default();
    let settings = Settings::new();
    let asks = [BlendAsk {
        edges: vec![edge],
        size,
        section: Section::Circle,
    }];
    let tol = doc.resolution().approx();
    let free = &mut Budget::unlimited();
    let plan = crate::plan::plan(body, &asks, tol, free, &Stop::new()).unwrap();
    let mut scratch = Scratch::new();
    let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    under_dished_top(body, &plan, &asks, (0, edge, face), budget, &cx)
}

/// The picked edge a straight spline: the read of its poles, the first thing done, ends at a short grant
/// and at a stop set within it.
#[test]
fn a_long_straight_pick_is_read_on_the_budget_and_the_stop() {
    let doc = Document::default();
    let (plain, edge, face) = dipped(doc);
    let size = || Size::Radius(Length::from_mm(9.0));
    let mut line = Budget::unlimited();
    assert!(asked(&plain, (edge, face), size(), &mut line, &Stop::new()).unwrap());
    for n in [2_u32, 256, 32_769] {
        let body = splined(&plain, edge, n, doc);
        let poles = u64::from(n);
        let mut all = Budget::unlimited();
        assert!(asked(&body, (edge, face), size(), &mut all, &Stop::new()).unwrap());
        // the ends once, and each pole
        assert_eq!(all.used(), line.used() + poles + 1, "{n}");
        for grant in [0, 1, poles / 2, poles, all.used() - 1] {
            let short = &mut Budget::new(grant);
            let cut = asked(&body, (edge, face), size(), short, &Stop::new()).unwrap_err();
            assert_eq!(cut.kind(), ErrorKind::Exhausted, "{n}: {grant}");
        }
        let mut some = Budget::unlimited();
        let run = |stop: &Stop| asked(&body, (edge, face), size(), &mut some, stop);
        let halted = stops_after(poles / 2, run).unwrap_err();
        assert_eq!(halted.kind(), ErrorKind::Cancelled, "{n}");
        assert_eq!(some.used(), poles / 2, "{n}");
    }
}

/// A law of one size is read as that size, a law that varies is not one the trim takes; its values are
/// paid for, and the edge's curve is walked no more than for a radius.
#[test]
fn a_law_is_read_as_its_one_size_on_the_budget() {
    let doc = Document::default();
    let (plain, edge, face) = dipped(doc);
    let body = splined(&plain, edge, 256, doc);
    let from = body.edge(edge).unwrap().start().id();
    let law = |a: f64, b: f64| {
        let values = [a, b].map(Length::from_mm);
        let law = EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &values, from).unwrap();
        Size::Law(Arc::new(law))
    };
    let run = |size: Size| {
        let mut budget = Budget::unlimited();
        let got = asked(&body, (edge, face), size, &mut budget, &Stop::new()).unwrap();
        (got, budget.used())
    };
    let (got, radius) = run(Size::Radius(Length::from_mm(9.0)));
    assert!(got);
    assert_eq!(run(law(9.0, 9.0)), (true, radius + 2));
    assert_eq!(run(law(9.0, 9.5)), (false, 2));
    let cut = asked(
        &body,
        (edge, face),
        law(9.0, 9.5),
        &mut Budget::new(1),
        &Stop::new(),
    );
    assert_eq!(cut.unwrap_err().kind(), ErrorKind::Exhausted);
}
