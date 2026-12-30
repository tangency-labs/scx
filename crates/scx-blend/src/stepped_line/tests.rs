// Written for solidcorex. Apache-2.0.
//! What the division costs, that it is paid before it is read, and what the reports keep.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Document, Draft};
use scx_make::{Span, extrude};
use scx_num::cert::{Basis, Recorded};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

use super::*;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The prism over `outline` from `z` up `high`.
fn prism(outline: &[[f64; 2]], z: f64, high: f64) -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let on = |i: usize| Point2::new(outline[i][0], outline[i][1]);
    let n = outline.len();
    let sides = (0..n).map(|i| Segment::line(on(i), on((i + 1) % n)));
    let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let at = Frame::new(Point3::new(0.0, 0.0, 0.0), up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let span = Span::new(mm(z), mm(z + high));
    extrude(&region, &at, span, cx).unwrap().body
}

fn combined(a: &Brep, b: &Brep, op: BooleanOp) -> Done<scx_boolean::NoItems> {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc)).unwrap()
}

/// `n` layers 5 high about one upright edge, turn about square and narrower.
fn tower(n: usize) -> Brep {
    let mut body: Option<Brep> = None;
    for k in 0..n {
        let low = if k % 2 == 0 { 0.0 } else { 9.0 };
        let layer = prism(
            &[[0.0; 2], [20.0, low], [20.0, 20.0], [0.0, 20.0]],
            5.0 * k as f64,
            5.0,
        );
        body = Some(match body {
            Some(under) => combined(&under, &layer, BooleanOp::Union).body,
            None => layer,
        });
    }
    body.unwrap()
}

/// The upright edges of `body` at which `at` holds of the start, lowest first.
fn uprights(body: &Brep, at: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    let mut out: Vec<(f64, EdgeId)> = Vec::new();
    for e in body.edges() {
        let (p, q) = (e.start().point(), e.end().point());
        if (p.x - q.x).abs() < 1e-9 && (p.y - q.y).abs() < 1e-9 && at(p) {
            out.push((p.z.min(q.z), e.id()));
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out.into_iter().map(|x| x.1).collect()
}

fn chamfers(edges: Vec<EdgeId>) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Chord,
    }
}

type Parted = Result<Option<Vec<Vec<BlendAsk>>>, InsertError>;

fn parted(body: &Brep, asks: &[BlendAsk], limit: u64) -> (Parted, u64) {
    let mut budget = Budget::new(limit);
    let made = passes(body, asks, 1e-5, &mut budget, &Stop::new());
    (made, budget.used())
}

/// The prism over a regular polygon of `n` corners, and its upright edges.
fn drum(n: usize) -> (Brep, Vec<EdgeId>) {
    let corner = |k: usize| {
        let t = core::f64::consts::TAU * k as f64 / n as f64;
        [100.0 * fmath::cos(t), 100.0 * fmath::sin(t)]
    };
    let body = prism(&(0..n).map(corner).collect::<Vec<_>>(), 0.0, 10.0);
    let edges = uprights(&body, |_| true);
    assert_eq!(edges.len(), n);
    (body, edges)
}

/// No step: twice the edges are twice the work, also where the last of them ends the reading.
#[test]
fn picks_with_no_step_cost_their_number() {
    let (few, some) = drum(64);
    let (many, more) = drum(128);
    let whole = |body: &Brep, edges: &[EdgeId]| {
        let (made, used) = parted(body, &[chamfers(edges.to_vec())], u64::MAX);
        assert!(made.unwrap().is_none());
        used
    };
    let (one, two) = (whole(&few, &some), whole(&many, &more));
    assert!(one >= 64 / 16 && two <= 2 * one + 2, "{one} and {two}");
    // an edge named again, last
    let again = |edges: &[EdgeId]| [edges, &edges[..1]].concat();
    let (one, two) = (whole(&few, &again(&some)), whole(&many, &again(&more)));
    assert!(
        one >= 64 / 16 && two <= 2 * one + 2,
        "late: {one} and {two}"
    );
}

/// Twice the steps on one line are at most about twice the work, and each piece has a pass of its own.
#[test]
fn a_line_up_many_steps_costs_their_number() {
    let cost = |n: usize| {
        let body = tower(n);
        let edges = uprights(&body, |p| p.x.abs() < 1e-9 && p.y.abs() < 1e-9);
        assert_eq!(edges.len(), n);
        let (made, used) = parted(&body, &[chamfers(edges)], u64::MAX);
        let made = made.unwrap().unwrap();
        let held: Vec<usize> = made.iter().map(|t| t[0].edges.len()).collect();
        assert_eq!(held, vec![1; n]);
        used
    };
    let (one, two) = (cost(6), cost(12));
    // the ends of the line have no step beyond them
    assert!(two <= 2 * one + one / 2, "{one} and {two}");
}

/// Every grant short of the whole ends in a spent budget and never past it by a read not paid for; a
/// stop set ends it too.
#[test]
fn a_short_grant_and_a_stop_end_the_division() {
    let body = tower(4);
    let asks = [chamfers(uprights(&body, |_| true))];
    let (made, whole) = parted(&body, &asks, u64::MAX);
    assert!(made.unwrap().is_some());
    for limit in 0..whole {
        let (made, _) = parted(&body, &asks, limit);
        assert!(
            matches!(
                made,
                Err(InsertError::Exhausted(_) | InsertError::Plan(PlanError::Exhausted(_)))
            ),
            "{limit} of {whole}: {made:?}"
        );
    }
    assert!(parted(&body, &asks, whole).0.unwrap().is_some());
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::new(u64::MAX);
    let made = passes(&body, &asks, 1e-5, &mut budget, &stop);
    assert!(
        matches!(
            made,
            Err(InsertError::Stopped | InsertError::Plan(PlanError::Stopped))
        ),
        "{made:?}"
    );
}

/// An ask with no edge, first or last, leaves the request to the plan.
#[test]
fn an_empty_ask_is_not_parted() {
    let body = tower(2);
    let full = chamfers(uprights(&body, |p| p.x.abs() < 1e-9 && p.y.abs() < 1e-9));
    let empty = chamfers(Vec::new());
    assert!(
        parted(&body, core::slice::from_ref(&full), u64::MAX)
            .0
            .unwrap()
            .is_some()
    );
    for asks in [[full.clone(), empty.clone()], [empty, full]] {
        assert!(parted(&body, &asks, u64::MAX).0.unwrap().is_none());
    }
}

/// The box over the square from `a` to `b` each way, 10 high.
fn square(a: f64, b: f64) -> Brep {
    prism(&[[a, a], [b, a], [b, b], [a, b]], 0.0, 10.0)
}

/// The upright edge of `body` at `x`, `x`.
fn corner(body: &Brep, x: f64) -> EdgeId {
    uprights(body, |p| (p.x - x).abs() < 1e-9 && (p.y - x).abs() < 1e-9)[0]
}

fn acc(x: f64) -> Accuracy {
    Accuracy::new(mm(x)).unwrap()
}

/// `body` with the accuracy `x` recorded on `e`, not raised where it is `None`.
fn recorded(body: &Brep, e: EdgeId, x: Option<f64>) -> Brep {
    let mut draft = body.edit();
    draft.edge_mut(e).unwrap().accuracy = x.map(|x| {
        let basis = Basis::Measured;
        Arc::new(Recorded { acc: acc(x), basis })
    });
    draft.finish(&Document::default()).unwrap().0
}

/// The pass that made `body`, its report saying `warnings` and raising each of `raised` from the first
/// of its accuracies to the second.
fn pass(body: &Brep, warnings: Vec<Warning>, raised: &[(Entity, f64, f64)]) -> Done<NoItems> {
    let mut report = Report::empty(7);
    report.warnings = warnings;
    for &(entity, before, after) in raised {
        report.raised.push(Raise {
            entity,
            before: if before > 0.0 {
                acc(before)
            } else {
                Accuracy::ZERO
            },
            after: acc(after),
        });
        report.warnings.push(Warning {
            entity,
            kind: WarningKind::AccuracyRaised,
        });
    }
    Done {
        body: body.clone(),
        changes: scx_brep::Changes::default(),
        report,
    }
}

type Said = Result<Report<NoItems>, InsertError>;

fn said<C>(asked: &Brep, of: [&Done<NoItems>; 2], cut: &Done<C>, limit: u64) -> (Said, u64) {
    let (mut budget, stop) = (Budget::new(limit), Stop::new());
    let passes = [(of[0], None), (of[1], Some(Operand::from_raw(1)))];
    let made = still_said(asked, passes, cut, &mut Walk::new(&mut budget, &stop));
    (made, budget.used())
}

/// A warning no Boolean and no raise makes.
const TOLD: WarningKind = WarningKind::AccuracyPastResolution;

/// Of two boxes that overlap, what each one's report says of an edge the intersection keeps stays on what
/// the edge became, what it says of one cut off goes, and a pick it names by the body asked stands.
#[test]
fn a_pass_s_warnings_go_through_the_intersection() {
    let (first, second) = (square(0.0, 10.0), square(5.0, 15.0));
    let cut = combined(&first, &second, BooleanOp::Intersect);
    // a body with more edges than either, for an id only it has
    let asked = drum(32).0;
    let pick = Entity::Edge(asked.edges().map(scx_brep::Edge::id).max().unwrap());
    let whole = Entity::Region(RegionId::OUTSIDE);
    // each box's corner inside the other, and its corner outside
    let report = |body: &Brep, inside: f64, outside: f64| {
        assert!(!holds(body, pick));
        let on = [inside, outside].map(|x| Entity::Edge(corner(body, x)));
        let all = [on[0], on[1], pick, whole];
        pass(
            body,
            all.map(|entity| Warning { entity, kind: TOLD }).to_vec(),
            &[],
        )
    };
    let of = [report(&first, 10.0, 0.0), report(&second, 5.0, 15.0)];
    let now = [10.0, 5.0].map(|x| Entity::Edge(corner(&cut.body, x)));
    for (k, now) in now.into_iter().enumerate() {
        let none = [&first, &second].map(|b| pass(b, vec![], &[]));
        let mut two = [&none[0], &none[1]];
        two[k] = &of[k];
        let got = said(&asked, two, &cut, u64::MAX).0.unwrap();
        let on: Vec<Entity> = got.warnings.iter().map(|w| w.entity).collect();
        assert_eq!(on, [whole, now, pick], "{k}");
        assert!(got.raised.is_empty());
    }
}

/// A raise says what the result records, not what its pass did: past a later step that took the entity
/// farther off it ends there, from the least it had before any step, once; one the result does not
/// record is none, nor its warning; and one whose entity is gone goes.
#[test]
fn a_raise_describes_the_result() {
    let (first, second) = (square(0.0, 10.0), square(5.0, 15.0));
    let mut cut = combined(&first, &second, BooleanOp::Intersect);
    let kept = corner(&cut.body, 10.0);
    let (inside, outside) = (corner(&first, 10.0), corner(&first, 0.0));
    let raised = [
        (Entity::Edge(inside), 1e-7, 1e-6),
        (Entity::Edge(outside), 1e-7, 1e-6),
    ];
    let (one, none) = (pass(&first, vec![], &raised), pass(&second, vec![], &[]));
    let edge = Entity::Edge(kept);
    let told = |cut: &Done<scx_boolean::NoItems>| {
        let got = said(&first, [&one, &none], cut, u64::MAX).0.unwrap();
        let kinds = got.warnings.iter().map(|w| (w.entity, w.kind));
        let raises = got.raised.iter().map(|r| (r.entity, r.before, r.after));
        (kinds.collect::<Vec<_>>(), raises.collect::<Vec<_>>())
    };
    let warned = vec![(edge, WarningKind::AccuracyRaised)];
    // as its pass left it, and taken on by a step after that says so
    cut.body = recorded(&cut.body, kept, Some(1e-6));
    assert_eq!(
        told(&cut),
        (warned.clone(), vec![(edge, acc(1e-7), acc(1e-6))])
    );
    cut.body = recorded(&cut.body, kept, Some(5e-6));
    assert_eq!(
        told(&cut),
        (warned.clone(), vec![(edge, acc(1e-7), acc(5e-6))])
    );
    let after = pass(&cut.body, vec![], &[(edge, 1e-6, 5e-6)]).report;
    (cut.report.warnings, cut.report.raised) = (after.warnings, after.raised);
    assert_eq!(told(&cut), (warned, vec![(edge, acc(1e-7), acc(5e-6))]));
    // made exact again, or no less so than it was
    for x in [None, Some(1e-7)] {
        cut.body = recorded(&cut.body, kept, x);
        assert_eq!(told(&cut), (vec![], vec![]), "{x:?}");
    }
    // the edge is gone
    cut.body = Draft::new().finish(&Document::default()).unwrap().0;
    assert!(!holds(&cut.body, edge));
    assert_eq!(told(&cut), (vec![], vec![]));
}

/// Many warnings on both operands cost the records once and themselves, the last on an entity that is gone;
/// every grant short of the whole is spent.
#[test]
fn many_reports_read_the_records_once() {
    let outline = |n: usize, by: f64| -> Vec<[f64; 2]> {
        let on = |k: usize| {
            let t = core::f64::consts::TAU * k as f64 / n as f64;
            [by + 100.0 * fmath::cos(t), 100.0 * fmath::sin(t)]
        };
        (0..n).map(on).collect()
    };
    let cost = |n: usize| {
        let bodies = [0.0, 30.0].map(|by| prism(&outline(n, by), 0.0, 10.0));
        let cut = combined(&bodies[0], &bodies[1], BooleanOp::Intersect);
        let of = [&bodies[0], &bodies[1]].map(|b| {
            let mut on: Vec<Entity> = b.edges().map(|e| Entity::Edge(e.id())).collect();
            // one no body has
            on.push(Entity::Edge(EdgeId::from_raw(u32::MAX)));
            pass(
                b,
                on.into_iter()
                    .map(|entity| Warning { entity, kind: TOLD })
                    .collect(),
                &[],
            )
        });
        let (got, used) = said(&bodies[0], [&of[0], &of[1]], &cut, u64::MAX);
        let kept = got.unwrap().warnings.len();
        // the caps' and walls' edges either body keeps
        assert!(kept > 2 * n, "{kept} of {n}");
        if n < 20 {
            for limit in 0..used {
                let short = said(&bodies[0], [&of[0], &of[1]], &cut, limit).0;
                assert!(matches!(short, Err(InsertError::Exhausted(_))), "{limit}");
            }
        }
        used
    };
    let (one, two, four) = (cost(16), cost(32), cost(64));
    assert!(
        two <= 2 * one + 2 && four <= 2 * two + 2,
        "{one} {two} {four}"
    );
}
