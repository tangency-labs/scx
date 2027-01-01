// Written for solidcorex. Apache-2.0.
//! A curved piece leaving a boundary edge inside its end vertex's ball (the pin's
//! `tail_gap_within_vertex_ball`, #18065): `faceface::runs_along` proves it within the
//! vertex's recorded accuracy. No corpus case reaches it (no operand there records a vertex
//! accuracy where a piece is read along an edge), so these are constructed, with closed-form
//! truth: an arc of radius `R` tangent to the cube's top front edge at `x = X_T` stands
//! `X_T^2 / (2 R)` (to first order) off it at the edge's end `x = 0`.

use scx_brep::{Brep, Document, EdgeId};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;

use super::{loosened, pt, unit};
use crate::contact::On;
use crate::error::BooleanError;
use crate::faceface::{Coincidence, EdgeArcs, RunProof, beside_its_edge, curve_failed, runs_along};
use crate::geom::{Operands, Side, nurbs_at};
use crate::points::Point;

const R: f64 = 1.0;

/// The unit cube's edge from `(0, 0, 1)` to `(1, 0, 1)`.
fn top_front(cube: &Brep) -> EdgeId {
    let want = [pt([0.0, 0.0, 1.0]), pt([1.0, 0.0, 1.0])];
    cube.edges()
        .find(|e| {
            let [v, w] = e.ends();
            let ps = [v, w].map(|id| cube.vertex(id).unwrap().point());
            ps == want || ps == [want[1], want[0]]
        })
        .unwrap()
        .id()
}

/// The arc of radius `R` in the cube's front face `y = 0`, tangent to its top edge at
/// `x = x_t` and run from there to `x = 0`, and how far its end at `x = 0` stands below the
/// edge (`R - sqrt(R^2 - x_t^2)`).
fn tail(x_t: f64) -> (Curve, Extent1d, f64) {
    let frame = Frame::new(
        pt([x_t, 0.0, 1.0 - R]),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let curve = Curve::Circle(Circle::new(frame, Length::from_mm(R), Sense::Forward).unwrap());
    // angle 0 is the tangent point; the end at x = 0 is at `asin(x_t / R)` one way or the other
    let a = fmath::asin(x_t / R);
    let t = [-a, a]
        .into_iter()
        .find(|&s| curve.point(s).x.abs() < 1e-12)
        .unwrap();
    let span = Extent1d::new(t.min(0.0), t.max(0.0)).unwrap();
    (curve, span, R - (R * R - x_t * x_t).sqrt())
}

fn along(a: &Brep, b: &Brep, x_t: f64) -> RunProof {
    let (curve, t, _) = tail(x_t);
    along_under(Proofs::Prove, a, b, &curve, t)
}

fn along_under(proofs: Proofs, a: &Brep, b: &Brep, curve: &Curve, t: Extent1d) -> RunProof {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    along_within(proofs, [a, b], curve, t, &mut budget, &stop).unwrap()
}

fn along_within(
    proofs: Proofs,
    [a, b]: [&Brep; 2],
    curve: &Curve,
    t: Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<RunProof, BooleanError> {
    runs_along(
        Operands { a, b },
        &EdgeArcs::default(),
        Side::A,
        top_front(a),
        curve,
        t,
        [None, None],
        None,
        None,
        proofs,
        budget,
        stop,
    )
}

/// The cube's corner `(0, 0, 1)` records an accuracy of 1e-3; the arc tangent at
/// `x = 0.03` stands 4.5e-4 off the edge at that corner, past the edge's coincidence and
/// inside the corner's ball, so the pin's second try proves it along the edge
/// ([`RunProof::Retried`], owing `PinRetry`). With the corner at the body's own resolution the
/// paired path is not proved.
#[test]
fn an_arc_leaving_an_edge_inside_its_corners_ball_runs_along_it() {
    let doc = Document::default();
    let b = unit(doc);
    let x_t = 0.03;
    let sag = tail(x_t).2;
    assert!((sag - 4.501_013e-4).abs() < 1e-9, "{sag:e}");
    let loose = loosened(&unit(doc), [0.0, 0.0, 1.0], 1e-3, doc);
    assert_eq!(along(&loose, &b, x_t), RunProof::Retried);
    // proved 4.5e-4 off the edge at the corner, past the coincidence (PF2895)
    assert_eq!(along(&unit(doc), &b, x_t), RunProof::Apart);
}

/// An arc whose end stands a hundredth under the edge's reach off it is proved along it, and one a
/// hundredth over is proved to leave it. On any fewer units than that takes the budget has run out, and
/// on a set stop the search was stopped: neither reads as a piece nothing is proved of.
#[test]
fn a_budget_or_a_stop_that_ends_the_proof_is_told() {
    let doc = Document::default();
    let (a, b) = (unit(doc), unit(doc));
    for (share, want) in [(0.99, RunProof::Proved), (1.01, RunProof::Apart)] {
        let sag = share * doc.resolution().zone().mm();
        let (curve, t, _) = tail((2.0 * R * sag - sag * sag).sqrt());
        let ask = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let got = along_within(Proofs::Prove, [&a, &b], &curve, t, &mut budget, stop);
            (got, budget.used())
        };
        let (got, took) = ask(u64::MAX, &Stop::new());
        assert_eq!(got.unwrap(), want, "{share}");
        assert_eq!(ask(took, &Stop::new()).0.unwrap(), want, "{share}");
        // the arc nearer than the reach is proved along it in closed form, on no units
        assert!(took > 0 || want == RunProof::Proved, "{share}");
        for limit in 0..took {
            let (got, _) = ask(limit, &Stop::new());
            let spent = matches!(got, Err(BooleanError::Exhausted { .. }));
            assert!(spent, "{share}, {limit} of {took}: {got:?}");
        }
        let stop = Stop::new();
        stop.set();
        let (got, _) = ask(u64::MAX, &stop);
        assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
    }
}

/// The arc tangent at `x = 0.05` stands 1.25e-3 off the edge at the corner, past the
/// corner's 1e-3: its end is outside the ball, so the ball does not widen the proof, and
/// the arc is proved off the edge past it (PF2895).
#[test]
fn an_arc_ending_outside_its_corners_ball_does_not_run_along_the_edge() {
    let doc = Document::default();
    let b = unit(doc);
    let x_t = 0.05;
    let sag = tail(x_t).2;
    assert!((sag - 1.250_782e-3).abs() < 1e-9, "{sag:e}");
    let loose = loosened(&unit(doc), [0.0, 0.0, 1.0], 1e-3, doc);
    assert_eq!(along(&loose, &b, x_t), RunProof::Apart);
}

/// The ball is the corner's at the edge's own end: a corner that records 1e-3 at the other
/// end of the edge, `(1, 0, 1)`, holds neither end of the arc and does not widen the proof:
/// the arc is proved off the edge (PF2895).
#[test]
fn a_loose_corner_at_the_edges_far_end_does_not_widen_the_proof() {
    let doc = Document::default();
    let b = unit(doc);
    let loose = loosened(&unit(doc), [1.0, 0.0, 1.0], 1e-3, doc);
    assert_eq!(along(&loose, &b, 0.03), RunProof::Apart);
}

/// A failed foot, inversion or certificate in `runs_along` passes on, as the pin's
/// `curve_piece_runs_along_edge` passes its curve errors on (PF1223): the budget's and the
/// stop's errors as themselves, any other as the edge's NURBS refusal, never as "does not run
/// along".
#[test]
fn a_failed_curve_query_refuses_rather_than_reading_as_not_along() {
    let doc = Document::default();
    let e = top_front(&unit(doc));
    let spent = Budget::new(0).charge(1).unwrap_err();
    assert_eq!(
        curve_failed(scx_curve::CurveError::Exhausted(spent), e, Side::A),
        BooleanError::of_budget(spent)
    );
    assert_eq!(
        curve_failed(scx_curve::CurveError::Stopped, e, Side::A),
        BooleanError::Cancelled
    );
    assert_eq!(
        curve_failed(
            scx_curve::CurveError::NotFinite(scx_curve::Part::Radius),
            e,
            Side::B
        ),
        nurbs_at(e, Side::B, crate::error::NurbsSite::CurveSearch)
    );
}

/// PF2911, PF2954: a piece proved off the cube's top front edge would stand beside it as a
/// section of its own (and so refuses, a strip thinner than the resolution) unless the other
/// operand's face lies on a face of the edge by stage 3's coincidences (the piece is then the
/// edge's own crossing, its gap the section's error, and is read along it). The other face
/// here is `b`'s face 0; the cube's top and front faces bound the edge, and another face does
/// not.
#[test]
fn a_piece_proved_off_its_edge_stands_beside_it_unless_the_other_face_lies_on_the_edges_face() {
    let doc = Document::default();
    let a = unit(doc);
    let b = unit(doc);
    let e = top_front(&a);
    let fins: Vec<_> = a.edge(e).unwrap().fins().map(|f| f.face).collect();
    let off = a
        .faces()
        .map(scx_brep::Face::id)
        .find(|f| !fins.contains(f))
        .unwrap();
    let x = b.faces().next().unwrap().id();
    let ops = Operands { a: &a, b: &b };
    let lying = |f| Coincidence {
        faces: [f, x],
        same: true,
        shared: Vec::new(),
        film: 0.0,
    };
    assert!(beside_its_edge(ops, Side::A, e, x, &[]));
    assert!(beside_its_edge(ops, Side::A, e, x, &[lying(off)]));
    for f in fins {
        assert!(!beside_its_edge(ops, Side::A, e, x, &[lying(f)]));
    }
}

/// Row PF4447 (`DecisionSite::EdgeCoincidenceSampled`): an arc of radius 1e5 in the cube's
/// front face, tangent to its top front edge at `x = 0.5` and run over `x` in `[0.1, 0.9]`,
/// stands at most `0.4^2 / 2e5 = 8e-7` below the edge, inside its coincidence. Under
/// `Proofs::Prove` the paired path proves it along the edge; under `Proofs::Sample` the pin's
/// coincidence check reads it along at its samples and the run is the site's decision, marked.
/// The arc of `an_arc_leaving_an_edge_inside_its_corners_ball_runs_along_it`, 4.5e-4 off at
/// the corner, reads "no" at the samples and is still proved off the edge, as under Prove.
#[test]
fn a_curve_within_an_edges_coincidence_is_read_along_it_at_the_pins_samples_under_sample_only() {
    let doc = Document::default();
    let (a, b) = (unit(doc), unit(doc));
    let big = 1e5;
    let frame = Frame::new(
        pt([0.5, 0.0, 1.0 - big]),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let curve = Curve::Circle(Circle::new(frame, Length::from_mm(big), Sense::Forward).unwrap());
    let a4 = fmath::asin(0.4 / big);
    let t = Extent1d::new(-a4, a4).unwrap();
    let ends = [t.min(), t.max()].map(|s| curve.point(s));
    assert!(
        ends.iter()
            .all(|p| (p.x - 0.5).abs() > 0.399 && p.y.abs() < 1e-12)
    );
    assert_eq!(
        along_under(Proofs::Prove, &a, &b, &curve, t),
        RunProof::Proved
    );
    match along_under(Proofs::Sample, &a, &b, &curve, t) {
        RunProof::Coincided(mark) => assert_eq!(
            mark.site().owed(),
            scx_num::cert::Owed::EdgeCoincidenceSampled
        ),
        other => panic!("{other:?}"),
    }
    let (tail_curve, tail_t, _) = tail(0.03);
    assert_eq!(
        along_under(Proofs::Sample, &unit(doc), &b, &tail_curve, tail_t),
        RunProof::Apart
    );
}

/// PF4518: an edge's arc proof read through [`EdgeArcs`] is the edge's own
/// ([`Curve::as_arc_within`]), on its first ask and every later one: the whole rational
/// circle of a cube edge's id, proved a circle, and the same circle squashed by 1%, proved one
/// only within a reach that holds the squash; each reach its own answer.
#[test]
fn an_edges_arc_proof_is_read_once_and_answers_as_the_edge() {
    let doc = Document::default();
    let cube = unit(doc);
    let e = top_front(&cube);
    let frame = Frame::new(
        pt([0.5, 0.5, 1.0]),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let round = Curve::Circle(Circle::new(frame, Length::from_mm(0.25), Sense::Forward).unwrap());
    let whole = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
    let nurbs = round.nurbs_over(whole).unwrap();
    let squashed = {
        let pts = nurbs
            .points()
            .iter()
            .map(|p| [p[0], 0.5 + 0.99 * (p[1] - 0.5), p[2]])
            .collect();
        scx_nurbs::NurbsCurve::new(
            nurbs.knot_vector().clone(),
            pts,
            nurbs.weights().map(<[f64]>::to_vec),
        )
        .unwrap()
    };
    let (round, squashed) = (
        Curve::Nurbs(std::sync::Arc::new(nurbs)),
        Curve::Nurbs(std::sync::Arc::new(squashed)),
    );
    let arcs = EdgeArcs::default();
    let direct = |c: &Curve, reach: f64| c.as_arc_within(whole, reach).map(|(b, _, h)| (b, h));
    for _ in 0..2 {
        let got = arcs.of(Side::A, e, &round, whole, 1e-5);
        assert!(got.is_some());
        assert_eq!(got, direct(&round, 1e-5));
        assert_eq!(arcs.of(Side::B, e, &squashed, whole, 1e-5), None);
        assert_eq!(direct(&squashed, 1e-5), None);
        let wide = arcs.of(Side::B, e, &squashed, whole, 0.1);
        assert!(wide.is_some());
        assert_eq!(wide, direct(&squashed, 0.1));
    }
}

/// An arc `8e-6` long, between two merged points on the cube's top front edge and within
/// `8e-12` of it, runs along the open edge; closed at one merged point it is a loop, which no
/// open edge holds.
#[test]
fn a_piece_shorter_than_the_reach_between_two_points_runs_along_an_open_edge() {
    let doc = Document::default();
    let (a, b) = (unit(doc), unit(doc));
    let e = top_front(&a);
    // radius 1 in the front face, tangent to the edge at x = 0.5: `(0.5 + sin s, 0, cos s)`
    let frame = Frame::new(
        pt([0.5, 0.0, 0.0]),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let curve = Curve::Circle(Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap());
    let t = Extent1d::new(-4e-6, 4e-6).unwrap();
    let point = |s: f64| Point {
        at: curve.point(s),
        anchor: None,
        gap: 0.0,
        on: [vec![On::Edge { edge: e, t: 0.5 }], Vec::new()],
        tangent: false,
        banded: false,
        crossed: 0.0,
        inside: Vec::new(),
    };
    let (p, q) = (point(t.min()), point(t.max()));
    let run = |ends: [Option<&Point>; 2]| {
        runs_along(
            Operands { a: &a, b: &b },
            &EdgeArcs::default(),
            Side::A,
            e,
            &curve,
            t,
            ends,
            None,
            None,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    assert_eq!(run([Some(&p), Some(&q)]), RunProof::Proved);
    assert_eq!(run([Some(&p), Some(&p)]), RunProof::Unproved);
}
