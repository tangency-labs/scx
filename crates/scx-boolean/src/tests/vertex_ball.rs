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
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;

use super::{loosened, pt, unit};
use crate::error::{BooleanError, BooleanUnsupported};
use crate::faceface::{Coincidence, RunProof, apart_off_its_faces, curve_failed, runs_along};
use crate::geom::{Operands, Side, nurbs_at};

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
    runs_along(
        Operands { a, b },
        Side::A,
        top_front(a),
        &curve,
        t,
        [None, None],
        None,
        None,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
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

/// PF2895: a piece proved off the cube's top front edge refuses unless the other operand's
/// face lies on a face of the edge by stage 3's coincidences (the piece is then the edge's own
/// crossing, its gap the section's error). The other face here is `b`'s face 0; the cube's
/// top and front faces bound the edge, and another face does not.
#[test]
fn a_piece_proved_off_its_edge_stands_only_where_the_other_face_lies_on_the_edges_face() {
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
    let apart = [(Side::A, e, x)].into_iter().collect();
    let lying = |f| Coincidence {
        faces: [f, x],
        same: true,
        shared: Vec::new(),
        film: 0.0,
    };
    let refused = Err(BooleanError::Unsupported(BooleanUnsupported::RunApart {
        operand: Side::A.operand(),
        edge: e,
    }));
    assert_eq!(apart_off_its_faces(ops, &apart, &[]), refused);
    assert_eq!(apart_off_its_faces(ops, &apart, &[lying(off)]), refused);
    for f in fins {
        assert_eq!(apart_off_its_faces(ops, &apart, &[lying(f)]), Ok(()));
    }
}
