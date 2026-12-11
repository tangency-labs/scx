// Written for solidcorex. Apache-2.0.
//! A curved piece leaving a boundary edge inside its end vertex's ball (the pin's
//! `tail_gap_within_vertex_ball`, #18065): `faceface::runs_along` proves it within the
//! vertex's recorded accuracy. No corpus case reaches it (no operand there records a vertex
//! accuracy where a piece is read along an edge), so these are constructed, with closed-form
//! truth: an arc of radius `R` tangent to the cube's top front edge at `x = X_T` stands
//! `X_T^2 / (2 R)` (to first order) off it at the edge's end `x = 0`.

use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;

use super::{loosened, pt, unit};
use crate::error::BooleanError;
use crate::faceface::{
    Beside, Coincidence, Placed, RunProof, beside_cut, beside_its_edge, curve_failed, runs_along,
};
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

/// PF2911: a piece proved off the cube's top front edge stands beside it as a section of its
/// own unless the other operand's face lies on a face of the edge by stage 3's coincidences
/// (the piece is then the edge's own crossing, its gap the section's error, and is read along
/// it). The other face here is `b`'s face 0; the cube's top and front faces bound the edge,
/// and another face does not.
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

/// PF2911 (review F1): which of a crease's lying cuts on a face a section placed beside the
/// crease stands for (dropped), which are other stretches (kept), and which refuse. The
/// section here runs between merged points 2 and 3 over the crease's parameters `[0.5, 1]`,
/// both ends cuts of the crease.
#[test]
fn a_section_placed_beside_a_crease_stands_only_for_the_cut_it_runs_beside() {
    let ext = |a, b| Extent1d::new(a, b).unwrap();
    let placed = Placed {
        side: Side::A,
        edge: EdgeId::from_raw(7),
        face: FaceId::from_raw(1),
        ends: [2, 3],
        extent: ext(0.5, 1.0),
        on: [true, true],
    };
    let none = |_| false;
    // A section split at the merged point 2 into a piece read along the crease (from 1 to 2)
    // and the placed piece (from 2 to 3): the along piece's cut shares only the point 2 with
    // the placed piece, a stretch of its own, and stays (case A).
    assert_eq!(
        beside_cut(ext(0.0, 0.5), [1, 2], &placed, none),
        Beside::Keep
    );
    // The cut between the section's own ends: the two would join the same two points, which
    // the check may read as one edge (the thread through a bore): refused.
    assert_eq!(
        beside_cut(ext(0.5, 1.0), [2, 3], &placed, none),
        Beside::Refuse
    );
    // Past the far end, another stretch: kept.
    assert_eq!(
        beside_cut(ext(1.0, 1.5), [3, 4], &placed, none),
        Beside::Keep
    );
    // A cut from the section's end on to a point it does not hold (where the crease runs on
    // to the face's rim, say): it would lose a cut of the face if dropped, so it refuses
    // (case B).
    assert_eq!(
        beside_cut(ext(0.5, 1.2), [2, 5], &placed, none),
        Beside::Refuse
    );
    // A point inside the extent that the section does not hold splits the cut: refused.
    assert_eq!(
        beside_cut(ext(0.5, 0.8), [2, 6], &placed, none),
        Beside::Refuse
    );
    // The thread's shape: the section's near end off the crease (its foot at 5e-5), the cut
    // running on to the crease's end vertex (point 8) that another edge joins to that end.
    let thread = Placed {
        ends: [9, 3],
        extent: ext(5e-5, 1.0),
        on: [false, true],
        ..placed
    };
    assert_eq!(
        beside_cut(ext(0.0, 1.0), [8, 3], &thread, |m| m == 8),
        Beside::Drop
    );
    assert_eq!(
        beside_cut(ext(0.0, 1.0), [8, 3], &thread, none),
        Beside::Refuse
    );
    // Both ends bridged, neither the section's: not what it stands for.
    assert_eq!(
        beside_cut(ext(0.0, 1.0), [8, 7], &thread, |_| true),
        Beside::Refuse
    );
}
