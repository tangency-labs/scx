// Written for solidcorex. Apache-2.0.
//! Holding measured gaps (the pin's `heal::bad_gaps`, its test
//! `heals_lifted_edge_and_displaced_vertex_on_box`), on the unit block. The truths are
//! constructions: a block edge moved `delta` along its first face's normal is off that face by
//! exactly `delta` (the faces are planes) and on the other, so the accuracy that holds it is
//! `delta`, and scx-check then finds the body clean where it found the edge off its face.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId, UseGeom};
use scx_check::{Finding, Scope};
use scx_curve::{Curve, Line};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_nurbs::Approach;
use scx_repair::{
    HoldCause, OnItemFailure, RepairCause, RepairError, Step, heal, hold_gaps, repair,
};
use scx_testkit::bodies::{Kind, generate};

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

fn plain() -> Brep {
    generate(Kind::Block, 0, 1)
        .unwrap()
        .draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The zone and the ratio limit of the block's resolution.
fn limit() -> (f64, f64) {
    let zone = plain().resolution().zone().mm();
    (zone, 1000.0 * zone)
}

/// The block with its first edge moved `delta` along its first face's normal; its vertices
/// and uses are given `delta` and a little, so the body finishes and only the face gap is
/// past its allowance (scx-check's `off_face`).
fn off_face(delta: f64) -> (Brep, EdgeId, FaceId) {
    let b = plain();
    let e = b.edges().next().unwrap().id();
    let (lifted, face) = lift(&b, e, delta);
    (lifted, e, face)
}

/// `b` with edge `id` moved `delta` along the normal of the face of its first use (so off that
/// face by exactly `delta` where the faces are square planes), its vertices and uses given
/// `delta` and a little: the body finishes and only the face gap is past its allowance. The
/// face is returned.
fn lift(b: &Brep, id: EdgeId, delta: f64) -> (Brep, FaceId) {
    let e = b.edge(id).unwrap();
    let u = e.uses().next().unwrap();
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        panic!("a block's use is a pcurve");
    };
    let uv = curve.point(0.5 * (interval.min() + interval.max()));
    let n = u
        .face()
        .surface()
        .normal(uv, [Approach::Above; 2])
        .unwrap()
        .as_vec();
    let face = u.face().id();
    let mut d = b.edit();
    let slack = delta.abs() * 1.01 + 1e-12;
    let g = d.edge_mut(id).unwrap();
    let EdgeShape::Curve {
        curve: Curve::Line(l),
        ..
    } = &mut g.shape
    else {
        panic!("a block's edge is a line");
    };
    *l = Line::new(l.origin() + n * delta, l.direction()).unwrap();
    for v in g.ends {
        d.vertex_mut(v).unwrap().accuracy = recorded(slack);
    }
    let faces: Vec<FaceId> = d.faces().map(|f| f.id()).collect();
    for f in faces {
        for lp in &mut d.face_mut(f).unwrap().loops {
            for u in &mut lp.uses {
                if u.edge == id {
                    u.bound = recorded(slack);
                }
            }
        }
    }
    let lifted = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    (lifted, face)
}

fn run<T>(b: &Brep, f: impl FnOnce(&Brep, &mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(b, &mut cx)
}

fn check(b: &Brep) -> scx_check::Findings {
    run(b, |b, cx| scx_check::check(b, cx, Scope::Full)).unwrap()
}

fn off_its_face(b: &Brep, edge: EdgeId) -> bool {
    check(b)
        .list
        .iter()
        .any(|f| matches!(f, Finding::EdgeOffFace { edge: e, .. } if *e == edge))
}

/// The pin's `heals_lifted_edge_and_displaced_vertex_on_box`, its edge half (a displaced
/// vertex is refused by finish here, see the module doc of `hold_gaps`): the edge off its
/// face is given the accuracy of its gap, `delta` to within the bracket's width, recorded
/// `Measured` and reported raised, and the body checks clean.
#[test]
fn an_edge_off_its_face_is_held_at_its_gap() {
    let (zone, limit) = limit();
    for delta in [0.1 * limit, 0.01 * limit] {
        let (b, edge, _) = off_face(delta);
        assert!(off_its_face(&b, edge), "{delta}");
        let max_gap = Length::from_mm(0.5 * limit);
        let done = run(&b, |b, cx| hold_gaps(b, max_gap, OnItemFailure::Stop, cx)).unwrap();
        assert!(done.report.skipped.is_empty());
        let after = done.body.edge(edge).unwrap();
        let rec = after.accuracy().unwrap();
        assert_eq!(rec.basis, Basis::Measured);
        let acc = rec.acc.length().mm();
        assert!(
            delta <= acc && acc <= delta + 1e-3 * 0.5 * limit,
            "{delta}: {acc}"
        );
        let [raise] = done.report.raised[..] else {
            panic!("{:?}", done.report.raised);
        };
        assert_eq!(raise.entity, Entity::Edge(edge));
        assert_eq!(raise.before.length().mm(), zone);
        assert_eq!(raise.after, rec.acc);
        let f = check(&done.body);
        assert!(f.is_clean(), "{delta}: {:?} {:?}", f.list, f.undecided);
    }
}

/// The pin's `ExceedsMaxGap`: a gap past `max_gap` is refused under `Stop` with its
/// bracket, left as it was and reported under `Skip`, listed under `Collect`.
#[test]
fn a_gap_past_the_limit_is_left_as_it_was() {
    let (_, limit) = limit();
    let delta = 0.1 * limit;
    let (b, edge, _) = off_face(delta);
    let max_gap = Length::from_mm(0.5 * delta);
    let e = run(&b, |b, cx| hold_gaps(b, max_gap, OnItemFailure::Stop, cx)).unwrap_err();
    let RepairError::Cause(RepairCause::Hold(HoldCause::TooFar { edge: e, gap, .. })) = e else {
        panic!("{e:?}");
    };
    assert_eq!(e, edge);
    assert!(gap.lower() <= delta && delta <= gap.upper(), "{gap:?}");

    let done = run(&b, |b, cx| hold_gaps(b, max_gap, OnItemFailure::Skip, cx)).unwrap();
    assert!(done.report.raised.is_empty());
    assert!(done.changes.is_empty());
    let [s] = &done.report.skipped[..] else {
        panic!("{:?}", done.report.skipped);
    };
    assert_eq!(s.cause.entity(), Entity::Edge(edge));
    assert!(off_its_face(&done.body, edge));

    let e = run(&b, |b, cx| {
        hold_gaps(b, max_gap, OnItemFailure::Collect, cx)
    })
    .unwrap_err();
    assert!(
        matches!(e, RepairError::Items(ref v) if v.len() == 1),
        "{e:?}"
    );
}

/// A body with no gap past its reach has nothing to hold: it comes back as it was, and a
/// list of only this step is `NothingToRepair`.
#[test]
fn a_clean_body_has_nothing_to_hold() {
    let (_, limit) = limit();
    let b = plain();
    let max_gap = Length::from_mm(0.5 * limit);
    let done = run(&b, |b, cx| hold_gaps(b, max_gap, OnItemFailure::Stop, cx)).unwrap();
    assert!(done.changes.is_empty() && done.report.raised.is_empty());
    let e = run(&b, |b, cx| {
        repair(b, &[Step::Hold { gap: max_gap }], OnItemFailure::Stop, cx)
    })
    .unwrap_err();
    assert_eq!(e, RepairError::Cause(RepairCause::NothingToRepair));
}

/// The step in a list is the entry run by hand, bit for bit.
#[test]
fn the_step_is_the_entry() {
    let (_, limit) = limit();
    let (b, edge, _) = off_face(0.1 * limit);
    let max_gap = Length::from_mm(0.5 * limit);
    let by_hand = run(&b, |b, cx| hold_gaps(b, max_gap, OnItemFailure::Stop, cx)).unwrap();
    let listed = run(&b, |b, cx| {
        repair(b, &[Step::Hold { gap: max_gap }], OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert_eq!(
        by_hand.body.edge(edge).unwrap().accuracy(),
        listed.body.edge(edge).unwrap().accuracy()
    );
    assert_eq!(by_hand.report.raised, listed.report.raised);
    assert_eq!(by_hand.report.work, listed.report.work);
}

/// The heal still grows no accuracy (04, 11-28): on the body with its edge off its face it
/// raises nothing and leaves the edge as it was; only the hold covers the gap.
#[test]
fn heal_alone_grows_no_accuracy() {
    let (_, limit) = limit();
    let (b, edge, _) = off_face(0.1 * limit);
    let before = b.edge(edge).unwrap().accuracy().cloned();
    match run(&b, |b, cx| heal(b, OnItemFailure::Skip, cx)) {
        Ok(done) => {
            assert!(done.report.raised.is_empty(), "{:?}", done.report.raised);
            assert_eq!(done.body.edge(edge).unwrap().accuracy().cloned(), before);
            assert!(off_its_face(&done.body, edge));
        }
        Err(e) => assert_eq!(e, RepairError::Cause(RepairCause::NothingToRepair), "{e:?}"),
    }
}

/// The gap is checked first: not above zero, or at the ratio limit, is refused.
#[test]
fn a_gap_outside_its_range_is_refused() {
    let (_, limit) = limit();
    let b = plain();
    // Past the ratio limit is taken, as the pin takes it (#25631 snaps within 0.2 mm).
    let done = run(&b, |b, cx| {
        hold_gaps(b, Length::from_mm(2.0 * limit), OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(done.report.raised.is_empty());
    for g in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let e = run(&b, |b, cx| {
            hold_gaps(b, Length::from_mm(g), OnItemFailure::Stop, cx)
        })
        .unwrap_err();
        assert!(
            matches!(e, RepairError::Cause(RepairCause::Gap { .. })),
            "{g}: {e:?}"
        );
    }
}

/// The block of `size` at the origin.
fn slab(size: [f64; 3]) -> Brep {
    let doc = Document::default();
    scx_testkit::bodies::made::block(
        &scx_num::frame::Frame::WORLD,
        size.map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body
}

/// The edge of `b` along axis `axis` (0, 1, 2) at the origin's corner.
fn edge_along(b: &Brep, axis: usize) -> EdgeId {
    b.edges()
        .find(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            let d = [(q.x - p.x).abs(), (q.y - p.y).abs(), (q.z - p.z).abs()];
            d[axis] > 0.5 * (d[0] + d[1] + d[2]) && p.x.min(q.x) < 1e-9 && p.y.min(q.y) < 1e-9
        })
        .unwrap()
        .id()
}

/// The pin's `ExceedsEdgeLength` (`SmEdge::Test #7`): an edge is held only where it is proved
/// longer than its new reach. The slab 1 by 1 by 1e-4, its edge along z (1e-4 long) moved 3e-4
/// along its first face's normal: the gap is 3e-4, past the edge's whole length, so the edge is
/// refused `TooShort` naming the gap and the length bracket (which holds 1e-4), and left as it
/// was under `Skip`. The slab's edge along x (1 long) lifted the same way is held: it is the
/// length that decides.
#[test]
fn an_edge_shorter_than_its_gap_is_not_held() {
    let (_, limit) = limit();
    let max_gap = Length::from_mm(0.5 * limit);
    let (delta, short_length) = (3e-4, 1e-4);
    let b = slab([1.0, 1.0, short_length]);
    let short = edge_along(&b, 2);
    let (lifted, _) = lift(&b, short, delta);
    assert!(off_its_face(&lifted, short));
    let e = run(&lifted, |b, cx| {
        hold_gaps(b, max_gap, OnItemFailure::Stop, cx)
    })
    .unwrap_err();
    let RepairError::Cause(RepairCause::Hold(HoldCause::TooShort { edge, need, length })) = e
    else {
        panic!("{e:?}");
    };
    assert_eq!(edge, short);
    assert!(
        delta <= need.mm() && need.mm() <= delta + 1e-3 * max_gap.mm(),
        "{need:?}"
    );
    let length = length.expect("the curve's length is bracketed");
    assert!(
        length.lower() <= short_length && short_length <= length.upper(),
        "{length:?}"
    );
    let done = run(&lifted, |b, cx| {
        hold_gaps(b, max_gap, OnItemFailure::Skip, cx)
    })
    .unwrap();
    assert!(done.report.raised.is_empty() && done.changes.is_empty());
    let [skipped] = &done.report.skipped[..] else {
        panic!("{:?}", done.report.skipped);
    };
    assert!(matches!(skipped.cause, HoldCause::TooShort { .. }));
    assert!(off_its_face(&done.body, short));
    // the long edge, lifted the same way, is held
    let long = edge_along(&b, 0);
    let (lifted, _) = lift(&b, long, delta);
    let done = run(&lifted, |b, cx| {
        hold_gaps(b, max_gap, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert_eq!(done.report.raised.len(), 1);
}

/// The pin's `TubeReachesOtherTopology`: a raised edge's tube reaches no entity it does not
/// bound. The slab 1 by 1 by 1e-4, its edge along x moved 3e-4 along its first face's normal
/// the way that brings it toward the slab's other face (1e-4 from the edge's own), is refused
/// `NotClear` naming that face; moved 3e-4 the other way, off the slab, the same raise is
/// held (the tube meets nothing else).
#[test]
fn a_raise_whose_tube_reaches_another_face_is_not_clear() {
    let (_, limit) = limit();
    let max_gap = Length::from_mm(0.5 * limit);
    let b = slab([1.0, 1.0, 1e-4]);
    let e = edge_along(&b, 0);
    let (_, own) = lift(&b, e, 1e-4);
    let own_faces: Vec<FaceId> = b.edge(e).unwrap().fins().map(|f| f.face).collect();
    assert!(own_faces.contains(&own));
    // away from the slab, held
    let (away, _) = lift(&b, e, 3e-4);
    let done = run(&away, |b, cx| {
        hold_gaps(b, max_gap, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert_eq!(done.report.raised.len(), 1);
    // toward it, not clear
    let (toward, _) = lift(&b, e, -3e-4);
    let refused = run(&toward, |b, cx| {
        hold_gaps(b, max_gap, OnItemFailure::Stop, cx)
    })
    .unwrap_err();
    let RepairError::Cause(RepairCause::Hold(HoldCause::NotClear { edge, finding })) = refused
    else {
        panic!("{refused:?}");
    };
    assert_eq!(edge, e);
    let Some(Finding::TubeNotClear {
        entity, reaches, ..
    }) = finding.as_deref().copied()
    else {
        panic!("{finding:?}");
    };
    assert_eq!(entity, Entity::Edge(e));
    let Entity::Face(f) = reaches else {
        panic!("{reaches:?}");
    };
    assert!(!own_faces.contains(&f), "reached its own face {f:?}");
}

/// `b` with the pcurve of edge `id`'s first use arched `delta` off the edge, in the face's uv:
/// eight quadratic arches, one over each eighth of the edge's interval, each rising `delta`
/// square to the old pcurve between its two ends. The pcurve meets the edge exactly at the ends
/// and at the eight parameters `finish` samples a use at, so the body finishes, and is off it
/// by `delta` between them (the check's gap holds the whole use). `edge_acc` is the edge's
/// recorded accuracy where given. The gap is `delta` on a plane of unit speed.
fn arched_use(b: &Brep, id: EdgeId, delta: f64, edge_acc: Option<f64>) -> (Brep, FaceId) {
    use scx_curve::Curve2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    const EIGHTHS: usize = 8;
    let face = b.edge(id).unwrap().uses().next().unwrap().face().id();
    let mut d = b.edit();
    if let Some(a) = edge_acc {
        d.edge_mut(id).unwrap().accuracy = recorded(a);
    }
    let u = d
        .face_mut(face)
        .unwrap()
        .loops
        .iter_mut()
        .flat_map(|l| l.uses.iter_mut())
        .find(|u| u.edge == id)
        .unwrap();
    let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
        panic!("a block's use is a pcurve");
    };
    let (t0, t1) = (interval.min(), interval.max());
    let at = |k: usize| t0 + (t1 - t0) * (k as f64 / EIGHTHS as f64);
    let chord = curve.point(t1) - curve.point(t0);
    let n = scx_num::vector2d::Vec2::new(-chord.y, chord.x);
    let n = n * (1.0 / (n.x * n.x + n.y * n.y).sqrt());
    // An arch `(1 - s) P + s Q + 4 delta s (1 - s) n` is the quadratic whose middle control
    // point is the chord's middle raised `2 delta`.
    let mut points = Vec::new();
    for k in 0..EIGHTHS {
        let (p, q) = (curve.point(at(k)), curve.point(at(k + 1)));
        let mid = p + (q - p) * 0.5 + n * (2.0 * delta);
        points.extend([[p.x, p.y], [mid.x, mid.y]]);
    }
    let last = curve.point(t1);
    points.push([last.x, last.y]);
    let mut knots = vec![t0; 3];
    for k in 1..EIGHTHS {
        knots.extend([at(k); 2]);
    }
    knots.extend([t1; 3]);
    let arches = NurbsCurve::<2>::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap();
    *curve = Curve2::Nurbs(Arc::new(arches));
    let arched = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    (arched, face)
}

fn pcurve_off_its_edge(b: &Brep, edge: EdgeId) -> bool {
    check(b)
        .list
        .iter()
        .any(|f| matches!(f, Finding::PcurveOffEdge { edge: e, .. } if *e == edge))
}

/// The pin's held use (`try_heal_edge`'s pcurve gaps): a use whose pcurve arches `delta` off its
/// edge between the samples `finish` takes, is found by the check (`PcurveOffEdge`) and held by
/// raising the use's recorded bound, not the edge's accuracy: the face's use is given
/// `Measured` `delta` to within the bracket's width, reported raised on the face, and the body
/// checks clean.
#[test]
fn a_pcurve_off_its_edge_is_held_at_the_use_s_bound() {
    let (zone, limit) = limit();
    let max_gap = Length::from_mm(0.5 * limit);
    let b = plain();
    let e = b.edges().next().unwrap().id();
    for delta in [0.1 * limit, 0.01 * limit] {
        let (arched, face) = arched_use(&b, e, delta, None);
        assert!(pcurve_off_its_edge(&arched, e), "{delta}");
        let before = arched.edge(e).unwrap().accuracy().cloned();
        let done = run(&arched, |b, cx| {
            hold_gaps(b, max_gap, OnItemFailure::Stop, cx)
        })
        .unwrap();
        assert!(done.report.skipped.is_empty());
        let [raise] = done.report.raised[..] else {
            panic!("{:?}", done.report.raised);
        };
        assert_eq!(raise.entity, Entity::Face(face));
        assert_eq!(raise.before.length().mm(), zone);
        let got = raise.after.length().mm();
        // The bound covers the gap and is no wider than a tenth past it (the certified upper
        // bound of the arches' gap).
        assert!(delta <= got && got <= 1.1 * delta, "{delta}: {got}");
        // the edge's own accuracy is not grown by a use's gap
        assert_eq!(done.body.edge(e).unwrap().accuracy().cloned(), before);
        let f = check(&done.body);
        assert!(f.is_clean(), "{delta}: {:?} {:?}", f.list, f.undecided);
    }
}

/// The pin's `ExceedsRatioLimit`: an edge already recorded at the ratio limit is not held
/// again. A use arched off an edge recorded at 1000 times the zone, the limit, is refused
/// `Limit` naming the reach and the limit, though its gap is within `max_gap`; the same arches
/// on an edge recorded at half the limit is held.
#[test]
fn an_edge_recorded_at_the_ratio_limit_is_not_held() {
    let (_, limit) = limit();
    let max_gap = Length::from_mm(0.5 * limit);
    let b = plain();
    let e = b.edges().next().unwrap().id();
    let delta = 0.1 * limit;
    let (wide, _) = arched_use(&b, e, delta, Some(limit));
    let refused = run(&wide, |b, cx| {
        hold_gaps(b, max_gap, OnItemFailure::Stop, cx)
    })
    .unwrap_err();
    let RepairError::Cause(RepairCause::Hold(HoldCause::Limit {
        edge,
        need,
        limit: at,
    })) = refused
    else {
        panic!("{refused:?}");
    };
    assert_eq!(edge, e);
    assert_eq!(at.mm(), limit);
    assert!(need.mm() >= limit, "{need:?}");
    let (half, _) = arched_use(&b, e, delta, Some(0.5 * limit));
    let done = run(&half, |b, cx| {
        hold_gaps(b, max_gap, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert_eq!(done.report.raised.len(), 1);
}
