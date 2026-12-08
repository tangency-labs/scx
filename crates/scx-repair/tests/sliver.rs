// Written for solidcorex. Apache-2.0.
//! The certified sliver collapse (research 75 §7, RP3) on input slivers, held to closed
//! forms: a prism `A x A x H` whose top front edge is split at `x0` and `x1`, the middle piece
//! a chord, with an arc of sagitta `s` from the chord's end back to its start, bulging into
//! the top face. The face between them is a D on the top plane: a sliver when `s` is within
//! the edges' reach. Collapsed onto the chord, the top face is the rectangle again: 10
//! vertices, 14 edges, 6 faces, the volume `A^2 H` unchanged.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_check::Scope;
use scx_curve::{Circle, Curve, Line};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{HealCause, Item, OnItemFailure, RepairCause, RepairError, heal, items};
use scx_surface::{Plane, Surface, pcurve_of};

const A: f64 = 10.0;
const H: f64 = 5.0;
const X0: f64 = 4.0;
const X1: f64 = 6.0;

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

/// A face: frame origin, normal, x hint, and its loop's (edge, forward) uses.
type FaceSpec = (Point3, Vec3, Vec3, Vec<(usize, bool)>);

/// The D prism with sagitta `s`; the chord gets accuracy `chord` and the arc `arc` (each
/// to its uses too).
fn d_prism(s: f64, chord: f64, arc: f64) -> Brep {
    let pts = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(A, 0.0, 0.0),
        Point3::new(A, A, 0.0),
        Point3::new(0.0, A, 0.0),
        Point3::new(0.0, 0.0, H),
        Point3::new(A, 0.0, H),
        Point3::new(A, A, H),
        Point3::new(0.0, A, H),
        Point3::new(X0, 0.0, H),
        Point3::new(X1, 0.0, H),
    ];
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = d.add_region(true).unwrap();
    let inner = d.add_shell(ShellRecord::new(solid)).unwrap();
    let vs: Vec<_> = pts
        .iter()
        .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
        .collect();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let line = |a: usize, b: usize| {
        (
            a,
            b,
            Curve::Line(Line::new(pts[a], pts[b] - pts[a]).unwrap()),
            unit,
        )
    };
    // The arc from 9 to 8 about +z, bulging toward +y by `s`.
    let half = 0.5 * (X1 - X0);
    let r = (half * half + s * s) / (2.0 * s);
    let centre = Point3::new(0.5 * (X0 + X1), s - r, H);
    let frame = Frame::new(centre, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
    let angle = |p: Point3| scx_num::fmath::atan2(p.y - centre.y, p.x - centre.x);
    let arc_over = Extent1d::new(angle(pts[9]), angle(pts[8])).unwrap();
    let mut edges = vec![
        line(0, 1),
        line(1, 2),
        line(2, 3),
        line(3, 0),
        line(4, 8),
        line(8, 9),
        line(9, 5),
        line(5, 6),
        line(6, 7),
        line(7, 4),
        line(0, 4),
        line(1, 5),
        line(2, 6),
        line(3, 7),
    ];
    edges.push((9, 8, Curve::Circle(circle), arc_over));
    let acc = |k: usize| match k {
        5 => recorded(chord),
        14 => recorded(arc),
        _ => None,
    };
    let ids: Vec<_> = edges
        .iter()
        .enumerate()
        .map(|(k, (a, b, c, over))| {
            let mut g = EdgeGeom::new(
                EdgeShape::Curve {
                    curve: c.clone(),
                    interval: *over,
                },
                [vs[*a], vs[*b]],
            );
            g.accuracy = acc(k);
            d.add_edge(g).unwrap()
        })
        .collect();
    let (up, down) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, -1.0));
    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    // Each face: a point and outward normal, and its ring of (edge, forward).
    let faces: Vec<FaceSpec> = vec![
        (
            pts[0],
            down,
            x,
            vec![(3, false), (2, false), (1, false), (0, false)],
        ),
        (
            pts[4],
            up,
            x,
            vec![
                (4, true),
                (14, false),
                (6, true),
                (7, true),
                (8, true),
                (9, true),
            ],
        ),
        (pts[8], up, x, vec![(5, true), (14, true)]),
        (
            pts[0],
            -y,
            x,
            vec![
                (0, true),
                (11, true),
                (6, false),
                (5, false),
                (4, false),
                (10, false),
            ],
        ),
        (
            pts[1],
            x,
            y,
            vec![(1, true), (12, true), (7, false), (11, false)],
        ),
        (
            pts[2],
            y,
            -x,
            vec![(2, true), (13, true), (8, false), (12, false)],
        ),
        (
            pts[3],
            -x,
            -y,
            vec![(3, true), (10, true), (9, false), (13, false)],
        ),
    ];
    let res = Document::default().resolution();
    for (o, n, hint, ring) in faces {
        let surface = Surface::Plane(Plane::new(Frame::new(o, n, hint).unwrap()));
        let uses = ring
            .iter()
            .map(|&(k, forward)| {
                let (_, _, c, over) = &edges[k];
                let c2 = pcurve_of(c, &surface, *over, res).unwrap();
                let sense = if forward {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                let mut u = EdgeUse::new(
                    ids[k],
                    sense,
                    UseGeom::Pcurve {
                        curve: c2,
                        interval: *over,
                    },
                );
                u.bound = acc(k);
                u
            })
            .collect();
        d.add_face(FaceRecord::new(
            surface,
            [outer, inner],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn run_heal(b: &Brep, mode: OnItemFailure, budget: u64) -> Result<Done<HealCause>, RepairError> {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_budget(budget);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    heal(b, mode, &mut cx)
}

fn check(b: &Brep) -> scx_check::Findings {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Import).unwrap()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.vertices().len(), b.edges().len(), b.faces().len())
}

/// The default zone (the reach of an edge recorded below it), and the D's sagitta.
const S: f64 = 1e-5;

#[test]
fn a_d_sliver_collapses_onto_its_chord() {
    let b = d_prism(S, 10.0 * S, 10.0 * S);
    assert_eq!(counts(&b), (10, 15, 7));
    let before = check(&b);
    assert!(before.undecided.is_empty(), "{:?}", before.undecided);
    // The D adds nothing: it is on the top plane, part of the top. (The input's own volume
    // is not taken: scx-mass stops on the plane face bounded by the 1e-5 arc with
    // `StepControl`, an open question of the integrator, not of the heal.)
    let truth = A * A * H;

    let its = items(&b);
    assert_eq!(its.len(), 1, "{its:?}");
    let Item::Sliver(s) = &its[0] else {
        panic!("{its:?}")
    };
    // The chord is the line: it is kept, and the arc runs the other way.
    let chord = b
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) && e.accuracy().is_some()
        })
        .unwrap()
        .id();
    assert_eq!(s.keep, chord);
    assert!(s.reversed);

    for mode in [
        OnItemFailure::Stop,
        OnItemFailure::Collect,
        OnItemFailure::Skip,
    ] {
        let done = run_heal(&b, mode, u64::MAX).unwrap();
        assert!(done.report.is_clean());
        let h = &done.body;
        assert_eq!(counts(h), (10, 14, 6));
        assert!(h.face(s.face).is_none());
        assert!(h.edge(s.gone).is_none());
        let kept = h.edge(chord).unwrap();
        assert_eq!(kept.uses().count(), 2);
        assert_eq!(
            kept.accuracy().map(|r| r.acc.reveal_length().mm()),
            Some(10.0 * S)
        );
        let after = check(h);
        assert!(after.is_clean(), "{:?} {:?}", after.list, after.undecided);
        let v1 = volume(h);
        assert!((v1 - truth).abs() <= 1e-9 * truth, "{v1}");
        assert!(items(h).is_empty());
    }
}

#[test]
fn a_half_disc_is_a_face_not_an_item() {
    // The arc's middle is far past either reach: no item, and the heal changes nothing.
    let b = d_prism(0.5, 10.0 * S, 10.0 * S);
    assert!(items(&b).is_empty());
    let done = run_heal(&b, OnItemFailure::Stop, u64::MAX).unwrap();
    assert!(done.report.is_clean());
    assert_eq!(counts(&done.body), (10, 15, 7));
}

#[test]
fn a_sliver_wider_than_the_kept_reach_is_refused() {
    // Sagitta three zones: within the arc's reach (four zones), so an item; past the
    // chord's (the zone, its own accuracy being below it), so the chord cannot stand for
    // the arc and no accuracy grows to let it.
    let b = d_prism(3.0 * S, 0.5 * S, 4.0 * S);
    assert_eq!(items(&b).len(), 1);
    let err = run_heal(&b, OnItemFailure::Stop, u64::MAX).unwrap_err();
    let RepairError::Cause(RepairCause::Heal(cause)) = &err else {
        panic!("{err:?}")
    };
    let HealCause::NotCoincident { bound, allowed, .. } = cause else {
        panic!("{cause:?}")
    };
    // Refused by the arc's midpoint off the chord's line: the sagitta, a floor under the
    // gap, certified past the allowance.
    assert!((allowed.mm() - S).abs() <= 1e-18, "{allowed:?}");
    assert!(bound.lower() > allowed.mm(), "{bound:?} {allowed:?}");
    assert!(bound.lower() <= 3.0 * S * (1.0 + 1e-6) && bound.upper() >= 3.0 * S);
    assert_eq!(err.kind(), ErrorKind::Refused);
    assert_eq!(err.name(), "not_coincident");

    let done = run_heal(&b, OnItemFailure::Skip, u64::MAX).unwrap();
    assert_eq!(done.report.skipped.len(), 1);
    assert_eq!(counts(&done.body), (10, 15, 7));
    // In closed form: no search ran.
    assert!(done.report.work < 100, "{}", done.report.work);
}

#[test]
fn a_sliver_on_its_allowance_is_refused_at_the_search_cap() {
    // Sagitta exactly the chord's reach: the gap is the allowance, so no bracket, however
    // fine, falls on one side of it. The search stops at its cap (1024 units, both ways)
    // and the bracket reached, straddling the allowance, is not within it. Uncapped it ran
    // to the op's budget (54,725 units here before the cap).
    let b = d_prism(S, 0.5 * S, 2.0 * S);
    assert_eq!(items(&b).len(), 1);
    let err = run_heal(&b, OnItemFailure::Stop, u64::MAX).unwrap_err();
    let RepairError::Cause(RepairCause::Heal(HealCause::NotCoincident { bound, allowed, .. })) =
        &err
    else {
        panic!("{err:?}")
    };
    assert!((allowed.mm() - S).abs() <= 1e-18, "{allowed:?}");
    assert!(bound.lower() <= S && bound.upper() >= S, "{bound:?}");
    let done = run_heal(&b, OnItemFailure::Skip, u64::MAX).unwrap();
    assert_eq!(done.report.skipped.len(), 1);
    assert_eq!(counts(&done.body), (10, 15, 7));
    let work = done.report.work;
    assert!((1024..1024 + 100).contains(&work), "{work}");
    // The same budget less one ends short, as any other charge: the op's budget, not the
    // cap, ran out.
    let err = run_heal(&b, OnItemFailure::Skip, work - 1).unwrap_err();
    assert!(
        matches!(err, RepairError::Exhausted { item: 0, .. }),
        "{err:?}"
    );
}

#[test]
fn the_budget_and_stop_end_a_collapse_typed() {
    let b = d_prism(S, 10.0 * S, 10.0 * S);
    let full = run_heal(&b, OnItemFailure::Stop, u64::MAX)
        .unwrap()
        .report
        .work;
    let err = run_heal(&b, OnItemFailure::Stop, full - 1).unwrap_err();
    assert!(
        matches!(err, RepairError::Exhausted { item: 0, .. }),
        "{err:?}"
    );
    assert_eq!(
        run_heal(&b, OnItemFailure::Stop, full).unwrap().report.work,
        full
    );
}

#[test]
fn a_collapse_is_deterministic() {
    let b = d_prism(S, 10.0 * S, 10.0 * S);
    let one = run_heal(&b, OnItemFailure::Stop, u64::MAX).unwrap();
    let two = run_heal(&b, OnItemFailure::Stop, u64::MAX).unwrap();
    assert_eq!(one.report, two.report);
    let ids = |h: &Brep| {
        (
            h.edges().map(|e| e.id()).collect::<Vec<_>>(),
            h.faces().map(|f| f.id()).collect::<Vec<_>>(),
        )
    };
    assert_eq!(ids(&one.body), ids(&two.body));
}
