// Written for solidcorex. Apache-2.0.
//! The certified heal of short-edge clusters (research 75 §8.2, RP1), on constructed
//! defective polyhedra whose healed forms are closed forms. Each heal is held to the truth
//! of §8.2: the check passes (or reports only what was left), no accuracy grew, the volume
//! moved by at most the area times the largest bound, and the counts are the closed form's.
//!
//! - **Hip roof.** A square base `a x a` and a ridge of length `delta` at height `h`, its two
//!   vertices within coincidence. Healed, it is the square pyramid: 5 vertices, 8 edges,
//!   5 faces. Its volume was `a h (2a + delta) / 6` and the pyramid's is `a^2 h / 3`.
//! - **Chamfered prism.** A square prism with corners cut by a chamfer of length `delta`;
//!   each chamfer's bottom and top pairs are clusters. A bottom pair heals (the chamfer wall
//!   becomes a triangle); the top pair then leaves a two-line wall, a sliver, which it
//!   collapses (RP3): healed, it is the square prism, 8 vertices, 12 edges, 6 faces. With the
//!   top edges at the zone the top pair cannot follow its faces, and the three failure modes
//!   say so.
//! - **Hair-step box** (the pin's `hair_step_box`). A box whose top steps up by `step` along
//!   `y = 5`; the riser's two end edges are clusters and the riser, once both are merged, a
//!   sliver. Healed, 10 vertices, 15 edges, 7 faces.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_check::{Finding, Findings, Scope};
use scx_curve::{Curve, Line};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{
    HealCause, Item, OnItemFailure, RepairCause, RepairError, Step, heal, items, repair,
};
use scx_surface::{Plane, Surface, pcurve_of};

// ---------------------------------------------------------------------------------------
// A polyhedron builder: straight edges over [0, 1], planar faces through their rings.

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

fn newell(pts: &[Point3]) -> Vec3 {
    let mut n = Vec3::ZERO;
    for (k, p) in pts.iter().enumerate() {
        let q = pts[(k + 1) % pts.len()];
        n += Vec3::new(
            (p.y - q.y) * (p.z + q.z),
            (p.z - q.z) * (p.x + q.x),
            (p.x - q.x) * (p.y + q.y),
        );
    }
    n
}

/// The accuracies a recipe gives: per vertex index, per edge (index pair, lower first), and
/// to every use of those edges.
#[derive(Default)]
struct Widen {
    vertices: BTreeMap<usize, f64>,
    edges: BTreeMap<(usize, usize), f64>,
}

/// The solid bounded by `rings` (each counter-clockwise seen from outside) through `pts`.
fn polyhedron(pts: &[Point3], rings: &[Vec<usize>], widen: &Widen) -> Brep {
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = d.add_region(true).unwrap();
    let inner = d.add_shell(ShellRecord::new(solid)).unwrap();
    let vs: Vec<VertexId> = pts
        .iter()
        .enumerate()
        .map(|(i, &p)| {
            let mut rec = VertexRecord::new(p);
            rec.accuracy = widen.vertices.get(&i).copied().and_then(recorded);
            d.add_vertex(rec).unwrap()
        })
        .collect();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut edges: BTreeMap<(usize, usize), (EdgeId, Curve)> = BTreeMap::new();
    for ring in rings {
        for k in 0..ring.len() {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            let key = (a.min(b), a.max(b));
            edges.entry(key).or_insert_with(|| {
                let (p, q) = (pts[key.0], pts[key.1]);
                let curve = Curve::Line(Line::new(p, q - p).unwrap());
                let mut g = EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: curve.clone(),
                        interval: unit,
                    },
                    [vs[key.0], vs[key.1]],
                );
                g.accuracy = widen.edges.get(&key).copied().and_then(recorded);
                (d.add_edge(g).unwrap(), curve)
            });
        }
    }
    for ring in rings {
        let rp: Vec<Point3> = ring.iter().map(|&i| pts[i]).collect();
        let frame = Frame::new(rp[0], newell(&rp), rp[1] - rp[0]).unwrap();
        let surface = Surface::Plane(Plane::new(frame));
        let mut uses = Vec::new();
        for k in 0..ring.len() {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            let key = (a.min(b), a.max(b));
            let (id, curve) = &edges[&key];
            let sense = if a < b {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let c2 = pcurve_of(curve, &surface, unit, Document::default().resolution()).unwrap();
            let mut u = EdgeUse::new(
                *id,
                sense,
                UseGeom::Pcurve {
                    curve: c2,
                    interval: unit,
                },
            );
            u.bound = widen.edges.get(&key).copied().and_then(recorded);
            uses.push(u);
        }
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

// ---------------------------------------------------------------------------------------
// Running and measuring.

fn run_heal(
    b: &Brep,
    mode: OnItemFailure,
    budget: u64,
) -> Result<scx_brep::op::Done<HealCause>, RepairError> {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_budget(budget);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    heal(b, mode, &mut cx)
}

fn check(b: &Brep) -> Findings {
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
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The largest recorded accuracy or use bound of `b`.
fn largest_bound(b: &Brep) -> f64 {
    let zone = b.resolution().zone().mm();
    let acc = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm());
    let v = b.vertices().map(|v| acc(v.accuracy())).fold(zone, f64::max);
    let e = b.edges().map(|e| acc(e.accuracy())).fold(zone, f64::max);
    let u = b
        .faces()
        .flat_map(|f| f.uses().map(|u| acc(u.bound())).collect::<Vec<_>>())
        .fold(zone, f64::max);
    v.max(e).max(u)
}

/// Every vertex's and edge's accuracy in `after` is at most what the entity had in
/// `before` (the survivor keeps its own; a rebuilt edge keeps its own).
fn no_accuracy_grew(before: &Brep, after: &Brep) {
    let mm = |r: Option<&Recorded>| r.map(|r| r.acc.length().mm());
    for v in after.vertices() {
        let was = before.vertex(v.id()).unwrap();
        assert_eq!(mm(v.accuracy()), mm(was.accuracy()), "{}", v.id());
    }
    for e in after.edges() {
        let was = before.edge(e.id()).unwrap();
        assert_eq!(mm(e.accuracy()), mm(was.accuracy()), "{}", e.id());
    }
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.vertices().len(), b.edges().len(), b.faces().len())
}

fn coincident_pairs(f: &Findings) -> usize {
    f.list
        .iter()
        .filter(|x| matches!(x, Finding::VerticesWithinCoincidence { .. }))
        .count()
}

// ---------------------------------------------------------------------------------------
// The recipes.

const A: f64 = 10.0;
const H: f64 = 5.0;

/// The hip roof with ridge `delta`; the ridge's vertices get `vacc`, the four slanted
/// edges (and their uses) `eacc`.
fn hip_roof(delta: f64, vacc: f64, eacc: f64) -> Brep {
    let pts = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(A, 0.0, 0.0),
        Point3::new(A, A, 0.0),
        Point3::new(0.0, A, 0.0),
        Point3::new(0.5 * (A - delta), 0.5 * A, H),
        Point3::new(0.5 * (A + delta), 0.5 * A, H),
    ];
    let rings = vec![
        vec![0, 3, 2, 1],
        vec![0, 1, 5, 4],
        vec![1, 2, 5],
        vec![2, 3, 4, 5],
        vec![3, 0, 4],
    ];
    let mut w = Widen::default();
    w.vertices.insert(4, vacc);
    w.vertices.insert(5, vacc);
    for e in [(0, 4), (3, 4), (1, 5), (2, 5)] {
        w.edges.insert(e, eacc);
    }
    polyhedron(&pts, &rings, &w)
}

/// A square prism `A x A x H` with the corners at `(A, A)` and, if `both`, `(A, 0)` cut
/// by chamfers of length `delta`. The chamfer vertices get `2 delta`, every edge at them
/// (and its uses) `delta / 2`: under the chamfer's length, which finish requires.
fn chamfered(delta: f64, both: bool) -> Brep {
    chamfered_with(delta, both, false)
}

/// [`chamfered`], with the top edges beside each top chamfer edge at the zone when
/// `tight_top`: re-ended, they are off their side faces by about `0.35 delta`.
fn chamfered_with(delta: f64, both: bool, tight_top: bool) -> Brep {
    let c = delta / 2f64.sqrt();
    let mut profile = vec![(0.0, 0.0)];
    let mut cut = Vec::new();
    if both {
        cut.extend([profile.len(), profile.len() + 1]);
        profile.extend([(A - c, 0.0), (A, c)]);
    } else {
        profile.push((A, 0.0));
    }
    cut.extend([profile.len(), profile.len() + 1]);
    profile.extend([(A, A - c), (A - c, A), (0.0, A)]);
    let n = profile.len();
    let mut pts: Vec<Point3> = profile
        .iter()
        .map(|&(x, y)| Point3::new(x, y, 0.0))
        .collect();
    pts.extend(profile.iter().map(|&(x, y)| Point3::new(x, y, H)));
    let mut rings = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
    for i in 0..n {
        let j = (i + 1) % n;
        rings.push(vec![i, j, j + n, i + n]);
    }
    let mut w = Widen::default();
    for &i in &cut {
        for v in [i, i + n] {
            w.vertices.insert(v, 2.0 * delta);
        }
    }
    for ring in &rings {
        for k in 0..ring.len() {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            if w.vertices.contains_key(&a) || w.vertices.contains_key(&b) {
                w.edges.insert((a.min(b), a.max(b)), 0.5 * delta);
            }
        }
    }
    if tight_top {
        let top = &rings[1];
        for k in 0..top.len() {
            let (a, b) = (top[k], top[(k + 1) % top.len()]);
            if w.vertices.contains_key(&a) != w.vertices.contains_key(&b) {
                w.edges.remove(&(a.min(b), a.max(b)));
            }
        }
    }
    polyhedron(&pts, &rings, &w)
}

/// The pin's hair-step box: 10 mm, its top's back half `step` higher. The riser's end
/// vertices get `2 step`, every edge at them (and its uses) `step`.
fn hair_step_box(step: f64) -> Brep {
    let h = 10.0 + step;
    let pts = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(10.0, 10.0, 0.0),
        Point3::new(0.0, 10.0, 0.0),
        Point3::new(0.0, 0.0, 10.0),
        Point3::new(10.0, 0.0, 10.0),
        Point3::new(10.0, 5.0, 10.0),
        Point3::new(0.0, 5.0, 10.0),
        Point3::new(0.0, 5.0, h),
        Point3::new(10.0, 5.0, h),
        Point3::new(10.0, 10.0, h),
        Point3::new(0.0, 10.0, h),
    ];
    let rings = vec![
        vec![0, 3, 2, 1],
        vec![4, 5, 6, 7],
        vec![7, 6, 9, 8],
        vec![8, 9, 10, 11],
        vec![0, 1, 5, 4],
        vec![2, 3, 11, 10],
        vec![1, 2, 10, 9, 6, 5],
        vec![0, 4, 7, 8, 11, 3],
    ];
    let mut w = Widen::default();
    for v in 6..=9 {
        w.vertices.insert(v, 2.0 * step);
    }
    for ring in &rings {
        for k in 0..ring.len() {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            if w.vertices.contains_key(&a) || w.vertices.contains_key(&b) {
                // Below the riser's length, which an edge must outlast; above the half
                // step its faces move by.
                w.edges.insert((a.min(b), a.max(b)), 0.9 * step);
            }
        }
    }
    polyhedron(&pts, &rings, &w)
}

const DELTA: f64 = 1e-4;

// ---------------------------------------------------------------------------------------
// The truths.

#[test]
fn a_hip_roof_heals_to_the_pyramid() {
    let b = hip_roof(DELTA, 2.0 * DELTA, DELTA);
    let before = check(&b);
    assert_eq!(coincident_pairs(&before), 1, "{:?}", before.list);
    assert_eq!(before.list.len(), 1);
    assert_eq!(counts(&b), (6, 9, 5));
    let v0 = volume(&b);
    let truth0 = A * H * (2.0 * A + DELTA) / 6.0;
    assert!((v0 - truth0).abs() <= 1e-9 * truth0, "{v0} {truth0}");

    let its = items(&b);
    assert_eq!(its.len(), 1);
    let Item::Cluster(c) = &its[0] else {
        panic!("one cluster")
    };
    assert_eq!(c.vertices.len(), 2);
    assert_eq!(c.edges.len(), 1);
    assert!((c.target - Point3::new(0.5 * A, 0.5 * A, H)).length() <= 1e-12);

    for mode in [
        OnItemFailure::Stop,
        OnItemFailure::Collect,
        OnItemFailure::Skip,
    ] {
        let done = run_heal(&b, mode, u64::MAX).unwrap();
        let h = &done.body;
        assert!(done.report.is_clean());
        assert!(done.report.work > 0);
        assert_eq!(counts(h), (5, 8, 5));
        let after = check(h);
        assert!(after.is_clean(), "{:?} {:?}", after.list, after.undecided);
        no_accuracy_grew(&b, h);
        assert_eq!(h.vertex(c.survivor).unwrap().point(), c.target);
        // The healed solid against the pyramid's closed form, and the change against the
        // area times the largest bound.
        let v1 = volume(h);
        let bound = area(&b) * largest_bound(&b);
        assert!((v1 - A * A * H / 3.0).abs() <= bound, "{v1}");
        assert!((v1 - v0).abs() <= bound, "{v0} {v1} {bound}");
        // Healing again finds nothing.
        assert!(items(h).is_empty());
    }
}

#[test]
fn a_ridge_past_the_accuracy_is_no_item() {
    let b = hip_roof(DELTA, DELTA / 10.0, DELTA);
    assert!(check(&b).is_clean());
    assert!(items(&b).is_empty());
    let done = run_heal(&b, OnItemFailure::Stop, u64::MAX).unwrap();
    assert_eq!(counts(&done.body), counts(&b));
    assert!(done.report.is_clean());
    assert!(check(&done.body).is_clean());
}

#[test]
fn a_cluster_needing_more_accuracy_is_refused() {
    // The re-ended slanted edges are off the end faces by about 0.35 delta: at zone
    // accuracy they cannot follow, and no accuracy is grown to let them.
    let b = hip_roof(DELTA, 2.0 * DELTA, 1e-9);
    let err = run_heal(&b, OnItemFailure::Stop, u64::MAX).unwrap_err();
    let RepairError::Cause(RepairCause::Heal(cause)) = &err else {
        panic!("{err:?}")
    };
    assert!(matches!(cause, HealCause::OffFace { .. }), "{cause:?}");
    assert_eq!(err.kind(), ErrorKind::Refused);
    assert_eq!(err.name(), "off_face");
}

/// The healed body against the closed form: counts, the check clean, no accuracy grown, the
/// volume within the area times the largest bound of `truth` and of the input's, and
/// nothing left to heal.
fn healed_to(b: &Brep, h: &Brep, n: (usize, usize, usize), truth: f64) {
    assert_eq!(counts(h), n);
    let after = check(h);
    assert!(after.is_clean(), "{:?} {:?}", after.list, after.undecided);
    no_accuracy_grew(b, h);
    let bound = area(b) * largest_bound(b);
    let (v0, v1) = (volume(b), volume(h));
    assert!((v1 - truth).abs() <= bound, "{v1} {truth} {bound}");
    assert!((v1 - v0).abs() <= bound, "{v0} {v1} {bound}");
    assert!(items(h).is_empty());
}

#[test]
fn a_chamfer_heals_to_the_prism() {
    let b = chamfered(DELTA, false);
    assert_eq!(coincident_pairs(&check(&b)), 2);
    assert_eq!(items(&b).len(), 2);
    let truth = (A * A - DELTA * DELTA / 4.0) * H;
    assert!((volume(&b) - truth).abs() <= 1e-9 * truth);
    for mode in [
        OnItemFailure::Stop,
        OnItemFailure::Collect,
        OnItemFailure::Skip,
    ] {
        let done = run_heal(&b, mode, u64::MAX).unwrap();
        assert!(done.report.is_clean());
        healed_to(&b, &done.body, (8, 12, 6), A * A * H);
    }
}

#[test]
fn a_chamfer_whose_top_cannot_follow_its_faces_fails_in_each_mode() {
    let b = chamfered_with(DELTA, false, true);
    assert_eq!(coincident_pairs(&check(&b)), 2);
    assert_eq!(items(&b).len(), 2);

    // Stop: the lowest failing item, no body.
    let err = run_heal(&b, OnItemFailure::Stop, u64::MAX).unwrap_err();
    assert!(
        matches!(
            err,
            RepairError::Cause(RepairCause::Heal(HealCause::OffFace { .. }))
        ),
        "{err:?}"
    );
    assert_eq!(err.kind(), ErrorKind::Refused);

    // Collect: every failing item, no body.
    let err = run_heal(&b, OnItemFailure::Collect, u64::MAX).unwrap_err();
    let RepairError::Items(failed) = &err else {
        panic!("{err:?}")
    };
    assert_eq!(failed.len(), 1);
    assert_eq!(failed[0].item, 1);
    assert_eq!(failed[0].round, 1);

    // Skip: the bottom healed, the top left as it was and reported.
    let done = run_heal(&b, OnItemFailure::Skip, u64::MAX).unwrap();
    assert_eq!(done.report.skipped.len(), 1);
    assert_eq!(done.report.skipped[0].item, 1);
    let h = &done.body;
    assert_eq!(
        counts(h),
        (counts(&b).0 - 1, counts(&b).1 - 1, counts(&b).2)
    );
    let after = check(h);
    assert_eq!(coincident_pairs(&after), 1);
    assert_eq!(after.list.len(), 1, "{:?}", after.list);
    assert!(after.undecided.is_empty(), "{:?}", after.undecided);
    no_accuracy_grew(&b, h);
    let bound = area(&b) * largest_bound(&b);
    assert!((volume(h) - volume(&b)).abs() <= bound);
}

#[test]
fn a_hair_step_box_heals_its_riser_away() {
    let step = 3e-4;
    let b = hair_step_box(step);
    assert_eq!(counts(&b), (12, 18, 8));
    assert_eq!(coincident_pairs(&check(&b)), 2);
    let its = items(&b);
    assert_eq!(its.len(), 2);
    assert!(its.iter().all(|i| matches!(i, Item::Cluster(_))));
    let truth = 1000.0 + 50.0 * step;
    assert!((volume(&b) - truth).abs() <= 1e-9 * truth);
    let done = run_heal(&b, OnItemFailure::Stop, u64::MAX).unwrap();
    assert!(done.report.is_clean());
    healed_to(&b, &done.body, (10, 15, 7), truth);
}

#[test]
fn two_clusters_on_one_edge_certify_it_with_both_ends() {
    // The bottom side between the two chamfers is re-ended by both clusters; the later
    // one certifies its final line, both ends moved.
    // Both top pairs then collapse their walls: the two collapses share no face or edge.
    let b = chamfered(DELTA, true);
    assert_eq!(items(&b).len(), 4);
    let done = run_heal(&b, OnItemFailure::Stop, u64::MAX).unwrap();
    assert!(done.report.is_clean(), "{:?}", done.report.skipped);
    healed_to(&b, &done.body, (8, 12, 6), A * A * H);
}

#[test]
fn the_budget_and_stop_end_a_heal_typed() {
    let b = chamfered(DELTA, true);
    let full = run_heal(&b, OnItemFailure::Skip, u64::MAX)
        .unwrap()
        .report
        .work;
    let err = run_heal(&b, OnItemFailure::Skip, full - 1).unwrap_err();
    let RepairError::Exhausted { item, work } = err else {
        panic!("{err:?}")
    };
    assert!(item < 4 && work < full);
    // the last item is named with one amount wherever its work ends, the merges of all items,
    // the last four units, included; as a step of a repair too
    assert_eq!((full, items(&b).len()), (246, 4));
    for grant in [184, 241, 242, 245] {
        let ended = RepairError::Exhausted { item: 3, work: 184 };
        let alone = run_heal(&b, OnItemFailure::Skip, grant).unwrap_err();
        assert_eq!(alone, ended, "{grant}");
        let doc = Document::with_resolution(b.resolution());
        let settings = Settings::new().with_budget(grant);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let listed = repair(&b, &[Step::Heal], OnItemFailure::Skip, &mut cx).unwrap_err();
        let error = Box::new(ended);
        assert_eq!(listed, RepairError::Step { step: 0, error }, "{grant}");
    }
    assert_eq!(
        run_heal(&b, OnItemFailure::Skip, full).unwrap().report.work,
        full
    );

    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        heal(&b, OnItemFailure::Stop, &mut cx).unwrap_err(),
        RepairError::Cancelled
    );
}

/// #652: a roof whose top is a square of 1e-4 mm heals to the pyramid, three of its corners merged
/// into the fourth. The runs of crossings those four carry are read on the budget: the list of the one
/// that stays once, however many bring it a run and only where one does, and each run that is brought.
#[test]
fn the_runs_at_healed_corners_are_paid_for() {
    let at = |x: f64, y: f64| Point3::new(0.5 * (A + x * DELTA), 0.5 * (A + y * DELTA), H);
    let pts = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(A, 0.0, 0.0),
        Point3::new(A, A, 0.0),
        Point3::new(0.0, A, 0.0),
        at(-1.0, -1.0),
        at(1.0, -1.0),
        at(1.0, 1.0),
        at(-1.0, 1.0),
    ];
    let mut rings = vec![vec![0, 3, 2, 1], vec![4, 5, 6, 7]];
    rings.extend((0..4).map(|k| vec![k, (k + 1) % 4, 4 + (k + 1) % 4, 4 + k]));
    let mut w = Widen::default();
    for k in 0..4 {
        w.vertices.insert(4 + k, 2.0 * DELTA);
        w.edges.insert((k, 4 + k), DELTA);
    }
    let b = polyhedron(&pts, &rings, &w);
    let plain = run_heal(&b, OnItemFailure::Stop, u64::MAX).unwrap();
    assert_eq!(counts(&plain.body), (5, 8, 5));
    let [one] = &plain.changes.vertices.merged[..] else {
        panic!("one corner stays")
    };
    assert_eq!(one.absorbed.len(), 3);
    let place = plain.body.vertex(one.survivor).unwrap().point();
    let aside = Point3::new(1.0, 2.0, 3.0);

    let run = |at, i: u32| {
        let wall = |x: f64, r: f64| {
            let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            scx_surface::Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap()
        };
        let walls = [wall(0.0, 5.0), wall(f64::from(i), 4.0)];
        scx_brep::CrossingRun::new(at, walls, Length::from_mm(1e-4)).unwrap()
    };
    for (at, each, more, left) in [
        (place, 1, 3 + 1000, 1003),
        (aside, 1, 3, 1000),
        (aside, 500, 1500, 1000),
    ] {
        let mut d = b.edit();
        let old = (0..1000).map(|i| run(aside, 10_000 + i)).collect();
        d.vertex_mut(one.survivor).unwrap().set_crossing_runs(old);
        for (&v, i) in one.absorbed.iter().zip(0..) {
            let runs = (0..each).map(|k| run(at, i * each + k)).collect();
            d.vertex_mut(v).unwrap().set_crossing_runs(runs);
        }
        let b = d.finish(&Document::default()).unwrap().0;
        let done = run_heal(&b, OnItemFailure::Stop, u64::MAX).unwrap();
        let runs = done.body.vertex(one.survivor).unwrap().crossing_runs();
        assert_eq!(runs.len(), left);
        assert_eq!(done.report.work, plain.report.work + more);
        assert!(run_heal(&b, OnItemFailure::Stop, done.report.work).is_ok());
        // the one item, begun once every vertex and edge was looked at, whichever unit is missing
        assert_eq!(items(&b).len(), 1);
        let work = (b.vertices().len() + b.edges().len()) as u64;
        for short in [1, 2, more] {
            let ended = run_heal(&b, OnItemFailure::Stop, done.report.work - short).unwrap_err();
            assert_eq!(ended, RepairError::Exhausted { item: 0, work }, "{short}");
        }
    }
}

#[test]
fn a_body_of_another_document_is_refused() {
    let b = hip_roof(DELTA, 2.0 * DELTA, DELTA);
    let doc =
        Document::with_resolution(scx_num::units::Resolution::new(Length::from_mm(1e-7)).unwrap());
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        heal(&b, OnItemFailure::Stop, &mut cx).unwrap_err(),
        RepairError::Cause(RepairCause::OtherDocument)
    );
}

#[test]
fn heal_is_deterministic() {
    let b = chamfered(DELTA, true);
    let one = run_heal(&b, OnItemFailure::Skip, u64::MAX).unwrap();
    let two = run_heal(&b, OnItemFailure::Skip, u64::MAX).unwrap();
    assert_eq!(one.report, two.report);
    let pts = |h: &Brep| {
        h.vertices()
            .map(|v| (v.id(), v.point()))
            .collect::<Vec<_>>()
    };
    assert_eq!(pts(&one.body), pts(&two.body));
}
