// Written for solidcorex. Apache-2.0.
//! The app's Repair Part as a step list (research 75 §13.59, RP8), on two fixtures in a
//! document of zone 1e-4 mm: the box and lid of `sew.rs` (8 free edges, a 0.05 mm gap), and
//! that body gathered with a hip roof 100 mm away whose ridge is a short-edge cluster, so a
//! heal and a sew each have work.
//!
//! The truth of §13.59: the step list in order equals the entries run by hand and their
//! `Changes` composed, bit for bit (body, changes, report, work), for every order tried;
//! the list adds no work; `Skip` carries across steps; and a list that changes nothing is
//! the app's "nothing to repair" refusal. The composed changes carry application data as the
//! two edits carried in turn do.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings, Skipped};
use scx_brep::{
    Brep, Carry, Changes, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord,
    LoopRecord, Operand, RegionId, ShellRecord, UseGeom, VertexId, VertexRecord, carry,
};
use scx_curve::{Curve, Line};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{
    OnItemFailure, RepairCause, RepairError, SewCause, Step, StepCause, heal, rebuild_analytic,
    repair, sew,
};
use scx_stitch::{Want, gather, open_edges, stitch};
use scx_surface::certificate::Analytic;
use scx_surface::{Plane, Surface, pcurve_of};
use scx_testkit::bodies::made;

/// The zone of the gap fixtures: a 0.05 mm gap is under its ratio limit (0.1 mm).
const ZONE: f64 = 1e-4;

fn doc(zone: f64) -> Document {
    Document::with_resolution(Resolution::new(Length::from_mm(zone)).unwrap())
}

fn with_cx<T>(d: &Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// `body`'s faces, each its own sheet, the top (`top`) moved by `lift` in z.
fn sheets(body: &Brep, top: scx_brep::FaceId, lift: f64, d: &Document) -> Vec<(bool, Brep)> {
    body.faces()
        .map(|f| {
            let mut dr = Draft::new();
            let shell = dr.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
            let mut vs: BTreeMap<VertexId, VertexId> = BTreeMap::new();
            let mut es: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
            let mut rec = f.record().clone();
            for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                let e = u.edge;
                if let Some(&x) = es.get(&e) {
                    u.edge = x;
                    continue;
                }
                let mut g = body.edge(e).unwrap().geometry().clone();
                for end in &mut g.ends {
                    let v = *end;
                    *end = *vs.entry(v).or_insert_with(|| {
                        dr.add_vertex(body.vertex(v).unwrap().record().clone())
                            .unwrap()
                    });
                }
                let x = dr.add_edge(g).unwrap();
                es.insert(e, x);
                u.edge = x;
            }
            rec.sides = [shell, shell];
            dr.add_face(rec).unwrap();
            let is_top = f.id() == top;
            if is_top {
                dr.transform(&Affine::translation(Vec3::new(0.0, 0.0, lift)), d)
                    .unwrap();
            }
            (is_top, dr.finish(d).map_err(|u| u.cause).unwrap().0)
        })
        .collect()
}

/// The open box and the lid `lift` above it, one body of two pieces.
fn lidded(lift: f64, d: &Document) -> Brep {
    let made = made::block(&Frame::WORLD, [10.0, 20.0, 30.0].map(Length::from_mm), d).unwrap();
    let all = sheets(&made.body, made.faces.top, lift, d);
    let walls: Vec<&Brep> = all.iter().filter(|(t, _)| !t).map(|(_, b)| b).collect();
    let lid = &all.iter().find(|(t, _)| *t).unwrap().1;
    let open = with_cx(d, |cx| stitch(&walls, Want::Sheets, cx)).unwrap();
    let open = open.done.body;
    with_cx(d, |cx| gather(&[&open, lid], cx)).unwrap().body
}

/// A hip roof 100 mm along x with a ridge of `delta`, whose two ridge vertices (accuracy
/// `2 delta`) and four slanted edges (`delta`) make one short-edge cluster.
fn hip_roof(delta: f64, d: &Document) -> Brep {
    let (a, h) = (10.0, 5.0);
    let pts = [
        Point3::new(100.0, 0.0, 0.0),
        Point3::new(100.0 + a, 0.0, 0.0),
        Point3::new(100.0 + a, a, 0.0),
        Point3::new(100.0, a, 0.0),
        Point3::new(100.0 + 0.5 * (a - delta), 0.5 * a, h),
        Point3::new(100.0 + 0.5 * (a + delta), 0.5 * a, h),
    ];
    let rings: Vec<Vec<usize>> = vec![
        vec![0, 3, 2, 1],
        vec![0, 1, 5, 4],
        vec![1, 2, 5],
        vec![2, 3, 4, 5],
        vec![3, 0, 4],
    ];
    let rec = |mm: f64| {
        Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: Basis::Measured,
        }))
    };
    let slanted = [(0, 4), (3, 4), (1, 5), (2, 5)];
    let mut dr = Draft::new();
    let outer = dr.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = dr.add_region(true).unwrap();
    let inner = dr.add_shell(ShellRecord::new(solid)).unwrap();
    let vs: Vec<VertexId> = pts
        .iter()
        .enumerate()
        .map(|(i, &p)| {
            let mut r = VertexRecord::new(p);
            if i >= 4 {
                r.accuracy = rec(2.0 * delta);
            }
            dr.add_vertex(r).unwrap()
        })
        .collect();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut edges: BTreeMap<(usize, usize), (EdgeId, Curve)> = BTreeMap::new();
    for ring in &rings {
        for k in 0..ring.len() {
            let (p, q) = (ring[k], ring[(k + 1) % ring.len()]);
            let key = (p.min(q), p.max(q));
            edges.entry(key).or_insert_with(|| {
                let curve = Curve::Line(Line::new(pts[key.0], pts[key.1] - pts[key.0]).unwrap());
                let mut g = EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: curve.clone(),
                        interval: unit,
                    },
                    [vs[key.0], vs[key.1]],
                );
                if slanted.contains(&key) {
                    g.accuracy = rec(delta);
                }
                (dr.add_edge(g).unwrap(), curve)
            });
        }
    }
    for ring in &rings {
        let rp: Vec<Point3> = ring.iter().map(|&i| pts[i]).collect();
        let mut n = Vec3::ZERO;
        for (k, p) in rp.iter().enumerate() {
            let q = rp[(k + 1) % rp.len()];
            n += Vec3::new(
                (p.y - q.y) * (p.z + q.z),
                (p.z - q.z) * (p.x + q.x),
                (p.x - q.x) * (p.y + q.y),
            );
        }
        let surface = Surface::Plane(Plane::new(Frame::new(rp[0], n, rp[1] - rp[0]).unwrap()));
        let uses = (0..ring.len())
            .map(|k| {
                let (p, q) = (ring[k], ring[(k + 1) % ring.len()]);
                let key = (p.min(q), p.max(q));
                let (id, curve) = &edges[&key];
                let sense = if p < q {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                let c2 = pcurve_of(curve, &surface, unit, d.resolution()).unwrap();
                let mut u = EdgeUse::new(
                    *id,
                    sense,
                    UseGeom::Pcurve {
                        curve: c2,
                        interval: unit,
                    },
                );
                if slanted.contains(&key) {
                    u.bound = rec(delta);
                }
                u
            })
            .collect();
        dr.add_face(FaceRecord::new(
            surface,
            [outer, inner],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    }
    dr.finish(d).map_err(|u| u.cause).unwrap().0
}

const HIP: f64 = 2e-4;

/// The lidded box and the hip roof, one body.
fn both(lift: f64, d: &Document) -> Brep {
    let (a, b) = (lidded(lift, d), hip_roof(HIP, d));
    with_cx(d, |cx| gather(&[&a, &b], cx)).unwrap().body
}

fn same(a: &Brep, b: &Brep) -> bool {
    format!("{a:?}") == format!("{b:?}")
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

/// The entries run by hand in the order given, their changes composed.
fn by_hand(
    b: &Brep,
    steps: &[Step],
    mode: OnItemFailure,
    d: &Document,
) -> Result<Done<StepCause>, RepairError> {
    let mut body = b.clone();
    let mut changes: Option<Changes> = None;
    let mut skipped: Vec<Skipped<StepCause>> = Vec::new();
    let mut raised = Vec::new();
    let mut warnings = Vec::new();
    let mut work = 0;
    for (i, s) in steps.iter().enumerate() {
        let wrap = |c| StepCause { step: i, cause: c };
        let (nb, ch, rep) = match *s {
            Step::Heal => {
                let r = with_cx(d, |cx| heal(&body, mode, cx)).map_err(|e| step(i, e))?;
                let sk = r
                    .report
                    .skipped
                    .into_iter()
                    .map(|k| Skipped {
                        item: k.item,
                        round: k.round,
                        cause: wrap(RepairCause::Heal(k.cause)),
                    })
                    .collect::<Vec<_>>();
                (
                    r.body,
                    r.changes,
                    (r.report.warnings, sk, r.report.raised, r.report.work),
                )
            }
            Step::Sew { gap } => {
                let r = with_cx(d, |cx| sew(&body, gap, mode, cx)).map_err(|e| step(i, e))?;
                let sk = r
                    .report
                    .skipped
                    .into_iter()
                    .map(|k| Skipped {
                        item: k.item,
                        round: k.round,
                        cause: wrap(RepairCause::Sew(k.cause)),
                    })
                    .collect::<Vec<_>>();
                (
                    r.body,
                    r.changes,
                    (r.report.warnings, sk, r.report.raised, r.report.work),
                )
            }
            Step::Rebuild => {
                let r = with_cx(d, |cx| rebuild_analytic(&body, mode, cx))
                    .map_err(|e| step(i, e))?
                    .done;
                let sk = r
                    .report
                    .skipped
                    .into_iter()
                    .map(|k| Skipped {
                        item: k.item,
                        round: k.round,
                        cause: wrap(RepairCause::Rebuild(k.cause)),
                    })
                    .collect::<Vec<_>>();
                (
                    r.body,
                    r.changes,
                    (r.report.warnings, sk, r.report.raised, r.report.work),
                )
            }
            _ => unreachable!(),
        };
        changes = Some(match changes {
            None => ch,
            Some(c) => {
                let base = top_operand(&c);
                c.then(ch, &nb, |o| {
                    Operand::from_raw(if o.raw() == 0 { 0 } else { o.raw() + base })
                })
            }
        });
        body = nb;
        warnings.extend(rep.0);
        skipped.extend(rep.1);
        raised.extend(rep.2);
        work += rep.3;
    }
    let changes = changes.unwrap_or_default();
    if changes.is_empty() && skipped.is_empty() && raised.is_empty() {
        return Err(RepairError::Cause(RepairCause::NothingToRepair));
    }
    Ok(Done::new(
        body,
        changes,
        scx_brep::op::Report::new(warnings, skipped, raised, work),
    ))
}

/// The highest operand `c` names.
fn top_operand(c: &Changes) -> u32 {
    let of = |os: &scx_brep::Origins| {
        os.iter()
            .map(|o| match o {
                scx_brep::Origin::Operand(n, _) => n.raw(),
                _ => 0,
            })
            .max()
            .unwrap_or(0)
    };
    let f = c.faces.created.iter().map(|(_, o)| of(o));
    let e = c.edges.created.iter().map(|(_, o)| of(o));
    let v = c.vertices.created.iter().map(|(_, o)| of(o));
    f.chain(e).chain(v).max().unwrap_or(0)
}

fn step(step: usize, e: RepairError) -> RepairError {
    RepairError::Step {
        step,
        error: Box::new(e),
    }
}

fn listed(
    b: &Brep,
    steps: &[Step],
    mode: OnItemFailure,
    d: &Document,
) -> Result<Done<StepCause>, RepairError> {
    with_cx(d, |cx| repair(b, steps, mode, cx))
}

fn gap(mm: f64) -> Step {
    Step::Sew {
        gap: Length::from_mm(mm),
    }
}

fn assert_equal(l: &Done<StepCause>, h: &Done<StepCause>, what: &str) {
    assert!(same(&l.body, &h.body), "{what}: body");
    assert_eq!(l.changes, h.changes, "{what}: changes");
    assert_eq!(l.report.warnings, h.report.warnings, "{what}: warnings");
    assert_eq!(l.report.skipped, h.report.skipped, "{what}: skipped");
    assert_eq!(l.report.raised, h.report.raised, "{what}: raised");
    assert_eq!(l.report.work, h.report.work, "{what}: work");
}

#[test]
fn the_fixtures_have_work_for_each_step() {
    let d = doc(ZONE);
    let b = both(0.05, &d);
    assert_eq!(open_edges(&b).len(), 8);
    assert_eq!(scx_repair::items(&b).len(), 1);
    let h = with_cx(&d, |cx| heal(&b, OnItemFailure::Stop, cx)).unwrap();
    assert!(!h.changes.is_empty() && h.report.work > 0);
    // A cluster in a piece makes the sew refuse it (two vertices within coincidence), so the
    // heal goes first.
    let r = with_cx(&d, |cx| {
        sew(&b, Length::from_mm(0.08), OnItemFailure::Stop, cx)
    });
    assert!(
        matches!(r, Err(RepairError::Cause(RepairCause::Stitch(_)))),
        "{r:?}"
    );
    let s = with_cx(&d, |cx| {
        sew(&h.body, Length::from_mm(0.08), OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(!s.changes.is_empty() && open_edges(&s.body).is_empty());
}

#[test]
fn the_step_list_equals_the_entries_composed_by_hand_in_every_order() {
    let d = doc(ZONE);
    let g = gap(0.08);
    let orders: Vec<(&str, Vec<Step>)> = vec![
        ("heal", vec![Step::Heal]),
        ("sew", vec![g]),
        ("heal, sew", vec![Step::Heal, g]),
        ("sew, heal", vec![g, Step::Heal]),
        ("heal, heal, sew", vec![Step::Heal, Step::Heal, g]),
        ("sew, heal, sew", vec![g, Step::Heal, g]),
        ("sew, sew", vec![g, g]),
        ("heal, sew, heal", vec![Step::Heal, g, Step::Heal]),
    ];
    let mut agreed = (0, 0);
    for (label, b) in [("both", both(0.05, &d)), ("lidded", lidded(0.05, &d))] {
        for (name, steps) in &orders {
            for mode in [OnItemFailure::Stop, OnItemFailure::Skip] {
                let what = format!("{label}: {name}, {mode:?}");
                let hand = by_hand(&b, steps, mode, &d);
                let list = listed(&b, steps, mode, &d);
                match (list, hand) {
                    (Ok(l), Ok(h)) => {
                        assert_equal(&l, &h, &what);
                        agreed.0 += 1;
                    }
                    (Err(l), Err(h)) => {
                        assert_eq!(l, h, "{what}");
                        agreed.1 += 1;
                    }
                    (l, h) => panic!("{what}: {l:?} against {h:?}"),
                }
            }
        }
    }
    // Both the results and the refusals are compared, and neither set is empty.
    assert!(agreed.0 >= 8 && agreed.1 >= 4, "{agreed:?}");
}

#[test]
fn the_list_adds_no_work_and_the_whole_budget_bounds_it() {
    let d = doc(ZONE);
    let b = both(0.05, &d);
    let steps = [Step::Heal, gap(0.08)];
    let h = with_cx(&d, |cx| heal(&b, OnItemFailure::Stop, cx)).unwrap();
    let s = with_cx(&d, |cx| {
        sew(&h.body, Length::from_mm(0.08), OnItemFailure::Stop, cx)
    })
    .unwrap();
    let total = h.report.work + s.report.work;
    let done = listed(&b, &steps, OnItemFailure::Stop, &d).unwrap();
    assert_eq!(done.report.work, total);
    let run = |limit: u64| {
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        repair(&b, &steps, OnItemFailure::Stop, &mut cx)
    };
    assert_eq!(run(u64::MAX).unwrap().report.work, total);
    // The heal fits in its own work and leaves the sew nothing: the list stops at the sew,
    // as the entry alone does with that budget, and names it.
    match run(h.report.work).unwrap_err() {
        RepairError::Step { step, error } => {
            assert_eq!(step, 1);
            let alone = {
                let settings = Settings::new().with_budget(0);
                let mut scratch = Scratch::new();
                let stop = Stop::new();
                let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
                sew(&h.body, Length::from_mm(0.08), OnItemFailure::Stop, &mut cx).unwrap_err()
            };
            // The entry alone spends nothing before its first item; the list adds the heal's.
            assert_eq!(
                *error,
                RepairError::Exhausted {
                    item: 0,
                    work: h.report.work
                }
            );
            assert!(matches!(alone, RepairError::Exhausted { item: 0, work: 0 }));
        }
        e => panic!("{e:?}"),
    }
    println!(
        "work: heal {}, sew {}, list {}",
        h.report.work, s.report.work, done.report.work
    );
}

/// What each entity holds: the set of ids of the input it descends from.
struct Union;

impl Carry<BTreeSet<u32>> for Union {
    fn split(&self, from: &BTreeSet<u32>) -> Option<BTreeSet<u32>> {
        Some(from.clone())
    }
    fn merge(&self, values: &[&BTreeSet<u32>]) -> Option<BTreeSet<u32>> {
        Some(values.iter().flat_map(|v| v.iter().copied()).collect())
    }
    fn coincident(
        &self,
        onto: Option<&BTreeSet<u32>>,
        from: &BTreeSet<u32>,
    ) -> Option<BTreeSet<u32>> {
        Some(onto.into_iter().flatten().chain(from).copied().collect())
    }
    fn offset(&self, from: &BTreeSet<u32>) -> Option<BTreeSet<u32>> {
        Some(from.clone())
    }
}

fn turn<I: scx_brep::Tracked>(
    own: &BTreeMap<I, BTreeSet<u32>>,
    a: &scx_brep::EntityChanges<I>,
    b: &scx_brep::EntityChanges<I>,
) -> BTreeMap<I, BTreeSet<u32>> {
    let mid = carry(a, own, &[], &Union);
    carry(b, &mid, &[], &Union)
}

fn tags<I: Ord + Copy>(ids: impl Iterator<Item = (I, u32)>) -> BTreeMap<I, BTreeSet<u32>> {
    ids.map(|(i, n)| (i, BTreeSet::from([n]))).collect()
}

#[test]
fn composed_changes_carry_as_the_two_edits_in_turn() {
    let d = doc(ZONE);
    let g = Length::from_mm(0.08);
    let run = |body: &Brep, s: Step| match s {
        Step::Heal => {
            let r = with_cx(&d, |cx| heal(body, OnItemFailure::Stop, cx)).unwrap();
            (r.changes, r.body)
        }
        _ => {
            let r = with_cx(&d, |cx| sew(body, g, OnItemFailure::Stop, cx)).unwrap();
            (r.changes, r.body)
        }
    };
    // The cluster must go before the sew (see above); the sew then the heal is the box alone.
    for (b, order) in [
        (both(0.05, &d), [Step::Heal, gap(0.08)]),
        (lidded(0.05, &d), [gap(0.08), Step::Heal]),
    ] {
        let (c1, mid) = run(&b, order[0]);
        let (c2, last) = run(&mid, order[1]);
        let c = c1.clone().then(c2.clone(), &last, |o| o);
        let f0 = tags(b.faces().map(|f| (f.id(), f.id().raw())));
        let e0 = tags(b.edges().map(|e| (e.id(), e.id().raw())));
        let v0 = tags(b.vertices().map(|v| (v.id(), v.id().raw())));
        assert_eq!(
            carry(&c.faces, &f0, &[], &Union),
            turn(&f0, &c1.faces, &c2.faces)
        );
        assert_eq!(
            carry(&c.edges, &e0, &[], &Union),
            turn(&e0, &c1.edges, &c2.edges)
        );
        assert_eq!(
            carry(&c.vertices, &v0, &[], &Union),
            turn(&v0, &c1.vertices, &c2.vertices)
        );
    }
}

#[test]
fn skip_carries_across_steps_and_stop_names_the_step() {
    let d = doc(ZONE);
    let b = both(0.05, &d);
    // The lid is 0.05 away and the gap 0.01: four pairs too far, each step by its place.
    let steps = [Step::Heal, gap(0.01), Step::Heal];
    let done = listed(&b, &steps, OnItemFailure::Skip, &d).unwrap();
    let at: Vec<usize> = done.report.skipped.iter().map(|s| s.cause.step).collect();
    assert_eq!(at, vec![1, 1, 1, 1]);
    assert!(
        done.report
            .skipped
            .iter()
            .all(|s| matches!(s.cause.cause, RepairCause::Sew(SewCause::TooFar { .. })))
    );
    // The heal between them still ran: the cluster is gone.
    assert!(scx_repair::items(&done.body).is_empty());
    assert_eq!(open_edges(&done.body).len(), 8);
    assert_equal(
        &done,
        &by_hand(&b, &steps, OnItemFailure::Skip, &d).unwrap(),
        "skip",
    );

    let first = done.report.skipped[0].cause.cause.clone();
    assert_eq!(
        listed(&b, &steps, OnItemFailure::Stop, &d).unwrap_err(),
        step(1, RepairError::Cause(first))
    );
    match listed(&b, &[Step::Heal, gap(0.01)], OnItemFailure::Collect, &d).unwrap_err() {
        RepairError::Step { step: 1, error } => {
            assert!(matches!(*error, RepairError::Items(ref v) if v.len() == 4));
        }
        e => panic!("{e:?}"),
    }
    // Two sews that each cut the body into operands: the second's are numbered past the first's.
    let lid = lidded(0.05, &d);
    let steps = [gap(0.01), gap(0.01)];
    let two = listed(&lid, &steps, OnItemFailure::Skip, &d).unwrap();
    assert_equal(
        &two,
        &by_hand(&lid, &steps, OnItemFailure::Skip, &d).unwrap(),
        "two sews",
    );
    assert!(top_operand(&two.changes) >= 1);
}

#[test]
fn a_list_that_changes_nothing_is_nothing_to_repair() {
    let d = Document::default();
    let b = made::block(&Frame::WORLD, [10.0, 20.0, 30.0].map(Length::from_mm), &d)
        .unwrap()
        .body;
    let nothing = RepairError::Cause(RepairCause::NothingToRepair);
    for steps in [vec![], vec![Step::Heal], vec![Step::Heal, gap(0.005)]] {
        assert_eq!(
            listed(&b, &steps, OnItemFailure::Stop, &d).unwrap_err(),
            nothing,
            "{steps:?}"
        );
    }
    assert_eq!(nothing.kind(), scx_num::error::ErrorKind::Refused);
    // A left item is something to repair that could not be done: the body comes back.
    let dd = doc(ZONE);
    let lid = lidded(0.05, &dd);
    let done = listed(&lid, &[gap(0.01)], OnItemFailure::Skip, &dd).unwrap();
    assert_eq!(done.report.skipped.len(), 4);
}

#[test]
fn another_document_and_a_set_stop_are_refused_and_the_list_is_deterministic() {
    let d = doc(ZONE);
    let b = both(0.05, &d);
    let other = Document::default();
    assert_eq!(
        listed(&b, &[Step::Heal], OnItemFailure::Stop, &other).unwrap_err(),
        RepairError::Cause(RepairCause::OtherDocument)
    );
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    stop.set();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        repair(&b, &[Step::Heal], OnItemFailure::Stop, &mut cx).unwrap_err(),
        RepairError::Cancelled
    );
    let steps = [Step::Heal, gap(0.08)];
    let one = listed(&b, &steps, OnItemFailure::Stop, &d).unwrap();
    let two = listed(&b, &steps, OnItemFailure::Stop, &d).unwrap();
    assert_equal(&one, &two, "twice");
    // The result is the closed pair of solids.
    assert!(open_edges(&one.body).is_empty());
    assert_eq!(counts(&one.body), (6 + 5, 12 + 8, 8 + 5));
}

/// `b` with the face whose plane stands highest (the lid) on its plane's exact NURBS form
/// over the face's box: a face the rebuild proves a plane.
fn nurbs_lid(b: &Brep, d: &Document) -> (Brep, scx_brep::FaceId) {
    let height = |f: &scx_brep::Face<'_>| {
        let bx = f.uv_box().unwrap();
        let mid = |e: Extent1d| 0.5 * (e.min() + e.max());
        let uv = scx_num::vector2d::Point2::new(mid(bx.x_interval()), mid(bx.y_interval()));
        f.surface().point(uv).z
    };
    let top = b
        .faces()
        .max_by(|x, y| height(x).total_cmp(&height(y)))
        .unwrap();
    let id = top.id();
    let n = top.surface().to_nurbs(&top.uv_box().unwrap()).unwrap();
    let mut dr = b.edit();
    dr.edit_face(id, |rec| rec.surface = Surface::Nurbs(Arc::new(n)))
        .unwrap();
    (dr.finish(d).map_err(|u| u.cause).unwrap().0, id)
}

#[test]
fn the_rebuild_is_a_step_and_goes_before_the_sew() {
    let d = doc(ZONE);
    let (b, lid) = nurbs_lid(&lidded(0.05, &d), &d);
    assert!(matches!(b.face(lid).unwrap().surface(), Surface::Nurbs(_)));
    let g = gap(0.08);
    let mut agreed = (0, 0);
    for steps in [
        vec![Step::Rebuild],
        vec![Step::Rebuild, g],
        vec![g, Step::Rebuild],
        vec![Step::Heal, Step::Rebuild, g],
    ] {
        for mode in [OnItemFailure::Stop, OnItemFailure::Skip] {
            let what = format!("{steps:?}, {mode:?}");
            match (listed(&b, &steps, mode, &d), by_hand(&b, &steps, mode, &d)) {
                (Ok(l), Ok(h)) => {
                    assert_equal(&l, &h, &what);
                    agreed.0 += 1;
                }
                (Err(l), Err(h)) => {
                    assert_eq!(l, h, "{what}");
                    agreed.1 += 1;
                }
                (l, h) => panic!("{what}: {l:?} against {h:?}"),
            }
        }
    }
    assert_eq!(agreed, (8, 0));
    // The pin's order: the lid is a plane again, then sewn shut.
    let done = listed(&b, &[Step::Heal, Step::Rebuild, g], OnItemFailure::Stop, &d).unwrap();
    assert!(open_edges(&done.body).is_empty());
    assert!(matches!(
        done.body.face(lid).unwrap().surface(),
        Surface::Plane(_)
    ));
    let alone = with_cx(&d, |cx| rebuild_analytic(&b, OnItemFailure::Stop, cx)).unwrap();
    assert_eq!(alone.faces.len(), 1);
    assert!(matches!(
        alone.faces[0].outcome,
        scx_repair::Outcome::Rebuilt {
            surface: Analytic::Plane(_),
            ..
        }
    ));
    // The list's work is the entries'.
    let sewn = with_cx(&d, |cx| {
        sew(
            &alone.done.body,
            Length::from_mm(0.08),
            OnItemFailure::Stop,
            cx,
        )
    })
    .unwrap();
    let r = listed(&b, &[Step::Rebuild, g], OnItemFailure::Stop, &d).unwrap();
    assert_eq!(r.report.work, alone.done.report.work + sewn.report.work);
    // The sew alone shuts the box too, as it does with the lid on its plane: the rim's lines are
    // fitted on the NURBS lid they stand 0.05 under, and the lid stays as it is.
    let first = listed(&b, &[g], OnItemFailure::Skip, &d).unwrap().body;
    assert!(open_edges(&first).is_empty());
    assert_eq!(counts(&first), counts(&done.body));
    let nets = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
    assert_eq!(first.faces().filter(nets).count(), 1);
    let rim = first
        .edges()
        .filter_map(|e| e.accuracy().map(|r| r.acc.length().mm()));
    let widest = rim.fold(0.0, f64::max);
    assert!((0.05..0.05 + ZONE).contains(&widest), "{widest}");
}
