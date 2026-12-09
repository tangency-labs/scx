// Written for solidcorex. Apache-2.0.
//! Snapping curve ends onto their vertex (the pin's #25631, `heal::bad_gaps::try_snap_edge_ends`,
//! run by [`hold_gaps`]), on the pin's test bodies: polyhedra whose lines at one vertex are
//! pulled off it, the vertex raised to the gap as the pin's growth (and scx's heal) raises it.
//!
//! The truths are constructions: a line pulled along itself, or across, and moved back onto its
//! vertex is the polyhedron's own edge again, so the vertex needs no more than the zone and
//! the body checks clean.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_check::{Findings, Scope};
use scx_curve::{Curve, Line};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{HoldCause, OnItemFailure, RepairCause, RepairError, hold_gaps};
use scx_surface::{Plane, Surface, pcurve_of};

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

/// Newell's normal of a planar ring.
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

/// Edge (lower, higher) whose end at `at` stands at `to` instead.
type Pulls = BTreeMap<((usize, usize), usize), Point3>;

/// One solid bounded by `rings` (each counter-clockwise seen from outside) on lines over
/// the unit interval, with exact pcurves; each line end in `pulls` stands where it says, and
/// each vertex in `vacc` carries that measured accuracy (as a heal or a stitch raises it).
fn polyhedron(
    pts: &[Point3],
    rings: &[Vec<usize>],
    pulls: &Pulls,
    vacc: &BTreeMap<usize, f64>,
) -> Brep {
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = d.add_region(true).unwrap();
    let inner = d.add_shell(ShellRecord::new(solid)).unwrap();
    let vs: Vec<VertexId> = pts
        .iter()
        .enumerate()
        .map(|(i, &p)| {
            let mut rec = VertexRecord::new(p);
            rec.accuracy = vacc.get(&i).copied().and_then(recorded);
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
                let p = pulls.get(&(key, key.0)).copied().unwrap_or(pts[key.0]);
                let q = pulls.get(&(key, key.1)).copied().unwrap_or(pts[key.1]);
                let curve = Curve::Line(Line::new(p, q - p).unwrap());
                let g = EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: curve.clone(),
                        interval: unit,
                    },
                    [vs[key.0], vs[key.1]],
                );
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
            uses.push(EdgeUse::new(
                *id,
                sense,
                UseGeom::Pcurve {
                    curve: c2,
                    interval: unit,
                },
            ));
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

/// The pin's `u_channel_record`: a 10 mm block with a slot `slot` wide from `x = 5` down to
/// `y = 2`.
fn u_channel(slot: f64) -> (Vec<Point3>, Vec<Vec<usize>>) {
    let xl = 5.0;
    let xr = xl + slot;
    let c = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [xr, 10.0, 0.0],
        [xr, 2.0, 0.0],
        [xl, 2.0, 0.0],
        [xl, 10.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 10.0],
        [10.0, 0.0, 10.0],
        [10.0, 10.0, 10.0],
        [xr, 10.0, 10.0],
        [xr, 2.0, 10.0],
        [xl, 2.0, 10.0],
        [xl, 10.0, 10.0],
        [0.0, 10.0, 10.0],
    ];
    let pts = c.iter().map(|p| Point3::new(p[0], p[1], p[2])).collect();
    let rings = vec![
        vec![7, 6, 5, 4, 3, 2, 1, 0],
        vec![8, 9, 10, 11, 12, 13, 14, 15],
        vec![0, 1, 9, 8],
        vec![1, 2, 10, 9],
        vec![2, 3, 11, 10],
        vec![3, 4, 12, 11],
        vec![4, 5, 13, 12],
        vec![5, 6, 14, 13],
        vec![6, 7, 15, 14],
        vec![7, 0, 8, 15],
    ];
    (pts, rings)
}

fn run<T>(b: &Brep, f: impl FnOnce(&Brep, &mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(b, &mut cx)
}

fn check(b: &Brep) -> Findings {
    run(b, |b, cx| scx_check::check(b, cx, Scope::Full)).unwrap()
}

fn clean(f: &Findings) -> bool {
    f.list.is_empty() && f.undecided.is_empty()
}

fn hold(b: &Brep, max_gap: f64, mode: OnItemFailure) -> Result<Done<HoldCause>, RepairError> {
    run(b, |b, cx| hold_gaps(b, Length::from_mm(max_gap), mode, cx))
}

/// The largest distance of a curve end at `v` from its point.
fn worst_end(b: &Brep, v: VertexId) -> f64 {
    let p = b.vertex(v).unwrap().point();
    let mut worst: f64 = 0.0;
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let [s, t] = e.ends();
        for (end, at) in [(s, interval.min()), (t, interval.max())] {
            if end == v {
                worst = worst.max((curve.point(at) - p).length());
            }
        }
    }
    worst
}

/// The vertex with record index `i` (the draft adds vertices first, in order).
fn vertex(b: &Brep, i: usize) -> VertexId {
    b.vertices().nth(i).unwrap().id()
}

/// The pin's `repair_bad_gaps_snaps_off_vertex_curves_when_vertex_ball_reaches_other_topology`:
/// the slot is 0.004 mm wide and the lines from its corner `(5, 10, 10)` down and along the
/// slot are each pulled 0.02 mm back along themselves, the corner raised to 0.02 mm. Its
/// ball reaches the slot's far corner; the hold snaps both ends back, the corner needs only
/// the zone again, and the body checks clean (the pin: kept, two ends snapped, valid).
#[test]
fn ends_off_a_vertex_whose_ball_reaches_the_slot_wall_are_snapped() {
    let (pts, rings) = u_channel(0.004);
    let mut pulls = Pulls::new();
    pulls.insert(((6, 14), 14), Point3::new(5.0, 10.0, 9.98));
    pulls.insert(((13, 14), 14), Point3::new(5.0, 9.98, 10.0));
    let vacc = BTreeMap::from([(14, 0.02 + 1e-12)]);
    let b = polyhedron(&pts, &rings, &pulls, &vacc);
    let v = vertex(&b, 14);
    assert!(!clean(&check(&b)));

    let done = hold(&b, 0.2, OnItemFailure::Stop).unwrap();
    assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
    assert!(done.report.raised.is_empty(), "{:?}", done.report.raised);
    let healed = &done.body;
    let zone = healed.resolution().zone().mm();
    assert!(healed.vertex(v).unwrap().accuracy().is_none());
    assert!(worst_end(healed, v) <= zone, "{}", worst_end(healed, v));
    let after = check(healed);
    assert!(clean(&after), "{after:#?}");
}

/// The pin's `repair_bad_gaps_reports_refusal_for_unrepairable_endpoint_and_trim_gaps`: the
/// block's first edge has its start pulled 0.35 mm, past `max_gap` = 0.1 mm. Nothing is
/// snapped and the vertex's refusal is reported with the gap measured (the pin: not kept,
/// refused non-empty). The pin pulls it across, off its faces, which also holds the edge; an
/// end off its vertex is refused the same way whichever way it stands off, so it is pulled
/// along its line here and the edge is the block's own.
#[test]
fn an_end_past_the_gap_is_not_snapped_and_is_reported() {
    let (pts, rings) = u_channel(2.0);
    let mut pulls = Pulls::new();
    pulls.insert(((0, 1), 0), Point3::new(0.35, 0.0, 0.0));
    let vacc = BTreeMap::from([(0, 0.35 + 1e-12)]);
    let b = polyhedron(&pts, &rings, &pulls, &vacc);
    let v = vertex(&b, 0);
    assert!(!clean(&check(&b)));

    let done = hold(&b, 0.1, OnItemFailure::Skip).unwrap();
    assert!(done.report.raised.is_empty());
    let far = done
        .report
        .skipped
        .iter()
        .find_map(|s| match s.cause {
            HoldCause::EndTooFar { vertex, gap, .. } if vertex == v => Some(gap),
            _ => None,
        })
        .unwrap_or_else(|| panic!("{:?}", done.report.skipped));
    assert!(far.lower() <= 0.35 && 0.35 <= far.upper(), "{far:?}");
    assert!(done.body.vertex(v).unwrap().accuracy().is_some());

    let e = hold(&b, 0.1, OnItemFailure::Stop).unwrap_err();
    assert!(
        matches!(
            e,
            RepairError::Cause(RepairCause::Hold(HoldCause::EndTooFar { .. }))
        ),
        "{e:?}"
    );
}

/// The same end within a gap past it (0.5 mm) still lies on its faces and is snapped back:
/// the block's own edge, the vertex the zone again.
#[test]
fn an_end_pulled_along_its_line_is_snapped_back() {
    let (pts, rings) = u_channel(2.0);
    let mut pulls = Pulls::new();
    pulls.insert(((0, 1), 0), Point3::new(0.35, 0.0, 0.0));
    let vacc = BTreeMap::from([(0, 0.35 + 1e-12)]);
    let b = polyhedron(&pts, &rings, &pulls, &vacc);
    let v = vertex(&b, 0);
    let done = hold(&b, 0.5, OnItemFailure::Stop).unwrap();
    assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
    assert!(done.body.vertex(v).unwrap().accuracy().is_none());
    assert!(worst_end(&done.body, v) <= done.body.resolution().zone().mm());
    assert!(clean(&check(&done.body)));
}

/// A wide vertex none of whose ends stands off it is not narrowed by a snap.
#[test]
fn a_wide_vertex_with_no_end_off_is_reported() {
    let (pts, rings) = u_channel(2.0);
    let vacc = BTreeMap::from([(0, 0.35 + 1e-12)]);
    let b = polyhedron(&pts, &rings, &Pulls::new(), &vacc);
    let v = vertex(&b, 0);
    let done = hold(&b, 0.5, OnItemFailure::Skip).unwrap();
    assert!(
        done.report
            .skipped
            .iter()
            .any(|s| matches!(s.cause, HoldCause::NoEndOff { vertex } if vertex == v)),
        "{:?}",
        done.report.skipped
    );
}
