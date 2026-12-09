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
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord,
    RegionId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_check::{Findings, Scope};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{HoldCause, OnItemFailure, RepairCause, RepairError, hold_gaps};
use scx_surface::{Plane, Surface, pcurve_of, pcurve_of_projection};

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

/// The body's options past its points and rings: the pulled ends, each vertex's measured
/// accuracy (as a heal or a stitch raises it) and each edge's.
#[derive(Default)]
struct Raised {
    pulls: Pulls,
    vacc: BTreeMap<usize, f64>,
    eacc: BTreeMap<(usize, usize), f64>,
    /// The edges whose curve is the line's NURBS form (degree 1, clamped).
    nurbs: Vec<(usize, usize)>,
}

/// One solid bounded by `rings` (each counter-clockwise seen from outside) on lines over
/// the unit interval, with exact pcurves; each line end in `pulls` stands where it says, and
/// each vertex in `vacc` carries that measured accuracy (as a heal or a stitch raises it).
fn polyhedron(
    pts: &[Point3],
    rings: &[Vec<usize>],
    pulls: &Pulls,
    vacc: &BTreeMap<usize, f64>,
) -> Brep {
    let r = Raised {
        pulls: pulls.clone(),
        vacc: vacc.clone(),
        eacc: BTreeMap::new(),
        nurbs: Vec::new(),
    };
    polyhedron_raised(pts, rings, &r)
}

/// [`polyhedron`] with edges recorded too: a line pulled off a face's plane gets its
/// projection's pcurve there, its bound the measured miss at its farther end.
fn polyhedron_raised(pts: &[Point3], rings: &[Vec<usize>], r: &Raised) -> Brep {
    let (pulls, vacc) = (&r.pulls, &r.vacc);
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
                let mut curve = Curve::Line(Line::new(p, q - p).unwrap());
                if r.nurbs.contains(&key) {
                    curve = Curve::Nurbs(curve.nurbs_form(unit).unwrap().curve);
                }
                let mut g = EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: curve.clone(),
                        interval: unit,
                    },
                    [vs[key.0], vs[key.1]],
                );
                g.accuracy = r.eacc.get(&key).copied().and_then(recorded);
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
            let res = Document::default().resolution();
            let (c2, bound) = match pcurve_of(curve, &surface, unit, res) {
                Ok(c2) => (c2, None),
                Err(_) => {
                    let n = newell(&rp);
                    let n = n / n.length();
                    let miss = [0.0, 1.0]
                        .map(|t| (curve.point(t) - rp[0]).dot(n).abs())
                        .into_iter()
                        .fold(0.0, f64::max);
                    let c2 = pcurve_of_projection(
                        curve,
                        &surface,
                        unit,
                        res,
                        Length::from_mm(2.0 * miss),
                    )
                    .unwrap();
                    (c2, recorded(miss))
                }
            };
            let mut u = EdgeUse::new(
                *id,
                sense,
                UseGeom::Pcurve {
                    curve: c2,
                    interval: unit,
                },
            );
            u.bound = bound;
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

/// The largest distance of a pulled end at point `i` from it: the vertex's exact gap.
fn gap(pts: &[Point3], pulls: &Pulls, i: usize) -> f64 {
    pulls
        .iter()
        .filter(|((_, at), _)| *at == i)
        .map(|(_, q)| (*q - pts[i]).length())
        .fold(0.0, f64::max)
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
    // The corner raised to the exact gap, as the heal measures it when the record is opened
    // (0.0199999999999996: under the check's wide-vertex bar, so only its clearance finds
    // it, PF2476).
    let vacc = BTreeMap::from([(14, gap(&pts, &pulls, 14))]);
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
    let vacc = BTreeMap::from([(0, gap(&pts, &pulls, 0))]);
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
    let vacc = BTreeMap::from([(0, gap(&pts, &pulls, 0))]);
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

/// The #25631 box with its first edge's start pulled sideways, 0.05 mm below the bottom
/// face's plane (still on the front face's), the vertex raised to the exact gap and the
/// edge's use on the bottom face given its projection: the edge's miss from the bottom face
/// is that end's gap, past the ratio limit. The pin snaps the end and needs no edge raise;
/// so does the hold (PF2476): the edge is not refused on the limit before the snap answers
/// it, and the block's own edge comes back, the vertex and edge at the zone.
#[test]
fn an_end_pulled_sideways_off_a_face_is_snapped_not_refused_on_the_limit() {
    for eacc in [None, Some(0.05)] {
        let (pts, rings) = u_channel(2.0);
        let mut r = Raised::default();
        r.pulls.insert(((0, 1), 0), Point3::new(0.0, 0.0, -0.05));
        r.vacc.insert(0, gap(&pts, &r.pulls, 0));
        if let Some(a) = eacc {
            r.eacc.insert((0, 1), a);
        }
        let b = polyhedron_raised(&pts, &rings, &r);
        let v = vertex(&b, 0);
        assert!(!clean(&check(&b)));

        let done = hold(&b, 0.1, OnItemFailure::Stop).unwrap();
        assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
        assert!(done.report.raised.is_empty(), "{:?}", done.report.raised);
        let healed = &done.body;
        assert!(healed.vertex(v).unwrap().accuracy().is_none());
        assert!(healed.edges().all(|e| e.accuracy().is_none()));
        assert!(worst_end(healed, v) <= healed.resolution().zone().mm());
        let after = check(healed);
        assert!(clean(&after), "{eacc:?}: {after:#?}");
    }
}

/// The same end pulled 0.35 mm sideways, past `max_gap` = 0.1: still refused as too far,
/// not snapped.
#[test]
fn an_end_pulled_sideways_past_the_gap_is_refused_too_far() {
    let (pts, rings) = u_channel(2.0);
    let mut r = Raised::default();
    r.pulls.insert(((0, 1), 0), Point3::new(0.0, 0.0, -0.35));
    r.vacc.insert(0, gap(&pts, &r.pulls, 0));
    let b = polyhedron_raised(&pts, &rings, &r);
    let e = hold(&b, 0.1, OnItemFailure::Stop).unwrap_err();
    assert!(
        matches!(
            e,
            RepairError::Cause(RepairCause::Hold(
                HoldCause::TooFar { .. } | HoldCause::EndTooFar { .. }
            ))
        ),
        "{e:?}"
    );
}

/// `body` with each face that has a vertex at one of `at` on its plane's exact NURBS form
/// over the face's uv box (a plane's uv is its NURBS form's, 63 D13); the pcurves stay as
/// they are, and the use of edge (lower, higher) `stale` on the face with points `on`
/// starts `by` further along `u` than its vertex (backwards where negative), its bound that
/// move (a record's trim held by the vertex's raised reach).
fn on_nurbs(body: &Brep, at: &[VertexId], stale: Option<(EdgeId, FaceId, f64)>) -> Brep {
    let mut d = body.edit();
    let faces: Vec<_> = body
        .faces()
        .filter(|f| {
            f.loops().flat_map(|l| l.uses()).any(|u| {
                body.edge(u.record().edge)
                    .unwrap()
                    .ends()
                    .iter()
                    .any(|v| at.contains(v))
            })
        })
        .map(|f| (f.id(), f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap()))
        .collect();
    for (f, n) in faces {
        d.edit_face(f, |rec| rec.surface = Surface::Nurbs(Arc::new(n)))
            .unwrap();
    }
    if let Some((e, f, by)) = stale {
        d.edit_face(f, |rec| {
            for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                if u.edge != e {
                    continue;
                }
                let UseGeom::Pcurve {
                    curve: Curve2::Line(l),
                    interval,
                } = &u.geom
                else {
                    panic!("a line's pcurve on a plane is a line");
                };
                let shift = Vec2::new(by, 0.0);
                let (a, b) = (l.point(interval.min()) + shift, l.point(interval.max()));
                let moved = Line2::new(a, (b - a) / interval.length()).unwrap();
                let moved =
                    Line2::new(moved.point(-interval.min()), (b - a) / interval.length()).unwrap();
                u.geom = UseGeom::Pcurve {
                    curve: Curve2::Line(moved),
                    interval: *interval,
                };
                u.bound = recorded(by.abs() * (1.0 + 1e-9));
            }
        })
        .unwrap();
    }
    d.finish(&Document::with_resolution(body.resolution()))
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The edge with ends at points `a` and `b` (record indices).
fn edge(b: &Brep, a: usize, c: usize) -> EdgeId {
    let (va, vc) = (vertex(b, a), vertex(b, c));
    b.edges()
        .find(|e| {
            let [s, t] = e.ends();
            (s, t) == (va, vc) || (s, t) == (vc, va)
        })
        .unwrap()
        .id()
}

/// The pin's `try_snap_edge_ends` on faces that are not planes: the block's end pulled
/// along its line 0.35 mm, every face at the vertex on its plane's NURBS form. The line is
/// snapped back and its pcurves on those faces written again by the draft's writer (the pin
/// fits a trim; scx writes a certified fit, PF2161): the vertex needs only the zone and the
/// body checks clean.
#[test]
fn an_end_on_nurbs_faces_is_snapped_and_its_pcurves_written_again() {
    let (pts, rings) = u_channel(2.0);
    let mut pulls = Pulls::new();
    pulls.insert(((0, 1), 0), Point3::new(0.35, 0.0, 0.0));
    let vacc = BTreeMap::from([(0, gap(&pts, &pulls, 0))]);
    let planar = polyhedron(&pts, &rings, &pulls, &vacc);
    let v = vertex(&planar, 0);
    let b = on_nurbs(&planar, &[v], None);
    assert!(
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .count()
            == 3
    );
    let done = hold(&b, 0.5, OnItemFailure::Stop).unwrap();
    assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
    assert!(done.report.raised.is_empty(), "{:?}", done.report.raised);
    let healed = &done.body;
    assert!(healed.vertex(v).unwrap().accuracy().is_none());
    assert!(worst_end(healed, v) <= healed.resolution().zone().mm());
    let after = check(healed);
    assert!(clean(&after), "{after:#?}");
}

/// As above, with a record's stale trim at the vertex: the front face's use of the edge up
/// from it starts 0.3 mm along the bottom edge, held by the vertex's raised reach (the pin's
/// `repair_bad_gaps_rebuilds_stale_uv_trim_on_failing_loop`, here on a NURBS face). The
/// snap lowers the vertex, so that use is written again from its curve with the snapped
/// edge's (the pin's loop trim rebuild); left as it was, the body would not finish.
#[test]
fn a_stale_trim_at_the_snapped_vertex_on_a_nurbs_face_is_written_again() {
    let (pts, rings) = u_channel(2.0);
    let mut pulls = Pulls::new();
    pulls.insert(((0, 1), 0), Point3::new(0.35, 0.0, 0.0));
    let vacc = BTreeMap::from([(0, gap(&pts, &pulls, 0))]);
    let planar = polyhedron(&pts, &rings, &pulls, &vacc);
    let v = vertex(&planar, 0);
    let up = edge(&planar, 0, 8);
    let front = planar
        .faces()
        .find(|f| {
            let es: Vec<EdgeId> = f
                .loops()
                .flat_map(|l| l.uses())
                .map(|u| u.record().edge)
                .collect();
            es.contains(&up) && es.contains(&edge(&planar, 0, 1))
        })
        .unwrap()
        .id();
    let b = on_nurbs(&planar, &[v], Some((up, front, 0.3)));
    let done = hold(&b, 0.5, OnItemFailure::Stop).unwrap();
    assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
    let healed = &done.body;
    assert!(healed.vertex(v).unwrap().accuracy().is_none());
    let zone = healed.resolution().zone().mm();
    let bound = healed
        .face(front)
        .unwrap()
        .loops()
        .flat_map(|l| l.uses())
        .find(|u| u.record().edge == up)
        .unwrap()
        .bound()
        .map_or(0.0, |r| r.acc.length().mm());
    assert!(bound <= zone, "{bound}");
    let after = check(healed);
    assert!(clean(&after), "{after:#?}");
}

/// The pin's first test with the two pulled edges NURBS curves (each line's degree-1 NURBS
/// form): the snap's NURBS branch on plane faces (the end control point moved onto the
/// vertex, `heal::ends`' re-ending, and the exact plane pcurves, `on_plane`), which no test
/// drove before (coord test gaps, #25631 PF2161). The corner needs only the zone again and
/// the body checks clean.
#[test]
fn nurbs_ends_off_a_vertex_on_planes_are_snapped() {
    let (pts, rings) = u_channel(0.004);
    let mut r = Raised::default();
    r.pulls.insert(((6, 14), 14), Point3::new(5.0, 10.0, 9.98));
    r.pulls.insert(((13, 14), 14), Point3::new(5.0, 9.98, 10.0));
    r.vacc.insert(14, gap(&pts, &r.pulls, 14));
    r.nurbs = vec![(6, 14), (13, 14)];
    let b = polyhedron_raised(&pts, &rings, &r);
    let v = vertex(&b, 14);
    assert!(
        b.edges()
            .filter(|e| matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                }
            ))
            .count()
            == 2
    );
    let done = hold(&b, 0.2, OnItemFailure::Stop).unwrap();
    assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
    let healed = &done.body;
    assert!(healed.vertex(v).unwrap().accuracy().is_none());
    assert!(worst_end(healed, v) <= healed.resolution().zone().mm());
    let after = check(healed);
    assert!(clean(&after), "{after:#?}");
}

/// A NURBS edge (the line's degree-1 form) pulled 0.35 mm along itself at a vertex whose
/// faces are all NURBS: the pin's `try_snap_edge_ends` on a NURBS edge on non-plane faces,
/// which slice 1 refused (`EndKind`). Its curve is re-ended and its pcurves written again
/// (a fit, certified), and the body checks clean.
#[test]
fn a_nurbs_end_on_nurbs_faces_is_snapped() {
    let (pts, rings) = u_channel(2.0);
    let mut r = Raised::default();
    r.pulls.insert(((0, 1), 0), Point3::new(0.35, 0.0, 0.0));
    r.vacc.insert(0, gap(&pts, &r.pulls, 0));
    r.nurbs = vec![(0, 1)];
    let planar = polyhedron_raised(&pts, &rings, &r);
    let v = vertex(&planar, 0);
    let b = on_nurbs(&planar, &[v], None);
    let done = hold(&b, 0.5, OnItemFailure::Stop).unwrap();
    assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
    let healed = &done.body;
    assert!(healed.vertex(v).unwrap().accuracy().is_none());
    assert!(worst_end(healed, v) <= healed.resolution().zone().mm());
    let after = check(healed);
    assert!(clean(&after), "{after:#?}");
}

/// The face with edges `a` and `b` both on it.
fn face_of(b: &Brep, a: EdgeId, c: EdgeId) -> FaceId {
    b.faces()
        .find(|f| {
            let es: Vec<EdgeId> = f
                .loops()
                .flat_map(|l| l.uses())
                .map(|u| u.record().edge)
                .collect();
            es.contains(&a) && es.contains(&c)
        })
        .unwrap()
        .id()
}

/// The bound (mm) of edge `e`'s use on face `f`, zero where it records none.
fn use_bound(b: &Brep, f: FaceId, e: EdgeId) -> f64 {
    b.face(f)
        .unwrap()
        .loops()
        .flat_map(|l| l.uses())
        .find(|u| u.record().edge == e)
        .unwrap()
        .bound()
        .map_or(0.0, |r| r.acc.length().mm())
}

/// The hold of a block whose front face's use of the edge up from vertex 0 starts `by`
/// along the front from it, every curve and vertex point exact, the vertex raised to
/// `raise` (as the heal holds the stale trim when the record is opened), on `nurbs`'s
/// faces at the vertex; the vertex comes back at the zone, the use's bound within it, and
/// the body checks clean.
fn stale_trim_with_no_end_off_is_written_again(nurbs: bool, by: f64, raise: f64, max_gap: f64) {
    let (pts, rings) = u_channel(2.0);
    let vacc = BTreeMap::from([(0, raise)]);
    let planar = polyhedron(&pts, &rings, &Pulls::new(), &vacc);
    let v = vertex(&planar, 0);
    let up = edge(&planar, 0, 8);
    let front = face_of(&planar, up, edge(&planar, 0, 1));
    let at: &[VertexId] = if nurbs { &[v] } else { &[] };
    let b = on_nurbs(&planar, at, Some((up, front, by)));
    assert!(use_bound(&b, front, up) > b.resolution().zone().mm());
    assert!(!clean(&check(&b)));

    let done = hold(&b, max_gap, OnItemFailure::Stop).unwrap();
    assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
    assert!(done.report.raised.is_empty(), "{:?}", done.report.raised);
    let healed = &done.body;
    let zone = healed.resolution().zone().mm();
    assert!(healed.vertex(v).unwrap().accuracy().is_none());
    let bound = use_bound(healed, front, up);
    assert!(bound <= zone, "{bound}");
    let after = check(healed);
    assert!(clean(&after), "{after:#?}");
}

/// The pin's `repair_bad_gaps_rebuilds_stale_uv_trim_on_failing_loop`: a box on planes
/// whose one trim starts 0.5 mm off its vertex in uv, all curves and vertices exact, healed
/// with `max_gap` 0.2. The pin's pass 4c rebuilds the trim (kept, one trim rebuilt, nothing
/// refused); the trim's own miss is not held to `max_gap` there. scx holds the stale trim
/// by the vertex's raised reach when the record is opened, so the vertex is wide; the hold
/// writes the use again from its edge's line (exact on the plane) with no end to snap
/// (PF2496), where it refused `NoEndOff` before.
#[test]
fn a_stale_trim_at_a_wide_vertex_on_a_plane_is_written_again_with_no_end_off() {
    stale_trim_with_no_end_off_is_written_again(false, 0.5, 0.5 * (1.0 + 1e-9), 0.2);
}

/// The same on the vertex's faces' NURBS forms: the pin's pass 4c fits the trim again on a
/// face that is not a plane; the draft's writer writes a certified fit (PF2496).
#[test]
fn a_stale_trim_at_a_wide_vertex_on_a_nurbs_face_is_written_again_with_no_end_off() {
    stale_trim_with_no_end_off_is_written_again(true, 0.3, 0.3 * (1.0 + 1e-9), 0.5);
}

/// A snapped vertex whose stale trim lies on a NURBS face that no snapped edge bounds: the
/// block's end pulled 0.35 mm along the bottom front edge, and the left face's use of the
/// edge up from the vertex starting 0.3 mm off it along the face. That face is written
/// again with the snapped edge's faces (PF2496 item 4), where the snap was refused
/// `VertexFinish` before: the vertex needs only the zone and the body checks clean.
#[test]
fn a_stale_trim_on_a_face_no_snapped_edge_bounds_is_written_again() {
    let (pts, rings) = u_channel(2.0);
    let mut pulls = Pulls::new();
    pulls.insert(((0, 1), 0), Point3::new(0.35, 0.0, 0.0));
    let vacc = BTreeMap::from([(0, gap(&pts, &pulls, 0))]);
    let planar = polyhedron(&pts, &rings, &pulls, &vacc);
    let v = vertex(&planar, 0);
    let up = edge(&planar, 0, 8);
    let left = face_of(&planar, up, edge(&planar, 0, 7));
    // The left face's u runs from point 7 to point 0, so the trim's start is moved back
    // along it, into the face.
    let b = on_nurbs(&planar, &[v], Some((up, left, -0.3)));
    assert!(use_bound(&b, left, up) > b.resolution().zone().mm());

    let done = hold(&b, 0.5, OnItemFailure::Stop).unwrap();
    assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
    let healed = &done.body;
    let zone = healed.resolution().zone().mm();
    assert!(healed.vertex(v).unwrap().accuracy().is_none());
    assert!(worst_end(healed, v) <= zone);
    let bound = use_bound(healed, left, up);
    assert!(bound <= zone, "{bound}");
    let after = check(healed);
    assert!(clean(&after), "{after:#?}");
}

/// A vertex that still needs twice the ratio limit once its ends are snapped (coord test
/// gaps, #25631 PF2161): the bottom front edge's end pulled 0.3 mm along itself, and the
/// edge up from the vertex pulled 0.6 mm sideways off the front face, past `max_gap` 0.5.
/// The edge pass refuses that edge too far (the pin's `ExceedsMaxGap`), so the snap leaves
/// it; the other end is snapped, but the refused end still needs the vertex's reach, and
/// the vertex is refused on the limit (the pin's vertex `ExceedsRatioLimit` after its pass
/// 4b), not kept.
#[test]
fn a_vertex_still_wide_once_its_ends_are_snapped_is_refused_on_the_limit() {
    let (pts, rings) = u_channel(2.0);
    let mut pulls = Pulls::new();
    pulls.insert(((0, 1), 0), Point3::new(0.3, 0.0, 0.0));
    pulls.insert(((0, 8), 0), Point3::new(0.0, -0.6, 0.0));
    let vacc = BTreeMap::from([(0, gap(&pts, &pulls, 0))]);
    let b = polyhedron(&pts, &rings, &pulls, &vacc);
    let v = vertex(&b, 0);
    let up = edge(&b, 0, 8);

    let done = hold(&b, 0.5, OnItemFailure::Skip).unwrap();
    let causes: Vec<&HoldCause> = done.report.skipped.iter().map(|s| &s.cause).collect();
    assert!(
        causes
            .iter()
            .any(|c| matches!(c, HoldCause::TooFar { edge, .. } if *edge == up)),
        "{causes:?}"
    );
    let need = causes
        .iter()
        .find_map(|c| match c {
            HoldCause::VertexLimit {
                vertex,
                need,
                limit,
            } if *vertex == v => Some((*need, *limit)),
            _ => None,
        })
        .unwrap_or_else(|| panic!("{causes:?}"));
    assert!(need.0.mm() >= need.1.mm(), "{need:?}");
    // Nothing at the vertex is kept: its ends and reach are the input's.
    assert!(worst_end(&done.body, v) > 0.5);
    assert!(done.body.vertex(v).unwrap().accuracy().is_some());
}

/// A snapped edge whose new line grows past its reach and whose tube then reaches the slot's
/// far wall (coord test gaps, #25631 PF2161): in the 0.004 mm slot, the top edge along the
/// slot wall has its end at the slot's back corner pulled 0.02 mm down off the top face and
/// its end at the slot's front pulled 0.0039 mm across the slot, off the wall face. The edge
/// pass leaves it to the snaps (its miss is the back end's gap, PF2476). Snapped at the back
/// corner, the line from there to the front end is off the wall face by 0.0039, its reach
/// grows to that and its tube reaches the far wall 0.004 away: refused `NotClear` (the pin's
/// `verify_edge_clearance`, `TubeReachesOtherTopology`), not kept.
#[test]
fn a_snapped_edge_whose_grown_tube_reaches_the_slot_wall_is_refused_not_clear() {
    let (pts, rings) = u_channel(0.004);
    let mut pulls = Pulls::new();
    pulls.insert(((13, 14), 14), Point3::new(5.0, 10.0, 9.98));
    pulls.insert(((13, 14), 13), Point3::new(5.0039, 2.0, 10.0));
    let vacc = BTreeMap::from([(13, gap(&pts, &pulls, 13)), (14, gap(&pts, &pulls, 14))]);
    let b = polyhedron(&pts, &rings, &pulls, &vacc);
    let top = edge(&b, 13, 14);

    let done = hold(&b, 0.2, OnItemFailure::Skip).unwrap();
    let causes: Vec<&HoldCause> = done.report.skipped.iter().map(|s| &s.cause).collect();
    assert!(
        causes
            .iter()
            .any(|c| matches!(c, HoldCause::NotClear { edge, .. } if *edge == top)),
        "{causes:?}"
    );
    // Snapped at the front instead, the line still misses the top face by 0.02, past the
    // ratio limit; and the edge left to the snaps keeps its own refusal: both `Limit`.
    let limits = causes
        .iter()
        .filter(|c| matches!(c, HoldCause::Limit { edge, .. } if *edge == top))
        .count();
    assert_eq!(limits, 2, "{causes:?}");
    // Nothing is kept at the slot's back corner: the edge's ends are the input's.
    assert!(worst_end(&done.body, vertex(&b, 14)) > 0.01);
}
