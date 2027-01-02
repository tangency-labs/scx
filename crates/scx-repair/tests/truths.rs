// Written for solidcorex. Apache-2.0.
//! The heal's truths (research 75 §7 RP4, §8.2): the pin's ops heal tests
//! (`solidcore-ops/tests/heal.rs`, all but the check-limit one, Q7) as scx truths, and one
//! defect of each kind at `10 acc`, `acc` and `acc / 10`, on constructed bodies whose healed
//! forms are closed forms. Each heal is held to §8.2's truth: the check passes, no accuracy
//! grew, the volume moved by at most the area times the largest bound, and the counts are
//! the closed form's.
//!
//! The pin states a tolerance per entity that may exceed the entity (a 3e-4 edge at 1e-3);
//! a draft refuses that here, so a short edge is recorded below its length (0.9 of it) and
//! its vertices at twice it, as RP1's hair step is. The pin's body tolerance is the
//! document's resolution. Where a pin test asserts its own heal's machinery (a refusal of a
//! rounding off a tolerance-0 vertex, a cancel token's polls, a NaN tolerance), the truth
//! here is the scx answer to the same question, and each says how it differs.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_check::{Finding, Findings, Scope, Undecided};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_repair::{HealCause, Item, OnItemFailure, RepairCause, RepairError, heal, items};
use scx_surface::{Plane, Surface, pcurve_of};

// ---------------------------------------------------------------------------------------
// A body builder: planar faces through rings of vertices; each edge a line unless drawn
// otherwise, and a second edge between two vertices (a sliver's other side) where asked.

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

fn domain(c: &Curve) -> Extent1d {
    match c {
        Curve::Nurbs(n) => n.domain(),
        _ => Extent1d::new(0.0, 1.0).unwrap(),
    }
}

type Key = (usize, usize);

fn key(a: usize, b: usize) -> Key {
    (a.min(b), a.max(b))
}

/// A body to build: points, rings (counter-clockwise seen from outside) and accuracies.
#[derive(Clone)]
struct Spec {
    pts: Vec<Point3>,
    rings: Vec<Vec<usize>>,
    /// The document's resolution.
    res: f64,
    vertices: BTreeMap<usize, f64>,
    edges: BTreeMap<Key, f64>,
    /// Curves other than the line, each from its key's lower vertex to its higher.
    curves: BTreeMap<Key, Curve>,
    /// A second edge between a key's vertices, from the lower to the higher, with its
    /// accuracy; used by the ring steps in `twin_steps`.
    twins: BTreeMap<Key, (Curve, Option<f64>)>,
    /// `(ring, k)`: the step from `ring[k]` to the next runs along the twin.
    twin_steps: BTreeSet<(usize, usize)>,
    /// A ring's plane (origin, outward normal, x hint) where its points do not give one: a
    /// two-edge face, or a face whose vertex stands off it.
    normals: BTreeMap<usize, (Point3, Vec3, Vec3)>,
    /// A ring's inner loop (clockwise seen from outside), on the ring's plane.
    holes: BTreeMap<usize, Vec<usize>>,
    /// `(ring, k)`: the use of the step from `ring[k]` to the next has a line pcurve that
    /// ends this many millimetres short of its edge's end, its start unmoved.
    short_uses: BTreeMap<(usize, usize), f64>,
}

impl Spec {
    fn new(pts: Vec<Point3>, rings: Vec<Vec<usize>>) -> Self {
        Self {
            pts,
            rings,
            res: Resolution::DEFAULT.zone().mm(),
            vertices: BTreeMap::new(),
            edges: BTreeMap::new(),
            curves: BTreeMap::new(),
            twins: BTreeMap::new(),
            twin_steps: BTreeSet::new(),
            normals: BTreeMap::new(),
            holes: BTreeMap::new(),
            short_uses: BTreeMap::new(),
        }
    }

    /// Every edge `a`-`b` of the rings.
    fn all_keys(&self) -> BTreeSet<Key> {
        let mut out = BTreeSet::new();
        for ring in self.rings.iter().chain(self.holes.values()) {
            for k in 0..ring.len() {
                out.insert(key(ring[k], ring[(k + 1) % ring.len()]));
            }
        }
        out
    }

    /// Records `acc` on each vertex in `vs`, and `edge` on every edge at one of them.
    fn widen(&mut self, vs: &[usize], acc: f64, edge: f64) {
        for &v in vs {
            self.vertices.insert(v, acc);
        }
        for k in self.all_keys() {
            if vs.contains(&k.0) || vs.contains(&k.1) {
                self.edges.insert(k, edge);
            }
        }
    }

    fn doc(&self) -> Document {
        Document::with_resolution(Resolution::new(Length::from_mm(self.res)).unwrap())
    }

    fn build(&self) -> Brep {
        let doc = self.doc();
        let mut d = Draft::new();
        let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let solid = d.add_region(true).unwrap();
        let inner = d.add_shell(ShellRecord::new(solid)).unwrap();
        let vs: Vec<VertexId> = self
            .pts
            .iter()
            .enumerate()
            .map(|(i, &p)| {
                let mut rec = VertexRecord::new(p);
                rec.accuracy = self.vertices.get(&i).copied().and_then(recorded);
                d.add_vertex(rec).unwrap()
            })
            .collect();
        let add = |d: &mut Draft, k: Key, curve: Curve, acc: Option<f64>| {
            let mut g = EdgeGeom::new(
                EdgeShape::Curve {
                    curve: curve.clone(),
                    interval: domain(&curve),
                },
                [vs[k.0], vs[k.1]],
            );
            g.accuracy = acc.and_then(recorded);
            (d.add_edge(g).unwrap(), curve, acc)
        };
        let mut edges: BTreeMap<Key, (EdgeId, Curve, Option<f64>)> = BTreeMap::new();
        let mut twins: BTreeMap<Key, (EdgeId, Curve, Option<f64>)> = BTreeMap::new();
        for (r, ring) in self.rings.iter().enumerate() {
            for k in 0..ring.len() {
                let kk = key(ring[k], ring[(k + 1) % ring.len()]);
                let map = if self.twin_steps.contains(&(r, k)) {
                    &mut twins
                } else {
                    &mut edges
                };
                if let Entry::Vacant(slot) = map.entry(kk) {
                    let (c, acc) = if self.twin_steps.contains(&(r, k)) {
                        self.twins[&kk].clone()
                    } else {
                        let (p, q) = (self.pts[kk.0], self.pts[kk.1]);
                        let c = self
                            .curves
                            .get(&kk)
                            .cloned()
                            .unwrap_or_else(|| Curve::Line(Line::new(p, q - p).unwrap()));
                        (c, self.edges.get(&kk).copied())
                    };
                    slot.insert(add(&mut d, kk, c, acc));
                }
            }
        }
        for hole in self.holes.values() {
            for k in 0..hole.len() {
                let kk = key(hole[k], hole[(k + 1) % hole.len()]);
                if let Entry::Vacant(slot) = edges.entry(kk) {
                    let (p, q) = (self.pts[kk.0], self.pts[kk.1]);
                    let c = Curve::Line(Line::new(p, q - p).unwrap());
                    slot.insert(add(&mut d, kk, c, self.edges.get(&kk).copied()));
                }
            }
        }
        for (r, ring) in self.rings.iter().enumerate() {
            let rp: Vec<Point3> = ring.iter().map(|&i| self.pts[i]).collect();
            let frame = match self.normals.get(&r) {
                Some(&(o, n, hint)) => Frame::new(o, n, hint).unwrap(),
                None => Frame::new(rp[0], newell(&rp), rp[1] - rp[0]).unwrap(),
            };
            let surface = Surface::Plane(Plane::new(frame));
            let mut loops = Vec::new();
            for (h, ring) in std::iter::once(ring).chain(self.holes.get(&r)).enumerate() {
                let mut uses = Vec::new();
                for k in 0..ring.len() {
                    let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
                    let kk = key(a, b);
                    let (id, curve, acc) = if h == 0 && self.twin_steps.contains(&(r, k)) {
                        &twins[&kk]
                    } else {
                        &edges[&kk]
                    };
                    let sense = if a < b {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    let over = domain(curve);
                    let mut c2 = pcurve_of(curve, &surface, over, doc.resolution()).unwrap();
                    if let Some(&short) = self.short_uses.get(&(r, k)).filter(|_| h == 0) {
                        let Curve2::Line(l) = &c2 else {
                            panic!("a line's pcurve on a plane is a line: {c2:?}")
                        };
                        let (start, end) = (l.point(over.min()), l.point(over.max()));
                        let along = end - start;
                        let to = end - along * (short / along.length());
                        let line = Line2::through(start, to).unwrap();
                        // the same parameters as the edge: t = 0 at its start, 1 at its end
                        assert_eq!((over.min(), over.max()), (0.0, 1.0));
                        c2 = Curve2::Line(line);
                    }
                    let mut u = EdgeUse::new(
                        *id,
                        sense,
                        UseGeom::Pcurve {
                            curve: c2,
                            interval: over,
                        },
                    );
                    u.bound = acc.and_then(recorded);
                    uses.push(u);
                }
                loops.push(LoopRecord::new(uses));
            }
            d.add_face(FaceRecord::new(surface, [outer, inner], loops))
                .unwrap();
        }
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }
}

// ---------------------------------------------------------------------------------------
// Running and measuring.

fn cx_run<T>(b: &Brep, budget: u64, stop: &Stop, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_budget(budget);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    f(&mut cx)
}

fn run_heal(b: &Brep, mode: OnItemFailure, budget: u64) -> Result<Done<HealCause>, RepairError> {
    cx_run(b, budget, &Stop::new(), |cx| heal(b, mode, cx))
}

fn healed(b: &Brep) -> Done<HealCause> {
    let done = run_heal(b, OnItemFailure::Stop, u64::MAX).unwrap();
    assert!(done.report.is_clean(), "{:?}", done.report.skipped);
    done
}

fn refused(b: &Brep) -> HealCause {
    match run_heal(b, OnItemFailure::Stop, u64::MAX) {
        Err(RepairError::Cause(RepairCause::Heal(c))) => c,
        other => panic!("{other:?}"),
    }
}

fn check(b: &Brep) -> Findings {
    cx_run(b, u64::MAX, &Stop::new(), |cx| {
        scx_check::check(b, cx, Scope::Import).unwrap()
    })
}

fn clean(b: &Brep) {
    let f = check(b);
    assert!(f.is_clean(), "{:?} {:?}", f.list, f.undecided);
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

/// The largest recorded accuracy or use bound of `b`, at least the zone.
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

/// Every vertex and edge of `after` has at most the accuracy it had in `before`: the heal
/// keeps each, except that it tightens one at or past the ratio limit (1000 zones: these
/// bodies' `3e-6` and `2e-6` at the resolution `1e-9`) to what its geometry needs, as the
/// pin's heal does last (`tighten_wide_tolerances`, #25309).
fn no_accuracy_grew(before: &Brep, after: &Brep) {
    let zone = before.resolution().zone().mm();
    let mm = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm().max(zone));
    for v in after.vertices() {
        let was = before.vertex(v.id()).unwrap();
        assert!(mm(v.accuracy()) <= mm(was.accuracy()), "{}", v.id());
    }
    for e in after.edges() {
        let was = before.edge(e.id()).unwrap();
        assert!(mm(e.accuracy()) <= mm(was.accuracy()), "{}", e.id());
    }
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.vertices().len(), b.edges().len(), b.faces().len())
}

/// §8.2's truth for a heal of `b` to `h`: the counts, the check clean, no accuracy grown,
/// the volume within the area times the largest bound of the truth and of the input's,
/// nothing left to heal.
fn healed_to(b: &Brep, h: &Brep, n: (usize, usize, usize), truth: f64) {
    assert_eq!(counts(h), n);
    clean(h);
    no_accuracy_grew(b, h);
    let bound = area(b) * largest_bound(b);
    let (v0, v1) = (volume(b), volume(h));
    assert!((v1 - truth).abs() <= bound, "{v1} {truth} {bound}");
    assert!((v1 - v0).abs() <= bound, "{v0} {v1} {bound}");
    assert!(items(h).is_empty());
}

/// The heal of `b` gives it back: no item, and no point or curve changed (an accuracy at
/// or past the ratio limit may be tightened, [`no_accuracy_grew`]).
fn given_back(b: &Brep) -> Done<HealCause> {
    assert!(items(b).is_empty(), "{:?}", items(b));
    let done = healed(b);
    only_tightened(b, &done.body);
    done
}

/// `h` is `b` with no point or curve changed and no accuracy grown.
fn only_tightened(b: &Brep, h: &Brep) {
    assert_eq!(counts(h), counts(b));
    no_accuracy_grew(b, h);
    for v in b.vertices() {
        assert_eq!(h.vertex(v.id()).unwrap().point(), v.point());
    }
    for e in b.edges() {
        assert_eq!(h.edge(e.id()).unwrap().shape(), e.shape());
    }
}

/// (squeezed edges, re-ended edges, collapsed faces) of a heal.
fn tally(done: &Done<HealCause>) -> (usize, usize, usize) {
    (
        done.changes.edges.removed.len(),
        done.changes.edges.replaced.len(),
        done.changes.faces.removed.len(),
    )
}

// ---------------------------------------------------------------------------------------
// The pin's recipes.

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// A 10 mm box whose top steps up by `step` along `y = 5` (the pin's `hair_step_box`).
/// Vertices 6 to 9 are the riser's corners, recorded at twice the step, and every edge at
/// them at 0.9 of it (below the riser's ends, above the half step its faces move by).
fn hair_step(step: f64) -> Spec {
    let h = 10.0 + step;
    let pts = vec![
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 10.0, 0.0),
        p(0.0, 10.0, 0.0),
        p(0.0, 0.0, 10.0),
        p(10.0, 0.0, 10.0),
        p(10.0, 5.0, 10.0),
        p(0.0, 5.0, 10.0),
        p(0.0, 5.0, h),
        p(10.0, 5.0, h),
        p(10.0, 10.0, h),
        p(0.0, 10.0, h),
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
    let mut s = Spec::new(pts, rings);
    s.widen(&[6, 7, 8, 9], 2.0 * step, 0.9 * step);
    s
}

/// The hair step's volume: the box and the step's slab.
fn hair_step_volume(step: f64) -> f64 {
    1000.0 + 50.0 * step
}

/// [`hair_step`] ending at the right face in a 45° triangular cap (the pin's
/// `hair_step_box_with_cap`): corners 9, 12 and 13 cut the corner where the riser, the back
/// top and the right face would meet, each `d = step / 2` from it along one side.
fn hair_step_with_cap(step: f64) -> Spec {
    let h = 10.0 + step;
    let d = step / 2.0;
    let pts = vec![
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 10.0, 0.0),
        p(0.0, 10.0, 0.0),
        p(0.0, 0.0, 10.0),
        p(10.0, 0.0, 10.0),
        p(10.0, 5.0, 10.0),
        p(0.0, 5.0, 10.0),
        p(0.0, 5.0, h),
        p(10.0 - d, 5.0, h),
        p(10.0, 10.0, h),
        p(0.0, 10.0, h),
        p(10.0, 5.0 + d, h),
        p(10.0, 5.0, h - d),
    ];
    let rings = vec![
        vec![0, 3, 2, 1],
        vec![4, 5, 6, 7],
        vec![7, 6, 13, 9, 8],
        vec![8, 9, 12, 10, 11],
        vec![0, 1, 5, 4],
        vec![2, 3, 11, 10],
        vec![1, 2, 10, 12, 13, 6, 5],
        vec![0, 4, 7, 8, 11, 3],
        vec![9, 13, 12],
    ];
    let mut s = Spec::new(pts, rings);
    s.widen(&[6, 7, 8, 9, 12, 13], 2.0 * step, 0.9 * step);
    // The cap's sides and the riser's right end, shorter than the step: below their lengths.
    for k in [(6, 13), (9, 13), (9, 12), (12, 13)] {
        s.edges.insert(k, 0.45 * step);
    }
    s
}

/// `s` with vertex `v` moved by `by`, its edges' curves and its faces' planes left where
/// they were: a gap of `|by|` the vertex's and its edges' accuracy `acc` covers (the pin's
/// `with_vertex_gap`).
fn with_vertex_gap(mut s: Spec, v: usize, by: Vec3, acc: f64) -> Spec {
    let at = s.pts[v];
    for (r, ring) in s.rings.iter().enumerate() {
        if ring.contains(&v) && !s.normals.contains_key(&r) {
            let rp: Vec<Point3> = ring.iter().map(|&i| s.pts[i]).collect();
            s.normals.insert(r, (rp[0], newell(&rp), rp[1] - rp[0]));
        }
    }
    for k in s.all_keys() {
        if k.0 == v || k.1 == v {
            let (a, b) = (s.pts[k.0], s.pts[k.1]);
            s.curves
                .entry(k)
                .or_insert_with(|| Curve::Line(Line::new(a, b - a).unwrap()));
            s.edges.insert(k, acc);
        }
    }
    s.pts[v] = at + by;
    s.vertices.insert(v, acc);
    s
}

/// A 10 mm cube.
fn cube() -> Spec {
    let pts = vec![
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 10.0, 0.0),
        p(0.0, 10.0, 0.0),
        p(0.0, 0.0, 10.0),
        p(10.0, 0.0, 10.0),
        p(10.0, 10.0, 10.0),
        p(0.0, 10.0, 10.0),
    ];
    let rings = vec![
        vec![0, 3, 2, 1],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    Spec::new(pts, rings)
}

fn cubic(knots: Vec<f64>, pts: Vec<Point3>) -> Curve {
    let pts = pts.iter().map(|x| [x.x, x.y, x.z]).collect();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, None).unwrap(),
    ))
}

/// [`cube`] whose bottom front edge (vertex 0 to 1) is a cubic of three Bezier pieces along
/// it (interior knots of multiplicity 3), the middle piece's control points `dt` apart in
/// the line's parameter: `30 dt` mm across (the pin's `box_with_a_short_spline_span`).
fn spline_span_box(dt: f64, res: f64, acc: f64) -> Spec {
    let mut s = cube();
    let (a, b) = (s.pts[0], s.pts[1]);
    let at = |t: f64| a + (b - a) * t;
    let pts = vec![
        a,
        at(1.0 / 6.0),
        at(2.0 / 6.0),
        at(0.5),
        at(0.5 + dt),
        at(0.5 + 2.0 * dt),
        at(0.5 + 3.0 * dt),
        at(4.0 / 6.0),
        at(5.0 / 6.0),
        b,
    ];
    let knots = vec![0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 3., 3., 3., 3.];
    s.curves.insert((0, 1), cubic(knots, pts));
    s.res = res;
    let all: Vec<usize> = (0..8).collect();
    s.widen(&all, acc, acc);
    s
}

/// [`cube`] whose bottom front edge has five Bezier pieces, the second and the fourth each
/// `30 dt` mm across, the pieces' parameter lengths their shares of the line (the pin's
/// `box_with_two_short_spline_spans`).
fn two_spans_box(dt: f64, res: f64, acc: f64) -> Spec {
    let mut s = cube();
    let (a, b) = (s.pts[0], s.pts[1]);
    let at = |t: f64| a + (b - a) * t;
    let short = |t: f64| [at(t + dt), at(t + 2.0 * dt), at(t + 3.0 * dt)];
    let mut pts = vec![a, at(0.1), at(0.2), at(0.3)];
    pts.extend(short(0.3));
    let t = 0.3 + 3.0 * dt;
    pts.extend([
        at(t + (0.6 - t) / 3.0),
        at(t + 2.0 * (0.6 - t) / 3.0),
        at(0.6),
    ]);
    pts.extend(short(0.6));
    let t = 0.6 + 3.0 * dt;
    pts.extend([at(t + (1.0 - t) / 3.0), at(t + 2.0 * (1.0 - t) / 3.0), b]);
    let (s1, s2) = (0.3 + 3.0 * dt, 0.6 + 3.0 * dt);
    let knots = vec![
        0.0, 0.0, 0.0, 0.0, 0.3, 0.3, 0.3, s1, s1, s1, 0.6, 0.6, 0.6, s2, s2, s2, 1.0, 1.0, 1.0,
        1.0,
    ];
    s.curves.insert((0, 1), cubic(knots, pts));
    s.res = res;
    let all: Vec<usize> = (0..8).collect();
    s.widen(&all, acc, acc);
    s
}

fn nurbs_of(b: &Brep, e: EdgeId) -> Arc<NurbsCurve<3>> {
    match b.edge(e).unwrap().shape() {
        EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } => Arc::clone(n),
        other => panic!("{other:?}"),
    }
}

fn spline_edge(b: &Brep) -> EdgeId {
    b.edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                }
            )
        })
        .unwrap()
        .id()
}

/// A prism over an outline at `z = 0` and `z = 50` (corners 0 to 7 and 8 to 15).
fn prism(outline: [[f64; 2]; 8], res: f64, acc: f64) -> Spec {
    let pts: Vec<Point3> = [0.0, 50.0]
        .iter()
        .flat_map(|&z| outline.iter().map(move |&[x, y]| p(x, y, z)))
        .collect();
    let mut rings = vec![
        vec![0, 7, 6, 5, 4, 3, 2, 1],
        vec![8, 9, 10, 11, 12, 13, 14, 15],
    ];
    rings.extend((0..8).map(|i| vec![i, (i + 1) % 8, (i + 1) % 8 + 8, i + 8]));
    let mut s = Spec::new(pts, rings);
    s.res = res;
    let all: Vec<usize> = (0..16).collect();
    s.widen(&all, acc, acc);
    s
}

/// A 50 mm block with a notch `depth` deep and 10 wide across its front face (the pin's
/// `notched_block`).
fn notched_block(depth: f64, res: f64, acc: f64) -> Spec {
    prism(
        [
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, depth],
            [30.0, depth],
            [30.0, 0.0],
            [50.0, 0.0],
            [50.0, 50.0],
            [0.0, 50.0],
        ],
        res,
        acc,
    )
}

/// A U 50 wide and 20 high, 50 deep, on a base `base` thick (the pin's `thin_based_u`).
fn thin_based_u(base: f64, res: f64, acc: f64) -> Spec {
    prism(
        [
            [0.0, 0.0],
            [50.0, 0.0],
            [50.0, 20.0],
            [45.0, 20.0],
            [45.0, base],
            [5.0, base],
            [5.0, 20.0],
            [0.0, 20.0],
        ],
        res,
        acc,
    )
}

/// A box `10 x 10 x 5` whose top front edge is split at `x = 4` and `x = 6` (vertices 8 and
/// 9): the middle a line (the chord, at `chord`), with a quadratic from 8 to 9 bowed `bow`
/// into the top face at its middle (at `arc`). The face between them is a sliver on the top
/// plane. RP3's D prism with the pin's bowed side (a quadratic whose middle control point
/// is `2 bow` off the chord).
fn bowed_sliver(bow: f64, chord: f64, arc: f64, res: f64) -> Spec {
    let (a, h) = (10.0, 5.0);
    let pts = vec![
        p(0.0, 0.0, 0.0),
        p(a, 0.0, 0.0),
        p(a, a, 0.0),
        p(0.0, a, 0.0),
        p(0.0, 0.0, h),
        p(a, 0.0, h),
        p(a, a, h),
        p(0.0, a, h),
        p(4.0, 0.0, h),
        p(6.0, 0.0, h),
    ];
    let rings = vec![
        vec![0, 3, 2, 1],
        vec![4, 8, 9, 5, 6, 7],
        vec![8, 9],
        vec![0, 1, 5, 9, 8, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    let mut s = Spec::new(pts, rings);
    s.res = res;
    let mid = p(5.0, 2.0 * bow, h);
    let q = Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            vec![[4.0, 0.0, h], [mid.x, mid.y, mid.z], [6.0, 0.0, h]],
            None,
        )
        .unwrap(),
    ));
    s.twins.insert((8, 9), (q, Some(arc)));
    s.twin_steps.insert((1, 1));
    s.twin_steps.insert((2, 1));
    s.edges.insert((8, 9), chord);
    s.normals.insert(
        2,
        (
            p(4.0, 0.0, h),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        ),
    );
    s
}

/// A roof over a square base `10 x 10` whose ridge, `delta` long at height 5, runs along
/// `y = 5` (vertices 4 and 5), recorded at `acc` with the edges at them (the ridge below its
/// length).
fn hip_roof(delta: f64, acc: f64, res: f64) -> Spec {
    let pts = vec![
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 10.0, 0.0),
        p(0.0, 10.0, 0.0),
        p(5.0 - delta / 2.0, 5.0, 5.0),
        p(5.0 + delta / 2.0, 5.0, 5.0),
    ];
    let rings = vec![
        vec![0, 3, 2, 1],
        vec![0, 1, 5, 4],
        vec![2, 3, 4, 5],
        vec![3, 0, 4],
        vec![1, 2, 5],
    ];
    let mut s = Spec::new(pts, rings);
    s.res = res;
    s.widen(&[4, 5], acc, acc);
    s.edges.insert((4, 5), acc.min(0.9 * delta));
    s
}

// ---------------------------------------------------------------------------------------
// The pin's tests, as truths.

const STEP: f64 = 3e-4;

/// Pin `a_hair_step_heals_to_one_edge_between_its_two_tops`: the riser's two ends squeezed,
/// the eight edges at them re-ended, the riser collapsed. Its low variant (vertices below
/// the step) is refused in the pin, "off a face"; here those vertices are not within
/// coincidence of each other, so the riser's ends are edges, not clusters, and the body is
/// valid and given back.
#[test]
fn a_hair_step_heals_to_one_edge_between_its_two_tops() {
    let b = hair_step(STEP).build();
    assert_eq!(counts(&b), (12, 18, 8));
    let its = items(&b);
    assert_eq!(its.len(), 2);
    assert!(its.iter().all(|i| matches!(i, Item::Cluster(_))));
    let done = healed(&b);
    healed_to(&b, &done.body, (10, 15, 7), hair_step_volume(STEP));
    // Squeezed 2 and the riser's gone side merged (3 edges); the four neighbours and the
    // riser's kept side re-ended (8 uses); the riser collapsed.
    assert_eq!(
        done.changes.edges.removed.len() + done.changes.edges.merged.len(),
        3
    );
    assert_eq!(done.changes.faces.removed.len(), 1);
    assert_eq!(done.changes.edges.replaced.len(), 5);

    let mut low = hair_step(STEP);
    low.widen(&[6, 7, 8, 9], 1e-5, 0.9 * STEP);
    let b = low.build();
    clean(&b);
    given_back(&b);
}

/// Pin `heal_tolerance_defects_keeps_good_squeezes_when_another_edge_is_refused` (#26135),
/// first half: the left riser's lower end recorded at `1e-5`. The pin refuses that riser's
/// squeeze (a proof its re-ending does not find) and keeps the right one. Here the cluster is
/// the riser's two ends, held to the survivor's reach (`2 step`), which the tight end lies
/// within: both risers heal, to the same closed form as the plain hair step. That an item
/// refused leaves the others done is `OnItemFailure::Skip` (tests/heal.rs).
#[test]
fn a_riser_with_one_tight_end_heals_with_the_other() {
    let mut s = hair_step(STEP);
    s.vertices.insert(7, 1e-5);
    let b = s.build();
    let its = items(&b);
    assert_eq!(its.len(), 2);
    assert!(its.iter().all(|i| matches!(i, Item::Cluster(_))));
    let done = healed(&b);
    healed_to(&b, &done.body, (10, 15, 7), hair_step_volume(STEP));
    assert_eq!(tally(&done), (2, 5, 1));
}

/// The hair step of `step` with a blind pocket through its left face, inside the step's
/// slab (the pin's second half of the #26135 test): the pocket's corners and edges at
/// `1e-5`, the riser's corners at `2 step`, their edges at `0.9 step`. The pocket's top lies
/// within the reach of the back top's left edge, so the full check finds the edges overlapping
/// before any heal. The top and the pocket's two level faces stand 2e-4 and 3.5e-4 apart, on planes that record
/// nothing: they do not cross (PF10945).
fn pocket_step(step: f64) -> Spec {
    let mut s = hair_step(step);
    for q in [
        p(0.0, 5.5, 10.00045),
        p(0.0, 5.5, 10.00060),
        p(0.0, 7.5, 10.00060),
        p(0.0, 7.5, 10.00045),
        p(5.0, 5.5, 10.00045),
        p(5.0, 5.5, 10.00060),
        p(5.0, 7.5, 10.00060),
        p(5.0, 7.5, 10.00045),
    ] {
        s.pts.push(q);
    }
    for r in [
        vec![16, 17, 18, 19],
        vec![12, 13, 17, 16],
        vec![13, 14, 18, 17],
        vec![14, 15, 19, 18],
        vec![15, 12, 16, 19],
    ] {
        s.rings.push(r);
    }
    s.holes.insert(7, vec![15, 14, 13, 12]);
    for v in 12..20 {
        s.vertices.insert(v, 1e-5);
    }
    for k in s.all_keys() {
        if k.0 >= 12 {
            s.edges.insert(k, 1e-5);
        }
    }
    s
}

/// A full-check finding by its kind and entities, without its measures.
fn finding_key(f: &Finding) -> String {
    match f {
        Finding::FacesCross { a, b, .. } => format!("FacesCross {a} {b}"),
        Finding::EdgesOverlap { face, a, b, .. } => format!("EdgesOverlap {face} {a} {b}"),
        other => format!("{other:?}"),
    }
}

/// Pin `heal_tolerance_defects_keeps_good_squeezes_when_another_edge_is_refused` (#26135),
/// second half: the left riser's squeeze re-ends the back top's left edge through the
/// pocket's opening. The pin makes the edit, finds a new failure in its local check and
/// rolls the edit back (`try_certified_edit`). scx certifies each item before any edit and
/// runs no check of its own (ops don't self-check, 12-08); the truth held here is the
/// full check's: both risers heal, and every finding after the heal is one the body had
/// before (the pocket within the edge's reach), by kind and entities. The moved edge's
/// overlap is 0.15e-3 into the opening against 0.2e-3 clear of it before, both within its
/// reach (`0.72e-3`).
///
/// The left riser's ends are one at half its height, 10.0004, so the back top's left edge climbs from there at
/// `y = 5` to 10.0008 at `y = 10` and is at 10.0006 at `y = 7.5`: on the opening's upper corner. The two loops
/// touch there, and the check says it cannot tell them apart.
#[test]
fn a_riser_beside_a_pocket_heals_with_no_new_full_finding() {
    let step = 8e-4;
    let b = pocket_step(step).build();
    assert_eq!(counts(&b), (20, 30, 13));
    let full = |b: &Brep| {
        cx_run(b, u64::MAX, &Stop::new(), |cx| {
            scx_check::check(b, cx, Scope::Full).unwrap()
        })
    };
    let before = full(&b);
    assert!(before.undecided.is_empty(), "{:?}", before.undecided);
    let was: BTreeSet<String> = before.list.iter().map(finding_key).collect();
    assert_eq!(was.len(), 4, "{was:?}");
    let done = healed(&b);
    let pocket = 5.0 * 2.0 * (10.0006 - 10.00045);
    healed_to(
        &b,
        &done.body,
        (18, 27, 12),
        hair_step_volume(step) - pocket,
    );
    assert_eq!(tally(&done), (2, 5, 1));
    let after = full(&done.body);
    let [Undecided::LoopContact { edges, .. }] = after.undecided[..] else {
        panic!("{:?}", after.undecided);
    };
    let [long, side] = edges.map(|e| {
        let ends = done.body.edge(e).unwrap().ends();
        ends.map(|v| done.body.vertex(v).unwrap().point())
    });
    let corner = p(0.0, 7.5, 10.0006);
    assert!(side.iter().any(|q| q.distance(corner) < 1e-12), "{side:?}");
    let way = (long[1] - long[0]).normalized().unwrap().as_vec();
    let off = (corner - long[0]).cross(way).length();
    assert!(off < 1e-12 && long[0].distance(long[1]) > 4.9, "{long:?}");
    let now: BTreeSet<String> = after.list.iter().map(finding_key).collect();
    assert!(now.is_subset(&was), "{now:?} {was:?}");
    // The two edges over the pocket's opening; the riser's two vertex pairs are healed.
    assert_eq!(now.len(), 2, "{now:?}");
}

/// Pin `standalone_collapse_short_edge_does_not_leave_unchecked_two_edge_face` (#26135): a
/// box `2e-4` thick, its four short edges each a cluster. The pin squeezes one, then refuses
/// the squeeze that leaves a side face of two edges (its local check, `CheckRegressed`).
/// Here each cluster's item collapses a side it leaves as two lines it rebuilt (the sliver
/// within the item), so three clusters heal; the fourth would collapse a side onto a face a
/// collapse already used, and is refused (`Sliver`). Under `Skip` the three are kept: the
/// volume is the box's, no accuracy grew, and the full check finds no failure the box did
/// not have, with nothing undecided (row PF2464). The two wide faces, now meeting at an edge,
/// are planes `2e-4` apart, closer than their reach (`1e-3`) as before any heal: one surface
/// to the check, read by its coincident rule as before, not a fold it cannot order. Their
/// unshared edges lie on each other's boundary, so they do not cross.
#[test]
fn a_box_thinner_than_its_reach_heals_three_corners_and_refuses_the_fourth() {
    let t = 2e-4;
    let mut s = cube();
    for q in &mut s.pts {
        q.x *= t / 10.0;
    }
    let all: Vec<usize> = (0..8).collect();
    s.widen(&all, 2.0 * t, 1e-3);
    for k in [(0, 1), (2, 3), (4, 5), (6, 7)] {
        s.edges.insert(k, 0.9 * t);
    }
    let b = s.build();
    assert_eq!(items(&b).len(), 4);
    assert!(matches!(refused(&b), HealCause::Sliver { .. }));
    let done = run_heal(&b, OnItemFailure::Skip, u64::MAX).unwrap();
    assert_eq!(done.report.skipped.len(), 1);
    assert_eq!(done.report.skipped[0].item, 3);
    assert_eq!(tally(&done), (3, 6, 2));
    let h = &done.body;
    assert_eq!(counts(h), (5, 7, 4));
    no_accuracy_grew(&b, h);
    let bound = area(&b) * largest_bound(&b);
    assert!((volume(h) - volume(&b)).abs() <= bound);
    let full = |b: &Brep| {
        cx_run(b, u64::MAX, &Stop::new(), |cx| {
            scx_check::check(b, cx, Scope::Full).unwrap()
        })
    };
    let before = full(&b);
    assert!(before.undecided.is_empty(), "{:?}", before.undecided);
    let was: BTreeSet<String> = before.list.iter().map(finding_key).collect();
    let after = full(h);
    let now: BTreeSet<String> = after.list.iter().map(finding_key).collect();
    assert!(now.is_subset(&was), "{now:?} {was:?}");
    // The two vertices the thickness apart, and the two sides left with three edges: their
    // long edges start at one vertex and end `t` apart, so each lies within the other's reach
    // all along, as the box's own long edges did (row PF6521).
    let of = |kind: &str| now.iter().filter(|k| k.starts_with(kind)).count();
    assert_eq!(
        (
            now.len(),
            of("EdgesOverlap"),
            of("VerticesWithinCoincidence")
        ),
        (3, 2, 1),
        "{now:?}"
    );
    assert!(after.undecided.is_empty(), "{:?}", after.undecided);
    // The truth the check reads: the wide faces are parallel planes the box's thickness
    // apart, within the reach of the edge they now share.
    let wide: Vec<_> = h
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Plane(p) if p.frame().z().as_vec().x.abs() == 1.0 => {
                Some(p.frame().origin().x)
            }
            _ => None,
        })
        .collect();
    assert_eq!(wide.len(), 2, "{wide:?}");
    assert!(((wide[0] - wide[1]).abs() - t).abs() <= 1e-15, "{wide:?}");
}

/// Pin `a_hair_step_heals_where_the_tolerance_covers_a_real_gap`: vertex 1 stands `2e-4`
/// off its edges' ends, covered by its accuracy and theirs (`1e-3`). The heal moves no
/// vertex it does not merge and keeps every accuracy: the gapped corner is where it was, at
/// its own. (The pin's second half is SMLib's healer, not ported.)
#[test]
fn a_hair_step_heals_where_the_accuracy_covers_a_real_gap() {
    let gap = 2e-4;
    let s = with_vertex_gap(hair_step(STEP), 1, Vec3::new(0.0, 0.0, gap), 1e-3);
    let b = s.build();
    // The gap is covered: the check finds the riser's ends and nothing else.
    let f = check(&b);
    assert_eq!(f.list.len(), 2, "{:?}", f.list);
    assert!(
        f.list
            .iter()
            .all(|x| matches!(x, Finding::VerticesWithinCoincidence { .. })),
        "{:?}",
        f.list
    );
    let done = healed(&b);
    let h = &done.body;
    assert_eq!(counts(h), (10, 15, 7));
    clean(h);
    no_accuracy_grew(&b, h);
    let corner = b
        .vertices()
        .find(|v| v.point() == p(10.0, 0.0, gap))
        .unwrap()
        .id();
    let v = h.vertex(corner).unwrap();
    assert_eq!(v.point(), p(10.0, 0.0, gap));
    assert_eq!(v.accuracy().map(|r| r.acc.length().mm()), Some(1e-3));
}

/// Pin `a_hair_step_with_a_triangular_cap_heals`: the cap's corners and the riser's right
/// end make one cluster of four vertices; its four short edges are squeezed, the cap, whose
/// every side is squeezed, goes with them, and the riser collapses. Healed, the hair step's
/// healed form. Also with the gapped corner.
#[test]
fn a_hair_step_with_a_triangular_cap_heals() {
    let b = hair_step_with_cap(STEP).build();
    assert_eq!(counts(&b), (14, 21, 9));
    let its = items(&b);
    assert_eq!(its.len(), 2, "{its:?}");
    let done = healed(&b);
    // The cap's prism is cut off the slab: within the area times the largest bound.
    healed_to(&b, &done.body, (10, 15, 7), hair_step_volume(STEP));
    assert_eq!(done.changes.edges.removed.len(), 5);
    assert_eq!(done.changes.faces.removed.len(), 2);

    let s = with_vertex_gap(hair_step_with_cap(STEP), 1, Vec3::new(0.0, 0.0, 2e-4), 1e-3);
    let b = s.build();
    let done = healed(&b);
    assert_eq!(counts(&done.body), (10, 15, 7));
    clean(&done.body);
    no_accuracy_grew(&b, &done.body);
}

/// Pin `a_spline_edge_with_a_piece_of_no_length_heals`: the middle piece, `3e-8` mm
/// across, is cut; nothing else changes.
#[test]
fn a_spline_edge_with_a_piece_of_no_length_heals() {
    let b = spline_span_box(1e-9, Resolution::DEFAULT.zone().mm(), 1e-3).build();
    let its = items(&b);
    assert_eq!(its.len(), 1);
    let Item::Pieces(pieces) = &its[0] else {
        panic!("{its:?}")
    };
    assert_eq!(pieces.pieces, vec![Extent1d::new(1.0, 2.0).unwrap()]);
    let done = healed(&b);
    healed_to(&b, &done.body, (8, 12, 6), 1000.0);
    assert_eq!(tally(&done), (0, 1, 0));
    let n = nurbs_of(&done.body, spline_edge(&b));
    assert_eq!(n.points().len(), 7);
    assert_eq!((n.domain().min(), n.domain().max()), (0.0, 2.0));
}

/// Pins `a_piece_longer_than_its_edge_tolerance_is_not_cut` and
/// `a_body_with_nothing_the_heal_takes_is_given_back_unchecked`: a piece `3e-7` mm across
/// on an edge at `1e-8` (the resolution `1e-9`) is a piece, not an empty one: no item, and
/// the body is given back with its knots. The pin refuses it (`PieceTooLong`); here it is
/// not the heal's, since no accuracy says it is a point.
#[test]
fn a_piece_wider_than_its_edge_reach_is_no_item() {
    let b = spline_span_box(1e-8, 1e-9, 1e-8).build();
    clean(&b);
    let done = given_back(&b);
    let e = spline_edge(&b);
    assert_eq!(nurbs_of(&done.body, e).knots(), nurbs_of(&b, e).knots());
}

/// Pin `a_body_that_passes_is_not_healed`: a step ten times its edges' accuracy is a face,
/// the body is valid and given back.
#[test]
fn a_body_that_passes_is_given_back() {
    let mut s = hair_step(3e-3);
    s.widen(&[6, 7, 8, 9], 1e-3, 1e-3);
    let b = s.build();
    clean(&b);
    let done = given_back(&b);
    assert!(done.report.work < 100, "{}", done.report.work);
}

/// Pin `a_block_notched_twice_the_tolerance_deep_is_valid`: the notch's walls, two zones
/// deep or more, are faces: valid, no item, the volume the block less the notch.
#[test]
fn a_block_notched_twice_the_zone_deep_is_valid() {
    for acc in [1e-5, 1e-7] {
        for depth in [2e-5, 2.1e-5, 5e-5] {
            let b = notched_block(depth, 1e-5, acc).build();
            clean(&b);
            assert_eq!(counts(&b), (16, 24, 10));
            let want = 10.0 * 50.0 * depth;
            let notch = 125_000.0 - volume(&b);
            assert!(
                (notch - want).abs() <= 1e-6 * want,
                "{acc} {depth}: {notch}"
            );
            given_back(&b);
        }
    }
}

/// Pin `a_u_whose_base_is_well_past_a_tight_tolerance_thick_is_valid`: at resolution and
/// accuracies `1e-7` a base `1.17e-6` thick or more is valid and no item. With its edges at
/// `1e-5` the floor is within the base's outer edge's reach. The pin's check refuses that
/// (its own test does not run it); here no vertex is within coincidence of another and no
/// face is a sliver, so the check passes it and the heal, whose items are short edges,
/// slivers and empty pieces, gives it back: a thin wall is a wall.
#[test]
fn a_u_whose_base_is_well_past_a_tight_resolution_thick_is_valid() {
    for base in [1.17e-6, 2e-6, 1e-5] {
        let b = thin_based_u(base, 1e-7, 1e-7).build();
        clean(&b);
        assert_eq!(counts(&b), (16, 24, 10));
        let want = 50.0 * 20.0 * 50.0 - 40.0 * (20.0 - base) * 50.0;
        let v = volume(&b);
        assert!((v - want).abs() <= 1e-9 * want, "{base}: {v} {want}");
        given_back(&b);
    }
    for base in [1.17e-6, 2e-6] {
        let b = thin_based_u(base, 1e-7, 1e-5).build();
        clean(&b);
        given_back(&b);
    }
}

/// Pin `an_edge_a_hair_longer_than_its_tolerance_is_not_squeezed`. Here a short edge is a
/// cluster when its ends are within coincidence (the larger vertex reach): at `0.999` of the
/// reach it is squeezed, at `1.001` it is an edge and the body is given back. The pin's
/// refusal, edges re-ended off their faces by more than they may be, is the certificate's:
/// with the edges at the riser at `0.499` of the step (the faces move by half of it) it is
/// refused with the gap; at `0.501` it heals.
#[test]
fn an_edge_a_hair_longer_than_its_reach_is_not_squeezed() {
    let reach = 2.0 * STEP;
    for (scale, squeezed) in [(0.999, true), (1.001, false)] {
        let step = scale * reach;
        let mut s = hair_step(step);
        s.widen(&[6, 7, 8, 9], reach, 0.9 * step);
        let b = s.build();
        if squeezed {
            let done = healed(&b);
            healed_to(&b, &done.body, (10, 15, 7), hair_step_volume(step));
        } else {
            clean(&b);
            given_back(&b);
        }
    }
    for (scale, heals) in [(0.499, false), (0.501, true)] {
        let mut s = hair_step(STEP);
        s.widen(&[6, 7, 8, 9], 2.0 * STEP, scale * STEP);
        let b = s.build();
        if heals {
            let done = healed(&b);
            healed_to(&b, &done.body, (10, 15, 7), hair_step_volume(STEP));
        } else {
            let HealCause::OffFace { gap, allowed, .. } = refused(&b) else {
                panic!()
            };
            assert!(gap.lower() > allowed.mm(), "{gap:?} {allowed:?}");
            assert!(gap.lower() <= 0.5 * STEP * (1.0 + 1e-9), "{gap:?}");
        }
    }
}

/// Pin `two_cuts_on_one_edge_are_bounded_by_their_sum`: two pieces `3e-7` across each on an
/// edge at `1.5` of that. Each is empty; cut, they would move the curve by their sum, past
/// the edge's reach: refused with the sum, and nothing is cut (the pin cuts the first and
/// refuses the second; one item is one edit here). At `3e-6` both are cut.
#[test]
fn two_cuts_on_one_edge_are_bounded_by_their_sum() {
    let (dt, span) = (1e-8, 3e-7);
    let b = two_spans_box(dt, 1e-9, 1.5 * span).build();
    let its = items(&b);
    assert_eq!(its.len(), 1);
    let Item::Pieces(pieces) = &its[0] else {
        panic!("{its:?}")
    };
    assert_eq!(pieces.pieces.len(), 2);
    let HealCause::PiecesSpread { bound, allowed, .. } = refused(&b) else {
        panic!()
    };
    assert!((allowed.mm() - 1.5 * span).abs() <= 1e-18);
    assert!(bound.lower() > allowed.mm(), "{bound:?}");
    assert!(bound.lower() >= 2.0 * span * (1.0 - 1e-6), "{bound:?}");
    let done = run_heal(&b, OnItemFailure::Skip, u64::MAX).unwrap();
    assert!(done.changes.is_empty());

    let b = two_spans_box(dt, 1e-9, 3e-6).build();
    let done = healed(&b);
    healed_to(&b, &done.body, (8, 12, 6), 1000.0);
    assert_eq!(nurbs_of(&done.body, spline_edge(&b)).points().len(), 10);
}

/// Pin `a_sliver_wider_than_its_tolerance_or_losing_the_larger_tolerance_is_not_collapsed`.
/// A sliver whose bowed side is `1.01` of the kept (straight) side's reach off it is refused
/// with the bow; at `0.99` it collapses. The riser with the larger accuracy on either side
/// collapses onto that side, which keeps it: the pin refuses one of the two (`WouldGrow`,
/// keeping its lower-id edge); here the kept edge is the one of the larger reach, so no
/// accuracy grows either way (RP3).
#[test]
fn a_sliver_wider_than_its_reach_is_refused_and_one_with_a_larger_side_keeps_it() {
    let acc = 1e-6;
    let b = bowed_sliver(1.01 * acc, acc, 2.0 * acc, 1e-9).build();
    assert_eq!(items(&b).len(), 1);
    let HealCause::NotCoincident { bound, allowed, .. } = refused(&b) else {
        panic!()
    };
    assert!((allowed.mm() - acc).abs() <= 1e-18);
    assert!(
        bound.lower() >= 1.01 * acc * (1.0 - 1e-9) && bound.lower() > acc,
        "{bound:?}"
    );

    let b = bowed_sliver(0.99 * acc, acc, 2.0 * acc, 1e-9).build();
    let done = healed(&b);
    healed_to(&b, &done.body, (10, 14, 6), 500.0);

    for side in [(6, 7), (8, 9)] {
        let mut s = hair_step(STEP);
        s.edges.insert(side, 1.8 * STEP);
        let b = s.build();
        let done = healed(&b);
        healed_to(&b, &done.body, (10, 15, 7), hair_step_volume(STEP));
        let kept = done.changes.edges.merged[0].survivor;
        let acc = done.body.edge(kept).unwrap().accuracy().unwrap();
        assert_eq!(acc.acc.length().mm(), 1.8 * STEP);
    }
}

/// Pins `the_sliver_collapse_stops_on_a_cancel_at_any_poll` and
/// `squeeze_targets_stop_when_cancelled`. scx's units are its budget's, not polls: every
/// budget below the hair step's whole work ends `Exhausted` at the item it ran out in, never
/// another answer, and the whole work heals; a set stop ends `Cancelled`.
#[test]
fn every_budget_below_the_work_and_a_set_stop_end_the_heal_typed() {
    let b = hair_step(STEP).build();
    let full = healed(&b).report.work;
    for n in 0..full {
        let r = run_heal(&b, OnItemFailure::Stop, n);
        assert!(
            matches!(r, Err(RepairError::Exhausted { item: 0 | 1, .. })),
            "{n}: {r:?}"
        );
    }
    assert_eq!(
        run_heal(&b, OnItemFailure::Stop, full).unwrap().report.work,
        full
    );
    let stop = Stop::new();
    stop.set();
    let r = cx_run(&b, u64::MAX, &stop, |cx| heal(&b, OnItemFailure::Stop, cx));
    assert!(matches!(r, Err(RepairError::Cancelled)), "{r:?}");
}

/// Pin `a_sliver_with_a_nan_tolerance_is_not_collapsed`: a NaN is not an accuracy, so no
/// body records one.
#[test]
fn a_nan_is_not_an_accuracy() {
    assert!(Accuracy::new(Length::from_mm(f64::NAN)).is_none());
    assert!(Accuracy::new(Length::from_mm(-1e-9)).is_none());
}

/// Pin `a_cut_whose_curve_misses_its_vertex_is_refused_and_nothing_is_cut`: the two-span edge
/// at `3e-6` with its vertices exact (accuracy 0, at the resolution `1e-9`). The pin's cut
/// ends a rounding off its vertex and is refused; here a cut keeps the curve's end control
/// points, so the cut curve ends on its vertices exactly, and both pieces are cut.
#[test]
fn a_cut_ends_on_its_exact_vertices() {
    let mut s = two_spans_box(1e-8, 1e-9, 3e-6);
    s.vertices.insert(0, 0.0);
    s.vertices.insert(1, 0.0);
    let b = s.build();
    let done = healed(&b);
    healed_to(&b, &done.body, (8, 12, 6), 1000.0);
    let e = spline_edge(&b);
    let edge = done.body.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!()
    };
    let [v0, v1] = edge.ends().map(|v| done.body.vertex(v).unwrap().point());
    let ends = [curve.point(interval.min()), curve.point(interval.max())];
    assert_eq!(ends, [v0, v1]);
}

/// Pin `a_squeeze_whose_neighbour_misses_a_vertex_is_refused`: the neighbours' far vertices
/// exact (accuracy 0). The pin's re-ended curves end a rounding off them; here a re-ended
/// line is built from its far vertex's point to the target, so it ends on it exactly, and
/// the heal goes through. (Its near variant, the riser's own corners exact, is the low
/// variant above: no cluster.)
#[test]
fn a_re_ended_line_ends_on_its_exact_far_vertex() {
    let mut s = hair_step(STEP);
    for v in [4, 5, 10, 11] {
        s.vertices.insert(v, 0.0);
    }
    let b = s.build();
    let done = healed(&b);
    let h = &done.body;
    healed_to(&b, h, (10, 15, 7), hair_step_volume(STEP));
    for e in h.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!()
        };
        // An exact vertex's edge ends on it exactly.
        let ends = [curve.point(interval.min()), curve.point(interval.max())];
        for (v, end) in e.ends().into_iter().zip(ends) {
            let v = h.vertex(v).unwrap();
            if v.accuracy().is_some_and(|r| r.acc.length().mm() == 0.0) {
                assert_eq!(end, v.point(), "{}", e.id());
            }
        }
    }
}

// ---------------------------------------------------------------------------------------
// One defect of each kind at `10 acc`, `acc` and `acc / 10` (75 §7 RP4): past the
// accuracy it is no item (or a typed refusal) and the body is given back; under it the heal
// is the truth; at it, either.

const ACC: f64 = 1e-6;
const RES: f64 = 1e-9;

/// What a heal at the boundary may do: heal to the truth, or refuse with a typed cause and
/// leave the body.
fn truth_or_typed(b: &Brep, n: (usize, usize, usize), truth: f64) -> &'static str {
    match run_heal(b, OnItemFailure::Stop, u64::MAX) {
        Ok(done) if done.changes.is_empty() => {
            assert!(items(b).is_empty());
            "given back"
        }
        Ok(done) => {
            healed_to(b, &done.body, n, truth);
            "healed"
        }
        Err(RepairError::Cause(RepairCause::Heal(c))) => {
            assert_eq!(c.kind(), ErrorKind::Refused, "{c:?}");
            let done = run_heal(b, OnItemFailure::Skip, u64::MAX).unwrap();
            only_tightened(b, &done.body);
            "refused"
        }
        Err(e) => panic!("{e:?}"),
    }
}

#[test]
fn a_ridge_at_ten_one_and_a_tenth_of_its_accuracy() {
    let pyramid = 100.0 * 5.0 / 3.0;
    let b = hip_roof(10.0 * ACC, ACC, RES).build();
    clean(&b);
    given_back(&b);
    let b = hip_roof(ACC / 10.0, ACC, RES).build();
    let done = healed(&b);
    healed_to(&b, &done.body, (5, 8, 5), pyramid);
    let b = hip_roof(ACC, ACC, RES).build();
    // On the accuracy: the ridge is within coincidence (`<=`), and the pyramid's apex is
    // within it of both ends.
    assert_eq!(truth_or_typed(&b, (5, 8, 5), pyramid), "healed");
}

#[test]
fn a_bowed_sliver_at_ten_one_and_a_tenth_of_its_accuracy() {
    let b = bowed_sliver(10.0 * ACC, ACC, 2.0 * ACC, RES).build();
    given_back(&b);
    let b = bowed_sliver(ACC / 10.0, ACC, 2.0 * ACC, RES).build();
    let done = healed(&b);
    healed_to(&b, &done.body, (10, 14, 6), 500.0);
    // On the reach: no bracket separates the gap from it, and the search's cap ends it.
    let b = bowed_sliver(ACC, ACC, 2.0 * ACC, RES).build();
    assert_eq!(truth_or_typed(&b, (10, 14, 6), 500.0), "refused");
    let done = run_heal(&b, OnItemFailure::Skip, u64::MAX).unwrap();
    assert!(done.report.work < 1024 + 100, "{}", done.report.work);
}

#[test]
fn an_empty_piece_at_ten_one_and_a_tenth_of_its_accuracy() {
    // The piece spans `30 dt` mm.
    let b = spline_span_box(10.0 * ACC / 30.0, RES, ACC).build();
    given_back(&b);
    let b = spline_span_box(ACC / 300.0, RES, ACC).build();
    let done = healed(&b);
    healed_to(&b, &done.body, (8, 12, 6), 1000.0);
    let b = spline_span_box(ACC / 30.0, RES, ACC).build();
    // On the accuracy: its spread is the reach, which holds it (`<=`).
    assert_eq!(truth_or_typed(&b, (8, 12, 6), 1000.0), "healed");
}

// ---------------------------------------------------------------------------------------
// Adjacent clusters (75 Q8): two items whose edits meet.

/// Two hair steps `gap` apart along `y`: the top rises by `step` at `y = 5` and again at
/// `y = 5 + gap`. Each riser's ends are clusters; the strip between the risers is a face.
fn two_steps(step: f64, gap: f64) -> Spec {
    let (h1, h2) = (10.0 + step, 10.0 + 2.0 * step);
    let y2 = 5.0 + gap;
    let pts = vec![
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 10.0, 0.0),
        p(0.0, 10.0, 0.0),
        p(0.0, 0.0, 10.0),
        p(10.0, 0.0, 10.0),
        p(10.0, 5.0, 10.0),
        p(0.0, 5.0, 10.0),
        p(0.0, 5.0, h1),
        p(10.0, 5.0, h1),
        p(10.0, y2, h1),
        p(0.0, y2, h1),
        p(0.0, y2, h2),
        p(10.0, y2, h2),
        p(10.0, 10.0, h2),
        p(0.0, 10.0, h2),
    ];
    let rings = vec![
        vec![0, 3, 2, 1],
        vec![4, 5, 6, 7],
        vec![7, 6, 9, 8],
        vec![8, 9, 10, 11],
        vec![11, 10, 13, 12],
        vec![12, 13, 14, 15],
        vec![0, 1, 5, 4],
        vec![2, 3, 15, 14],
        vec![1, 2, 14, 13, 10, 9, 6, 5],
        vec![0, 4, 7, 8, 11, 12, 15, 3],
    ];
    let mut s = Spec::new(pts, rings);
    s.widen(&[6, 7, 8, 9, 10, 11, 12, 13], 2.0 * step, 0.9 * step);
    s
}

#[test]
fn two_hair_steps_heal_one_after_the_other() {
    // The strip between the risers is 10 steps wide: four clusters, each riser a sliver.
    let b = two_steps(STEP, 10.0 * STEP).build();
    let its = items(&b);
    assert_eq!(its.len(), 4, "{its:?}");
    let done = healed(&b);
    let truth = 1000.0 + 50.0 * STEP + 10.0 * (5.0 - 10.0 * STEP) * STEP;
    healed_to(&b, &done.body, (12, 18, 8), truth);
}

/// Two steps whose strip is narrower than the corners' reach (75 Q8): each side's four
/// corners are one cluster, whose target is the middle of the strip, off the top below and
/// the top above by more than their edges' reach. The interaction is found before any edit
/// and refused with the gap (`OffFace`), each cluster on its own; the body is given back.
#[test]
fn two_hair_steps_within_reach_of_each_other_are_refused_off_a_face() {
    let b = two_steps(STEP, 1.5 * STEP).build();
    let its = items(&b);
    assert_eq!(its.len(), 2, "{its:?}");
    assert!(
        its.iter()
            .all(|i| matches!(i, Item::Cluster(c) if c.vertices.len() == 4))
    );
    let HealCause::OffFace { gap, allowed, .. } = refused(&b) else {
        panic!()
    };
    assert!(gap.lower() > allowed.mm(), "{gap:?} {allowed:?}");
    let done = run_heal(&b, OnItemFailure::Skip, u64::MAX).unwrap();
    assert_eq!(done.report.skipped.len(), 2);
    assert!(done.changes.is_empty());
}

/// A 10 mm cube whose top face's use of the edge from vertex 4 `(0, 0, 10)` to vertex 5
/// `(10, 0, 10)` has a line pcurve ending `short` before the edge's end: its lift leaves the
/// edge by `short` at the corner `(10, 0, 10)`, and nothing else is off. Every vertex, edge
/// and use records `acc`; the document's resolution is `res`.
fn cube_with_a_short_trim(short: f64, acc: f64, res: f64) -> Spec {
    let mut s = cube();
    s.res = res;
    s.widen(&(0..8).collect::<Vec<_>>(), acc, acc);
    assert_eq!(&s.rings[1][..2], &[4, 5]);
    s.short_uses.insert((1, 0), short);
    s
}

/// Pin `a_trim_ending_short_of_its_edge_inside_its_tolerance_keeps_a_cover_through_the_heal`
/// (#27027): a UV trim that ends short of its edge's end inside the accuracy it was given
/// keeps a cover through the heal. The pin's heal re-measured each edge's tolerance from its
/// 3D curves' gaps alone, shrank both edges at the corner and then refused its own healed
/// body at that corner; the fix measures the loop's trim gap too (`trim_loop_gap`). Here a
/// use's lift is held by the use's own recorded bound (scx-check `gaps`: the pcurve against
/// the edge, to `rb`), which the heal never changes; only the tightening of accuracies past
/// the ratio limit touches edges, and it reads their curves. So at the pin's resolution
/// (`1e-5`, the accuracies `1e-3` under the limit) the body is given back, and at `1e-7`
/// (the accuracies past the limit) every edge and vertex is tightened while the short use
/// keeps its bound; both are clean, under the import and the full check.
#[test]
fn a_trim_ending_short_of_its_edge_inside_its_accuracy_keeps_a_cover_through_the_heal() {
    let (short, acc) = (4e-4, 1e-3);
    for res in [1e-5, 1e-7] {
        let b = cube_with_a_short_trim(short, acc, res).build();
        clean(&b);
        let done = healed(&b);
        let h = &done.body;
        clean(h);
        let full = cx_run(h, u64::MAX, &Stop::new(), |cx| {
            scx_check::check(h, cx, Scope::Full).unwrap()
        });
        assert!(
            full.is_clean(),
            "{res}: {:?} {:?}",
            full.list,
            full.undecided
        );
        only_tightened(&b, h);
        assert!((volume(h) - 1000.0).abs() <= 1e-9, "{res}: {}", volume(h));
        // the short use keeps the bound that covers it
        let bounds: Vec<f64> = h
            .faces()
            .flat_map(|f| {
                f.uses()
                    .map(|u| u.bound().map_or(0.0, |r| r.acc.length().mm()))
                    .collect::<Vec<_>>()
            })
            .collect();
        assert!(bounds.iter().all(|&x| x >= short), "{res}: {bounds:?}");
        let tightened = h
            .edges()
            .filter(|e| e.accuracy().is_some_and(|r| r.acc.length().mm() < acc))
            .count();
        if res * MAX_ACCURACY_RATIO <= acc {
            assert_eq!(tightened, 12, "{res}: every edge is past the limit");
        } else {
            assert_eq!(tightened, 0, "{res}: given back");
        }
    }
}
