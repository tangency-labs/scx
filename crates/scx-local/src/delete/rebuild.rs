// Written for solidcorex. Apache-2.0.
//! A rebuild (the pin's offset executive mating neighbours across collapsed faces,
//! `mate_edges_across_with_marked`): a piece of rounds closed by its neighbours' meets, as
//! when every edge and corner of a block is rounded. Every cycle is the whole outer loop of a
//! plane neighbour, which takes a new outer loop, or runs round neighbours joined by kept
//! edges (an L block's inside round between its two inner sides), whose loops keep those
//! edges and take new edges for their runs.
//!
//! **The closure.** Each cycle is read the way out as runs, each of one neighbour `n` along one
//! deleted face `g` (consecutive uses on one face are one run). Each such `g` must carry runs of
//! exactly two neighbours, `n` and `m` (an edge round between them); `n` and `m` then meet on
//! one new edge, and consecutive runs with the same `n` and `m` are one. A deleted face that
//! carries no run (a ball corner between three rounds) only goes. Each junction of two runs
//! becomes a vertex, named by its three faces:
//! - two runs of one neighbour `n`, with `m_1` and `m_2` across them: a new vertex, the point
//!   of the three planes, solved in closed form and refused where they are near parallel; where
//!   one of the three is an analytic surface, the point where the other two planes' line
//!   crosses it, the crossing nearest the old junction (a D-shaped disc rounded all round: its
//!   side, its flat and its top); where fewer than two are planes, the point where the meet of
//!   `n` and `m_1` (its piece through the old junction) crosses `m_2`, the crossing nearest the
//!   old junction (a lens of two cylinders rounded all round: its top and its two sides);
//! - runs of two neighbours `n_1` and `n_2` joined by a kept edge (the spoke), the same
//!   neighbour `m` across both: the spoke's end, moved to where the spoke's curve crosses `m`,
//!   the spoke run on to it.
//!
//! A new edge between two planes is the line between its ends. Any other pair meets on the
//! piece of their section through both ends, the arc of it whose middle is nearest the old
//! run's. A whole loop (of a plane, or of an analytic face whose loop alone bounds a region
//! on its surface) is dropped and replaced by its new edges in the same order; any other
//! loop has each run's uses taken out and its new edge put in their place.
//!
//! **Decided on shape.** Whether the rebuild applies is decided from the topology and the
//! surfaces' kinds alone, before any geometry is built; once it applies, what does not close is
//! a refusal. Every neighbour names the same three faces at each end of each shared edge, the
//! two neighbours of an edge use it in opposite senses read the way out, and each new edge's
//! chord runs the way of the old run's, so a round wider than its face (planes whose meets
//! cross over) is refused as [`DeleteRefusal::GapDoesNotClose`].
//!
//! **Not built.** A deleted face with runs of one or of more than two neighbours, a junction
//! between two neighbours with no single spoke or with different faces across, a neighbour on a
//! surface neither analytic nor NURBS (a procedural one not exactly its net): `None`, and the
//! caller keeps its refusal. A whole loop that is a hole (a face's hole loop lost to its rim's rounds) is
//! `None` too, decided on shape: the band closure (`banded`, the rim's rounds between that
//! loop and the hole's walls) closes it, for holes of lines, arcs and splines alike, to the
//! pin's cavities (offset-drop-6). A NURBS neighbour meets the others by section and its
//! crossings, as an analytic one does (PF1943: a spline prism rounded on every edge, shelled
//! past its rounds).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, EdgeShape, FaceId, FaceRecord, VertexId};
use scx_curve::Curve;
use scx_curve::Line;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{
    Bound, DeleteRefusal, DeleteUnsupported, Ins, NewLoop, NoClosure, Plan, arc, edge_middle,
    gap_face, nth, span_of,
};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{NewCurve, Work, absent, is_analytic};

/// One run of a cycle: the neighbour `n` and its loop, the neighbour `m` across, the run's
/// ends, its bounds' positions in the loop (the way out), and its first old edge.
#[derive(Clone)]
struct Run {
    n: FaceId,
    lp: usize,
    m: FaceId,
    from: VertexId,
    to: VertexId,
    pos: Vec<usize>,
    edge: EdgeId,
}

/// A junction's three faces, sorted.
type Triple = [FaceId; 3];

/// A spoke's end: the vertex, the spoke, and the face it runs on to.
type SpokeEnd = (VertexId, EdgeId, FaceId);

/// A junction: its three faces, and which of their points it is.
type Key = (Triple, usize);

/// A new edge by its two faces and its two junctions, each pair sorted.
type EdgeKey = ((FaceId, FaceId), Key, Key);

/// A new edge as first read: its index, and the junctions at its two ends.
type Seen = (usize, Key, Key);

fn triple(a: FaceId, b: FaceId, c: FaceId) -> Triple {
    let mut t = [a, b, c];
    t.sort();
    t
}

/// Plans the rebuild of a piece (module docs); `None` where its shape does not fit.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let Some(shape) = shape(work, faces, cycles, plan)? else {
        return Ok(None);
    };
    build(work, faces, cycles, &shape, plan).map(Some)
}

/// What the shape test reads: each cycle's runs and whether it is a whole loop, the planes,
/// and each spoke junction by its triple.
struct Shape {
    rings: Vec<(bool, Vec<Run>)>,
    planes: BTreeMap<FaceId, (Vec3, f64)>,
    spokes: BTreeMap<Triple, SpokeEnd>,
}

/// The shape test: topology and surface kinds only, no geometry built.
fn shape(
    work: &Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    plan: &Plan,
) -> Result<Option<Shape>, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut planes: BTreeMap<FaceId, (Vec3, f64)> = BTreeMap::new();
    // Each cycle's runs by deleted face, the way out.
    let mut by_gap: Vec<(bool, Vec<(Run, FaceId)>)> = Vec::new();
    for c in cycles {
        let b0 = *nth(c, 0)?;
        let rec0 = body
            .face(b0.face)
            .ok_or_else(|| absent(b0.face.into()))?
            .record();
        let whole = c.iter().all(|x| x.face == b0.face && x.lp == b0.lp)
            && rec0.loops.get(b0.lp).map(|l| l.uses.len()) == Some(c.len());
        if whole {
            // A whole loop of a plane, an analytic surface (a disc's side whose rims and edges
            // are all rounded) or a NURBS one (a spline prism's wall rounded all round,
            // PF1943): its new loop must bound a region on the surface alone.
            if !is_analytic(&rec0.surface) && !matches!(rec0.surface, Surface::Nurbs(_)) {
                return Ok(None);
            }
            let lp = rec0.loops.get(b0.lp).ok_or(LocalDefect::Boundary)?;
            let alone = FaceRecord::new(rec0.surface.clone(), rec0.sides, vec![lp.clone()]);
            if alone.is_bounded_region() != Some(true) {
                return Ok(None);
            }
        }
        let mut runs: Vec<(Run, FaceId)> = Vec::new();
        for b in c {
            let rec = body
                .face(b.face)
                .ok_or_else(|| absent(b.face.into()))?
                .record();
            match &rec.surface {
                Surface::Plane(p) => {
                    let z = *p.frame().z();
                    planes.insert(b.face, (z, z.dot(p.frame().origin().to_vec())));
                }
                // A NURBS neighbour meets its neighbours by section as an analytic one does
                // (the pin's `edgeuse_across_collapsed_face` reads any surface, PF1943).
                s if is_analytic(s) || matches!(s, Surface::Nurbs(_)) => {}
                // A procedural face that is exactly its net (a blend's) meets as that net
                // (`Surface::exact`, PF2002).
                Surface::Procedural(p) if p.exact_net().is_some() => {}
                _ => return Ok(None),
            }
            // A loop another closure edits, or on a face losing a loop, keeps its place.
            if !whole
                && (plan.edits.contains_key(&(b.face, b.lp)) || plan.drops.contains_key(&b.face))
            {
                return Ok(None);
            }
            let edge = rec
                .loops
                .get(b.lp)
                .and_then(|l| l.uses.get(b.pos))
                .ok_or(LocalDefect::Boundary)?
                .edge;
            let g = gap_face(body, &gone, *b)?;
            match runs.last_mut() {
                Some((r, rg)) if r.n == b.face && *rg == g => {
                    r.to = b.to;
                    r.pos.push(b.pos);
                }
                _ => runs.push((
                    Run {
                        n: b.face,
                        lp: b.lp,
                        m: b.face,
                        from: b.from,
                        to: b.to,
                        pos: vec![b.pos],
                        edge,
                    },
                    g,
                )),
            }
        }
        wrap(&mut runs, |a, b| a.0.n == b.0.n && a.1 == b.1);
        by_gap.push((whole, runs));
    }
    // Each deleted face's neighbours: exactly two.
    let mut on: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for (_, runs) in &by_gap {
        for (r, g) in runs {
            on.entry(*g).or_default().insert(r.n);
        }
    }
    if on.values().any(|s| s.len() != 2) {
        return Ok(None);
    }
    // Then by neighbour across.
    let mut rings: Vec<(bool, Vec<Run>)> = Vec::new();
    for (whole, runs) in by_gap {
        let mut out: Vec<Run> = Vec::new();
        for (mut r, g) in runs {
            r.m = on
                .get(&g)
                .and_then(|s| s.iter().copied().find(|&x| x != r.n))
                .ok_or(LocalDefect::Boundary)?;
            match out.last_mut() {
                Some(o) if o.n == r.n && o.m == r.m => {
                    o.to = r.to;
                    o.pos.extend(r.pos);
                }
                _ => out.push(r),
            }
        }
        wrap(&mut out, |a, b| a.n == b.n && a.m == b.m);
        // A whole loop of two runs closes only where one of its edges is curved (a D-shaped
        // face: an arc and a line); two lines between the same points bound nothing.
        let curved = out
            .iter()
            .any(|r| !planes.contains_key(&r.n) || !planes.contains_key(&r.m));
        if out.len() < 2 || (whole && out.len() < 3 && !curved) {
            return Ok(None);
        }
        rings.push((whole, out));
    }
    // The junctions: three planes, or a spoke's end with one face across both runs.
    let mut spokes: BTreeMap<Triple, SpokeEnd> = BTreeMap::new();
    let mut ends: BTreeSet<VertexId> = BTreeSet::new();
    for (_, runs) in &rings {
        let k = runs.len();
        for i in 0..k {
            let (a, b) = (nth(runs, i)?, nth(runs, (i + 1) % k)?);
            if a.n == b.n {
                if a.m == b.m {
                    return Ok(None);
                }
                continue;
            }
            if a.m != b.m || a.to != b.from {
                return Ok(None);
            }
            let v = body.vertex(a.to).ok_or_else(|| absent(a.to.into()))?;
            let off: Vec<EdgeId> = v
                .edges()
                .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
                .map(scx_brep::Edge::id)
                .collect();
            let [s] = off[..] else {
                return Ok(None);
            };
            let fins = work.fins(s)?;
            if !(fins == [a.n, b.n] || fins == [b.n, a.n]) || !ends.insert(a.to) {
                return Ok(None);
            }
            let e = body.edge(s).ok_or_else(|| absent(s.into()))?;
            if !matches!(e.geometry().shape, EdgeShape::Curve { .. }) {
                return Ok(None);
            }
            if spokes
                .insert(triple(a.n, b.n, a.m), (a.to, s, a.m))
                .is_some()
            {
                return Ok(None);
            }
        }
    }
    // Every other junction is two runs of one neighbour: the meet of the neighbour and the
    // first face across, trimmed where it crosses the second (the pin's
    // `edgeuse_across_collapsed_face`, whose extended edges are trimmed where they cross the
    // face across), whatever the three faces' kinds (analytic or NURBS, as read above).
    Ok(Some(Shape {
        rings,
        planes,
        spokes,
    }))
}

/// Joins a cycle's last run onto its first where `same` says they are one.
fn wrap<T>(runs: &mut Vec<T>, same: impl Fn(&T, &T) -> bool)
where
    T: Clone + Joined,
{
    if runs.len() > 1
        && let (Some(first), Some(last)) = (runs.first(), runs.last())
        && same(first, last)
        && let Some(last) = runs.pop()
        && let Some(f) = runs.first_mut()
    {
        f.prepend(last);
    }
}

/// A run that takes another before it.
trait Joined {
    fn prepend(&mut self, before: Self);
}

impl Joined for Run {
    fn prepend(&mut self, before: Self) {
        self.from = before.from;
        let mut pos = before.pos;
        pos.append(&mut self.pos);
        self.pos = pos;
        self.edge = before.edge;
    }
}

impl Joined for (Run, FaceId) {
    fn prepend(&mut self, before: Self) {
        self.0.prepend(before.0);
    }
}

/// Builds the rebuild the shape test passed; what does not close is refused.
fn build(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    shape: &Shape,
    plan: &mut Plan,
) -> Result<Extent3d, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let refuse = |why| -> LocalError {
        DeleteRefusal::GapDoesNotClose {
            faces: faces.to_vec(),
            why,
        }
        .into()
    };
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let corners = work.work_box(&BTreeSet::new())?;
    // The spokes' ends, moved to where each spoke crosses the face across.
    let mut moved: BTreeMap<VertexId, Point3> = BTreeMap::new();
    for &(v, s, m) in shape.spokes.values() {
        let EdgeShape::Curve { curve, .. } = &body
            .edge(s)
            .ok_or_else(|| absent(s.into()))?
            .geometry()
            .shape
        else {
            return Err(absent(s.into()));
        };
        let surf = work.surface_of(m)?.exact().into_owned();
        let p = work
            .hit(curve, &surf, point(v)?, &corners)?
            .ok_or_else(|| refuse(NoClosure::NoMeet))?;
        moved.insert(v, p);
    }
    let plane = |f: FaceId| shape.planes.get(&f).copied().ok_or(LocalDefect::Boundary);
    // Each junction's point and key. Three planes meet in one point, solved in closed form; a
    // spoke's end is where it was moved to; two planes and an analytic face meet where the
    // planes' line crosses the face's surface, at the crossing nearest the old junction (the
    // pin's `edgeuse_across_collapsed_face`: extended edges trimmed where they cross the face
    // across). A line can cross a surface twice (a D-shaped disc's top, side and flat meet at
    // both ends of its flat), so a junction is named by its three faces and by which of their
    // points it is: the points of one triple within the tolerance are one.
    let mut points: BTreeMap<Triple, Vec<Point3>> = BTreeMap::new();
    let mut keys: Vec<Vec<Key>> = Vec::with_capacity(shape.rings.len());
    for (_, runs) in &shape.rings {
        let k = runs.len();
        let mut ring = Vec::with_capacity(k);
        for i in 0..k {
            let (a, b) = (nth(runs, i)?, nth(runs, (i + 1) % k)?);
            let t = if a.n == b.n {
                triple(a.n, a.m, b.m)
            } else {
                triple(a.n, b.n, a.m)
            };
            let p = if let Some((v, ..)) = shape.spokes.get(&t) {
                moved.get(v).copied().ok_or(LocalDefect::Boundary)?
            } else if t.iter().filter(|f| shape.planes.contains_key(f)).count() < 2 {
                // Fewer than two planes: the run's own meet (`n` with the face across it),
                // the piece through the old junction, where it crosses the next run's face.
                junction(work, a, b.m, point(a.to)?, &corners)?
                    .ok_or_else(|| refuse(NoClosure::NoMeet))?
            } else if let Some(&other) = t.iter().find(|f| !shape.planes.contains_key(f)) {
                let two: Vec<FaceId> = t.iter().copied().filter(|&f| f != other).collect();
                let [f1, f2] = two[..] else {
                    return Err(LocalDefect::Boundary.into());
                };
                let [(n1, d1), (n2, d2)] = [plane(f1)?, plane(f2)?];
                let along = n1.cross(n2);
                if along.length() < 1e-6 {
                    return Err(refuse(NoClosure::NoMeet));
                }
                // The point of both planes in the span of their normals.
                let c = n1.dot(n2);
                let det = n1.dot(n1) * n2.dot(n2) - c * c;
                let on = n1 * ((d1 * n2.dot(n2) - d2 * c) / det)
                    + n2 * ((d2 * n1.dot(n1) - d1 * c) / det);
                let line =
                    Line::new(Point3::ORIGIN + on, along).map_err(|_| refuse(NoClosure::NoMeet))?;
                let surf = work.surface_of(other)?.exact().into_owned();
                work.hit(&Curve::Line(line), &surf, point(a.to)?, &corners)?
                    .ok_or_else(|| refuse(NoClosure::NoMeet))?
            } else {
                let [x, y, z] = t;
                let [(n1, d1), (n2, d2), (n3, d3)] = [plane(x)?, plane(y)?, plane(z)?];
                let det = n1.dot(n2.cross(n3));
                if det.abs() < 1e-6 {
                    return Err(refuse(NoClosure::NoMeet));
                }
                let v = (n2.cross(n3) * d1 + n3.cross(n1) * d2 + n1.cross(n2) * d3) / det;
                Point3::ORIGIN + v
            };
            let seen = points.entry(t).or_default();
            let which = if let Some(w) = seen.iter().position(|q| q.distance(p) <= tol) {
                w
            } else {
                seen.push(p);
                seen.len() - 1
            };
            ring.push((t, which));
        }
        keys.push(ring);
    }
    let meet = |key: Key| -> Result<Point3, LocalError> {
        points
            .get(&key.0)
            .and_then(|ps| ps.get(key.1))
            .copied()
            .ok_or_else(|| LocalDefect::Boundary.into())
    };
    let first = nth(cycles, 0).and_then(|c| nth(c, 0)).map(|b| b.from)?;
    // The edges: one per pair of neighbours and pair of junctions (a disc's side meets its
    // flat on two lines), as the first run to reach it reads it.
    let base = plan.edges.len();
    let mut edges: BTreeMap<EdgeKey, Seen> = BTreeMap::new();
    let mut made: Vec<(Curve, Extent1d, [VertexId; 2], Point3, Point3)> = Vec::new();
    let mut fresh: BTreeMap<Key, (Point3, Vec<(usize, usize)>)> = BTreeMap::new();
    let mut cover: Vec<Extent3d> = Vec::new();
    let mut uses: Vec<Vec<(usize, Sense)>> = Vec::new();
    for ((_, runs), ks) in shape.rings.iter().zip(&keys) {
        let k = runs.len();
        let mut ring = Vec::with_capacity(k);
        for i in 0..k {
            let r = nth(runs, i)?;
            let (t0, t1) = (*nth(ks, (i + k - 1) % k)?, *nth(ks, i)?);
            let (a, b) = (point(r.from)?, point(r.to)?);
            let pair = if r.n < r.m { (r.n, r.m) } else { (r.m, r.n) };
            let key = (pair, t0.min(t1), t0.max(t1));
            let sense = match edges.get(&key) {
                None => {
                    let (p0, p1) = (meet(t0)?, meet(t1)?);
                    // The new edge runs as the old run did, and is no point.
                    if (p1 - p0).length() <= tol || (p1 - p0).dot(b - a) <= 0.0 {
                        return Err(refuse(NoClosure::NoMeet));
                    }
                    let idx = made.len();
                    let (curve, ivl) = if shape.planes.contains_key(&r.n)
                        && shape.planes.contains_key(&r.m)
                    {
                        let line = Line::through(p0, p1).map_err(|_| refuse(NoClosure::NoMeet))?;
                        (
                            Curve::Line(line),
                            Extent1d::new(0.0, 1.0).ok_or(LocalDefect::Boundary)?,
                        )
                    } else {
                        let c = section(work, r, p0, p1, &corners)?
                            .ok_or_else(|| refuse(NoClosure::NoMeet))?;
                        let near = edge_middle(body, r.edge)?;
                        let (c, ivl) = arc(work, &c, p0, p1, near)?
                            .ok_or_else(|| refuse(NoClosure::NoMeet))?;
                        cover.push(work.held.curve(&c, ivl.min(), ivl.max())?);
                        (c, ivl)
                    };
                    let mut ends = [first, first];
                    for (slot, (t, p)) in [(t0, p0), (t1, p1)].into_iter().enumerate() {
                        match shape.spokes.get(&t.0) {
                            Some(&(v, ..)) => {
                                if let Some(e) = ends.get_mut(slot) {
                                    *e = v;
                                }
                            }
                            None => fresh
                                .entry(t)
                                .or_insert_with(|| (p, Vec::new()))
                                .1
                                .push((base + idx, slot)),
                        }
                    }
                    made.push((curve, ivl, ends, p0, p1));
                    edges.insert(key, (idx, t0, t1));
                    Sense::Forward
                }
                Some(&(idx, s0, s1)) => {
                    // The other side runs it backwards, through the same triples.
                    if (s0, s1) != (t1, t0) {
                        return Err(DeleteUnsupported::Interacting { face: r.n }.into());
                    }
                    let (.., p0, p1) = nth(&made, idx)?;
                    if (*p0 - *p1).dot(b - a) <= 0.0 {
                        return Err(refuse(NoClosure::NoMeet));
                    }
                    Sense::Reversed
                }
            };
            let idx = edges.get(&key).map(|e| e.0).ok_or(LocalDefect::Boundary)?;
            ring.push((base + idx, sense));
        }
        uses.push(ring);
    }
    // Every edge used twice.
    let mut count: BTreeMap<usize, usize> = BTreeMap::new();
    for ring in &uses {
        for (e, _) in ring {
            *count.entry(*e).or_default() += 1;
        }
    }
    if count.values().any(|&c| c != 2) {
        return Err(DeleteUnsupported::Interacting {
            face: *nth(faces, 0)?,
        }
        .into());
    }
    // Each spoke run on to its moved ends.
    let mut spoked: BTreeSet<EdgeId> = BTreeSet::new();
    for &(_, s, _) in shape.spokes.values() {
        if !spoked.insert(s) {
            continue;
        }
        let edge = body.edge(s).ok_or_else(|| absent(s.into()))?;
        let EdgeShape::Curve { curve, .. } = &edge.geometry().shape else {
            return Err(absent(s.into()));
        };
        let [v0, v1] = edge.geometry().ends;
        let at = |v: VertexId| moved.get(&v).copied().map_or_else(|| point(v), Ok);
        let ivl =
            span_of(work, curve, at(v0)?, at(v1)?)?.ok_or_else(|| refuse(NoClosure::NoMeet))?;
        // Only the extension can encounter a new face. The old span
        // can reach a remote shelf well outside the healed region.
        if let Some(extra) = super::spoke_growth(body, work.held, s, curve, ivl, None)? {
            cover.push(extra);
        }
        plan.spokes.insert(s, (curve.clone(), ivl));
    }
    let points = fresh.values().map(|v| v.0).chain(moved.values().copied());
    let mut patch = work.held.hull(points).ok_or(LocalDefect::Boundary)?;
    for c in cover {
        patch = patch.union(c);
    }
    for (curve, ivl, ends, ..) in made {
        plan.edges.push((curve, ivl, ends));
    }
    for (_, (p, ends)) in fresh {
        plan.fresh.push((p, ends));
    }
    plan.points.extend(moved);
    for ((whole, runs), ring) in shape.rings.iter().zip(uses) {
        if *whole {
            let r = nth(runs, 0)?;
            if !plan.drops.entry(r.n).or_default().insert(r.lp) {
                return Err(DeleteUnsupported::Interacting { face: r.n }.into());
            }
            plan.touched.insert(r.n);
            // A plane's new loop is shown to bound a region once built; an analytic face's
            // was shown on its record before (the shape test).
            if shape.planes.contains_key(&r.n) {
                plan.apart.insert(r.n, None);
            }
            // The new outer loop takes the old one's place; `NewLoop` reads the way out, as
            // the uses are.
            plan.loops.push(NewLoop {
                face: r.n,
                first: true,
                uses: ring,
            });
            continue;
        }
        // Each run's uses out, its new edge where its first use stood.
        for (r, u) in runs.iter().zip(ring) {
            plan.touched.insert(r.n);
            if shape.planes.contains_key(&r.n) {
                plan.apart.insert(r.n, None);
            }
            let ed = plan.edits.entry((r.n, r.lp)).or_default();
            ed.out.extend(r.pos.iter().copied());
            let at = *nth(&r.pos, 0)?;
            ed.new.entry(at).or_default().push((Ins::New(u.0), u.1));
        }
    }
    Ok(patch)
}

/// Where the meet of `run`'s two faces crosses the surface of `third`: the piece of the
/// section nearest the old junction `old`, then its crossing nearest `old`; `None` where the
/// faces do not meet there or the piece does not cross.
fn junction(
    work: &mut Work<'_, '_>,
    run: &Run,
    third: FaceId,
    old: Point3,
    corners: &[Point3; 8],
) -> Result<Option<Point3>, LocalError> {
    let (sa, sb, sc) = (
        work.surface_of(run.n)?.exact().into_owned(),
        work.surface_of(run.m)?.exact().into_owned(),
        work.surface_of(third)?.exact().into_owned(),
    );
    let NewCurve::Pieces(pieces, false) = work.section_of(run.edge, &sa, &sb, corners)? else {
        return Ok(None);
    };
    let mut best: Option<(f64, Curve)> = None;
    for piece in pieces {
        let off = work.foot_on(&piece.curve, old)?.foot().distance;
        if best.as_ref().is_none_or(|(d, _)| off < *d) {
            best = Some((off, piece.curve));
        }
    }
    let Some((_, curve)) = best else {
        return Ok(None);
    };
    work.hit(&curve, &sc, old, corners)
}

/// The piece of the section of `run`'s two faces through `p0` and `p1`, if one passes both.
fn section(
    work: &mut Work<'_, '_>,
    run: &Run,
    p0: Point3,
    p1: Point3,
    corners: &[Point3; 8],
) -> Result<Option<Curve>, LocalError> {
    let (sa, sb) = (
        work.surface_of(run.n)?.exact().into_owned(),
        work.surface_of(run.m)?.exact().into_owned(),
    );
    let NewCurve::Pieces(pieces, false) = work.section_of(run.edge, &sa, &sb, corners)? else {
        return Ok(None);
    };
    for piece in pieces {
        let mut on = true;
        for p in [p0, p1] {
            let foot = work.foot_on(&piece.curve, p)?.foot().at;
            on &= piece.curve.point(foot).distance(p) <= work.tol;
        }
        if on {
            return Ok(Some(piece.curve));
        }
    }
    Ok(None)
}
