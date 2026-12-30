// Written for solidcorex. Apache-2.0.
//! A rebuild (the pin's offset executive mating neighbours across collapsed faces,
//! `mate_edges_across_with_marked`): a piece of rounds closed by its neighbours' meets, as
//! when every edge and corner of a block is rounded. Every cycle is the whole outer loop of a
//! plane neighbour, which takes a new outer loop, or runs round neighbours joined by kept
//! edges (an L block's inside round between its two inner sides), whose loops keep those
//! edges and take new edges for their runs.
//!
//! A round may also **end** on a third face (a block's upright round on the block's bottom, the three
//! rounds of a tray's inside corner on its rim): that face gets its corner back. No deleted face that
//! runs along neighbours is flat then, and two of the three faces at such a corner are planes.
//!
//! **The closure.** Each cycle is read the way out as runs, each of one neighbour `n` along one
//! deleted face `g` (consecutive uses on one face are one run). Each such `g` must carry runs of
//! exactly two neighbours, `n` and `m` (an edge round between them); `n` and `m` then meet on
//! one new edge, and consecutive runs with the same `n` and `m` are one. A deleted face that
//! carries no run (a ball corner between three rounds) only goes. Two kinds of run go before that is
//! read, by the order of the runs alone:
//! - an **end**: a run of `c` along `g` between a run of `n` and a run of `m`, both along `g` too, and
//!   neither of them an end. `n` and `m` run on until they meet on `c`;
//! - a **patch**: a run of `n` along a face that no other neighbour borders, between two other runs of
//!   `n` (the ring piece where a top's round turns an upright round of another radius).
//!
//! Each junction of two runs becomes a vertex, named by its three faces:
//! - two runs of one neighbour `n`, with `m_1` and `m_2` across them: a new vertex, the point
//!   of the three planes, solved in closed form and refused where they are near parallel; where
//!   one of the three is an analytic surface, the point where the other two planes' line
//!   crosses it, the crossing nearest the old junction (a D-shaped disc rounded all round: its
//!   side, its flat and its top); where fewer than two are planes, the point where the meet of
//!   `n` and `m_1` (its piece through the old junction) crosses `m_2`, the crossing nearest the
//!   old junction (a lens of two cylinders rounded all round: its top and its two sides);
//! - runs of two neighbours `n_1` and `n_2` joined by a kept edge (the spoke), the same
//!   neighbour `m` across both: the spoke's end, moved to where the spoke's curve crosses `m`,
//!   the spoke run on to it;
//! - runs of `n` and `m` with an end on `c` between them: the two kept edges `n` and `m` have with
//!   `c` there, each run on (or cut back) to where it crosses the third face. The two points are
//!   one within the tolerance or the gap is refused, and the end's two vertices are one from then on.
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
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{
    Bound, DeleteRefusal, DeleteUnsupported, Ins, NewLoop, NoClosure, Plan, Reach, arc,
    edge_middle, gap_box, gap_face, nth, planned_reach, span_of,
};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{NewCurve, Work, absent};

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
    /// The face the run ends on, where an end follows it.
    end: Option<FaceId>,
}

/// An end taken out of a cycle: `n`'s run on its loop, from the one neighbour's spoke to the other's.
struct End {
    run: Run,
    /// The kept edges at the run's two ends, and the neighbour each is run on to.
    spokes: [(EdgeId, FaceId); 2],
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

/// Plans the rebuild of a piece (module docs); `None` where its shape does not fit. The reach is
/// in pieces where they are shown to hold all the heal adds or takes off ([`Cover::pieces`]: a
/// floor round's ring inside a shelled box, whose one box holds the box's outer upright
/// rounds), else one box over them all. Each neighbour grows to its new edges and over its
/// spokes' added parts, held to `limits` ([`planned_reach`]).
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    limits: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let Some(shape) = shape(work, faces, cycles, plan)? else {
        return Ok(None);
    };
    // One gap no neighbour of which holds it whole, and no round of which ends on a third face, is
    // another closure's (the caller's order).
    if let ([(false, _)], true) = (&shape.rings[..], shape.ends.is_empty()) {
        return Ok(None);
    }
    let cover = build(work, faces, cycles, &shape, limits, plan)?;
    // perf: every face is read against each piece, where it was against one box: the cube with its
    // twelve edges cut back deletes for 2.53 M instructions, 2.04 M over the one box; with one edge
    // cut back, 0.75 M and 0.74 M. The one box names faces the heal never meets.
    if let Some(parts) = cover.pieces(work, faces, cycles)? {
        return Ok(Some(Reach::fine(parts)));
    }
    Ok(Some(Reach::whole(cover.whole)))
}

/// What the rebuild adds or takes off.
struct Cover {
    /// One box over the new edges, the new and moved vertices and the spokes' growth; the gate
    /// takes it with the deleted faces' boxes.
    whole: Extent3d,
    /// Each new edge.
    strips: Vec<Strip>,
    /// Each junction's old vertices, with the point the junction becomes and the new edges
    /// that end there.
    at: BTreeMap<VertexId, (Point3, BTreeSet<usize>)>,
    /// Whether some old vertex became two points, or a round ended on a curved face.
    torn: bool,
}

/// A new edge: the box of it and of the spokes' change at its ends, the deleted faces it
/// replaces and the two neighbours it lies between.
struct Strip {
    cover: Extent3d,
    over: BTreeSet<FaceId>,
    between: [FaceId; 2],
}

impl Cover {
    /// Boxes that together hold all the material the heal adds or takes off, each new edge's
    /// and each corner's; `None` where that is not shown.
    ///
    /// **Why they hold it.** That material is bounded by the deleted faces and by the strip each
    /// neighbour gains (or loses) between its rail and its new edges. Cut each neighbour's
    /// strip from each junction's old vertex to its new point, and the material along each edge
    /// two deleted faces of different pieces share, by the cone on that edge from the new point.
    /// Each piece is then closed: a new edge with its deleted faces, its two strips and its end
    /// cones, or a deleted face between new edges with its cones. A closed surface
    /// holds nothing outside its convex hull, and the pieces' sum is the whole boundary, so a
    /// point of the material lies in the box of some piece. What this needs, and checks:
    /// - the edges two pieces share at a corner all go to one new point (else `None`), which
    ///   both boxes take in;
    /// - a strip lies in its piece's box. On a plane the cuts are straight, so the strip's
    ///   boundary (rail, new edge, cuts, and at a spoke the spoke's own change, which may bow
    ///   out) holds it. On a cylinder the cuts are no lines, so its strips are not cut: every
    ///   piece on it goes into one box, which holds their whole boundary and so, along the
    ///   rulings, them. On any other surface it is not shown (a cone's ruling may end at its
    ///   apex, a net of degree one may bend at a knot).
    fn pieces(
        &self,
        work: &Work<'_, '_>,
        faces: &[FaceId],
        cycles: &[Vec<Bound>],
    ) -> Result<Option<Vec<Extent3d>>, LocalError> {
        let body = work.body;
        if self.torn {
            return Ok(None);
        }
        // The pieces: the new edges, then each deleted face none of them replaces.
        let mut boxes: Vec<Extent3d> = Vec::with_capacity(self.strips.len());
        let mut piece_of: BTreeMap<FaceId, usize> = BTreeMap::new();
        for (i, s) in self.strips.iter().enumerate() {
            let mut b = s.cover;
            for &g in &s.over {
                b = b.union(gap_box(body, work.held, g)?);
                if piece_of.insert(g, i).is_some_and(|j| j != i) {
                    return Ok(None);
                }
            }
            boxes.push(b);
        }
        for &g in faces {
            if let std::collections::btree_map::Entry::Vacant(e) = piece_of.entry(g) {
                e.insert(boxes.len());
                boxes.push(gap_box(body, work.held, g)?);
            }
        }
        // The edges between two pieces, each to go to one new point.
        let mut shared: BTreeMap<EdgeId, ([usize; 2], [VertexId; 2])> = BTreeMap::new();
        for &g in faces {
            let face = body.face(g).ok_or_else(|| absent(g.into()))?;
            for u in face.uses() {
                let id = u.record().edge;
                let edge = body.edge(id).ok_or_else(|| absent(id.into()))?;
                let on: BTreeSet<usize> = edge
                    .fins()
                    .filter_map(|f| piece_of.get(&f.face).copied())
                    .collect();
                match on.iter().copied().collect::<Vec<_>>()[..] {
                    [a, b] => {
                        shared.insert(id, ([a, b], edge.ends()));
                    }
                    [_] => {}
                    _ => return Ok(None),
                }
            }
        }
        let rim: BTreeSet<VertexId> = cycles.iter().flatten().map(|b| b.from).collect();
        let mut to: BTreeMap<VertexId, Point3> = self.at.iter().map(|(v, a)| (*v, a.0)).collect();
        // A vertex inside the gap goes where the edges at it go.
        let mut left: Vec<_> = shared.into_values().collect();
        while !left.is_empty() {
            let before = left.len();
            let mut next = Vec::with_capacity(before);
            for (on, ends) in left {
                // A shared edge that ends on a rail away from every junction.
                if ends
                    .iter()
                    .any(|v| rim.contains(v) && !self.at.contains_key(v))
                {
                    return Ok(None);
                }
                let known = ends.map(|v| to.get(&v).copied());
                let Some(p) = known[0].or(known[1]) else {
                    next.push((on, ends));
                    continue;
                };
                if known.iter().flatten().any(|q| q.distance(p) > work.tol) {
                    return Ok(None);
                }
                for v in ends {
                    to.insert(v, p);
                }
                let point = work.held.hull([p]).ok_or(LocalDefect::NoBox)?;
                for i in on {
                    if let Some(b) = boxes.get_mut(i) {
                        *b = b.union(point);
                    }
                }
            }
            if next.len() == before {
                return Ok(None);
            }
            left = next;
        }
        // Every piece on one curved neighbour in one box.
        let mut group: Vec<usize> = (0..boxes.len()).collect();
        let mut curved: BTreeMap<FaceId, usize> = BTreeMap::new();
        for (i, s) in self.strips.iter().enumerate() {
            for n in s.between {
                match work.surface_of(n)? {
                    Surface::Plane(_) => {}
                    Surface::Cylinder(_) => {
                        let (a, b) = (
                            *nth(&group, *curved.entry(n).or_insert(i))?,
                            *nth(&group, i)?,
                        );
                        for g in &mut group {
                            if *g == b {
                                *g = a;
                            }
                        }
                    }
                    _ => return Ok(None),
                }
            }
        }
        let mut out: BTreeMap<usize, Extent3d> = BTreeMap::new();
        for (g, b) in group.into_iter().zip(boxes) {
            out.entry(g).and_modify(|x| *x = x.union(b)).or_insert(b);
        }
        Ok(Some(out.into_values().collect()))
    }
}

/// The box of what spoke `e` gains or loses at its end `v` as it becomes `ivl` of `curve`, read
/// in its old interval's period; `None` where `v` keeps its place.
fn spoke_change(
    work: &Work<'_, '_>,
    (e, v): (EdgeId, VertexId),
    curve: &Curve,
    ivl: Extent1d,
) -> Result<Option<Extent3d>, LocalError> {
    let edge = work.body.edge(e).ok_or_else(|| absent(e.into()))?;
    let EdgeShape::Curve { interval: was, .. } = edge.shape() else {
        return Err(absent(e.into()));
    };
    let shift = curve
        .domain()
        .period()
        .map_or(0.0, |per| ((was.mid() - ivl.mid()) / per).round() * per);
    let [v0, v1] = edge.ends();
    let mut out: Option<Extent3d> = None;
    for (end, a, b) in [
        (v0, was.min(), ivl.min() + shift),
        (v1, was.max(), ivl.max() + shift),
    ] {
        if end == v && a != b {
            let part = work.held.curve(curve, a.min(b), a.max(b))?;
            out = Some(out.map_or(part, |o| o.union(part)));
        }
    }
    Ok(out)
}

/// What the shape test reads: each cycle's runs and whether it is a whole loop, the planes,
/// and each spoke junction by its triple.
struct Shape {
    rings: Vec<(bool, Vec<Run>)>,
    planes: BTreeMap<FaceId, (Vec3, f64)>,
    spokes: BTreeMap<Triple, SpokeEnd>,
    ends: BTreeMap<Triple, End>,
}

impl Shape {
    /// The old vertex that a junction keeps, where it keeps one.
    fn kept(&self, t: &Triple) -> Option<VertexId> {
        let end = self.ends.get(t).map(|e| e.run.from);
        end.or_else(|| self.spokes.get(t).map(|s| s.0))
    }
}

/// The ends among a cycle's runs, by place: a run on one deleted face with a run of another
/// neighbour on the same face before and after it, neither of the two an end itself (a round alone in
/// its gap has four such runs: the collapse's).
fn ends_of(runs: &[(Run, FaceId)]) -> Result<Vec<usize>, LocalError> {
    let k = runs.len();
    let like = |i: usize| -> Result<bool, LocalError> {
        let ((a, ga), (b, gb), (c, gc)) = (
            nth(runs, (i + k - 1) % k)?,
            nth(runs, i % k)?,
            nth(runs, (i + 1) % k)?,
        );
        Ok(ga == gb && gb == gc && a.n != b.n && b.n != c.n && a.n != c.n)
    };
    let mut out = Vec::new();
    for i in 0..k {
        if like(i)? && !like(i + k - 1)? && !like(i + 1)? {
            out.push(i);
        }
    }
    Ok(out)
}

/// The one kept edge at `v`, where it lies between `a` and `b` and is a curve.
fn spoke_at(
    work: &Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    v: VertexId,
    (a, b): (FaceId, FaceId),
) -> Result<Option<EdgeId>, LocalError> {
    let body = work.body;
    let vertex = body.vertex(v).ok_or_else(|| absent(v.into()))?;
    let off: Vec<EdgeId> = vertex
        .edges()
        .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
        .map(scx_brep::Edge::id)
        .collect();
    let [s] = off[..] else {
        return Ok(None);
    };
    let fins = work.fins(s)?;
    let e = body.edge(s).ok_or_else(|| absent(s.into()))?;
    let curve = matches!(e.geometry().shape, EdgeShape::Curve { .. });
    Ok((curve && (fins == [a, b] || fins == [b, a])).then_some(s))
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
            if !rec0.surface.is_analytic() && !matches!(rec0.surface, Surface::Nurbs(_)) {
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
                s if s.is_analytic() || matches!(s, Surface::Nurbs(_)) => {}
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
                        end: None,
                    },
                    g,
                )),
            }
        }
        wrap(&mut runs, |a, b| a.0.n == b.0.n && a.1 == b.1);
        by_gap.push((whole, runs));
    }
    // The ends out of their cycles.
    let mut ended: Vec<Run> = Vec::new();
    for (whole, runs) in &mut by_gap {
        let at = if *whole { Vec::new() } else { ends_of(runs)? };
        for &i in at.iter().rev() {
            let k = runs.len();
            let c = nth(runs, i)?.0.n;
            if let Some(before) = runs.get_mut((i + k - 1) % k) {
                before.0.end = Some(c);
            }
            ended.push(runs.remove(i).0);
        }
    }
    // The patches: a deleted face one neighbour alone borders, between two runs of that neighbour.
    let mut beside: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for (r, g) in by_gap.iter().flat_map(|(_, runs)| runs) {
        beside.entry(*g).or_default().insert(r.n);
    }
    for (_, runs) in &mut by_gap {
        let mut i = 0;
        while i < runs.len() && runs.len() > 2 {
            let k = runs.len();
            let (r, g) = nth(runs, i)?.clone();
            let (before, after) = (nth(runs, (i + k - 1) % k)?, nth(runs, (i + 1) % k)?);
            let alone = beside.get(&g).is_some_and(|s| s.len() == 1);
            let between = before.0.n == r.n && after.0.n == r.n && before.0.lp == r.lp;
            if !(alone && between && r.end.is_none() && before.0.end.is_none()) {
                i += 1;
                continue;
            }
            if let Some((b, _)) = runs.get_mut((i + k - 1) % k) {
                b.to = r.to;
                b.pos.extend(r.pos);
            }
            runs.remove(i);
        }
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
    // Only rounds end so: a flat strip that ends on a third face (a chamfer) is the extended surfaces'.
    let flat = |g: &FaceId| {
        let g = body.face(*g).map(scx_brep::Face::surface);
        matches!(g, Some(Surface::Plane(_)))
    };
    if !ended.is_empty() && on.keys().any(flat) {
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
                    o.end = r.end;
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
    // The junctions: three planes, or a spoke's end with one face across both runs, or a round's end.
    let mut spokes: BTreeMap<Triple, SpokeEnd> = BTreeMap::new();
    let mut last: BTreeMap<Triple, End> = BTreeMap::new();
    let mut ends: BTreeSet<VertexId> = BTreeSet::new();
    for (_, runs) in &rings {
        let k = runs.len();
        for i in 0..k {
            let (a, b) = (nth(runs, i)?, nth(runs, (i + 1) % k)?);
            if let Some(c) = a.end {
                let Some(at) = ended.iter().position(|r| r.from == a.to && r.n == c) else {
                    return Err(LocalDefect::Boundary.into());
                };
                let run = ended.swap_remove(at);
                if a.m != b.n || b.m != a.n || run.to != b.from || run.from == run.to {
                    return Ok(None);
                }
                let s0 = spoke_at(work, &gone, run.from, (a.n, c))?;
                let s1 = spoke_at(work, &gone, run.to, (b.n, c))?;
                let (Some(s0), Some(s1)) = (s0, s1) else {
                    return Ok(None);
                };
                let new = ends.insert(run.from) && ends.insert(run.to);
                let t = triple(a.n, b.n, c);
                // Two of the three planes, as at a corner solved in closed form.
                if t.iter().filter(|f| planes.contains_key(f)).count() < 2 {
                    return Ok(None);
                }
                let end = End {
                    run,
                    spokes: [(s0, b.n), (s1, a.n)],
                };
                if !new || last.insert(t, end).is_some() {
                    return Ok(None);
                }
                continue;
            }
            if a.n == b.n {
                if a.m == b.m {
                    return Ok(None);
                }
                continue;
            }
            if a.m != b.m || a.to != b.from {
                return Ok(None);
            }
            let Some(s) = spoke_at(work, &gone, a.to, (a.n, b.n))? else {
                return Ok(None);
            };
            if !ends.insert(a.to) {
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
    // A junction is one of the three kinds by its faces alone: the same three meeting twice, at an
    // end and elsewhere, is not told apart here.
    if !last.is_empty() {
        for (_, runs) in &rings {
            let k = runs.len();
            for i in 0..k {
                let (a, b) = (nth(runs, i)?, nth(runs, (i + 1) % k)?);
                let other = a.end.is_none() && last.contains_key(&triple(a.n, a.m, b.m));
                if other || last.keys().any(|t| spokes.contains_key(t)) {
                    return Ok(None);
                }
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
        ends: last,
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
    limits: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Cover, LocalError> {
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
    // An end's two spokes, each to where it crosses the third face: one point.
    for End { run, spokes } in shape.ends.values() {
        let mut met = Vec::with_capacity(2);
        for (v, (s, m)) in [run.from, run.to].into_iter().zip(*spokes) {
            let edge = body.edge(s).ok_or_else(|| absent(s.into()))?;
            let EdgeShape::Curve { curve, .. } = &edge.geometry().shape else {
                return Err(absent(s.into()));
            };
            let surf = work.surface_of(m)?.exact().into_owned();
            let p = work
                .hit(curve, &surf, point(v)?, &corners)?
                .ok_or_else(|| refuse(NoClosure::NoMeet))?;
            met.push(p);
        }
        let (p, q) = (*nth(&met, 0)?, *nth(&met, 1)?);
        if p.distance(q) > tol {
            return Err(refuse(NoClosure::NoMeet));
        }
        moved.insert(run.from, p);
        moved.insert(run.to, p);
        plan.merges.insert(run.to, run.from);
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
            let t = if let Some(c) = a.end {
                triple(a.n, a.m, c)
            } else if a.n == b.n {
                triple(a.n, a.m, b.m)
            } else {
                triple(a.n, b.n, a.m)
            };
            let p = if let Some(v) = shape.kept(&t) {
                moved.get(&v).copied().ok_or(LocalDefect::Boundary)?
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
    // Each new edge's cover, by its index in `made`, and where each junction goes ([`Cover`]).
    let mut strips: Vec<Strip> = Vec::new();
    let mut goes: BTreeMap<VertexId, (Point3, BTreeSet<usize>)> = BTreeMap::new();
    let mut torn = false;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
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
                        (c, ivl)
                    };
                    let mut ends = [first, first];
                    for (slot, (t, p)) in [(t0, p0), (t1, p1)].into_iter().enumerate() {
                        match shape.kept(&t.0) {
                            Some(v) => {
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
                    strips.push(Strip {
                        cover: work.held.curve(&curve, ivl.min(), ivl.max())?,
                        over: BTreeSet::new(),
                        between: [r.n, r.m],
                    });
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
            for &pos in &r.pos {
                let g = across(body, &gone, r, pos)?;
                if let Some(s) = strips.get_mut(idx) {
                    s.over.insert(g);
                }
            }
            for (v, t) in [(r.from, t0), (r.to, t1)] {
                let p = meet(t)?;
                let (q, on) = goes.entry(v).or_insert_with(|| (p, BTreeSet::new()));
                torn |= q.distance(p) > tol;
                on.insert(idx);
            }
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
    let points = fresh.values().map(|v| v.0).chain(moved.values().copied());
    let mut whole = work.held.hull(points).ok_or(LocalDefect::Boundary)?;
    for s in &strips {
        whole = whole.union(s.cover);
    }
    // Each spoke run on to its moved ends.
    let mut spoked: BTreeSet<EdgeId> = BTreeSet::new();
    let run_on = || {
        let ends = shape.ends.values().flat_map(|e| {
            let [(s0, _), (s1, _)] = e.spokes;
            [(e.run.from, s0), (e.run.to, s1)]
        });
        shape.spokes.values().map(|x| (x.0, x.1)).chain(ends)
    };
    for (_, s) in run_on() {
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
            whole = whole.union(extra);
        }
        for (v, _) in run_on().filter(|x| x.1 == s) {
            let (Some((_, on)), Some(b)) = (goes.get(&v), spoke_change(work, (s, v), curve, ivl)?)
            else {
                continue;
            };
            for &i in on {
                if let Some(x) = strips.get_mut(i) {
                    x.cover = x.cover.union(b);
                }
            }
        }
        plan.spokes.insert(s, (curve.clone(), ivl));
    }
    for (curve, ivl, ends, ..) in made {
        plan.edges.push((curve, ivl, ends));
    }
    // Each neighbour grows to its new edges and over its spokes' added parts.
    let mut grown = Vec::with_capacity(2 * strips.len());
    for (i, s) in strips.iter().enumerate() {
        grown.extend(s.between.map(|n| (vec![n], vec![base + i])));
    }
    // A face a round ended on grows (or loses) over its two spokes' change alone.
    for End { run, .. } in shape.ends.values() {
        grown.push((vec![run.n], Vec::new()));
        plan.touched.insert(run.n);
        if shape.planes.contains_key(&run.n) {
            plan.apart.insert(run.n, None);
        }
        let ed = plan.edits.entry((run.n, run.lp)).or_default();
        ed.out.extend(run.pos.iter().copied());
    }
    planned_reach(work, faces, (&grown, &spoked), limits, plan)?;
    for (_, (p, ends)) in fresh {
        plan.fresh.push((p, ends));
    }
    moved.retain(|v, _| !plan.merges.contains_key(v));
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
                uses: ring.into_iter().map(|(i, s)| (Ins::New(i), s)).collect(),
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
            let first = *nth(&r.pos, 0)?;
            ed.new.entry(first).or_default().push((Ins::New(u.0), u.1));
        }
    }
    Ok(Cover {
        whole,
        strips,
        at: goes,
        // An end's strip lies in its round's box where it is flat.
        torn: torn
            || shape
                .ends
                .values()
                .any(|e| !shape.planes.contains_key(&e.run.n)),
    })
}

/// The deleted face across the use at `pos` of `run`'s loop.
fn across(
    body: &scx_brep::Brep,
    gone: &BTreeSet<FaceId>,
    run: &Run,
    pos: usize,
) -> Result<FaceId, LocalError> {
    let face = body.face(run.n).ok_or_else(|| absent(run.n.into()))?;
    let u = face
        .record()
        .loops
        .get(run.lp)
        .and_then(|l| l.uses.get(pos))
        .ok_or(LocalDefect::Boundary)?;
    let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
    edge.fins()
        .map(|f| f.face)
        .find(|f| gone.contains(f))
        .ok_or_else(|| LocalDefect::Boundary.into())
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
