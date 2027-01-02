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
//! carries no run (a ball corner between three rounds) only goes, and so does one that carries a
//! single run between two rounds' runs on the same neighbour (the turn two rounds make round an
//! edge standing on the face they share, a slot's floor and wall rounded against the block's
//! end): its run closes to their junction. A round that runs on past such an edge over the next
//! neighbour, to the round it meets there, carries a third run on it, which goes with that round's
//! ([`join_ends`]). Each junction of two runs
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
//! A neighbour's own seam that ends on a round's contact ends on the new edge instead, which is cut there,
//! whether the round is one face along it or two that meet at the seam (an oval's wall, issue 2830). Where
//! the neighbours' section is a closed spline that starts and ends at that seam, the two sides of the cut
//! are two stretches of it ([`legs`]).
//!
//! A chain of rounds that stops on a face at each end (a slot's edges rounded but for the one along
//! its far wall) closes too: the face it stops on loses that run, and the two edges that came to the
//! round's end there run on to one point, where the chain's new edge ends ([`take_stops`]).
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
//! **Not built.** A deleted face with runs of more than two neighbours, or of one that is no turn, a junction
//! between two neighbours with no single spoke or with different faces across, a neighbour on a
//! surface neither analytic nor NURBS (a procedural one not exactly its net): `None`, and the
//! caller keeps its refusal. A whole loop that is a hole (a face's hole loop lost to its rim's rounds) is
//! `None` too but where two of the rounds turn a corner in a patch or one runs on past it, decided on shape: the band closure (`banded`, the rim's rounds between that
//! loop and the hole's walls) closes it, for holes of lines, arcs and splines alike, to the
//! pin's cavities (offset-drop-6). A NURBS neighbour meets the others by section and its
//! crossings, as an analytic one does (PF1943: a spline prism rounded on every edge, shelled
//! past its rounds).

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_brep::{EdgeId, EdgeShape, FaceId, FaceRecord, VertexId};
use scx_curve::Curve;
use scx_curve::Line;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::{
    ArcRun, Bound, CurveError, DeleteRefusal, DeleteUnsupported, Ins, NewLoop, NoClosure, Plan,
    Reach, arc, edge_middle, gap_box, gap_face, nearest_run_over, nth, planned_reach, span_of,
};
use crate::blend::is_rail;
use crate::error::{LocalDefect, LocalError};
use crate::motion::TANGENT_ANGLE;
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
    /// The uses on this run of deleted faces other than its own, at a corner ([`shape`]): a turn's,
    /// or the end of the round it meets there. They go with it.
    beside: Vec<usize>,
    /// The old vertices between those and its own, and whether each is at `from`.
    inner: Vec<(VertexId, bool)>,
    /// The deleted faces along its first use and its last.
    gaps: [FaceId; 2],
}

/// A unit for the next step of a walk, and a poll of the stop, before it is read.
///
/// # Errors
///
/// A stop or a spent budget.
pub(super) fn pay(work: &mut Work<'_, '_>) -> Result<(), LocalError> {
    work.stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(work.budget.charge(1).map_err(CurveError::Exhausted)?)
}

/// A junction's three faces, sorted.
type Triple = [FaceId; 3];

/// A spoke's end: the vertex, the spoke, and the face it runs on to.
type SpokeEnd = (VertexId, EdgeId, FaceId);

/// A junction: its three faces, and which of their points it is.
type Key = (Triple, usize);

/// A new edge by its two faces and its two junctions, each pair sorted.
type EdgeKey = ((FaceId, FaceId), Key, Key);

/// A new edge as first read: its index, or its pieces' where seams cut it, the way it runs, and the junctions at its two ends.
type Seen = (Vec<usize>, Key, Key);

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
///
/// Without `last` it takes the plain shapes alone: every deleted face between two neighbours, no three faces
/// met twice, no neighbour's seam on a rail, no whole loop a hole. The others (a corner's patch, a round that
/// runs on past its corner, a chain that stops) are `None` then, as the closures after this one build some
/// of them; the caller asks again with `last` where none does.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    (limits, last): (&BTreeMap<FaceId, Length>, bool),
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let Some(shape) = shape(work, faces, cycles, last, plan)? else {
        return Ok(None);
    };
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
    /// Whether some old vertex became two points, or the pieces are not shown for another reason.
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
                        union_find::join(&mut group, *curved.entry(n).or_insert(i), i);
                    }
                    _ => return Ok(None),
                }
            }
        }
        let mut out: BTreeMap<usize, Extent3d> = BTreeMap::new();
        for (i, b) in boxes.into_iter().enumerate() {
            out.entry(union_find::root(&mut group, i))
                .and_modify(|x| *x = x.union(b))
                .or_insert(b);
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
    spokes: BTreeMap<Triple, Vec<SpokeEnd>>,
    /// The junction each spoke's vertex is, and the vertices of a junction where two deleted faces
    /// meet: which of a triple's spokes a corner beside them is ([`Shape::spoke_at`]).
    corners: BTreeMap<VertexId, Triple>,
    meets: BTreeMap<(Triple, [FaceId; 2]), Vec<VertexId>>,
    /// The seams of a neighbour that end on a round's rail, by the round's two neighbours, and the uses
    /// past them.
    seams: BTreeMap<(FaceId, FaceId), Vec<SpokeEnd>>,
    past: BTreeSet<(FaceId, usize, usize)>,
    /// Whether the other closures have declined ([`close`]).
    last: bool,
    folds: BTreeMap<VertexId, Fold>,
    /// The whole loops that are holes of their face.
    holes: BTreeSet<(FaceId, usize)>,
}

/// The two deleted faces that meet at the end of `a` and the start of `b`, sorted.
fn met(a: &Run, b: &Run) -> [FaceId; 2] {
    let mut two = [a.gaps[1], b.gaps[0]];
    two.sort();
    two
}

impl Shape {
    /// The spoke whose end the junction `t` of `a` and `b` is; `None` where the triple has no spoke. The
    /// junction's own vertex, or the one vertex of the triple where the same two deleted faces meet: the
    /// cycles border one gap, so that corner is this one, seen from the face across it. Never the nearest,
    /// nor the first: a triple can meet twice, alike.
    ///
    /// # Errors
    ///
    /// [`DeleteUnsupported::Interacting`] where none or several are.
    fn spoke_at(&self, t: Triple, a: &Run, b: &Run) -> Result<Option<VertexId>, LocalError> {
        let Some(ends) = self.spokes.get(&t) else {
            return Ok(None);
        };
        if self.corners.get(&a.to) == Some(&t) {
            return Ok(Some(a.to));
        }
        match (
            self.meets.get(&(t, met(a, b))).map(Vec::as_slice),
            &ends[..],
        ) {
            (Some(&[v]), _) => Ok(Some(v)),
            (None, &[(v, ..)]) if !self.last => Ok(Some(v)),
            _ => Err(DeleteUnsupported::Interacting { face: a.n }.into()),
        }
    }
}

/// Where a chain of rounds stops on a face: the uses of its loop along the last round, and their two
/// ends, the way out.
struct Stop {
    face: FaceId,
    lp: usize,
    pos: Vec<usize>,
    ends: [VertexId; 2],
}

/// The end of a chain: its two faces' edge ends on the stop's face, where the stop's two spokes meet.
/// The first is a spoke as any other; `other` is the second, its vertex merged into the first's.
struct Fold {
    stop: Stop,
    t: Triple,
    other: SpokeEnd,
}

/// The shape test: topology and surface kinds, no geometry built. Where a deleted face has more than two
/// neighbours, whether each of its runs goes along it is read too ([`along`]).
fn shape(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    last: bool,
    plan: &Plan,
) -> Result<Option<Shape>, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut planes: BTreeMap<FaceId, (Vec3, f64)> = BTreeMap::new();
    // Each cycle's runs by deleted face, the way out.
    let mut by_gap: Vec<(bool, Vec<(Run, FaceId)>)> = Vec::new();
    // Whether a whole loop is a hole: for the band ([`super::banded`]), unless the rounds meet at a corner
    // no band closes.
    let mut holes: BTreeSet<(FaceId, usize)> = BTreeSet::new();
    for c in cycles {
        pay(work)?;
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
                if !last {
                    return Ok(None);
                }
                holes.insert((b0.face, b0.lp));
            }
        }
        let mut runs: Vec<(Run, FaceId)> = Vec::new();
        for b in c {
            pay(work)?;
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
                        beside: Vec::new(),
                        inner: Vec::new(),
                        gaps: [g, g],
                    },
                    g,
                )),
            }
        }
        wrap(&mut runs, |a, b| a.0.n == b.0.n && a.1 == b.1);
        by_gap.push((whole, runs));
    }
    // Each deleted face's neighbours: exactly two.
    let mut on = neighbours(&by_gap, &mut || pay(work))?;
    if !last && on.values().any(|s| s.len() != 2) {
        return Ok(None);
    }
    let mut stops: Vec<Stop> = Vec::new();
    let mut joined = false;
    if on.values().any(|s| s.len() > 2) {
        // The runs across a round's end, not along it: of one that carries more than two.
        let mut across: BTreeSet<EdgeId> = BTreeSet::new();
        for (r, g) in by_gap.iter().flat_map(|(_, runs)| runs) {
            pay(work)?;
            if on.get(g).is_some_and(|s| s.len() > 2) && !along(work, r, *g)? {
                across.insert(r.edge);
            }
        }
        for (_, runs) in &mut by_gap {
            let step = &mut || pay(work);
            let Some(out) = take_stops(runs, &across, step)? else {
                return Ok(None);
            };
            stops.extend(out);
            let Some(any) = join_ends(runs, &across, step)? else {
                return Ok(None);
            };
            joined |= any;
        }
        on = neighbours(&by_gap, &mut || pay(work))?;
    }
    // A patch where two rounds turn a corner of the face they both roll on carries one run, on
    // that face, between theirs: it closes to the corner.
    let Some(turns) = turned(&by_gap, &on, &mut || pay(work))? else {
        return Ok(None);
    };
    if !holes.is_empty() && turns.is_empty() && !joined {
        return Ok(None);
    }
    // Then by neighbour across.
    let mut rings: Vec<(bool, Vec<Run>)> = Vec::new();
    for (whole, mut runs) in by_gap {
        // A turn's uses go with the run before it, so a cycle starts on a round's run.
        if let Some(start) = runs.iter().position(|(_, g)| !turns.contains(g)) {
            runs.rotate_left(start);
        }
        let mut out: Vec<Run> = Vec::new();
        for (mut r, g) in runs {
            pay(work)?;
            if turns.contains(&g) {
                let before = out.last_mut().ok_or(LocalDefect::Boundary)?;
                before.beside.extend(r.pos);
                continue;
            }
            r.m = on
                .get(&g)
                .and_then(|s| s.iter().copied().find(|&x| x != r.n))
                .ok_or(LocalDefect::Boundary)?;
            match out.last_mut() {
                Some(o) if o.n == r.n && o.m == r.m => {
                    o.to = r.to;
                    o.gaps[1] = r.gaps[1];
                    o.pos.extend(r.pos);
                    o.beside.extend(r.beside);
                    o.inner.extend(r.inner);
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
    let mut spokes: BTreeMap<Triple, Vec<SpokeEnd>> = BTreeMap::new();
    let mut corners: BTreeMap<VertexId, Triple> = BTreeMap::new();
    let mut meets: BTreeMap<(Triple, [FaceId; 2]), Vec<VertexId>> = BTreeMap::new();
    let mut ends: BTreeSet<VertexId> = BTreeSet::new();
    let mut folds: BTreeMap<VertexId, Fold> = BTreeMap::new();
    let mut stops: BTreeMap<[VertexId; 2], Stop> = stops.into_iter().map(|s| (s.ends, s)).collect();
    for (_, runs) in &rings {
        let k = runs.len();
        for i in 0..k {
            pay(work)?;
            let (a, b) = (nth(runs, i)?, nth(runs, (i + 1) % k)?);
            if a.n == b.n {
                if a.m == b.m {
                    return Ok(None);
                }
                continue;
            }
            // A chain's end: both runs are of its last round, whose stop is out ([`take_stops`]).
            if a.to != b.from {
                let Some(stop) = stops.remove(&[a.to, b.from]) else {
                    return Ok(None);
                };
                if a.m != b.n || b.m != a.n {
                    return Ok(None);
                }
                let (Some(s1), Some(s2)) = (
                    spoke(work, &gone, a.to, [a.n, stop.face])?,
                    spoke(work, &gone, b.from, [b.n, stop.face])?,
                ) else {
                    return Ok(None);
                };
                let t = triple(a.n, b.n, stop.face);
                if !ends.insert(a.to) || !ends.insert(b.from) {
                    return Ok(None);
                }
                spokes.entry(t).or_default().push((a.to, s1, b.n));
                corners.insert(a.to, t);
                meets.entry((t, met(a, b))).or_default().push(a.to);
                let other = (b.from, s2, a.n);
                folds.insert(a.to, Fold { stop, t, other });
                continue;
            }
            if a.m != b.m {
                return Ok(None);
            }
            let Some(s) = spoke(work, &gone, a.to, [a.n, b.n])? else {
                return Ok(None);
            };
            if !ends.insert(a.to) {
                return Ok(None);
            }
            // (a slot in a ball: its floor and a wall meet the ball at both ends)
            let t = triple(a.n, b.n, a.m);
            corners.insert(a.to, t);
            meets.entry((t, met(a, b))).or_default().push(a.to);
            let at = spokes.entry(t).or_default();
            at.push((a.to, s, a.m));
            if !last && at.len() > 1 {
                return Ok(None);
            }
        }
    }
    // One cycle closes here only as a chain that stops at both ends; a stop no junction took is of
    // another shape.
    if !stops.is_empty() || (cycles.len() == 1 && folds.is_empty()) {
        return Ok(None);
    }
    // A neighbour's own seam that ends on a rail is cut in there again on the new edge.
    let mut seams: BTreeMap<(FaceId, FaceId), Vec<SpokeEnd>> = BTreeMap::new();
    let mut past = BTreeSet::new();
    for c in cycles {
        for (a, b) in c.iter().zip(c.iter().cycle().skip(1)) {
            pay(work)?;
            if a.face != b.face || a.to != b.from {
                continue;
            }
            let Some(s) = spoke(work, &gone, a.to, [a.face; 2])? else {
                continue;
            };
            if !last {
                return Ok(None);
            }
            // (the seam may part the round too, its two pieces between the same two neighbours: an oval's)
            let across = |g: FaceId| on.get(&g)?.iter().copied().find(|&x| x != a.face);
            let (g, h) = (gap_face(body, &gone, *a)?, gap_face(body, &gone, *b)?);
            let Some(m) = across(g).filter(|&m| across(h) == Some(m)) else {
                return Ok(None);
            };
            let pair = (a.face.min(m), a.face.max(m));
            seams.entry(pair).or_default().push((a.to, s, m));
            past.insert((b.face, b.lp, b.pos));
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
        corners,
        meets,
        seams,
        past,
        last,
        folds,
        holes,
    }))
}

/// The one edge at `v` clear of the gap, a curve between the faces `of`.
fn spoke(
    work: &mut Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    v: VertexId,
    of: [FaceId; 2],
) -> Result<Option<EdgeId>, LocalError> {
    let body = work.body;
    let at = body.vertex(v).ok_or_else(|| absent(v.into()))?;
    let mut off = None;
    for e in at.edges() {
        let mut clear = true;
        for f in e.fins() {
            pay(work)?;
            clear &= !gone.contains(&f.face);
        }
        if clear && off.replace(e.id()).is_some() {
            return Ok(None);
        }
    }
    let Some(s) = off else {
        return Ok(None);
    };
    let fins = work.fins(s)?;
    let e = body.edge(s).ok_or_else(|| absent(s.into()))?;
    let curve = matches!(e.geometry().shape, EdgeShape::Curve { .. });
    Ok((curve && (fins == of || fins == [of[1], of[0]])).then_some(s))
}

/// Each cycle's runs with the deleted face along each, and whether it is a whole loop.
type ByGap = [(bool, Vec<(Run, FaceId)>)];

/// The neighbours of each deleted face.
///
/// # Errors
///
/// Those of `step`, asked once a run.
fn neighbours(
    by_gap: &ByGap,
    step: &mut dyn FnMut() -> Result<(), LocalError>,
) -> Result<BTreeMap<FaceId, BTreeSet<FaceId>>, LocalError> {
    let mut on: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for (r, g) in by_gap.iter().flat_map(|(_, runs)| runs) {
        step()?;
        on.entry(*g).or_default().insert(r.n);
    }
    Ok(on)
}

/// The run before the `i`th of a cycle, that one, and the one after it.
fn round_about<T>(runs: &[T], i: usize) -> Option<[&T; 3]> {
    let k = runs.len();
    let at = |j: usize| runs.get(j % k);
    (k > 0)
        .then(|| Some([at(i + k - 1)?, at(i)?, at(i + 1)?]))
        .flatten()
}

/// Whether the runs `out` of a cycle can all go: no two are neighbours, so each was told from runs that stay
/// and the order they are read in is no matter, and three or more stay.
fn apart(out: &BTreeSet<usize>, k: usize) -> bool {
    out.is_empty() || (k >= out.len() + 3 && out.iter().all(|&i| !out.contains(&((i + 1) % k))))
}

/// Takes the runs a chain of rounds stops on out of a cycle: a run on the face the last round ends at,
/// between that round's two own. `None` where two such runs hang on each other.
///
/// # Errors
///
/// Those of `step`, asked once a run.
fn take_stops(
    runs: &mut Vec<(Run, FaceId)>,
    across: &BTreeSet<EdgeId>,
    step: &mut dyn FnMut() -> Result<(), LocalError>,
) -> Result<Option<Vec<Stop>>, LocalError> {
    let k = runs.len();
    let mut out: BTreeSet<usize> = BTreeSet::new();
    for i in 0..k {
        step()?;
        let Some([(a, ga), (own, g), (b, gb)]) = round_about(runs, i) else {
            continue;
        };
        let last = ga == g && gb == g && a.n != b.n && a.n != own.n && b.n != own.n;
        if k >= 4 && last && across.contains(&own.edge) {
            out.insert(i);
        }
    }
    if !apart(&out, k) {
        return Ok(None);
    }
    let mut stops = Vec::with_capacity(out.len());
    let mut kept = Vec::with_capacity(k - out.len());
    for (i, (r, g)) in core::mem::take(runs).into_iter().enumerate() {
        if out.contains(&i) {
            stops.push(Stop {
                face: r.n,
                lp: r.lp,
                pos: r.pos,
                ends: [r.from, r.to],
            });
        } else {
            kept.push((r, g));
        }
    }
    *runs = kept;
    Ok(Some(stops))
}

/// Where two rounds do not come to the edge they turn at together, the one runs on past it over the
/// next neighbour until it meets the other: a slot's wall and floor rounded against a ball. It
/// then carries a third run, on that neighbour, between its own run and the other round's there.
/// That run, one of those `across` a round, goes with the other round's, which so reaches the edge
/// between the two neighbours. Whether any did; `None` where two such runs hang on each other.
///
/// # Errors
///
/// Those of `step`, asked once a run.
fn join_ends(
    runs: &mut Vec<(Run, FaceId)>,
    across: &BTreeSet<EdgeId>,
    step: &mut dyn FnMut() -> Result<(), LocalError>,
) -> Result<Option<bool>, LocalError> {
    let k = runs.len();
    // Each run that goes, and whether to the one after it.
    let mut out: BTreeMap<usize, bool> = BTreeMap::new();
    for i in 0..k {
        step()?;
        let Some([before, own, after]) = round_about(runs, i) else {
            continue;
        };
        let third = k > 3 && across.contains(&own.0.edge);
        // own run on one side, the other round's on this neighbour on the other
        let past = |a: &(Run, FaceId), b: &(Run, FaceId)| {
            third && a.1 == own.1 && a.0.n != own.0.n && b.0.n == own.0.n && b.1 != own.1
        };
        let (to_next, to_last) = (past(before, after), past(after, before));
        if to_next != to_last {
            out.insert(i, to_next);
        }
    }
    if !apart(&out.keys().copied().collect(), k) {
        return Ok(None);
    }
    if out.is_empty() {
        return Ok(Some(false));
    }
    let mut slots: Vec<Option<(Run, FaceId)>> =
        core::mem::take(runs).into_iter().map(Some).collect();
    for (i, to_next) in out {
        step()?;
        let j = if to_next {
            (i + 1) % k
        } else {
            (i + k - 1) % k
        };
        let gone = slots.get_mut(i).and_then(Option::take);
        let (Some((gone, _)), Some(Some((r, _)))) = (gone, slots.get_mut(j)) else {
            return Err(LocalDefect::Boundary.into());
        };
        r.inner.push(if to_next {
            (core::mem::replace(&mut r.from, gone.from), true)
        } else {
            (core::mem::replace(&mut r.to, gone.to), false)
        });
        r.beside.extend(gone.pos);
    }
    *runs = slots.into_iter().flatten().collect();
    Ok(Some(true))
}

/// Whether run `r` goes along the round `g`, as its rails do, and not across its end: told by its curve on
/// a cylinder or a torus ([`is_rail`]); on any other surface by the two faces' normals at its middle, within
/// the angle a rail is tangent to ([`TANGENT_ANGLE`]).
fn along(work: &mut Work<'_, '_>, r: &Run, g: FaceId) -> Result<bool, LocalError> {
    pay(work)?;
    let edge = work
        .body
        .edge(r.edge)
        .ok_or_else(|| absent(r.edge.into()))?;
    let round = work.body.face(g).ok_or_else(|| absent(g.into()))?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(false);
    };
    if matches!(round.surface(), Surface::Cylinder(_) | Surface::Torus(_)) {
        return Ok(is_rail(round.surface(), curve, work.tol));
    }
    let middle = curve.point(interval.mid());
    let mut normals = Vec::with_capacity(2);
    for f in [g, r.n] {
        let surface = work.surface_of(f)?.clone();
        let (uv, _) = work.foot(&surface, middle)?;
        normals.push(surface.normal(uv, [Approach::Above; 2]));
    }
    let [Some(a), Some(b)] = normals[..] else {
        return Ok(false);
    };
    Ok(a.as_vec().cross(b.as_vec()).length() <= TANGENT_ANGLE)
}

/// The deleted faces that are turns, of those without two neighbours in `on`; `None` where one of these
/// is no turn. A turn carries one run in all, and the runs either side of that one are its neighbour's too,
/// each along a round (a deleted face with runs of two neighbours) to another neighbour across.
///
/// # Errors
///
/// Those of `step`, asked once a run and once a face.
fn turned(
    by_gap: &ByGap,
    on: &BTreeMap<FaceId, BTreeSet<FaceId>>,
    step: &mut dyn FnMut() -> Result<(), LocalError>,
) -> Result<Option<BTreeSet<FaceId>>, LocalError> {
    let mut turns: BTreeSet<FaceId> = BTreeSet::new();
    let mut odd: BTreeMap<FaceId, Vec<(usize, usize)>> = BTreeMap::new();
    for (g, s) in on {
        step()?;
        if s.len() != 2 {
            odd.insert(*g, Vec::new());
        }
    }
    if odd.is_empty() {
        return Ok(Some(turns));
    }
    for (c, (_, runs)) in by_gap.iter().enumerate() {
        for (i, (_, g)) in runs.iter().enumerate() {
            step()?;
            if let Some(at) = odd.get_mut(g) {
                at.push((c, i));
            }
        }
    }
    let round = |r: &(Run, FaceId)| {
        let two = on.get(&r.1).filter(|s| s.len() == 2)?;
        two.iter().copied().find(|&f| f != r.0.n)
    };
    for (g, at) in odd {
        step()?;
        let [(c, i)] = at[..] else {
            return Ok(None);
        };
        let Some([a, own, b]) = by_gap.get(c).and_then(|(_, runs)| round_about(runs, i)) else {
            return Ok(None);
        };
        let same = a.0.n == own.0.n && b.0.n == own.0.n;
        if !same || !matches!((round(a), round(b)), (Some(x), Some(y)) if x != y) {
            return Ok(None);
        }
        turns.insert(g);
    }
    Ok(Some(turns))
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
        self.gaps[0] = before.gaps[0];
        let mut pos = before.pos;
        pos.append(&mut self.pos);
        self.pos = pos;
        self.edge = before.edge;
        self.beside.extend(before.beside);
        self.inner.extend(before.inner);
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
    let seams = shape.seams.values().flatten();
    for &(v, s, m) in shape.spokes.values().flatten().chain(seams) {
        pay(work)?;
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
    // A chain's end: its second spoke comes to the same point, or the three faces have no corner.
    let mut folded: BTreeMap<VertexId, Point3> = BTreeMap::new();
    for (first, fold) in &shape.folds {
        let (v, s, m) = fold.other;
        let to = *moved.get(first).ok_or(LocalDefect::Boundary)?;
        let EdgeShape::Curve { curve, .. } = &body
            .edge(s)
            .ok_or_else(|| absent(s.into()))?
            .geometry()
            .shape
        else {
            return Err(absent(s.into()));
        };
        let surf = work.surface_of(m)?.exact().into_owned();
        let p = work.hit(curve, &surf, point(v)?, &corners)?;
        if p.is_none_or(|p| p.distance(to) > tol) {
            return Err(refuse(NoClosure::NoMeet));
        }
        folded.insert(v, to);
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
    // The spokes' ends among them.
    let mut kept: BTreeMap<Key, VertexId> = BTreeMap::new();
    let mut keys: Vec<Vec<Key>> = Vec::with_capacity(shape.rings.len());
    for (_, runs) in &shape.rings {
        let k = runs.len();
        let mut ring = Vec::with_capacity(k);
        for i in 0..k {
            pay(work)?;
            let (a, b) = (nth(runs, i)?, nth(runs, (i + 1) % k)?);
            let t = if a.n == b.n {
                triple(a.n, a.m, b.m)
            } else if let Some(fold) = shape.folds.get(&a.to) {
                fold.t
            } else {
                triple(a.n, b.n, a.m)
            };
            let spoked = shape.spoke_at(t, a, b)?;
            let p = if let Some(v) = spoked {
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
            let mut near = None;
            for (w, q) in seen.iter().enumerate() {
                pay(work)?;
                // (two of them within the tolerance: which it is hangs on the order they came in)
                if q.distance(p) <= tol && near.replace(w).is_some() {
                    return Err(DeleteUnsupported::Interacting { face: a.n }.into());
                }
            }
            let which = near.unwrap_or(seen.len());
            if near.is_none() {
                seen.push(p);
            }
            // One spoke a point: two that end within the tolerance of each other are two corners still.
            if let Some(v) = spoked
                && kept.insert((t, which), v).is_some_and(|w| w != v)
            {
                return Err(DeleteUnsupported::Interacting { face: a.n }.into());
            }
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
    // (or a chain stops on a face that is no plane, whose part there is in no piece's box)
    let mut torn = !shape.seams.is_empty()
        || (shape.folds.values()).any(|f| !shape.planes.contains_key(&f.stop.face));
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut uses: Vec<Vec<Vec<(usize, Sense)>>> = Vec::new();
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
                    // The curve, its legs (two where the run goes over the ends of a closed spline, which
                    // has no parameter for that), and the seam that stands there.
                    let (curve, legs, shut) = if shape.planes.contains_key(&r.n)
                        && shape.planes.contains_key(&r.m)
                    {
                        let line = Line::through(p0, p1).map_err(|_| refuse(NoClosure::NoMeet))?;
                        (
                            Curve::Line(line),
                            vec![Extent1d::new(0.0, 1.0).ok_or(LocalDefect::Boundary)?],
                            None,
                        )
                    } else {
                        let c = section(work, r, p0, p1, &corners)?
                            .ok_or_else(|| refuse(NoClosure::NoMeet))?;
                        let near = edge_middle(body, r.edge)?;
                        let mut seams = Vec::new();
                        for (v, ..) in shape.seams.get(&pair).into_iter().flatten() {
                            pay(work)?;
                            seams.push((*v, *moved.get(v).ok_or(LocalDefect::Boundary)?));
                        }
                        legs(work, &c, [p0, p1], near, &seams)?
                            .ok_or_else(|| refuse(NoClosure::NoMeet))?
                    };
                    // Each piece: its interval, its ends, and the seams' vertices at them.
                    let mut pieces: Vec<(Extent1d, [Point3; 2], [VertexId; 2])> = Vec::new();
                    let (mut p, mut start) = (p0, first);
                    for (i, leg) in legs.iter().enumerate() {
                        let (to, end) =
                            shut.filter(|_| i == 0).map_or((p1, first), |(v, q)| (q, v));
                        let mut stops: Vec<(f64, VertexId, Point3)> = Vec::new();
                        for (v, ..) in shape.seams.get(&pair).into_iter().flatten() {
                            pay(work)?;
                            let q = moved.get(v).copied().ok_or(LocalDefect::Boundary)?;
                            if let Some(t) = within(work, (&curve, *leg), [p, to], q)? {
                                stops.push((t, *v, q));
                            }
                        }
                        stops.sort_by(|a, b| a.0.total_cmp(&b.0));
                        stops.push((leg.max(), end, to));
                        let mut from = leg.min();
                        for (t, v, q) in stops {
                            let piece = Extent1d::new(from, t).ok_or(LocalDefect::Boundary)?;
                            pieces.push((piece, [p, q], [start, v]));
                            (from, p, start) = (t, q, v);
                        }
                    }
                    let last = pieces.len().saturating_sub(1);
                    let mut idxs = Vec::with_capacity(pieces.len());
                    for (k, (piece, [p, q], mut ends)) in pieces.into_iter().enumerate() {
                        let idx = made.len();
                        for (slot, t, here) in [(0, t0, k == 0), (1, t1, k == last)] {
                            if !here {
                                continue;
                            }
                            if let Some(v) = kept.get(&t) {
                                if let Some(e) = ends.get_mut(slot) {
                                    *e = *v;
                                }
                            } else {
                                let at = if slot == 0 { p0 } else { p1 };
                                let fresh = fresh.entry(t).or_insert_with(|| (at, Vec::new()));
                                fresh.1.push((base + idx, slot));
                            }
                        }
                        strips.push(Strip {
                            cover: work.held.curve(&curve, piece.min(), piece.max())?,
                            over: BTreeSet::new(),
                            between: [r.n, r.m],
                        });
                        made.push((curve.clone(), piece, ends, p, q));
                        idxs.push(idx);
                    }
                    edges.insert(key, (idxs, t0, t1));
                    Sense::Forward
                }
                Some((idxs, s0, s1)) => {
                    // The other side runs it backwards, through the same triples.
                    if (*s0, *s1) != (t1, t0) {
                        return Err(DeleteUnsupported::Interacting { face: r.n }.into());
                    }
                    let last = idxs.last().ok_or(LocalDefect::Boundary)?;
                    let (p0, p1) = (nth(&made, *nth(idxs, 0)?)?.3, nth(&made, *last)?.4);
                    if (p0 - p1).dot(b - a) <= 0.0 {
                        return Err(refuse(NoClosure::NoMeet));
                    }
                    Sense::Reversed
                }
            };
            let mut idxs = edges
                .get(&key)
                .map(|e| e.0.clone())
                .ok_or(LocalDefect::Boundary)?;
            if sense == Sense::Reversed {
                idxs.reverse();
            }
            // (the pieces' covers are not used apart where there are several)
            let idx = *nth(&idxs, 0)?;
            for &pos in &r.pos {
                pay(work)?;
                let g = across(body, &gone, r, pos)?;
                if let Some(s) = strips.get_mut(idx) {
                    s.over.insert(g);
                }
            }
            let inner = r
                .inner
                .iter()
                .map(|&(v, first)| (v, if first { t0 } else { t1 }));
            for (v, t) in [(r.from, t0), (r.to, t1)].into_iter().chain(inner) {
                let p = meet(t)?;
                let (q, on) = goes.entry(v).or_insert_with(|| (p, BTreeSet::new()));
                torn |= q.distance(p) > tol;
                on.insert(idx);
            }
            ring.push(idxs.into_iter().map(|i| (base + i, sense)).collect());
        }
        uses.push(ring);
    }
    // Every edge used twice.
    let mut count: BTreeMap<usize, usize> = BTreeMap::new();
    for ring in &uses {
        for (e, _) in ring.iter().flatten() {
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
    let mut others: Vec<SpokeEnd> = shape.folds.values().map(|f| f.other).collect();
    others.extend(shape.seams.values().flatten());
    let mut ends_of: BTreeMap<EdgeId, Vec<VertexId>> = BTreeMap::new();
    for &(v, s, _) in shape.spokes.values().flatten().chain(&others) {
        pay(work)?;
        ends_of.entry(s).or_default().push(v);
    }
    for &(_, s, _) in shape.spokes.values().flatten().chain(&others) {
        if !spoked.insert(s) {
            continue;
        }
        let edge = body.edge(s).ok_or_else(|| absent(s.into()))?;
        let EdgeShape::Curve { curve, .. } = &edge.geometry().shape else {
            return Err(absent(s.into()));
        };
        let [v0, v1] = edge.geometry().ends;
        let went = |v: VertexId| moved.get(&v).or_else(|| folded.get(&v)).copied();
        let at = |v: VertexId| went(v).map_or_else(|| point(v), Ok);
        let ivl =
            span_of(work, curve, at(v0)?, at(v1)?)?.ok_or_else(|| refuse(NoClosure::NoMeet))?;
        // Only the extension can encounter a new face. The old span
        // can reach a remote shelf well outside the healed region.
        if let Some(extra) = super::spoke_growth(body, work.held, s, curve, ivl, None)? {
            whole = whole.union(extra);
        }
        for &v in ends_of.get(&s).into_iter().flatten() {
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
    planned_reach(work, faces, (&grown, &spoked), limits, plan)?;
    for (_, (p, ends)) in fresh {
        plan.fresh.push((p, ends));
    }
    plan.points.extend(moved);
    for (&first, fold) in &shape.folds {
        plan.merges.insert(fold.other.0, first);
        let stop = &fold.stop;
        plan.touched.insert(stop.face);
        if shape.planes.contains_key(&stop.face) {
            plan.apart.insert(stop.face, None);
        }
        let ed = plan.edits.entry((stop.face, stop.lp)).or_default();
        ed.out.extend(stop.pos.iter().copied());
    }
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
                first: !shape.holes.contains(&(r.n, r.lp)),
                uses: ring
                    .into_iter()
                    .flatten()
                    .map(|(i, s)| (Ins::New(i), s))
                    .collect(),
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
            ed.out.extend(r.pos.iter().chain(&r.beside).copied());
            // Each piece of a new edge that the run's own seam cuts stands past that seam.
            let past = |p: usize| shape.past.contains(&(r.n, r.lp, p));
            let seams = r.pos.iter().skip(1).copied().filter(|&p| past(p));
            let mut places: Vec<usize> = std::iter::once(*nth(&r.pos, 0)?).chain(seams).collect();
            if places.len() == 1 {
                places.resize(u.len(), *nth(&r.pos, 0)?);
            }
            if places.len() != u.len() {
                return Err(DeleteUnsupported::Interacting { face: r.n }.into());
            }
            for (at, (i, s)) in places.into_iter().zip(u) {
                ed.new.entry(at).or_default().push((Ins::New(i), s));
            }
        }
    }
    Ok(Cover {
        whole,
        strips,
        at: goes,
        torn,
    })
}

/// A new edge's curve and its legs, and the seam that stands between two legs.
type Legs = (Curve, Vec<Extent1d>, Option<(VertexId, Point3)>);

/// The run of `c` between `ends` whose middle is nearest `near`. A closed spline has no parameter for a run
/// over its own two ends, as a section of an oval's wall has them at the wall's seam: where one of `seams`
/// stands there, within the tolerance of both, the run is two legs and the edge is cut between them.
/// Nothing is joined. `None` where the curve has no such run.
///
/// # Errors
///
/// A stop or a spent budget, and those of reading a point's foot.
fn legs(
    work: &mut Work<'_, '_>,
    c: &Curve,
    ends: [Point3; 2],
    near: Point3,
    seams: &[(VertexId, Point3)],
) -> Result<Option<Legs>, LocalError> {
    let tol = work.tol;
    let mut shut = None;
    if let Curve::Nurbs(n) = c {
        let [lo, hi] = [n.domain().min(), n.domain().max()].map(|t| c.point(t));
        for &(v, q) in seams {
            pay(work)?;
            if q.distance(lo) <= tol && q.distance(hi) <= tol && shut.replace((v, q)).is_some() {
                // (two seams at one point: which of them parts the edge is not told)
                return Ok(None);
            }
        }
    }
    let Some(at) = shut else {
        let one = arc(work, c, ends[0], ends[1], near)?;
        return Ok(one.map(|(c, ivl)| (c, vec![ivl], None)));
    };
    let run = nearest_run_over(work, (c, 2.0 * tol), ends[0], ends[1], &[near])?;
    Ok(match run {
        Some((ArcRun::Across { curve, tail, head }, _)) => {
            Some((Curve::Nurbs(curve), vec![tail, head], Some(at)))
        }
        Some((ArcRun::Direct(c, ivl), _)) => Some((c, vec![ivl], None)),
        None => None,
    })
}

/// Where `p` lies on the piece `ivl` of `curve` between its `ends`; `None` off it or at an end.
fn within(
    work: &mut Work<'_, '_>,
    (curve, ivl): (&Curve, Extent1d),
    ends: [Point3; 2],
    p: Point3,
) -> Result<Option<f64>, LocalError> {
    let tol = work.tol;
    let foot = work.foot_on(curve, p)?.foot().at;
    let period = curve.domain().period();
    let t = period.map_or(foot, |per| ivl.min() + (foot - ivl.min()).rem_euclid(per));
    let on = curve.point(t).distance(p) <= tol;
    let inside = ivl.min() < t && t < ivl.max() && ends.iter().all(|e| e.distance(p) > tol);
    Ok((on && inside).then_some(t))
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;

    use super::*;

    /// Faces, vertices and edges to name in cycles: those of a box.
    struct Names(Vec<FaceId>, Vec<VertexId>, Vec<EdgeId>);

    fn names() -> Names {
        let size = [1.0, 2.0, 3.0].map(Length::from_mm);
        let doc = Document::default();
        let made = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc));
        let b = made.unwrap().body;
        Names(
            b.faces().map(scx_brep::Face::id).collect(),
            b.vertices().map(scx_brep::Vertex::id).collect(),
            b.edges().map(scx_brep::Edge::id).collect(),
        )
    }

    impl Names {
        /// A cycle of runs, each its neighbour and the deleted face along it, by number.
        fn cycle(&self, runs: &[(usize, usize)]) -> Vec<(Run, FaceId)> {
            let k = runs.len();
            let run = |(i, &(n, g)): (usize, &(usize, usize))| {
                let r = Run {
                    n: self.0[n],
                    lp: 0,
                    m: self.0[n],
                    from: self.1[i],
                    to: self.1[(i + 1) % k],
                    pos: vec![i],
                    edge: self.2[i],
                    beside: Vec::new(),
                    inner: Vec::new(),
                    gaps: [self.0[g]; 2],
                };
                (r, self.0[g])
            };
            runs.iter().enumerate().map(run).collect()
        }

        fn shape(&self, ends: &[(usize, [usize; 2])], last: bool) -> Shape {
            let t = triple(self.0[0], self.0[1], self.0[2]);
            let mut meets: BTreeMap<_, Vec<VertexId>> = BTreeMap::new();
            for &(v, [g, h]) in ends {
                let mut two = [self.0[g], self.0[h]];
                two.sort();
                meets.entry((t, two)).or_default().push(self.1[v]);
            }
            let end = |&(v, _): &(usize, [usize; 2])| (self.1[v], self.2[v], self.0[2]);
            Shape {
                rings: Vec::new(),
                planes: BTreeMap::new(),
                spokes: [(t, ends.iter().map(end).collect())].into(),
                corners: ends.iter().map(|&(v, _)| (self.1[v], t)).collect(),
                meets,
                seams: BTreeMap::new(),
                past: BTreeSet::new(),
                last,
                folds: BTreeMap::new(),
                holes: BTreeSet::new(),
            }
        }
    }

    /// A step that gives out after `limit`, and how often it was asked.
    fn within<T>(
        limit: usize,
        ask: impl FnOnce(&mut dyn FnMut() -> Result<(), LocalError>) -> Result<T, LocalError>,
    ) -> (Result<T, LocalError>, usize) {
        let mut n = 0;
        let made = ask(&mut || {
            n += 1;
            if n > limit {
                Err(LocalError::Stopped)
            } else {
                Ok(())
            }
        });
        (made, n)
    }

    /// The faces and vertices of a cycle, from its lowest edge on: the same for every start.
    fn told(runs: &[(Run, FaceId)]) -> Vec<(FaceId, VertexId, VertexId, usize)> {
        let k = runs.len();
        let first = (0..k).min_by_key(|&i| runs[i].0.edge).unwrap_or(0);
        (0..k)
            .map(|i| &runs[(first + i) % k].0)
            .map(|r| (r.n, r.from, r.to, r.beside.len()))
            .collect()
    }

    /// The runs a chain stops on, and those that join the next round's, are told from the cycle as it came:
    /// the same ones for every start and for the cycle read the other way. Each run is paid for, and a step
    /// that gives out ends the walk there.
    #[test]
    fn the_runs_taken_out_of_a_cycle_do_not_hang_on_its_start() {
        let x = names();
        // round 4 stops on face 3 between its own 0 and 1; round 5 between 1 and 0
        let stopped = [(0, 4), (3, 4), (1, 4), (1, 5), (2, 5), (0, 5)];
        // round 4, between 0 and 1, runs on over 2 to round 5's run there
        let joined = [(0, 4), (2, 4), (2, 5), (1, 5), (1, 4)];
        for turned_round in [false, true] {
            let mut want = None;
            for start in 0..6 {
                let mut runs = x.cycle(&stopped);
                if turned_round {
                    runs.reverse();
                }
                let across = [1, 4].map(|i| x.2[i]).into();
                runs.rotate_left(start);
                let whole = runs.clone();
                let (out, paid) = within(usize::MAX, |s| take_stops(&mut runs, &across, s));
                let mut out: Vec<_> = out.unwrap().unwrap().iter().map(|s| s.ends).collect();
                out.sort();
                assert_eq!((out.len(), runs.len(), paid), (2, 4, 6));
                let got = (out, told(&runs));
                assert_eq!(
                    *want.get_or_insert_with(|| got.clone()),
                    got,
                    "from {start}"
                );
                for limit in 0..paid {
                    let mut runs = whole.clone();
                    let (out, n) = within(limit, |s| take_stops(&mut runs, &across, s));
                    assert!(matches!(out, Err(LocalError::Stopped)));
                    assert_eq!((n, runs.len()), (limit + 1, 6));
                }
            }
            let mut want = None;
            for start in 0..5 {
                let mut runs = x.cycle(&joined);
                if turned_round {
                    runs.reverse();
                }
                runs.rotate_left(start);
                let across = [x.2[1]].into();
                let (any, paid) = within(usize::MAX, |s| join_ends(&mut runs, &across, s));
                assert_eq!((any.unwrap(), runs.len(), paid), (Some(true), 4, 6));
                let got = told(&runs);
                assert_eq!(
                    *want.get_or_insert_with(|| got.clone()),
                    got,
                    "from {start}"
                );
            }
        }
    }

    /// Two runs next to each other would both go: which one goes first would tell what is left, so the
    /// shape is declined.
    #[test]
    fn two_runs_that_hang_on_each_other_are_declined() {
        let x = names();
        let across: BTreeSet<EdgeId> = x.2.iter().copied().collect();
        let cycle = [(0, 4), (1, 4), (2, 4), (3, 4), (5, 5)];
        for start in 0..5 {
            let mut runs = x.cycle(&cycle);
            runs.rotate_left(start);
            let (out, _) = within(usize::MAX, |s| take_stops(&mut runs, &across, s));
            assert!(out.unwrap().is_none(), "from {start}");
        }
    }

    /// Three faces that meet twice: a junction is the one of its own vertex, else the one where the same two
    /// deleted faces meet, whichever of them came first and whichever way the cycle runs. Where both ends have
    /// the same two, or neither has them, it is declined and not guessed.
    #[test]
    fn a_junction_met_twice_is_told_by_its_rounds() {
        let x = names();
        let v = &x.1;
        let runs = x.cycle(&[(0, 3), (1, 4), (0, 5), (1, 3)]);
        let run = |i: usize| &runs[i].0;
        let t = triple(x.0[0], x.0[1], x.0[2]);
        // (vertices 5 and 6 are no run's own)
        for ends in [[(5, [3, 4]), (6, [4, 5])], [(6, [4, 5]), (5, [3, 4])]] {
            let shape = x.shape(&ends, true);
            for (a, b, want) in [(0, 1, v[5]), (1, 0, v[5]), (1, 2, v[6]), (2, 1, v[6])] {
                assert_eq!(shape.spoke_at(t, run(a), run(b)).unwrap(), Some(want));
            }
            assert!(shape.spoke_at(t, run(2), run(3)).is_err());
        }
        // its own vertex, though the other end has its rounds
        let own = x.shape(&[(6, [3, 4]), (1, [4, 5])], true);
        assert_eq!(own.spoke_at(t, run(0), run(1)).unwrap(), Some(v[1]));
        let alike = x.shape(&[(5, [3, 4]), (6, [3, 4])], true);
        assert!(alike.spoke_at(t, run(0), run(1)).is_err());
        // one end alone is taken as it was before the shapes asked last, and there only by its rounds
        let one = [(5, [4, 5])];
        assert_eq!(
            x.shape(&one, false).spoke_at(t, run(0), run(1)).unwrap(),
            Some(v[5])
        );
        assert!(x.shape(&one, true).spoke_at(t, run(0), run(1)).is_err());
        let other = triple(x.0[3], x.0[4], x.0[5]);
        assert_eq!(
            x.shape(&one, true).spoke_at(other, run(0), run(1)).unwrap(),
            None
        );
    }
}
