// Written for solidcorex. Apache-2.0.
//! Faces narrower than the document's zone (slivers) left out, their sides made one (the pin's
//! `assembly::slivers`). Some writers leave a face a fraction of a µm wide where two faces meet:
//! a strip bounded by two long edges that lie within the zone of each other and short edges no
//! longer than it (which [`Reading::joins`] already makes no edges), or a face of short edges
//! alone (a dot), or a face of several such pairs (an L out and back). At the document's
//! resolution such a face is no face: it is the lines its pairs are. The face is left out, the
//! short edges' vertices made one, and each pair made one edge, so the faces either side of it
//! meet along it.
//!
//! The pin reads the body with its slivers first and leaves out only the ones the read refuses
//! (its pcurves, fitted at the file's tolerance, meet), then reads it again. Here the face is
//! decided from its geometry before any edge is made, at the zone: every proof is certified
//! (the short edges' lengths by
//! [`Assembler::length_at_most`](crate::assemble::Assembler::length_at_most), the pairs by the two one-sided
//! Hausdorff distances, [`curve_curve_gap`]), and nothing is read twice. A face wider than the
//! zone is a face scx holds, and is built as the file has it, however far under the file's
//! uncertainty (the pin's rule for the faces its read keeps).

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::Sets;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_stitch::{Run, alongside};
use scx_surface::{Aim, curve_curve_gap};

use super::Reading;

mod back_to_back;
mod chained;
mod hairpins;
mod whole;
pub(super) use back_to_back::on_one_side;

use crate::import::Note;
use crate::{FacePlan, ImportedBody, Numbering};

/// One use of an `EDGE_CURVE` in a face's `EDGE_LOOP`: the edge and its `ORIENTED_EDGE`
/// orientation.
type Use = (u64, bool);

/// A face of the body as the file writes it: the face and its `EDGE_LOOP`s (a `VERTEX_LOOP`
/// bound is not one, and a face with one is never a sliver).
struct FileFace {
    entity: u64,
    /// Its surface entity and that entity's type.
    surface: u64,
    kind: String,
    /// Its loops, by their places in [`FileFaces::loops`].
    loops: Vec<usize>,
    /// Each of `loops`' `FACE_BOUND` orientations, in the same order.
    loop_senses: Vec<bool>,
    /// The face's `same_sense`: its normal is its surface's (true) or turned.
    same_sense: bool,
    points: bool,
}

/// An `EDGE_LOOP` of the file.
struct FileLoop {
    uses: Vec<Use>,
    /// How many bounds of the body's faces it is, those of a face listed again counted again;
    /// none for a loop only faces left out have.
    bounds: usize,
    /// A face it bounds, by its place in [`FileFaces::faces`]: the one, where `bounds` is one.
    face: usize,
}

/// The faces of a body. A file may list one face many times, and bound many faces by one
/// `EDGE_LOOP`, in a few bytes each: every face and every loop is held once, so that all of this
/// takes memory in proportion to the file and not to its faces times its edges.
#[derive(Default)]
pub(super) struct FileFaces {
    /// Each face once, in the order the body first lists them.
    faces: Vec<FileFace>,
    /// The body's list of faces, by their places in `faces`, in the file's order.
    listed: Vec<usize>,
    /// Each `EDGE_LOOP` once.
    loops: Vec<FileLoop>,
    /// Every use of an edge in a loop that bounds a face: the edge and the loop, sorted.
    by_edge: Vec<(u64, usize)>,
}

/// Two long edges of a sliver made one: the one kept, the one made it, and whether that one
/// runs against it.
struct Pair {
    kept: u64,
    gone: u64,
    against: bool,
}

/// What leaving out one sliver does.
struct Collapse {
    face: u64,
    /// The short edges, left out of every loop.
    short: Vec<u64>,
    /// Each vertex made one with another (the pair to join).
    joined: Vec<[u64; 2]>,
    pairs: Vec<Pair>,
}

/// What an entity a `FACE_BOUND` names bounds its face by.
#[derive(Clone, Copy)]
enum Bound {
    /// A `VERTEX_LOOP`.
    Point,
    /// An `EDGE_LOOP`, by its place in [`FileFaces::loops`].
    Loop(usize),
}

/// The entity references in the list `p[i]`.
fn refs(p: &[scx_p21::Param], i: usize) -> impl Iterator<Item = u64> {
    p.get(i)
        .and_then(scx_p21::Param::as_list)
        .into_iter()
        .flatten()
        .filter_map(scx_p21::Param::as_ref_id)
}

/// The faces of `body` with their edge loops. A reference the walk cannot follow leaves the face
/// out (the build reads it and refuses it).
pub(super) fn file_faces(ex: &scx_p21::Exchange, body: &ImportedBody) -> FileFaces {
    let mut out = FileFaces::default();
    // Every face and every loop entity read so far; `None` where the walk could not follow it.
    let mut faces: BTreeMap<u64, Option<usize>> = BTreeMap::new();
    let mut bounds: BTreeMap<u64, Option<Bound>> = BTreeMap::new();
    for plan in body.shells.iter().flat_map(|s| &s.faces) {
        let at = *faces.entry(plan.entity).or_insert_with(|| {
            let face = out.face(ex, plan, &mut bounds)?;
            out.faces.push(face);
            Some(out.faces.len() - 1)
        });
        out.listed.extend(at);
    }
    let mut times = vec![0_usize; out.faces.len()];
    for &k in &out.listed {
        if let Some(n) = times.get_mut(k) {
            *n += 1;
        }
    }
    for (k, (face, n)) in out.faces.iter().zip(times).enumerate() {
        for &l in &face.loops {
            if let Some(l) = out.loops.get_mut(l) {
                l.bounds = l.bounds.saturating_add(n);
                l.face = k;
            }
        }
    }
    for (at, l) in out.loops.iter().enumerate().filter(|(_, l)| l.bounds > 0) {
        out.by_edge.extend(l.uses.iter().map(|&(e, _)| (e, at)));
    }
    out.by_edge.sort_unstable();
    out
}

impl FileFaces {
    /// The face `plan` plans, its loops added to `self` where no face before had them.
    fn face(
        &mut self,
        ex: &scx_p21::Exchange,
        plan: &FacePlan,
        bounds: &mut BTreeMap<u64, Option<Bound>>,
    ) -> Option<FileFace> {
        let f = ex.get(plan.entity)?;
        let fp = f
            .record("ADVANCED_FACE")
            .or_else(|| f.record("FACE_SURFACE"))?;
        let mut face = FileFace {
            entity: plan.entity,
            surface: plan.surface,
            kind: plan.surface_kind.clone(),
            loops: Vec::new(),
            loop_senses: Vec::new(),
            same_sense: fp.get(3)?.as_bool()?,
            points: false,
        };
        for bid in refs(fp, 1) {
            let be = ex.get(bid)?;
            let bp = be
                .record("FACE_OUTER_BOUND")
                .or_else(|| be.record("FACE_BOUND"))?;
            let (lid, sense) = (bp.get(1)?.as_ref_id()?, bp.get(2)?.as_bool()?);
            let bound = *bounds
                .entry(lid)
                .or_insert_with(|| self.bound(ex.get(lid)?, ex));
            match bound? {
                Bound::Point => face.points = true,
                Bound::Loop(l) => {
                    face.loops.push(l);
                    face.loop_senses.push(sense);
                }
            }
        }
        Some(face)
    }

    /// What `e` bounds a face by, an `EDGE_LOOP` added to `self`.
    fn bound(&mut self, e: &scx_p21::Instance, ex: &scx_p21::Exchange) -> Option<Bound> {
        if e.record("VERTEX_LOOP").is_some() {
            return Some(Bound::Point);
        }
        let uses = refs(e.record("EDGE_LOOP")?, 1)
            .map(|oid| {
                let oe = ex.get(oid)?;
                let op = oe
                    .record("ORIENTED_EDGE")
                    .or_else(|| oe.record("SEAM_EDGE"))?;
                Some((op.get(3)?.as_ref_id()?, op.get(4)?.as_bool()?))
            })
            .collect::<Option<Vec<Use>>>()?;
        self.loops.push(FileLoop {
            uses,
            bounds: 0,
            face: 0,
        });
        Some(Bound::Loop(self.loops.len() - 1))
    }

    /// The one loop of `face`, by its place, and its uses. `None` where it has another bound, or
    /// where the loop is a bound more than twice: each of its edges is then used more than
    /// twice, and no face of it is a sliver or a lens. One that is a bound twice may be a dot's
    /// ([`Reading::sliver`]); no two of its edges part two other faces.
    fn only_loop(&self, face: &FileFace) -> Option<(usize, &[Use])> {
        let &[l] = face.loops.as_slice() else {
            return None;
        };
        let lp = self.loops.get(l)?;
        (!face.points && lp.bounds <= 2).then_some((l, lp.uses.as_slice()))
    }

    /// The loops that use `edge`, each as often as it does.
    fn loops_of(&self, edge: u64) -> impl Iterator<Item = usize> + '_ {
        let from = self.by_edge.partition_point(|&(e, _)| e < edge);
        self.by_edge
            .iter()
            .skip(from)
            .take_while(move |&&(e, _)| e == edge)
            .map(|&(_, l)| l)
    }

    /// Whether the faces of the body, as it lists them, use `edge` twice in all.
    fn used_twice(&self, edge: u64) -> bool {
        let bounds = |l: usize| self.loops.get(l).map_or(0, |l| l.bounds);
        // Each loop here is a bound: three of them settle it.
        self.loops_of(edge).take(3).map(bounds).sum::<usize>() == 2
    }

    /// The loops of the two uses of `edge`; `None` where the faces of the body use it once or
    /// more than twice.
    fn twice(&self, edge: u64) -> Option<[usize; 2]> {
        let mut loops = self.loops_of(edge);
        let two = [loops.next()?, loops.next()?];
        let once = |l: usize| self.loops.get(l).is_some_and(|l| l.bounds == 1);
        (loops.next().is_none() && two.into_iter().all(once)).then_some(two)
    }

    /// The face, by its place, on the other side of `edge` of loop `l`, where it is used
    /// [`Self::twice`]: the loop's own face where the loop itself uses it again.
    fn across(&self, edge: u64, l: usize) -> Option<usize> {
        let other = self.twice(edge)?.into_iter().find(|&m| m != l);
        Some(self.loops.get(other.unwrap_or(l))?.face)
    }
}

/// The edges of a body under their vertices, kept up to date with each collapse, so that the next
/// face is judged by the edges at its own vertices and not by every edge of the body.
#[derive(Default)]
struct Left {
    /// The edges that run between two vertices, under each of the two as the joins have it.
    at: BTreeMap<u64, Vec<u64>>,
    /// Whether the ends of an edge of the body cannot be read.
    unread: bool,
}

impl Left {
    /// What the edges `collapsed` leave of `body`, `ends` giving an edge's vertices as the joins
    /// have them.
    fn new(
        body: &FileFaces,
        collapsed: &BTreeSet<u64>,
        ends: impl Fn(u64) -> Option<[u64; 2]>,
    ) -> Self {
        let mut left = Self::default();
        let mut last = None;
        for &(e, _) in &body.by_edge {
            if last.replace(e) == Some(e) || collapsed.contains(&e) {
                continue;
            }
            match ends(e) {
                Some([a, z]) if a != z => {
                    left.at.entry(a).or_default().push(e);
                    left.at.entry(z).or_default().push(e);
                }
                Some(_) => {}
                None => left.unread = true,
            }
        }
        left
    }

    /// The vertices `was` made the one vertex `now`.
    fn join(&mut self, was: [u64; 2], now: u64) {
        let [a, z] = was.map(|v| self.at.remove(&v).unwrap_or_default());
        // The shorter list moves, so no edge moves more often than the lists can double.
        let (mut long, mut short) = if a.len() < z.len() { (z, a) } else { (a, z) };
        long.append(&mut short);
        self.at.insert(now, long);
    }

    /// Whether the collapse of the edges `short`, their vertices made one as `sets` says,
    /// leaves another edge of the body running from a vertex to itself; true as well where an
    /// edge's ends cannot be read. `ends` gives an edge's vertices as the joins have them, and
    /// is asked of the edges at `sets`' only: no other can come to run so.
    fn broken_by(
        &self,
        short: &BTreeSet<u64>,
        sets: &Sets<u64>,
        collapsed: &BTreeSet<u64>,
        mut ends: impl FnMut(u64) -> Option<[u64; 2]>,
    ) -> bool {
        self.unread
            || (sets.keys().filter_map(|v| self.at.get(&v)).flatten())
                .filter(|e| !short.contains(e) && !collapsed.contains(e))
                .any(|&e| ends(e).is_none_or(|[a, z]| a != z && sets.root(a) == sets.root(z)))
    }
}

/// The vertices the collapse of edges between `ends` makes one, and the pairs of sets it joins,
/// in turn. An edge that already closes on its vertex makes nothing one, and its vertex is held
/// by no set: [`Left::broken_by`] asks every edge at a vertex that is.
fn made_one(ends: &[[u64; 2]]) -> (Sets<u64>, Vec<[u64; 2]>) {
    let mut sets = Sets::default();
    let mut joined = Vec::new();
    for &[p, q] in ends {
        let (rp, rq) = (sets.root(p), sets.root(q));
        if rp != rq && sets.join(p, q) {
            joined.push([rp.min(rq), rp.max(rq)]);
        }
    }
    (sets, joined)
}

impl Reading<'_> {
    /// Leaves out each sliver of `body` ([`Self::sliver`]), decided over the whole body before
    /// any edge is made, after the joins of edges no longer than the zone: its short edges
    /// collapsed, its vertices joined, its face dropped and each of its pairs made one edge
    /// ([`Joins::merged`](super::Joins)), each noted ([`Note::SliverDropped`]). `wrong` is what
    /// [`Self::left_by_loops`] says of the file.
    ///
    /// A search that `budget` or `stop` ends keeps the face, as one that proves nothing does. The
    /// budget stays spent and the stop set, and the caller says so once all are asked: in
    /// [`Self::chained_slivers`], or by itself where it reads as 0.8.0 did, which does not ask that.
    pub(super) fn slivers(
        &mut self,
        body: &FileFaces,
        wrong: &BTreeMap<u64, BTreeSet<u64>>,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) {
        // Read once a face first needs it: most bodies have no face that does.
        let mut left = None;
        // As the body lists them: two dots may share one loop, or be one face listed twice.
        for face in body.listed.iter().filter_map(|&k| body.faces.get(k)) {
            let Some(c) = self.sliver(body, face, &mut left, zone, budget, stop) else {
                continue;
            };
            for &e in &c.short {
                if !self.joins.collapsed.insert(e) {
                    continue;
                }
                // A zero-length edge between two vertices at one point was read as closed on
                // its one vertex; in a sliver it is no edge.
                self.joins
                    .notes
                    .retain(|n| !matches!(n, Note::EndsJoined { edge, .. } if *edge == e));
            }
            // An edge of no length that goes with this face, though the loop of another face
            // does not run on without it or cannot be read there: the body is whole without
            // the edge, and the note says that the file has it wrong.
            for &e in &c.short {
                let elsewhere = |at: &BTreeSet<u64>| at.iter().any(|&face| face != c.face);
                if wrong.get(&e).is_some_and(elsewhere)
                    && let Some(vertices) = self.file_ends(e)
                {
                    let note = Note::EdgeCollapsed { edge: e, vertices };
                    if !self.joins.notes.contains(&note) {
                        self.joins.notes.push(note);
                    }
                }
            }
            for &[a, z] in &c.joined {
                let was = [self.joins.find(a), self.joins.find(z)];
                if self.joins.join(a, z)
                    && let Some(left) = &mut left
                {
                    left.join(was, self.joins.find(a));
                }
            }
            for p in &c.pairs {
                self.joins.merged.insert(p.gone, (p.kept, p.against));
            }
            self.joins.dropped.insert(c.face);
            self.joins.notes.push(Note::SliverDropped {
                face: c.face,
                pairs: c.pairs.len(),
            });
            // The next face's tests see this one's joins (two slivers may share a vertex).
        }
    }

    /// The `EDGE_CURVE`'s two `VERTEX_POINT`s as the file writes them.
    pub(super) fn file_ends(&self, edge: u64) -> Option<[u64; 2]> {
        let p = self.ex.get(edge)?.record("EDGE_CURVE")?;
        Some([p.get(1)?.as_ref_id()?, p.get(2)?.as_ref_id()?])
    }

    /// The `EDGE_CURVE`'s two `VERTEX_POINT`s, each as the joins have it.
    pub(super) fn ends_of(&self, edge: u64) -> Option<[u64; 2]> {
        self.file_ends(edge).map(|v| v.map(|x| self.joins.find(x)))
    }

    /// The `EDGE_CURVE`'s curve and the interval it runs over between its vertices' feet
    /// (forward round a period from the start's foot, the way `same_sense` says); `None` where
    /// the curve or a foot cannot be read here, or the interval is a single parameter.
    fn edge_span(
        &mut self,
        edge: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<(Curve, Extent1d)> {
        let (curve, [s, t], _) = self.edge_feet(edge, budget, stop)?;
        Some((curve, Extent1d::new(s.min(t), s.max(t))?))
    }

    /// [`Self::edge_span`]'s curve, the feet of the edge's first and last point along it, and
    /// whether the edge runs the curve's way.
    fn edge_feet(
        &mut self,
        edge: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<(Curve, [f64; 2], bool)> {
        let p = self.ex.get(edge)?.record("EDGE_CURVE")?;
        let (a, z) = (p.get(1)?.as_ref_id()?, p.get(2)?.as_ref_id()?);
        let same = p.get(4)?.as_bool()?;
        let read = self.curve(p.get(3)?.as_ref_id()?, budget, stop)?;
        let (curve, _) = crate::geom::edge_curve(&read).ok()?;
        let [pa, pz] = [self.vertex_at(a)?, self.vertex_at(z)?];
        let near = self.asm.allowance();
        let run = crate::geom::trims::run(&read, &curve, [pa, pz], same, near, budget, stop);
        let same = run.ok()?.same;
        let (from, to) = if same { (pa, pz) } else { (pz, pa) };
        let foot = |q: Point3, budget: &mut Budget| {
            curve
                .invert_within(q, None, budget, stop)
                .ok()
                .map(|i| i.foot().at)
        };
        let mut s = foot(from, budget)?;
        let mut t = foot(to, budget)?;
        let domain = curve.domain();
        if let Some(period) = domain.period() {
            t = s + (t - s).rem_euclid(period);
        } else if s > t
            && let ParamDomain::Bounded(over) = domain
            && let (lo, hi) = (over.min(), over.max())
            && (curve.point(lo) - curve.point(hi)).length() <= self.asm.allowance()
        {
            // A bounded curve closed on itself (a spline circle): a foot at its joint is at
            // either end of its domain, the one the run needs. An edge that still runs back
            // crosses the joint, two intervals, and is not read here; nor is it the other
            // arc between its feet, which one interval [t, s] would be.
            // Nor is one over the gap of a curve that closes only within the allowance. Nor one
            // from the end of the domain to its start that the build takes for the whole curve, a
            // vertex being too far beside its end: the two edges would look like a wall, and the
            // face between them would go without a finding.
            // 0.8.0 took both for the whole curve.
            let over = (self.asm).over_the_gap(&curve, [s, t], [from, to], budget, stop);
            if over.ok()? {
                return None;
            }
            if s == hi && t == lo && !self.body.source.is_as_in_0_8() {
                self.asm.read_since_0_8();
                return None;
            }
            if s == hi {
                s = lo;
            }
            if t == lo {
                t = hi;
            }
            if s > t {
                return None;
            }
        }
        Some((curve, [s, t], same))
    }

    /// Whether `edge`, whose two `VERTEX_POINT`s are written at one point, is a line from that
    /// point to itself: both feet at one parameter of a line, so exactly no length. A curve of
    /// another kind may leave the point and come back between its feet (the pin's
    /// excursion between samples), so its feet prove nothing.
    fn zero_length(&mut self, edge: u64, budget: &mut Budget, stop: &Stop) -> bool {
        self.edge_feet(edge, budget, stop)
            .is_some_and(|(c, [s, t], _)| matches!(c, Curve::Line(_)) && s == t)
    }

    /// How `face` collapses, where it is a sliver: one loop of edges, the long ones in pairs,
    /// each edge used by one other face (not the same one for the two of a pair), the two of
    /// a pair certified within the zone of each other both ways, and the rest short (no edge
    /// at the zone: collapsed by the joins, or a zero-length line between two vertices at one
    /// point), their vertices made one leaving each pair between the same two vertices; or a
    /// loop of two closed edges and the short seam between them (a round wall, #4952); or a
    /// loop of short edges alone (a dot), its vertices within the zone of each other; and
    /// where that leaves no other edge running from a vertex to itself. The pin's
    /// `Assembly::sliver`, at the zone.
    ///
    /// The pin also keeps a sliver whose short edges are all another loop has. Here a short edge
    /// is no edge whether the face goes or not, so such a loop bounds nothing either way: its
    /// face is a sliver itself, or the build refuses it ([`Reading::face`]). Asking for it only
    /// made slivers hold each other back, by the order the file lists them in.
    fn sliver(
        &mut self,
        body: &FileFaces,
        face: &FileFace,
        left: &mut Option<Left>,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Collapse> {
        let (own, es) = body.only_loop(face)?;
        if es.len() < 2 {
            return None;
        }
        let mut short = Vec::new();
        let mut long = Vec::new();
        for &(e, forward) in es {
            let [a, z] = self.ends_of(e)?;
            let is_short = self.joins.collapsed.contains(&e)
                || self.joins.no_length.contains(&e)
                || (a == z && self.zero_length(e, budget, stop));
            if is_short {
                short.push(e);
            } else {
                long.push((e, forward));
            }
        }
        // The short edges' vertices, one class each.
        let ends: Option<Vec<_>> = short.iter().map(|&e| self.ends_of(e)).collect();
        let (sets, joined) = made_one(&ends?);
        let class = |v: u64| sets.root(v);
        // The long edges run in pairs between the same two vertices, once those are made one,
        // and not round to where they start: two edges to each pair of vertices, no more.
        let old = self.body.source.is_as_in_0_8();
        let round = !old && long.len() == 2 && !short.is_empty();
        let mut ends: Vec<([u64; 2], u64, usize)> = Vec::new();
        for (at, &(e, _)) in long.iter().enumerate() {
            let [a, z] = self.ends_of(e)?;
            let (p, q) = (class(a), class(z));
            // Two closed edges are the rims of a round wall, which its seam, a short edge, joins.
            if p == q && !round {
                return None;
            }
            ends.push(([p.min(q), p.max(q)], e, at));
        }
        ends.sort_unstable();
        let from = |at: usize| {
            let &(e, forward) = long.get(at)?;
            let [a, z] = self.ends_of(e)?;
            Some(class(if forward { a } else { z }))
        };
        // Each pair, the one the loop meets first ahead: it is the one kept, and its use's
        // orientation goes with it.
        let mut matched: Vec<(Use, u64)> = Vec::new();
        let mut closed = false;
        let mut at = 0;
        while at < ends.len() {
            match (ends.get(at), ends.get(at + 1), ends.get(at + 2)) {
                (Some((ka, a, i)), Some((kb, b, j)), after)
                    if ka == kb && a != b && after.is_none_or(|(kc, ..)| kc != ka) =>
                {
                    closed = ka[0] == ka[1];
                    // The two of a pair run opposite ways round the loop: from different
                    // vertices.
                    match (from(*i), from(*j)) {
                        (Some(x), Some(y)) if x != y || closed => {}
                        _ => return None,
                    }
                    let (first, gone) = if i <= j { (i, b) } else { (j, a) };
                    matched.push((*long.get(*first)?, *gone));
                    at += 2;
                }
                _ => return None,
            }
        }
        // A face of short edges alone is a dot: its vertices lie within the zone of the one
        // each is made one with, and some are.
        if matched.is_empty() {
            // The file's vertices, each against the one its class is made (the joins may have
            // made them one already).
            let vs: BTreeSet<u64> = short
                .iter()
                .filter_map(|&e| self.file_ends(e))
                .flatten()
                .collect();
            for &v in &vs {
                let at = class(self.joins.find(v));
                let (x, y) = (self.vertex_at(v)?, self.vertex_at(at)?);
                if (x - y).length() > zone {
                    return None;
                }
            }
        }
        // Each long edge bounds one other face, and not the same one for the two of a pair,
        // which would then run along one edge twice.
        for &((a, _), b) in &matched {
            if body.across(a, own)? == body.across(b, own)? {
                return None;
            }
        }
        // A dot's edges each join it to one other face, none more: the shell is manifold
        // there.
        if matched.is_empty() && short.iter().any(|&e| !body.used_twice(e)) {
            return None;
        }
        // No other edge is made to run from a vertex to itself.
        let short_set: BTreeSet<u64> = short.iter().copied().collect();
        let ends = |e: u64| self.ends_of(e);
        let collapsed = &self.joins.collapsed;
        let left = left.get_or_insert_with(|| Left::new(body, collapsed, ends));
        if left.broken_by(&short_set, &sets, collapsed, ends) {
            return None;
        }
        // The two long edges of a pair lie within the zone of each other, both ways: certified
        // over their whole spans. Where that is not proved, the face is kept.
        let mut pairs = Vec::new();
        for &((a, _), b) in &matched {
            let (ca, ia) = self.edge_span(a, budget, stop)?;
            let (cb, ib) = self.edge_span(b, budget, stop)?;
            let within =
                |x: &Curve, xi: &Extent1d, y: &Curve, yi: &Extent1d, budget: &mut Budget| {
                    curve_curve_gap(x, xi, y, yi, Aim::Against(zone), budget, stop)
                        .ok()
                        .and_then(|g| g.exceeds(zone))
                        == Some(false)
                };
            if !(within(&ca, &ia, &cb, &ib, budget) && within(&cb, &ib, &ca, &ia, budget)) {
                return None;
            }
            let against = if closed {
                // The two rims of a wall run opposite ways round its loop too.
                let way = |e: u64| long.iter().find(|u| u.0 == e).map(|u| u.1);
                let against = against([(&ca, ia), (&cb, ib)], budget, stop)?;
                if (way(a)? == way(b)?) != against {
                    return None;
                }
                against
            } else {
                let ([ka, _], [kb, _]) = (self.ends_of(a)?, self.ends_of(b)?);
                class(ka) != class(kb)
            };
            pairs.push(Pair {
                kept: a,
                gone: b,
                against,
            });
        }
        // Two edges on each other bound no area between them, but on a closed surface the loop may
        // bound all the rest round them, as its sense says: that is no sliver.
        let whole = !old
            && !matched.is_empty()
            && self.may_be_whole(body, face, own, &matched, zone, budget, stop);
        // 0.8.0 asked each pair for that sense alone, and only on a surface of a closed kind.
        let rest = self.body.source.numbering() == Numbering::V0_8
            && CLOSED_KINDS.contains(&face.kind.as_str())
            && (matched.iter()).any(|&((a, forward), b)| {
                self.bounds_the_rest(face, a, forward, b, budget, stop) == Some(true)
            });
        if !old && whole != rest {
            self.asm.read_since_0_8();
        }
        if whole || old && rest {
            return None;
        }
        if closed {
            // 0.8.0 had the wall.
            self.asm.read_since_0_8();
            self.joins.numbered.insert(face.entity);
        }
        Some(Collapse {
            face: face.entity,
            short,
            joined,
            pairs,
        })
    }
}

/// Whether the second of two edges, closed curves that lie on each other, runs against the first one: at
/// the middle of the first.
fn against(
    [(a, ia), (b, ib)]: [(&Curve, Extent1d); 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Option<bool> {
    let here = a.jet::<1>(ia.mid(), Approach::Above);
    let at = b.invert_within(here.point, Some(&ib), budget, stop).ok()?;
    let there = b.jet::<1>(at.foot().at, Approach::Above);
    let along = here.d[0].dot(there.d[0]);
    (along != 0.0).then_some(along < 0.0)
}

/// The surfaces a face of one loop may cover all of but what lies between its edges: with no
/// edge of their own (no boundary), a loop on them parts two faces, and either may be the one
/// the file means (#25731: a sphere's or a torus's outside round a lens).
const CLOSED_KINDS: [&str; 3] = [
    "SPHERICAL_SURFACE",
    "TOROIDAL_SURFACE",
    "DEGENERATE_TOROIDAL_SURFACE",
];

/// The ulps of the largest coordinate a point read off a curve, and the foot of another curve
/// found from it, keep to ([`Curve::invert_within`]'s few dozen; its polish stops there): an
/// offset no larger than this many has no sign here.
const SIDE_ULPS: f64 = 64.0;

impl Reading<'_> {
    /// Whether `face` (one loop) lies off the strip between its paired edges `a` and `b`, all
    /// the rest of its closed surface round them: at the middle of `a`, the face's side of the
    /// loop (left of its run, seen against the face's normal, ISO 10303-42) points away from
    /// `b`. `None` where that is not read here or the offset to `b` there is within rounding
    /// of the points (then the face is taken as before).
    fn bounds_the_rest(
        &mut self,
        face: &FileFace,
        a: u64,
        forward: bool,
        b: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<bool> {
        let here = self.beside(
            face,
            *face.loop_senses.first()?,
            (a, forward),
            None,
            budget,
            stop,
        )?;
        let m = here.at;
        let (cb, [sb, tb], _) = self.edge_feet(b, budget, stop)?;
        let over = Extent1d::new(sb.min(tb), sb.max(tb))?;
        let q = match cb.invert_within(m, Some(&over), budget, stop).ok()? {
            scx_num::invert::Inversion::Inside(f) => cb.point(f.at),
            scx_num::invert::Inversion::Outside(_) => return None,
        };
        let side = here.into.dot(q - m);
        let scale = [m, q]
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(0.0_f64, |x, c| x.max(c.abs()));
        let err = SIDE_ULPS * f64::EPSILON * scale;
        (side.abs() > err).then_some(side < 0.0)
    }
}

impl Reading<'_> {
    /// Leaves out each face of `body` wider than the zone that is two edges lying within twice
    /// the file's allowance of each other ([`Self::lens`]), the two made one
    /// ([`Note::LensDropped`]): the pin's `collapse_coincident_pairs`. Such a face is one scx
    /// would hold (a sliver is one narrower: [`Self::slivers`]), but its two edges lie within
    /// twice the allowance of each other, which the pin reads as one line (the full check,
    /// since PF2816, only within the wider of their reaches: `EdgesWithinCoincidence`).
    pub(super) fn lenses(
        &mut self,
        body: &FileFaces,
        allowance: f64,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) {
        // The edges another was made one with.
        let mut kept: BTreeSet<u64> = self.joins.merged.values().map(|(e, _)| *e).collect();
        for face in &body.faces {
            let Some(c) = self.lens(body, face, &kept, allowance, zone, budget, stop) else {
                continue;
            };
            let Some(p) = c.pairs.first() else {
                continue;
            };
            kept.insert(p.kept);
            self.joins.merged.insert(p.gone, (p.kept, p.against));
            self.joins.dropped.insert(c.face);
            self.joins.notes.push(Note::LensDropped {
                face: c.face,
                kept: p.kept,
                gone: p.gone,
            });
        }
    }

    /// How `face` collapses, where it is a lens: on a plane, a cylinder or a cone (where its
    /// loop bounds only what lies between its edges), one loop of two uses of two edges
    /// between the same two vertices, running opposite ways round it, neither made one with
    /// another or collapsed already, each used by one other face (not the same one); the two
    /// run alongside each other within twice `allowance` ([`alongside`]; the pin reads them
    /// to the file's tolerance once); and the edge kept lies within `allowance` of the
    /// surfaces of the two faces it then bounds.
    /// Of two edges that both do, the one kept is the one nearer the two faces it then
    /// bounds (the larger of its certified gaps to their surfaces, each to within the zone:
    /// the pin keeps the edge its read holds to the smaller tolerance, which covers the same
    /// gaps), then the one the loop lists first. `None` keeps the face as written.
    #[allow(clippy::too_many_arguments)]
    fn lens(
        &mut self,
        body: &FileFaces,
        face: &FileFace,
        kept: &BTreeSet<u64>,
        allowance: f64,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Collapse> {
        if self.joins.dropped.contains(&face.entity) {
            return None;
        }
        if !matches!(
            face.kind.as_str(),
            "PLANE" | "CYLINDRICAL_SURFACE" | "CONICAL_SURFACE"
        ) {
            return None;
        }
        let (own, &[(a, fa), (b, fb)]) = body.only_loop(face)? else {
            return None;
        };
        let taken = |e: u64| {
            self.joins.collapsed.contains(&e)
                || self.joins.merged.contains_key(&e)
                || kept.contains(&e)
        };
        if a == b || taken(a) || taken(b) {
            return None;
        }
        let ([a0, a1], [b0, b1]) = (self.ends_of(a)?, self.ends_of(b)?);
        if a0 == a1 || [a0.min(a1), a0.max(a1)] != [b0.min(b1), b0.max(b1)] {
            return None;
        }
        // Round the loop the two run from different vertices.
        let from = |[s, e]: [u64; 2], forward: bool| if forward { s } else { e };
        if from([a0, a1], fa) == from([b0, b1], fb) {
            return None;
        }
        // Each longer than the allowance: its ends are further apart.
        let (pa, pz) = (self.vertex_at(a0)?, self.vertex_at(a1)?);
        if (pa - pz).length() <= allowance {
            return None;
        }
        // Each bounds one other face, not the same one.
        let (ga, gb) = (body.across(a, own)?, body.across(b, own)?);
        let itself = body.loops.get(own)?.face;
        if ga == gb || ga == itself || gb == itself {
            return None;
        }
        let against = a0 != b0;
        let (ra, rb) = (self.run(a, budget, stop)?, self.run(b, budget, stop)?);
        // Two edges each within the allowance of where their faces meet lie up to twice it
        // apart: the pin's width (`collapse_coincident_pairs`). The body's check reads two
        // edges of one vertex pair as one only within the wider of their reaches
        // (`EdgesWithinCoincidence`, PF2816; the sum before), so a lens between the two
        // widths is one the check would keep: left as the pin reads it for now.
        if !alongside(&ra, &rb, against, 2.0 * allowance, budget, stop) {
            return None;
        }
        // Each as the one kept: how near it lies to the face across the other.
        let mut best: Option<(f64, u64, u64)> = None;
        for (kept, run, faces_kept, gone) in [(a, &ra, [ga, gb], b), (b, &rb, [gb, ga], a)] {
            let mut gap = 0.0_f64;
            for gi in faces_kept {
                let g = body.faces.get(gi)?;
                match self.gap_to_surface(run, g.surface, allowance, zone, budget, stop) {
                    Some(d) => gap = gap.max(d),
                    None => gap = f64::INFINITY,
                }
            }
            if gap.is_finite() && best.is_none_or(|(d, _, _)| gap < d) {
                best = Some((gap, kept, gone));
            }
        }
        let (_, kept, gone) = best?;
        Some(Collapse {
            face: face.entity,
            short: Vec::new(),
            joined: Vec::new(),
            pairs: vec![Pair {
                kept,
                gone,
                against,
            }],
        })
    }

    /// The `EDGE_CURVE` as it runs ([`Run`]).
    fn run(&mut self, edge: u64, budget: &mut Budget, stop: &Stop) -> Option<Run> {
        let (curve, [s, t], same) = self.edge_feet(edge, budget, stop)?;
        Run::new(curve, [s, t], same)
    }

    /// The certified upper bound, to within `width`, on how far `run` strays from the surface
    /// entity `surface`, where that is within `allowance`; `None` otherwise or where the
    /// surface cannot be read here.
    fn gap_to_surface(
        &mut self,
        run: &Run,
        surface: u64,
        allowance: f64,
        width: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<f64> {
        let read = self.surface(surface, budget, stop)?;
        let (basis, _) = crate::geom::untrimmed(&read);
        let mut rec = crate::geom::Recognize {
            accuracy: scx_num::units::Accuracy::ZERO,
            kind: crate::geom::KIND,
            rims: Vec::new(),
            ends: crate::geom::Ends::EACH,
            hull: None,
            budget,
            stop,
        };
        let (surf, _) = crate::geom::surface(basis, &mut rec).ok()?;
        let [s, t] = run.over();
        let over = Extent1d::new(s, t)?;
        let gap = scx_surface::curve_surface_gap(
            run.curve(),
            &over,
            &surf,
            Aim::Width(width),
            budget,
            stop,
        )
        .ok()?;
        (gap.upper() <= allowance).then_some(gap.upper())
    }
}

#[cfg(test)]
mod tests;
