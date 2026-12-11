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

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_stitch::{Run, alongside};
use scx_surface::{Aim, curve_curve_gap};

use super::Reading;

mod hairpins;
use crate::ImportedBody;
use crate::import::Note;

/// One use of an `EDGE_CURVE` in a face's `EDGE_LOOP`: the edge and its `ORIENTED_EDGE`
/// orientation.
type Use = (u64, bool);

/// A face of the body as the file lists it: the face and its `EDGE_LOOP`s (a `VERTEX_LOOP`
/// bound is not one, and a face with one is never a sliver).
struct FileFace {
    entity: u64,
    /// Its surface entity and that entity's type.
    surface: u64,
    kind: String,
    loops: Vec<Vec<Use>>,
    /// Each of `loops`' `FACE_BOUND` orientations, in the same order.
    loop_senses: Vec<bool>,
    /// The face's `same_sense`: its normal is its surface's (true) or turned.
    same_sense: bool,
    points: bool,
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

/// The faces of `body`, each with its edge loops, in the file's order. A reference the walk
/// cannot follow leaves the face out (the build reads it and refuses it).
fn file_faces(ex: &scx_p21::Exchange, body: &ImportedBody) -> Vec<FileFace> {
    let list = |p: &[scx_p21::Param], i: usize| {
        p.get(i)
            .and_then(scx_p21::Param::as_list)
            .into_iter()
            .flatten()
            .filter_map(scx_p21::Param::as_ref_id)
            .collect::<Vec<_>>()
    };
    let mut out = Vec::new();
    'faces: for plan in body.shells.iter().flat_map(|s| &s.faces) {
        let Some(fp) = ex.get(plan.entity).and_then(|f| {
            f.record("ADVANCED_FACE")
                .or_else(|| f.record("FACE_SURFACE"))
        }) else {
            continue;
        };
        let Some(same_sense) = fp.get(3).and_then(scx_p21::Param::as_bool) else {
            continue;
        };
        let mut face = FileFace {
            entity: plan.entity,
            surface: plan.surface,
            kind: plan.surface_kind.clone(),
            loops: Vec::new(),
            loop_senses: Vec::new(),
            same_sense,
            points: false,
        };
        for bid in list(fp, 1) {
            let Some((lid, sense)) = ex.get(bid).and_then(|be| {
                let bp = be
                    .record("FACE_OUTER_BOUND")
                    .or_else(|| be.record("FACE_BOUND"))?;
                Some((bp.get(1)?.as_ref_id()?, bp.get(2)?.as_bool()?))
            }) else {
                continue 'faces;
            };
            let Some(le) = ex.get(lid) else {
                continue 'faces;
            };
            if le.record("VERTEX_LOOP").is_some() {
                face.points = true;
                continue;
            }
            let Some(lp) = le.record("EDGE_LOOP") else {
                continue 'faces;
            };
            let mut uses = Vec::new();
            for oid in list(lp, 1) {
                let Some(u) = ex.get(oid).and_then(|oe| {
                    let op = oe
                        .record("ORIENTED_EDGE")
                        .or_else(|| oe.record("SEAM_EDGE"))?;
                    Some((op.get(3)?.as_ref_id()?, op.get(4)?.as_bool()?))
                }) else {
                    continue 'faces;
                };
                uses.push(u);
            }
            face.loops.push(uses);
            face.loop_senses.push(sense);
        }
        out.push(face);
    }
    out
}

/// Union-find root of `v` in `parent` (a vertex not in it is its own).
fn root(parent: &BTreeMap<u64, u64>, mut v: u64) -> u64 {
    while let Some(&p) = parent.get(&v) {
        if p == v {
            break;
        }
        v = p;
    }
    v
}

impl Reading<'_> {
    /// Leaves out each sliver of `body` ([`Self::sliver`]), decided over the whole body before
    /// any edge is made, after the joins of edges no longer than the zone: its short edges
    /// collapsed, its vertices joined, its face dropped and each of its pairs made one edge
    /// ([`Joins::merged`](super::Joins)), each noted ([`Note::SliverDropped`]).
    pub(super) fn slivers(
        &mut self,
        body: &ImportedBody,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) {
        let faces = file_faces(self.ex, body);
        let mut uses: BTreeMap<u64, usize> = BTreeMap::new();
        for u in faces.iter().flat_map(|f| f.loops.iter().flatten()) {
            *uses.entry(u.0).or_default() += 1;
        }
        for k in 0..faces.len() {
            let Some(c) = self.sliver(&faces, k, &uses, zone, budget, stop) else {
                continue;
            };
            for &e in &c.short {
                self.joins.collapsed.insert(e);
                // A zero-length edge between two vertices at one point was read as closed on
                // its one vertex; in a sliver it is no edge.
                self.joins
                    .notes
                    .retain(|n| !matches!(n, Note::EndsJoined { edge, .. } if *edge == e));
            }
            for [a, z] in &c.joined {
                self.joins.join(*a, *z);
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
    fn file_ends(&self, edge: u64) -> Option<[u64; 2]> {
        let p = self.ex.get(edge)?.record("EDGE_CURVE")?;
        Some([p.get(1)?.as_ref_id()?, p.get(2)?.as_ref_id()?])
    }

    /// The `EDGE_CURVE`'s two `VERTEX_POINT`s, each as the joins have it.
    fn ends_of(&self, edge: u64) -> Option<[u64; 2]> {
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
        let (curve, [s, t]) = self.edge_feet(edge, budget, stop)?;
        Some((curve, Extent1d::new(s.min(t), s.max(t))?))
    }

    /// [`Self::edge_span`]'s curve and the feet of its first and last point.
    fn edge_feet(
        &mut self,
        edge: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<(Curve, [f64; 2])> {
        let p = self.ex.get(edge)?.record("EDGE_CURVE")?;
        let (a, z) = (p.get(1)?.as_ref_id()?, p.get(2)?.as_ref_id()?);
        let same = p.get(4)?.as_bool()?;
        let read = self.reader.curve(p.get(3)?.as_ref_id()?).ok()?;
        let (curve, _) = crate::geom::edge_curve(&read).ok()?;
        let [pa, pz] = [self.vertex_at(a)?, self.vertex_at(z)?];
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
        Some((curve, [s, t]))
    }

    /// Whether `edge`, whose two `VERTEX_POINT`s are written at one point, is a line from that
    /// point to itself: both feet at one parameter of a line, so exactly no length. A curve of
    /// another kind may leave the point and come back between its feet (the pin's
    /// excursion between samples), so its feet prove nothing.
    fn zero_length(&mut self, edge: u64, budget: &mut Budget, stop: &Stop) -> bool {
        self.edge_feet(edge, budget, stop)
            .is_some_and(|(c, [s, t])| matches!(c, Curve::Line(_)) && s == t)
    }

    /// How face `k` collapses, where it is a sliver: one loop of edges, the long ones in pairs,
    /// each edge used by one other face (not the same one for the two of a pair), the two of
    /// a pair certified within the zone of each other both ways, and the rest short (no edge
    /// at the zone: collapsed by the joins, or a zero-length line between two vertices at one
    /// point), their vertices made one leaving each pair between the same two vertices; or a
    /// loop of short edges alone (a dot), its vertices within the zone of each other; and
    /// where that leaves every other loop with an edge and no other edge running from a
    /// vertex to itself. The pin's `Assembly::sliver`, at the zone.
    fn sliver(
        &mut self,
        faces: &[FileFace],
        k: usize,
        uses: &BTreeMap<u64, usize>,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Collapse> {
        let face = faces.get(k)?;
        let [es] = face.loops.as_slice() else {
            return None;
        };
        if face.points || es.len() < 2 {
            return None;
        }
        let mut short = Vec::new();
        let mut long = Vec::new();
        for &(e, forward) in es {
            let [a, z] = self.ends_of(e)?;
            let is_short =
                self.joins.collapsed.contains(&e) || (a == z && self.zero_length(e, budget, stop));
            if is_short {
                short.push(e);
            } else {
                long.push((e, forward));
            }
        }
        // The short edges' vertices, one class each.
        let mut parent: BTreeMap<u64, u64> = BTreeMap::new();
        let mut joined = Vec::new();
        for &e in &short {
            let [p, q] = self.ends_of(e)?;
            let (rp, rq) = (root(&parent, p), root(&parent, q));
            if rp != rq {
                let (lo, hi) = (rp.min(rq), rp.max(rq));
                parent.insert(hi, lo);
                parent.entry(lo).or_insert(lo);
                joined.push([lo, hi]);
            }
        }
        let class = |v: u64| root(&parent, v);
        // The long edges run in pairs between the same two vertices, once those are made one,
        // and not round to where they start: two edges to each pair of vertices, no more.
        let mut ends: Vec<([u64; 2], u64)> = Vec::new();
        for &(e, _) in &long {
            let [a, z] = self.ends_of(e)?;
            let (p, q) = (class(a), class(z));
            if p == q {
                return None;
            }
            ends.push(([p.min(q), p.max(q)], e));
        }
        ends.sort_unstable();
        let from = |e: u64| {
            let (_, forward) = long.iter().find(|(x, _)| *x == e)?;
            let [a, z] = self.ends_of(e)?;
            Some(class(if *forward { a } else { z }))
        };
        let mut matched: Vec<(u64, u64)> = Vec::new();
        let mut at = 0;
        while at < ends.len() {
            match (ends.get(at), ends.get(at + 1), ends.get(at + 2)) {
                (Some((ka, a)), Some((kb, b)), after)
                    if ka == kb && a != b && after.is_none_or(|(kc, _)| kc != ka) =>
                {
                    // The two of a pair run opposite ways round the loop: from different
                    // vertices.
                    match (from(*a), from(*b)) {
                        (Some(x), Some(y)) if x != y => {}
                        _ => return None,
                    }
                    // The one the loop meets first is the one kept.
                    let first = |e: u64| long.iter().position(|(x, _)| *x == e);
                    matched.push(if first(*a) <= first(*b) {
                        (*a, *b)
                    } else {
                        (*b, *a)
                    });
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
        let bounding = |e: u64| {
            faces
                .iter()
                .enumerate()
                .position(|(gi, g)| gi != k && g.loops.iter().flatten().any(|u| u.0 == e))
        };
        for &(a, b) in &matched {
            if uses.get(&a) != Some(&2) || uses.get(&b) != Some(&2) || bounding(a) == bounding(b) {
                return None;
            }
        }
        // A dot's edges each join it to one other face, none more: the shell is manifold
        // there.
        if matched.is_empty() && short.iter().any(|e| uses.get(e) != Some(&2)) {
            return None;
        }
        // No other edge is made to run from a vertex to itself, and no other loop is left
        // without an edge.
        let short_set: BTreeSet<u64> = short.iter().copied().collect();
        for &e in uses.keys() {
            if short_set.contains(&e) || self.joins.collapsed.contains(&e) {
                continue;
            }
            let [a, z] = self.ends_of(e)?;
            if a != z && class(a) == class(z) {
                return None;
            }
        }
        for (gi, g) in faces.iter().enumerate() {
            if gi == k {
                continue;
            }
            if g.loops.iter().any(|l| {
                l.iter()
                    .all(|(e, _)| short_set.contains(e) || self.joins.collapsed.contains(e))
            }) {
                return None;
            }
        }
        // The two long edges of a pair lie within the zone of each other, both ways: certified
        // over their whole spans. Where that is not proved, the face is kept.
        let mut pairs = Vec::new();
        for &(a, b) in &matched {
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
            // On a closed surface the loop bounds the strip or all the rest of the surface
            // round it, as its sense says: the rest is no sliver.
            if CLOSED_KINDS.contains(&face.kind.as_str()) {
                let (_, forward) = long.iter().find(|(x, _)| *x == a)?;
                if self.bounds_the_rest(face, a, *forward, b, budget, stop) == Some(true) {
                    return None;
                }
            }
            let ([ka, _], [kb, _]) = (self.ends_of(a)?, self.ends_of(b)?);
            pairs.push(Pair {
                kept: a,
                gone: b,
                against: class(ka) != class(kb),
            });
        }
        Some(Collapse {
            face: face.entity,
            short,
            joined,
            pairs,
        })
    }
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
        let same = self.ex.get(a)?.record("EDGE_CURVE")?.get(4)?.as_bool()?;
        let (curve, [s, t]) = self.edge_feet(a, budget, stop)?;
        // The curve runs from the edge's start to its end where `same`; the loop runs the
        // edge's way where `forward`, and its bound's where the bound's sense is true.
        let along = (same == forward) == *face.loop_senses.first()?;
        let jet = curve.jet::<1>(0.5 * (s + t), Approach::Above);
        let (m, run) = (jet.point, if along { jet.d[0] } else { -jet.d[0] });
        let read = self.reader.surface(face.surface).ok()?;
        let (basis, turned) = crate::geom::untrimmed(&read);
        let mut rec = crate::geom::Recognize {
            accuracy: scx_num::units::Accuracy::ZERO,
            budget,
            stop,
        };
        let (surf, _) = crate::geom::surface(basis, &mut rec).ok()?;
        let uv = surf
            .invert(m, None, None, budget, stop)
            .ok()?
            .into_foot()
            .at;
        let normal = surf.normal(uv, [Approach::Above; 2])?;
        let up = face.same_sense != turned;
        let left = if up {
            normal.cross(run)
        } else {
            run.cross(*normal)
        };
        let (cb, [sb, tb]) = self.edge_feet(b, budget, stop)?;
        let over = Extent1d::new(sb.min(tb), sb.max(tb))?;
        let q = match cb.invert_within(m, Some(&over), budget, stop).ok()? {
            scx_num::invert::Inversion::Inside(f) => cb.point(f.at),
            scx_num::invert::Inversion::Outside(_) => return None,
        };
        let (len, dir) = left.length_and_unit()?;
        let side = dir.dot(q - m);
        let scale = [m, q]
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(0.0_f64, |x, c| x.max(c.abs()));
        let err = SIDE_ULPS * f64::EPSILON * scale;
        (len > 0.0 && side.abs() > err).then_some(side < 0.0)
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
        body: &ImportedBody,
        allowance: f64,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) {
        let faces = file_faces(self.ex, body);
        let mut uses: BTreeMap<u64, usize> = BTreeMap::new();
        for u in faces.iter().flat_map(|f| f.loops.iter().flatten()) {
            *uses.entry(u.0).or_default() += 1;
        }
        for k in 0..faces.len() {
            let Some(c) = self.lens(&faces, k, &uses, allowance, zone, budget, stop) else {
                continue;
            };
            let Some(p) = c.pairs.first() else {
                continue;
            };
            self.joins.merged.insert(p.gone, (p.kept, p.against));
            self.joins.dropped.insert(c.face);
            self.joins.notes.push(Note::LensDropped {
                face: c.face,
                kept: p.kept,
                gone: p.gone,
            });
        }
    }

    /// How face `k` collapses, where it is a lens: on a plane, a cylinder or a cone (where its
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
        faces: &[FileFace],
        k: usize,
        uses: &BTreeMap<u64, usize>,
        allowance: f64,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Collapse> {
        let face = faces.get(k)?;
        if self.joins.dropped.contains(&face.entity) || face.points {
            return None;
        }
        if !matches!(
            face.kind.as_str(),
            "PLANE" | "CYLINDRICAL_SURFACE" | "CONICAL_SURFACE"
        ) {
            return None;
        }
        let [es] = face.loops.as_slice() else {
            return None;
        };
        let &[(a, fa), (b, fb)] = es.as_slice() else {
            return None;
        };
        let taken = |e: u64| {
            self.joins.collapsed.contains(&e)
                || self.joins.merged.contains_key(&e)
                || self.joins.merged.values().any(|(x, _)| *x == e)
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
        let across = |e: u64| {
            faces
                .iter()
                .enumerate()
                .position(|(gi, g)| gi != k && g.loops.iter().flatten().any(|u| u.0 == e))
        };
        let (ga, gb) = (across(a)?, across(b)?);
        if uses.get(&a) != Some(&2) || uses.get(&b) != Some(&2) || ga == gb {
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
                let g = faces.get(gi)?;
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
        let same = self.ex.get(edge)?.record("EDGE_CURVE")?.get(4)?.as_bool()?;
        let (curve, [s, t]) = self.edge_feet(edge, budget, stop)?;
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
        let read = self.reader.surface(surface).ok()?;
        let (basis, _) = crate::geom::untrimmed(&read);
        let mut rec = crate::geom::Recognize {
            accuracy: scx_num::units::Accuracy::ZERO,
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
