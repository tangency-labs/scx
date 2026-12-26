// Written for solidcorex. Apache-2.0.
//! An edge whose new ends meet or cross (the pin's #1126,
//! `offset_executive::step_gaps::edge_flip`, the closed edge `close_loop_gap` squeezes and the
//! split `split_corner_vertices` makes of each end).
//!
//! The prism of a trapezoid whose slanted sides converge on a line past its short wall: the
//! wall drafted about its top leans out below, and its foot runs toward where the sides meet.
//! The wall's foot edge (between the wall and the bottom) ends where the wall, the bottom and
//! each side meet. Those two points close up as the foot reaches the sides' meeting line, and
//! past it they cross.
//!
//! - **Closed** (the ends within the tolerance): the edge is squeezed out, its two vertices
//!   one, as the pin squeezes an edge whose vertices met (`squeeze_closed_edge`, for a straight
//!   edge, `squeezes_to_its_vertex`).
//!   A fixed hyperbolic ridge can also shrink back to a bevel stop on a round wall.
//! - **Crossed** (by more than the tolerance): the edge flips. Its faces, `wall` and `across`,
//!   part, and the two faces at its ends (`sides`, one more at each end, which joins exactly
//!   three edges) meet instead, along their planes' line from where it meets the wall's plane
//!   (`p`) to where it meets the other's (`q`). The end vertices become `p` (with the wall's
//!   edges) and `q` (with the other face's). Only between four planes, no end shared by two
//!   flips, as in the pin; anything else leaves the gap refused as before.
//!
//! Each is decided from the vertices' closed-form places, before any edge is built.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{Meeting, Near, OutwardPlane, planes_meeting};
use scx_brep::{Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, Fin, UseGeom, VertexId};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Work, absent};
use crate::error::{LocalDefect, LocalError};

/// An edge whose new ends cross, flipped (module docs).
pub(super) struct Flip {
    /// The edge; it goes.
    pub(super) edge: EdgeId,
    /// Its end vertices, the first becoming `p`, the second `q`.
    pub(super) ends: [VertexId; 2],
    /// At each end, the edge on `wall` and the edge on `across`.
    pub(super) wall_edges: [EdgeId; 2],
    pub(super) across_edges: [EdgeId; 2],
    /// The face at each end that the new edge runs between.
    pub(super) sides: [FaceId; 2],
    /// Where the sides' line meets the wall's plane and the other face's.
    pub(super) p: Point3,
    pub(super) q: Point3,
}

/// What the new ends of the changed edges reshape.
#[derive(Default)]
pub(super) struct Reshape {
    /// Edges squeezed out, in order: the edge, the vertex kept and the vertex merged into it,
    /// each as the squeezes before it left them (the same vertex twice where they already
    /// merged its ends).
    pub(super) squeezed: Vec<(EdgeId, VertexId, VertexId)>,
    pub(super) flips: Vec<Flip>,
}

impl Reshape {
    /// The edges that go.
    pub(super) fn gone(&self) -> impl Iterator<Item = EdgeId> + '_ {
        self.squeezed
            .iter()
            .map(|s| s.0)
            .chain(self.flips.iter().map(|f| f.edge))
    }

    /// The ends edge `e` has after the reshape, its old ones `ends`.
    pub(super) fn ends(&self, e: EdgeId, ends: [VertexId; 2]) -> [VertexId; 2] {
        let mut out = ends;
        for &(_, keep, gone) in &self.squeezed {
            for v in &mut out {
                if *v == gone {
                    *v = keep;
                }
            }
        }
        for f in &self.flips {
            // The wall's edge at the second end now ends at the first (`p`); the other face's
            // edge at the first end, at the second (`q`).
            for (edge, from, to) in [
                (f.wall_edges[1], f.ends[1], f.ends[0]),
                (f.across_edges[0], f.ends[0], f.ends[1]),
            ] {
                if e == edge {
                    for v in &mut out {
                        if *v == from {
                            *v = to;
                        }
                    }
                }
            }
        }
        out
    }
}

/// A plane surface's point and normal.
pub(super) fn plane(s: &Surface) -> Option<(Point3, Vec3)> {
    match s {
        Surface::Plane(p) => Some((p.frame().origin(), *p.frame().z())),
        _ => None,
    }
}

/// The third face at an ordinary corner of an edge, and the two
/// rails in the order of the incident faces.
fn corner(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    [w, a]: [FaceId; 2],
) -> Result<Option<(FaceId, EdgeId, EdgeId)>, LocalError> {
    let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
    let others: Vec<EdgeId> = vx
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&x| x != e)
        .collect();
    let mut unique = others.clone();
    unique.sort_unstable();
    unique.dedup();
    if unique.len() != 2 || others.len() != 2 {
        return Ok(None);
    }
    let mut side = None;
    let (mut on_w, mut on_a) = (None, None);
    for &x in &unique {
        let fins: Vec<FaceId> = body
            .edge(x)
            .ok_or_else(|| absent(x.into()))?
            .fins()
            .map(|f| f.face)
            .collect();
        let [f, g] = fins[..] else {
            return Ok(None);
        };
        let (here, other) = if f == w || f == a { (f, g) } else { (g, f) };
        if other == w || other == a || (here != w && here != a) {
            return Ok(None);
        }
        if side.is_some_and(|s| s != other) {
            return Ok(None);
        }
        side = Some(other);
        if here == w {
            on_w = Some(x);
        } else {
            on_a = Some(x);
        }
    }
    let (Some(s), Some(x), Some(y)) = (side, on_w, on_a) else {
        return Ok(None);
    };
    Ok(Some((s, x, y)))
}

impl Work<'_, '_> {
    /// The squeezes and flips of the touched edges, or of the changed ones alone
    /// ([`Work::passing`]), `vertices` their ends' new places
    /// (module docs). A flip's ends are moved to `p` and `q` in `vertices`.
    pub(super) fn reshape(
        &self,
        touched: &BTreeSet<EdgeId>,
        changed: &BTreeSet<EdgeId>,
        vertices: &mut BTreeMap<VertexId, Point3>,
        fixed: &BTreeSet<VertexId>,
    ) -> Result<Reshape, LocalError> {
        let body = self.body;
        let mut out = Reshape::default();
        let mut flips: Vec<Flip> = Vec::new();
        for &e in if self.passing { touched } else { changed } {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let [v0, v1] = edge.geometry().ends;
            // An end another change places (a split or a step) is decided there.
            if v0 == v1 || fixed.contains(&v0) || fixed.contains(&v1) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                continue;
            };
            // The ridge left by a bevel stop is a single nonperiodic
            // branch. It can close back onto the fixed barrel corner,
            // but crossing that corner is a different change.
            if matches!(curve, Curve::Hyperbola(_)) && !changed.contains(&e) {
                let (held, moving, p) = match (vertices.get(&v0), vertices.get(&v1)) {
                    (Some(&p), None) => (edge.end(), edge.start(), p),
                    (None, Some(&p)) => (edge.start(), edge.end(), p),
                    _ => continue,
                };
                if p.distance(held.point()) > self.tol || edge.fins().len() != 2 {
                    continue;
                }
                let mut fins = edge.fins();
                let (Some(l), Some(r)) = (fins.next(), fins.next()) else {
                    continue;
                };
                let sides = [l.face, r.face];
                if let Some((barrel, _, _)) = corner(body, e, held.id(), sides)?
                    && let Some((stop, _, _)) = corner(body, e, moving.id(), sides)?
                    && self.bevel_stop(
                        [l.face, barrel, r.face, stop],
                        p,
                        held.point(),
                        moving.point(),
                    )
                {
                    out.squeezed.push((e, held.id(), moving.id()));
                }
                continue;
            }
            // On a fixed line one end can pass the other even
            // when only one transverse plane moves. The far end
            // then has no entry in the vertex plan.
            let (p0, p1, far) = match (vertices.get(&v0), vertices.get(&v1)) {
                (Some(&p), Some(&q)) => (p, q, None),
                (Some(&p), None) if matches!(curve, Curve::Line(_)) => {
                    (p, edge.end().point(), Some(edge.end()))
                }
                (None, Some(&q)) if matches!(curve, Curve::Line(_)) => {
                    (edge.start().point(), q, Some(edge.start()))
                }
                _ => continue,
            };
            // Only collisions need the incidence and support checks.
            let run = curve.point(interval.max()) - curve.point(interval.min());
            let length = run.length();
            if length <= self.tol {
                continue;
            }
            let closed = p0.distance(p1) <= self.tol;
            let crossed = (p1 - p0).dot(run) / length < -self.tol;
            if !closed && !crossed {
                continue;
            }
            // The additional corner lies outside the original
            // trimming set. Admit only an ordinary planar corner
            // whose two other straight runs can be retrimmed.
            if let Some(v) = far
                && (changed.contains(&e)
                    || v.edges().count() != 3
                    || !v.edges().all(|rail| {
                        matches!(
                            rail.shape(),
                            EdgeShape::Curve {
                                curve: Curve::Line(_),
                                ..
                            }
                        ) && rail.fins().len() == 2
                            && rail.fins().all(|fin| {
                                body.face(fin.face)
                                    .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
                            })
                    }))
            {
                continue;
            }
            let mut fins = edge.fins();
            let (Some(first), Some(second), None) = (fins.next(), fins.next(), fins.next()) else {
                continue;
            };
            let [w, a] = [first.face, second.face];
            if w == a {
                continue;
            }
            let (Some(pw), Some(pa)) = (plane(self.surface_of(w)?), plane(self.surface_of(a)?))
            else {
                continue;
            };
            // A stationary section may wrap through a seam. Only
            // a straight run is ordered by its chord.
            if !changed.contains(&e) && !matches!(curve, Curve::Line(_)) {
                continue;
            }
            if closed {
                out.squeezed.push((e, v0, v1));
            } else if let Some(flip) = self.flip(body, e, [v0, v1], [w, a], [pw, pa], [p0, p1])? {
                flips.push(flip);
            }
        }
        // An unchanged edge is judged above by where its ends would go of themselves. Where a
        // changed edge flips at one of them, the flip places that end instead (`p` or `q`), so
        // the edge has not met or passed its far end there: the flip alone is the event.
        let placed: BTreeSet<VertexId> = flips
            .iter()
            .filter(|f| changed.contains(&f.edge))
            .flat_map(|f| f.ends)
            .collect();
        let own = |e: &EdgeId, ends: [VertexId; 2]| {
            changed.contains(e) || !ends.iter().any(|v| placed.contains(v))
        };
        flips.retain(|f| own(&f.edge, f.ends));
        out.squeezed.retain(|s| own(&s.0, [s.1, s.2]));
        // A short loop cannot borrow edges from another loop of
        // the same face. Charge all disappearing edges to the
        // actual contour before accepting any of its changes.
        let mut lost = BTreeMap::<FaceId, BTreeSet<EdgeId>>::new();
        for e in out
            .squeezed
            .iter()
            .map(|s| s.0)
            .chain(flips.iter().map(|f| f.edge))
        {
            for fin in body.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
                lost.entry(fin.face).or_default().insert(e);
            }
        }
        let mut blocked = BTreeSet::new();
        for (f, removed) in lost {
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            for lp in face.loops() {
                if lp.len() >= 3 + removed.len() {
                    continue;
                }
                let losses = || {
                    lp.uses()
                        .map(|u| u.edge().id())
                        .filter(|id| removed.contains(id))
                };
                if lp.len() < 3 + losses().count() {
                    blocked.extend(losses());
                }
            }
        }
        out.squeezed.retain(|s| !blocked.contains(&s.0));
        flips.retain(|f| !blocked.contains(&f.edge));
        // Only a retained squeeze can fold its rails. Opposite short
        // sides of a narrow wall can both be candidates and both stay:
        // the section test then decides each span at the body zone.
        let mut stationary = BTreeSet::new();
        for &(e, v0, v1) in &out.squeezed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            // Add a stationary endpoint only once the squeeze is
            // retained. Its other incident edges are retrimmed too.
            for v in [v0, v1] {
                if let std::collections::btree_map::Entry::Vacant(slot) = vertices.entry(v) {
                    stationary.insert(v);
                    slot.insert(body.vertex(v).ok_or_else(|| absent(v.into()))?.point());
                }
            }
            let p0 = *vertices.get(&v0).ok_or_else(|| absent(v0.into()))?;
            let p1 = *vertices.get(&v1).ok_or_else(|| absent(v1.into()))?;
            // Two parallel rails running in the same direction from
            // this short side would be folded onto one another by
            // the squeeze. The end of a thin strip is not an apex.
            for face in edge.fins().map(|fin| fin.face) {
                let ray = |v, p| {
                    let mut edges = body
                        .vertex(v)?
                        .edges()
                        .filter(|x| x.id() != e && x.fins().any(|u| u.face == face));
                    let rail = edges.next()?;
                    if edges.next().is_some()
                        || !matches!(
                            rail.shape(),
                            EdgeShape::Curve {
                                curve: Curve::Line(_),
                                ..
                            }
                        )
                    {
                        return None;
                    }
                    let far = if rail.start().id() == v {
                        rail.end()
                    } else {
                        rail.start()
                    };
                    let q = vertices
                        .get(&far.id())
                        .copied()
                        .unwrap_or_else(|| far.point());
                    let dir: Vec3 = q - p;
                    (dir.length() > self.tol).then_some(dir)
                };
                if let (Some(a), Some(b)) = (ray(v0, p0), ray(v1, p1))
                    && a.dot(b) > 0.
                    && a.cross(b).length() <= 128. * f64::EPSILON * a.length() * b.length()
                {
                    return Err(
                        super::gap(vec![face], super::GapCause::EdgeVanishes { edge: e }).into(),
                    );
                }
            }
        }
        // Squeezes that share a vertex chain into one point (two short edges at a corner,
        // each closing onto it): each merges the vertices its ends have become so far, as the
        // pin's `squeeze_closed_edge` squeezes one edge after another on the body as it then
        // is. An edge whose ends are one already goes with nothing more to merge (row PF5588).
        let mut into: BTreeMap<VertexId, VertexId> = BTreeMap::new();
        let root = |into: &BTreeMap<VertexId, VertexId>, mut v: VertexId| {
            while let Some(&w) = into.get(&v) {
                v = w;
            }
            v
        };
        // Keep a stationary corner exactly on its original supports,
        // even if the moving end is within tolerance. Otherwise prefer
        // the corner shared by more squeezes, then the first end.
        let mut shared: BTreeMap<VertexId, usize> = BTreeMap::new();
        for v in out.squeezed.iter().flat_map(|s| [s.1, s.2]) {
            *shared.entry(v).or_default() += 1;
        }
        let priority = |v: VertexId| {
            (
                stationary.contains(&v),
                shared.get(&v).copied().unwrap_or(0),
            )
        };
        for s in &mut out.squeezed {
            let (mut keep, mut gone) = (root(&into, s.1), root(&into, s.2));
            if priority(gone) > priority(keep) {
                (keep, gone) = (gone, keep);
            }
            if keep != gone {
                into.insert(gone, keep);
            }
            *s = (s.0, keep, gone);
        }
        // An end shared by two flips, or by a flip and a squeeze, has more changes than one
        // edge: those stay as they are (and refuse as before).
        let mut uses: BTreeMap<VertexId, usize> = BTreeMap::new();
        for v in flips
            .iter()
            .flat_map(|f| f.ends)
            .chain(out.squeezed.iter().flat_map(|s| [s.1, s.2]))
        {
            *uses.entry(v).or_default() += 1;
        }
        flips.retain(|f| f.ends.iter().all(|v| uses.get(v) == Some(&1)));
        for f in &flips {
            vertices.insert(f.ends[0], f.p);
            vertices.insert(f.ends[1], f.q);
        }
        for &(_, keep, gone) in &out.squeezed {
            if let Some(&p) = vertices.get(&keep) {
                vertices.insert(gone, p);
            }
        }
        out.flips = flips;
        Ok(out)
    }

    /// The flip of edge `e` between the planes of `faces`, or `None` where its ends are not
    /// each a vertex of three edges with one more plane face, two different ones, whose line
    /// meets both planes.
    fn flip(
        &self,
        body: &Brep,
        e: EdgeId,
        ends: [VertexId; 2],
        faces: [FaceId; 2],
        planes: [(Point3, Vec3); 2],
        at_ends: [Point3; 2],
    ) -> Result<Option<Flip>, LocalError> {
        let Some((s0, w0, a0)) = corner(body, e, ends[0], faces)? else {
            return Ok(None);
        };
        let Some((s1, w1, a1)) = corner(body, e, ends[1], faces)? else {
            return Ok(None);
        };
        if s0 == s1 {
            return Ok(None);
        }
        let (Some(q0), Some(q1)) = (plane(self.surface_of(s0)?), plane(self.surface_of(s1)?))
        else {
            return Ok(None);
        };
        let Some(line) = self.planes_line(q0, q1, at_ends) else {
            return Ok(None);
        };
        let (Some(p), Some(q)) = (
            meet(line, planes[0], self.tol),
            meet(line, planes[1], self.tol),
        ) else {
            return Ok(None);
        };
        Ok(Some(Flip {
            edge: e,
            ends,
            wall_edges: [w0, w1],
            across_edges: [a0, a1],
            sides: [s0, s1],
            p,
            q,
        }))
    }

    /// The line of two planes, from [`planes_meeting`] held to the tolerance over the body's
    /// reach (the planes' and the edge ends' spread); `None` where they are parallel or no point of it can be placed.
    pub(super) fn planes_line(
        &self,
        a: (Point3, Vec3),
        b: (Point3, Vec3),
        at: [Point3; 2],
    ) -> Option<(Point3, Vec3)> {
        let reach = a.0.distance(b.0) + a.0.distance(at[0]) + a.0.distance(at[1]);
        let near = Near::new(
            Length::from_mm(self.tol),
            Length::from_mm(reach.max(self.tol)),
        )
        .ok()?;
        let plane = |(point, outward): (Point3, Vec3)| OutwardPlane { point, outward };
        match planes_meeting(&plane(a), &plane(b), &near) {
            Ok(Meeting::Line(l)) => Some((l.point, l.direction)),
            _ => None,
        }
    }
}

/// Where the line `(point, unit direction)` meets the plane, `None` where it runs along it or
/// the point found is not on the plane within `tol`.
pub(super) fn meet(line: (Point3, Vec3), plane: (Point3, Vec3), tol: f64) -> Option<Point3> {
    let ((o, d), (q, n)) = (line, plane);
    let across = d.dot(n);
    if across == 0.0 {
        return None;
    }
    let p = o + d * ((q - o).dot(n) / across);
    (p.is_finite() && (p - q).dot(n).abs() <= tol * n.length()).then_some(p)
}

/// Writes the reshape into `draft`: each squeezed edge's vertices merged, and each flip's
/// edges rewired and its new edge put into its sides' loops. The gone edges are already
/// removed with their uses.
pub(super) fn build(draft: &mut Draft, reshape: &Reshape) -> Result<(), LocalError> {
    for &(_, keep, gone) in &reshape.squeezed {
        if keep == gone {
            continue;
        }
        rewire(draft, gone, keep, None)?;
        draft
            .merge_vertex(gone, keep)
            .ok_or_else(|| absent(gone.into()))?;
    }
    for f in &reshape.flips {
        let [v0, v1] = f.ends;
        rewire(draft, v1, v0, Some(f.wall_edges[1]))?;
        rewire(draft, v0, v1, Some(f.across_edges[0]))?;
        let line = Line::new(f.p, f.q - f.p).map_err(LocalDefect::Curve)?;
        let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| absent(f.edge.into()))?;
        let e = draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Line(line),
                interval: unit,
            },
            [v0, v1],
        ))?;
        for (side, pair) in [
            (f.sides[0], [f.wall_edges[0], f.across_edges[0]]),
            (f.sides[1], [f.wall_edges[1], f.across_edges[1]]),
        ] {
            let sense = place(draft, side, pair, e, v0)?;
            draft
                .adjacency_mut(e)
                .ok_or_else(|| absent(e.into()))?
                .fins
                .push(Fin::new(side, sense));
        }
    }
    Ok(())
}

/// Every end at `from` of `only` (or of every edge) moved to `to`.
pub(super) fn rewire(
    draft: &mut Draft,
    from: VertexId,
    to: VertexId,
    only: Option<EdgeId>,
) -> Result<(), LocalError> {
    let edges: Vec<EdgeId> = match only {
        Some(e) => vec![e],
        None => draft.edges().map(scx_brep::Edge::id).collect(),
    };
    for e in edges {
        let geom = draft.edge_mut(e).ok_or_else(|| absent(e.into()))?;
        for end in &mut geom.ends {
            if *end == from {
                *end = to;
            }
        }
    }
    Ok(())
}

/// Puts a use of the new edge `e` (from `start`) into `side`'s loop between the uses of the
/// two edges `pair`, running on from where the first of them ends; the use's sense. Where the
/// two edges meet twice in the loop (a loop of just the two, as a piece's arc and its edge
/// across a side), the meeting at one of `e`'s ends.
pub(super) fn place(
    draft: &mut Draft,
    side: FaceId,
    pair: [EdgeId; 2],
    e: EdgeId,
    start: VertexId,
) -> Result<Sense, LocalError> {
    let face = draft.face(side).ok_or_else(|| absent(side.into()))?;
    let mut found = Vec::new();
    for (l, lp) in face.record().loops.iter().enumerate() {
        let nexts = lp.uses.iter().cycle().skip(1);
        for (i, (u, next)) in lp.uses.iter().zip(nexts).enumerate() {
            if pair.contains(&u.edge) && pair.contains(&next.edge) && u.edge != next.edge {
                let ends = draft.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
                let [s, t] = ends.geometry().ends;
                let end = if u.sense == Sense::Forward { t } else { s };
                found.push((l, i + 1, end));
            }
        }
    }
    if found.len() > 1 {
        let own = draft
            .edge(e)
            .ok_or_else(|| absent(e.into()))?
            .geometry()
            .ends;
        found.retain(|&(_, _, end)| own.contains(&end));
    }
    let Some(&(l, i, end)) = found.last() else {
        return Err(absent(pair[0].into()));
    };
    let sense = if end == start {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let rec = draft.face_mut(side).ok_or_else(|| absent(side.into()))?;
    let lp = rec.loops.get_mut(l).ok_or_else(|| absent(side.into()))?;
    lp.uses.insert(
        i,
        EdgeUse::new(e, sense, UseGeom::Point(Point2::new(0.0, 0.0))),
    );
    Ok(sense)
}
