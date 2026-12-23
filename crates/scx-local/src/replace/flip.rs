// Written for solidcorex. Apache-2.0.
//! An edge between two planes whose new ends meet or cross (the pin's #1126,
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

impl Work<'_, '_> {
    /// The squeezes and flips of the changed edges, `vertices` their ends' new places
    /// (module docs). A flip's ends are moved to `p` and `q` in `vertices`.
    pub(super) fn reshape(
        &self,
        changed: &BTreeSet<EdgeId>,
        vertices: &mut BTreeMap<VertexId, Point3>,
        fixed: &BTreeSet<VertexId>,
    ) -> Result<Reshape, LocalError> {
        let body = self.body;
        let mut out = Reshape::default();
        let mut flips: Vec<Flip> = Vec::new();
        for &e in changed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let [v0, v1] = edge.geometry().ends;
            // An end another change places (a split or a step) is decided there.
            if v0 == v1 || fixed.contains(&v0) || fixed.contains(&v1) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                continue;
            };
            let (Some(&p0), Some(&p1)) = (vertices.get(&v0), vertices.get(&v1)) else {
                continue;
            };
            let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            let [w, a] = fins[..] else {
                continue;
            };
            if w == a {
                continue;
            }
            let (Some(pw), Some(pa)) = (plane(self.surface_of(w)?), plane(self.surface_of(a)?))
            else {
                continue;
            };
            // Each face of the edge must keep three edges or more: a face that closes to
            // nothing with it is the pin's `remove_closed_faces`, not built here.
            if fins.iter().any(|&f| {
                body.face(f)
                    .is_none_or(|x| x.loops().count() != 1 || x.uses().count() < 4)
            }) {
                continue;
            }
            let run = curve.point(interval.max()) - curve.point(interval.min());
            // An edge already within tolerance of a point was not closed by the change.
            if run.length() <= self.tol {
                continue;
            }
            let along = (p1 - p0).dot(run) / run.length();
            if p0.distance(p1) <= self.tol {
                out.squeezed.push((e, v0, v1));
            } else if along < -self.tol
                && let Some(flip) = self.flip(body, e, [v0, v1], [w, a], [pw, pa], [p0, p1])?
            {
                flips.push(flip);
            }
        }
        // A face left with fewer than three edges by its squeezes closes to nothing: that is
        // the pin's `remove_closed_faces`, not built here, so its edges stay as they are.
        let mut lost: BTreeMap<FaceId, usize> = BTreeMap::new();
        for &(e, _, _) in &out.squeezed {
            for f in body.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
                *lost.entry(f.face).or_default() += 1;
            }
        }
        out.squeezed.retain(|&(e, _, _)| {
            body.edge(e).is_some_and(|x| {
                x.fins().all(|f| {
                    body.face(f.face).is_some_and(|face| {
                        face.uses().count() >= 3 + lost.get(&f.face).copied().unwrap_or(0)
                    })
                })
            })
        });
        // Only a retained squeeze can fold its rails. Opposite short
        // sides of a narrow wall can both be candidates and both stay:
        // the section test then decides each span at the body zone.
        for &(e, v0, v1) in &out.squeezed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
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
        // The vertex the edges close onto stays where it is: of two ends, the one more
        // squeezes share (a corner two short edges run into keeps its place, each far end
        // merging into it), else the first as for a lone squeeze.
        let mut shared: BTreeMap<VertexId, usize> = BTreeMap::new();
        for v in out.squeezed.iter().flat_map(|s| [s.1, s.2]) {
            *shared.entry(v).or_default() += 1;
        }
        let count = |v: VertexId| shared.get(&v).copied().unwrap_or(0);
        for s in &mut out.squeezed {
            let (mut keep, mut gone) = (root(&into, s.1), root(&into, s.2));
            if count(gone) > count(keep) {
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
        let [w, a] = faces;
        // At each end: the one more face, the edge on the wall and the edge on the other.
        let mut at: Vec<(FaceId, EdgeId, EdgeId)> = Vec::new();
        for v in ends {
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
            at.push((s, x, y));
        }
        let [(s0, w0, a0), (s1, w1, a1)] = at[..] else {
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
