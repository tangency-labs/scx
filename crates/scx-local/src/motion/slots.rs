// Written for solidcorex. Apache-2.0.
//! A through bore moved out through a side (the pin's #32203,
//! `cut_passing_walls`). Both lids cross at once. The two sections of
//! the side with the bore run from one lid to the other, so neither
//! lid has a path between its two crossings on that side alone.
//!
//! Read a straight plate with parallel circular bores and convex polygonal
//! ends. Every moved disc must cut just one common side, clear of the
//! corners, the other sides and all other discs. In a section parallel to
//! a lid, the result is that polygon less the translated discs. On both
//! lids keep the arcs inside the plate and the segments outside the discs.
//! Join matching crossings by rulings. A seam in the removed cap of the
//! disc goes with it. A seam in the surviving arc still divides the wall.
//!
//! The surviving material stays connected: the cutouts are disjoint,
//! each meets the outline in one interval, and the other holes stay
//! strictly inside it. All the faces keep their sides. A bore's surface
//! is translated, and each piece of the side or bore has its old sense.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, LoopRecord, Origin, VertexId};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::math::Affine;

use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Moved, out_side};

// Frame axes after a rigid placement, allowing for rounding only.
const ROUND_OFF: f64 = 64.0 * f64::EPSILON;

fn across(body: &Brep, edge: EdgeId, face: FaceId) -> Option<FaceId> {
    let mut fins = body.edge(edge)?.fins();
    let (a, b) = (fins.next()?.face, fins.next()?.face);
    if fins.next().is_some() {
        return None;
    }
    if a == face {
        Some(b)
    } else if b == face {
        Some(a)
    } else {
        None
    }
}

struct Bore {
    rims: [EdgeId; 2],
    seam: EdgeId,
    lids: [FaceId; 2],
}

fn bore(body: &Brep, wall: FaceId) -> Option<Bore> {
    let f = body.face(wall)?;
    let Surface::Cylinder(c) = f.surface() else {
        return None;
    };
    if f.loops().len() != 1 || out_side(body, wall).ok()?? * c.sense().sign() >= 0. {
        return None;
    }
    let mut seam = None;
    let mut rims = Vec::new();
    for u in f.uses() {
        let e = u.edge();
        let other = across(body, e.id(), wall)?;
        match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } if other == wall => {
                if seam.replace(e.id()).is_some_and(|s| s != e.id()) {
                    return None;
                }
            }
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            } if e.start().id() == e.end().id() && other != wall => {
                rims.push((other, e.id()));
            }
            _ => return None,
        }
    }
    rims.sort_unstable();
    let [(a, x), (b, y)] = rims[..] else {
        return None;
    };
    let seam = seam?;
    let ends = body.edge(seam)?.ends();
    if a == b
        || ends[0] == ends[1]
        || !ends.contains(&body.edge(x)?.start().id())
        || !ends.contains(&body.edge(y)?.start().id())
    {
        return None;
    }
    Some(Bore {
        rims: [x, y],
        seam,
        lids: [a, b],
    })
}

struct Side {
    face: FaceId,
    origin: Point3,
    outward: Vec3,
    edges: [EdgeId; 2],
}

impl Side {
    fn height(&self, p: Point3) -> f64 {
        (p - self.origin).dot(self.outward)
    }
}

fn edge_on(body: &Brep, lid: FaceId, side: FaceId) -> Option<EdgeId> {
    body.face(side)?
        .uses()
        .map(|u| u.edge().id())
        .find(|&e| across(body, e, side) == Some(lid))
}

fn side(body: &Brep, lids: [FaceId; 2], face: FaceId, axis: Vec3) -> Option<Side> {
    let f = body.face(face)?;
    let Surface::Plane(p) = f.surface() else {
        return None;
    };
    let outward = p.frame().z().as_vec() * out_side(body, face).ok()??;
    if outward.dot(axis).abs() > ROUND_OFF
        || f.loops().len() != 1
        || f.uses().count() != 4
        || !f.uses().all(|u| {
            matches!(
                u.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        })
    {
        return None;
    }
    Some(Side {
        face,
        origin: p.frame().origin(),
        outward,
        edges: [edge_on(body, lids[0], face)?, edge_on(body, lids[1], face)?],
    })
}

struct Opening {
    side: Side,
    bores: BTreeMap<FaceId, Bore>,
}

// Test a disc on the first lid first. In particular a move wholly
// inside the plate need not visit the other holes.
fn opening(body: &Brep, moved: &BTreeSet<FaceId>, delta: Vec3, cx: &Cx<'_>) -> Option<Opening> {
    let &first = moved.first()?;
    let Bore { lids, .. } = bore(body, first)?;
    let Surface::Cylinder(c) = body.face(first)?.surface() else {
        return None;
    };
    let axis = c.frame().z().as_vec();
    let zone = body.resolution().zone().mm();
    if delta.dot(axis).abs() > ROUND_OFF * delta.length() {
        return None;
    }
    let sides: Vec<Side> = body
        .face(lids[0])?
        .loops()
        .next()?
        .uses()
        .map(|u| side(body, lids, across(body, u.edge().id(), lids[0])?, axis))
        .collect::<Option<_>>()?;
    let index = sides
        .iter()
        .position(|s| s.height(c.frame().origin() + delta).abs() < c.radius().mm() - zone)?;
    let exit = sides.get(index)?;
    // Do not make a classification at the document's resolution on
    // entities which need a larger tolerance.
    let loose = |r: &scx_num::cert::Recorded| r.acc.length().mm() > zone;
    if body.regions().len() != 2
        || body.shells().len() != 2
        || body
            .edges()
            .any(|e| e.fins().len() != 2 || e.accuracy().is_some_and(loose))
        || body
            .vertices()
            .any(|v| v.edges().next().is_none() || v.accuracy().is_some_and(loose))
        || body
            .faces()
            .any(|f| f.uses().any(|u| u.bound().is_some_and(loose)))
    {
        return None;
    }
    let names: BTreeSet<_> = sides.iter().map(|s| s.face).collect();
    if names.len() != sides.len() {
        return None;
    }
    for (i, lid) in lids.into_iter().enumerate() {
        let face = body.face(lid)?;
        let Surface::Plane(p) = face.surface() else {
            return None;
        };
        if p.frame().z().as_vec().cross(axis).length() > ROUND_OFF {
            return None;
        }
        let outline = face.loops().next()?;
        let edges = sides
            .iter()
            .map(|s| s.edges.get(i).copied())
            .collect::<Option<BTreeSet<_>>>()?;
        if outline.uses().len() != sides.len()
            || edges.len() != sides.len()
            || !outline.uses().all(|u| edges.contains(&u.edge().id()))
        {
            return None;
        }
        for u in outline.uses() {
            if sides.iter().any(|s| s.height(u.start().point()) > zone) {
                return None;
            }
        }
    }
    let mut bores = BTreeMap::new();
    let mut discs = Vec::new();
    for lp in body.face(lids[0])?.loops().skip(1) {
        cx.stop.check().ok()?;
        let mut uses = lp.uses();
        let edge = uses.next()?.edge();
        if uses.next().is_some() {
            return None;
        }
        let wall = across(body, edge.id(), lids[0])?;
        let hole = bore(body, wall)?;
        let Surface::Cylinder(s) = body.face(wall)?.surface() else {
            return None;
        };
        if hole.lids != lids || s.frame().z().as_vec().cross(axis).length() > ROUND_OFF {
            return None;
        }
        let EdgeShape::Curve {
            curve: Curve::Circle(circle),
            ..
        } = edge.shape()
        else {
            return None;
        };
        let center = circle.frame().origin();
        let r = s.radius().mm();
        // Both caps must cut this same cylinder at right angles.
        for rim in hole.rims {
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            } = body.edge(rim)?.shape()
            else {
                return None;
            };
            if c.frame().z().as_vec().cross(axis).length() > ROUND_OFF
                || (c.frame().origin() - s.frame().origin())
                    .cross(axis)
                    .length()
                    > zone
                || (c.radius().mm() - r).abs() > zone
                || (interval.max() - interval.min() - core::f64::consts::TAU).abs() > ROUND_OFF
            {
                return None;
            }
        }
        let moves = moved.contains(&wall);
        let at = if moves { center + delta } else { center };
        for plane in &sides {
            if plane.height(center) >= -r - zone {
                return None;
            }
            let h = plane.height(at);
            if moves && plane.face == exit.face {
                if h.abs() >= r - zone {
                    return None;
                }
            } else if h >= -r - zone {
                return None;
            }
        }
        if discs
            .iter()
            .any(|&(p, radius)| at.distance(p) <= r + radius + zone)
        {
            return None;
        }
        discs.push((at, r));
        if moves {
            bores.insert(wall, hole);
        }
    }
    if bores.len() != moved.len()
        || body.faces().len() != sides.len() + discs.len() + 2
        || body.face(lids[1])?.loops().len() != discs.len() + 1
    {
        return None;
    }
    Some(Opening {
        side: sides.into_iter().nth(index)?,
        bores,
    })
}

// A transverse section, away from the seam and the ends of the side.
// The two hits on the line are the foot of the centre plus or minus
// the half chord. Return the parameters on the circle and line together.
fn crossings(d: &Draft, rim: EdgeId, edge: EdgeId, zone: f64) -> Option<[(f64, f64); 2]> {
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        interval: arc,
    } = d.edge(rim)?.shape()?
    else {
        return None;
    };
    let EdgeShape::Curve {
        curve: Curve::Line(l),
        interval: span,
    } = d.edge(edge)?.shape()?
    else {
        return None;
    };
    let frame = c.frame();
    let center = frame.origin();
    let r = c.radius().mm();
    let speed = l.direction().length();
    let mid = (center - l.origin()).dot(l.direction() * (1. / speed)) / speed;
    let h = l.point(mid).distance(center);
    if h >= r - zone {
        return None;
    }
    let dt = ((r - h) * (r + h)).sqrt() / speed;
    let hit = |t: f64| {
        if t <= span.min() + zone / speed || t >= span.max() - zone / speed {
            return None;
        }
        let v = l.point(t) - center;
        let angle = fmath::atan2(
            c.sense().sign() * v.dot(frame.y().as_vec()),
            v.dot(frame.x().as_vec()),
        );
        let u = arc.min() + (angle - arc.min()).rem_euclid(core::f64::consts::TAU);
        if u <= arc.min() + zone / r
            || u >= arc.max() - zone / r
            || c.point(u).distance(l.point(t)) > zone
        {
            return None;
        }
        Some((u, t))
    };
    Some([hit(mid - dt)?, hit(mid + dt)?])
}

fn shift(d: &mut Draft, id: EdgeId, map: &Affine) -> Option<()> {
    let EdgeShape::Curve { curve, .. } = &mut d.edge_mut(id)?.shape else {
        return None;
    };
    *curve = curve.transformed(map).ok()?.0;
    Some(())
}

fn point(d: &Draft, v: VertexId) -> Option<Point3> {
    Some(d.vertex(v)?.record().point)
}

#[derive(Default)]
struct Cuts {
    // Each cut of a side edge, in that edge's own parameter.
    hits: BTreeMap<EdgeId, Vec<(f64, VertexId)>>,
    // The new pieces besides the first, which keeps the input id.
    parts: BTreeMap<EdgeId, Vec<EdgeId>>,
    gone: BTreeSet<EdgeId>,
    vertices: Vec<VertexId>,
    sections: Vec<EdgeId>,
}

impl Cuts {
    fn rim(
        &mut self,
        d: &mut Draft,
        rim: EdgeId,
        edge: EdgeId,
        side: &Side,
        zone: f64,
    ) -> Option<[VertexId; 2]> {
        let [mut a, mut b] = crossings(d, rim, edge, zone)?;
        if a.0 > b.0 {
            core::mem::swap(&mut a, &mut b);
        }
        let (x, middle) = d.split_edge(rim, a.0).ok()?;
        let (y, last) = d.split_edge(middle, b.0).ok()?;
        self.hits
            .entry(edge)
            .or_default()
            .extend([(a.1, x), (b.1, y)]);
        self.parts.insert(rim, vec![middle, last]);
        for e in [rim, middle, last] {
            let EdgeShape::Curve { curve, interval } = d.edge(e)?.shape()? else {
                return None;
            };
            let height = side.height(curve.point(interval.mid()));
            if height > 0. {
                self.gone.insert(e);
            }
        }
        Some([x, y])
    }

    fn wall(
        &mut self,
        d: &mut Draft,
        wall: FaceId,
        hole: &Bore,
        side: &Side,
        delta: Vec3,
        zone: f64,
    ) -> Option<()> {
        let map = Affine::translation(delta);
        let s = d.face(wall)?.surface().transformed(&map).ok()?.0;
        d.edit_face(wall, |r| r.surface = s)?;
        for e in [hole.seam, hole.rims[0], hole.rims[1]] {
            shift(d, e, &map)?;
        }
        let ends = d.edge(hole.seam)?.ends();
        for v in ends {
            let p = point(d, v)? + delta;
            if side.height(p).abs() <= zone {
                return None;
            }
            d.vertex_mut(v)?.point = p;
        }
        let outside = |v| Some(side.height(point(d, v)?) > 0.);
        if outside(ends[0])? != outside(ends[1])? {
            return None;
        }
        if outside(ends[0])? {
            self.gone.insert(hole.seam);
            self.vertices.extend(ends);
        }
        let first = self.rim(d, hole.rims[0], side.edges[0], side, zone)?;
        let mut last = self.rim(d, hole.rims[1], side.edges[1], side, zone)?;
        let Surface::Cylinder(c) = d.face(wall)?.surface() else {
            return None;
        };
        let axis = c.frame().z().as_vec();
        if (point(d, last[0])? - point(d, first[0])?)
            .cross(axis)
            .length()
            > zone
        {
            last.swap(0, 1);
        }

        for (x, y) in first.into_iter().zip(last) {
            let (a, b) = (point(d, x)?, point(d, y)?);
            if (b - a).cross(axis).length() > zone {
                return None;
            }
            let edge = EdgeShape::Curve {
                curve: Curve::Line(Line::through(a, b).ok()?),
                interval: Extent1d::new(0., 1.)?,
            };
            let id = d.add_edge(EdgeGeom::new(edge, [x, y])).ok()?;
            d.derive(id, Origin::Free).ok()?;
            self.sections.push(id);
        }

        Some(())
    }

    // The lid and side loops are off the draft during the cuts. Split
    // the long edges in order, writing those faces only once however
    // many holes open on them. Each second piece lies inside a disc.
    fn split_side(&mut self, d: &mut Draft) -> Option<()> {
        for (&edge, hits) in &mut self.hits {
            hits.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut rest = edge;
            for (i, &(t, keep)) in hits.iter().enumerate() {
                let (gone, next) = d.split_edge(rest, t).ok()?;
                for e in [rest, next] {
                    for v in &mut d.edge_mut(e)?.ends {
                        if *v == gone {
                            *v = keep;
                        }
                    }
                }
                d.merge_vertex(gone, keep)?;
                self.parts.entry(edge).or_default().push(next);
                if i % 2 == 0 {
                    self.gone.insert(next);
                }
                rest = next;
            }
        }
        Some(())
    }

    fn cut(&self, lp: &LoopRecord) -> bool {
        lp.uses.iter().any(|u| self.parts.contains_key(&u.edge))
    }

    fn pieces(&self, body: &Brep, id: FaceId) -> Option<Vec<(EdgeId, Sense)>> {
        let mut uses = Vec::new();
        for u in body
            .face(id)?
            .record()
            .loops
            .iter()
            .filter(|lp| self.cut(lp))
            .flat_map(|lp| &lp.uses)
        {
            let e = u.edge;
            for &part in core::iter::once(&e).chain(self.parts.get(&e).into_iter().flatten()) {
                if !self.gone.contains(&part) {
                    uses.push((part, u.sense));
                }
            }
        }
        Some(uses)
    }
}

// Each loose end has just one continuation. At a surviving seam
// distinguish the two departures from the same vertex: an arc goes
// to the seam and the seam goes to the arc on that same patch.
fn cycles(
    d: &Draft,
    id: FaceId,
    cx: &Cx<'_>,
    uses: Vec<(EdgeId, Sense)>,
    links: &[EdgeId],
    seam: Option<EdgeId>,
) -> Option<Vec<LoopRecord>> {
    let mut starts = BTreeMap::new();
    for u in uses {
        let a = d.edge(u.0)?.geometry().start(u.1);
        if starts.insert((a, Some(u.0) == seam), u).is_some() {
            return None;
        }
    }
    for &link in links {
        let [a, b] = d.edge(link)?.ends();
        let (start, sense) = match (
            starts.contains_key(&(a, false)),
            starts.contains_key(&(b, false)),
        ) {
            (false, true) => (a, Sense::Forward),
            (true, false) => (b, Sense::Reversed),
            _ => return None,
        };
        starts.insert((start, false), (link, sense));
    }
    let mut result = Vec::new();
    while let Some((first, mut u)) = starts.pop_first() {
        let mut path = Vec::new();
        loop {
            let end = d.edge(u.0)?.geometry().end(u.1);
            let take_seam = Some(u.0) != seam
                && seam.is_some_and(|s| d.edge(s).is_some_and(|e| e.ends().contains(&end)));
            path.push(u);
            let next = (end, take_seam);
            if next == first {
                break;
            }
            u = starts.remove(&next)?;
        }
        cx.stop.check().ok()?;
        // Each cycle bounds a separate patch. Only write the new
        // outline on a lid: its remaining inner loops stay as they are.
        let surface = d.face(id)?.surface();
        result.push(d.exact_loops(surface, &[path], cx.doc).ok()?.pop()?);
    }
    Some(result)
}

fn patches(d: &mut Draft, id: FaceId, loops: Vec<LoopRecord>) -> Option<()> {
    let mut parts = loops.into_iter();
    let first = parts.next()?;
    d.edit_face(id, |r| r.loops = vec![first])?;

    for lp in parts {
        let old = d.face(id)?.record();
        let record = scx_brep::FaceRecord::new(old.surface.clone(), old.sides, vec![lp]);
        let new = d.add_face(record).ok()?;
        d.derive(new, Origin::Face(id)).ok()?;
    }
    Some(())
}

pub(super) fn opened(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    delta: Vec3,
    cx: &Cx<'_>,
    work: u64,
) -> Option<Done<Moved>> {
    let Opening { side, bores } = opening(body, moved, delta, cx)?;
    let lids = bores.values().next()?.lids;
    let zone = body.resolution().zone().mm();
    let mut d = body.edit();
    for id in [lids[0], lids[1], side.face] {
        d.edit_face(id, |r| r.loops.clear())?;
    }
    let mut cuts = Cuts::default();

    for (&wall, hole) in &bores {
        cx.stop.check().ok()?;
        let n = cuts.sections.len();
        cuts.wall(&mut d, wall, hole, &side, delta, zone)?;
        let seam = (!cuts.gone.contains(&hole.seam)).then_some(hole.seam);
        let loops = cycles(
            &d,
            wall,
            cx,
            cuts.pieces(body, wall)?,
            cuts.sections.get(n..)?,
            seam,
        )?;
        if loops.len() != 1 + usize::from(seam.is_some()) {
            return None;
        }
        patches(&mut d, wall, loops)?;
    }
    cuts.split_side(&mut d)?;
    for lid in lids {
        let mut loops = cycles(&d, lid, cx, cuts.pieces(body, lid)?, &[], None)?;
        if loops.len() != 1 {
            return None;
        }
        loops.extend(
            body.face(lid)?
                .record()
                .loops
                .iter()
                .skip(1)
                .filter(|lp| !cuts.cut(lp))
                .cloned(),
        );
        d.edit_face(lid, |r| r.loops = loops)?;
    }
    let loops = cycles(
        &d,
        side.face,
        cx,
        cuts.pieces(body, side.face)?,
        &cuts.sections,
        None,
    )?;
    if loops.len() != bores.len() + 1 {
        return None;
    }
    patches(&mut d, side.face, loops)?;
    for e in cuts.gone {
        if !d.edge(e)?.is_wire() {
            return None;
        }
        d.remove_edge(e)?;
    }
    for v in cuts.vertices {
        if d.vertex(v)?.edges().next().is_some() {
            return None;
        }
        d.remove_vertex(v)?;
    }
    let (result, changes) = d.finish_sides_carried(cx.doc, &[body]).ok()?;
    Some(Done::new(result, changes, Report::empty(work)))
}
