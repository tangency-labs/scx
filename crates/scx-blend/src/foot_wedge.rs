// Written for solidcorex. Apache-2.0.
//! The wedge under a wall of an inner corner whose feet are chamfered by different sizes (row `PF14242`).
//!
//! The larger chamfer, made first, ends at the other wall. The smaller one then runs on under it to the first
//! flat, and a narrow triangle of the other wall is left between the two. So at the corner the edge ends on the
//! larger chamfer's flat alone, though the smaller one's lies farther on along it.
//!
//! A fill of the corner's edge reaches the farther flat, so the first wall has to run on down to it too. Here it does:
//! the wedge between the triangle, the first flat, the farther flat carried on and the wall's plane is filled
//! before the blend. The smaller chamfer made first leaves the same part. The edge then ends on the farther flat, and a
//! wide fill goes over the two flats' common line onto the first one ([`crate::plan`]).
//!
//! No face is made: the triangle's side edge turns from the other wall and the first flat to the first wall and the
//! farther flat, and its two vertices move along lines that are there already.

use scx_algo::geom::cylinder_circle::three_planes_meet;
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Changes, Draft, EdgeId, EdgeShape, EdgeUse, FaceId, FinishCause, VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Surface;

use crate::BlendAsk;
use crate::carry_on::{Wedge, concave_edge, wedge_read};
use crate::flat::{pay, whole_plane};
use crate::insert::InsertError;

#[cfg(test)]
mod tests;

/// The corner at one end of a picked edge.
#[derive(Debug, Clone, Copy)]
struct Corner {
    /// The picked edge, and the vertex it ends at.
    pick: (EdgeId, VertexId),
    /// The wall that runs on, and its foot on the first flat.
    wall: (FaceId, EdgeId),
    /// The other wall, and the side edge of its triangle on the first flat.
    other: (FaceId, EdgeId),
    /// The flat the edge ends on, and the one that lies farther on.
    flats: [FaceId; 2],
    /// The side edge's far vertex, the other wall's foot on the farther flat from there, and the flats' fold.
    beyond: (VertexId, EdgeId, EdgeId),
}

/// The two faces of `e`; `None` for any other number.
fn sides(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let mut fins = body.edge(e)?.fins().map(|f| f.face);
    let two = [fins.next()?, fins.next()?];
    (fins.next().is_none() && two[0] != two[1]).then_some(two)
}

/// The face across `e` from `f`.
fn across(body: &Brep, e: EdgeId, f: FaceId) -> Option<FaceId> {
    match sides(body, e)? {
        [a, b] if a == f => Some(b),
        [a, b] if b == f => Some(a),
        _ => None,
    }
}

/// The plane of `f`, a plane or a net that is one: its unit normal out of the part's material, and how far along
/// it the plane lies.
fn flat(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(UnitVec3, f64)>, InsertError> {
    let zone = body.resolution().zone().mm();
    let Some((p, _)) = whole_plane(body, f, zone, budget, cx.stop)? else {
        return Ok(None);
    };
    let n = crate::chain::outward(body, f, Vec3::from(p.frame().z()));
    let n = n.and_then(Vec3::normalized);
    Ok(n.map(|n| (n, n.dot(p.frame().origin().to_vec()))))
}

/// The two edges at `v` beside `e`; `None` where there are not just three.
fn beside(
    body: &Brep,
    (v, e): (VertexId, EdgeId),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<[EdgeId; 2]>, InsertError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let (mut two, mut n) = ([e; 2], 0);
    for x in vertex.edges().map(scx_brep::Edge::id) {
        pay(1, budget, cx.stop)?;
        if x == e {
            continue;
        }
        let Some(slot) = two.get_mut(n) else {
            return Ok(None);
        };
        (*slot, n) = (x, n + 1);
    }
    Ok((n == 2).then_some(two))
}

/// The corners at the end `v` of `e`, by which faces and edges meet there: none or one, or two where both walls
/// have a side edge that ends at three edges.
fn corners(
    body: &Brep,
    (e, v): (EdgeId, VertexId),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Corner>, InsertError> {
    let mut out = Vec::new();
    let (Some(walls), Some(two)) = (sides(body, e), beside(body, (v, e), budget, cx)?) else {
        return Ok(out);
    };
    for [foot, side] in [two, [two[1], two[0]]] {
        let of = |x: EdgeId| {
            walls
                .into_iter()
                .find_map(|w| Some((w, across(body, x, w)?)))
        };
        let (Some((wall, near)), Some((other, same))) = (of(foot), of(side)) else {
            continue;
        };
        let far = body.edge(side).map(scx_brep::Edge::ends);
        let Some(w) = far.and_then(|ends| ends.into_iter().find(|&w| w != v)) else {
            continue;
        };
        if wall == other || near != same || walls.contains(&near) {
            continue;
        }
        let Some(on) = beside(body, (w, side), budget, cx)? else {
            continue;
        };
        for [run, fold] in [on, [on[1], on[0]]] {
            if let (Some(a), Some(b)) = (across(body, run, other), across(body, fold, near))
                && a == b
                && ![wall, other, near].contains(&a)
            {
                out.push(Corner {
                    pick: (e, v),
                    wall: (wall, foot),
                    other: (other, side),
                    flats: [near, a],
                    beyond: (w, run, fold),
                });
            }
        }
    }
    Ok(out)
}

/// The wedge: its corners, and the unit normal out of it of each side, across from the corner of its index.
struct Tetra {
    corners: [Point3; 4],
    out: [Vec3; 4],
}

impl Tetra {
    /// `None` for four points in one plane.
    fn new(corners: [Point3; 4]) -> Option<Self> {
        let [a, b, c, d] = corners;
        let side = |[p, q, r]: [Point3; 3], across: Point3| {
            let n = Vec3::from((q - p).cross(r - p).normalized()?);
            let h = n.dot(across - p);
            (h != 0.0).then(|| if h > 0.0 { -n } else { n })
        };
        let out = [
            side([b, c, d], a)?,
            side([a, c, d], b)?,
            side([a, b, d], c)?,
            side([a, b, c], d)?,
        ];
        Some(Self { corners, out })
    }

    /// Whether all of the convex hull of `hull` is proved more than `zone` off: past one of the wedge's sides, or the
    /// wedge all on one side of the plane of the first points that span one.
    fn clear_of(&self, hull: &[Point3], zone: f64) -> bool {
        // (a corner each side holds: the next one's)
        let [a, b, c, d] = self.corners;
        let past = |(n, from): (&Vec3, Point3)| hull.iter().all(|p| (*p - from).dot(*n) > zone);
        if self.out.iter().zip([b, c, d, a]).any(past) {
            return true;
        }
        let Some((&p, rest)) = hull.split_first() else {
            return true;
        };
        let Some(q) = rest.iter().find(|q| (**q - p).length() > zone) else {
            return false;
        };
        let normal = rest.iter().find_map(|r| {
            let n = (*q - p).cross(*r - p);
            (n.length() > zone).then(|| n.normalized()).flatten()
        });
        normal.is_some_and(|n| {
            let n = Vec3::from(n);
            let ends = |points: &[Point3]| {
                points
                    .iter()
                    .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
                        let h = (*x - p).dot(n);
                        [lo.min(h), hi.max(h)]
                    })
            };
            let ([a, b], [c, d]) = (ends(hull), ends(&self.corners));
            a > d + zone || c > b + zone
        })
    }
}

/// Points whose convex hull holds the edge `x`, added to `hull`; `false` where it has no box.
fn edge_hull(
    x: scx_brep::Edge<'_>,
    hull: &mut Vec<Point3>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    match x.shape() {
        EdgeShape::Collapsed
        | EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } => {
            pay(2, budget, cx.stop)?;
            hull.extend([x.start().point(), x.end().point()]);
        }
        EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } => {
            pay(n.points().len() as u64, budget, cx.stop)?;
            hull.extend(n.points().iter().map(|&p| Point3::from(p)));
        }
        EdgeShape::Curve { .. } => {
            let Some(b) = x.bounding_box() else {
                return Ok(false);
            };
            pay(8, budget, cx.stop)?;
            hull.extend(b.corners());
        }
    }
    Ok(true)
}

/// Points whose convex hull holds the face `f`; `None` where it has no box.
fn face_hull(
    f: scx_brep::Face<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<Point3>>, InsertError> {
    let mut hull = Vec::new();
    match f.surface() {
        Surface::Plane(_) => {
            for u in f.uses() {
                if !edge_hull(u.edge(), &mut hull, budget, cx)? {
                    return Ok(None);
                }
            }
        }
        Surface::Nurbs(n) => {
            pay(n.points().points().len() as u64, budget, cx.stop)?;
            hull.extend(n.points().points().iter().map(|&p| Point3::from(p)));
        }
        _ => {
            let Some(b) = f.bounding_box() else {
                return Ok(None);
            };
            pay(8, budget, cx.stop)?;
            hull.extend(b.corners());
        }
    }
    Ok(Some(hull))
}

/// The loops [`pay_uses`] reads on one payment.
const LOOPS: usize = 64;

/// Pays for a pass over the uses of `f`: a unit for each loop before its length is read, [`LOOPS`] at a time, and then
/// one for each of their uses.
fn pay_uses(f: scx_brep::Face<'_>, budget: &mut Budget, cx: &Cx<'_>) -> Result<(), InsertError> {
    let mut loops = f.loops();
    while loops.len() > 0 {
        let n = loops.len().min(LOOPS);
        pay(n as u64, budget, cx.stop)?;
        let uses: usize = loops.by_ref().take(n).map(|l| l.uses().len()).sum();
        pay(uses as u64, budget, cx.stop)?;
    }
    Ok(())
}

/// The body of `d`, its checks paid for; `None` where they refuse it.
///
/// # Errors
///
/// A spent budget or a stop, which say nothing of the draft.
fn finished(
    d: Draft,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, InsertError> {
    #[cfg(test)]
    tests::finishing(budget, cx.stop);
    let done = d.finish_within(cx.doc, budget, cx.stop);
    #[cfg(test)]
    tests::ended(budget, cx.stop);
    match done {
        Ok(made) => Ok(Some(made)),
        Err(e) => match e.cause {
            FinishCause::Exhausted(x) => Err(InsertError::Exhausted(x)),
            FinishCause::Stopped(_) => Err(InsertError::Stopped),
            _ => Ok(None),
        },
    }
}

/// Where the edges and vertices of a [`Corner`] go.
struct Moved {
    /// Where the picked edge ends on the farther flat.
    end: Point3,
    /// Where the flats' fold meets the wall that runs on.
    fold: Point3,
    /// The nets that grow with the wedge, each carried on.
    nets: Vec<(FaceId, Surface)>,
}

impl Corner {
    /// Where the wedge's corners are, `w` read at the picked edge; `None` where the other flat is no farther on, where
    /// a face is no plane, or where something else of the part stands in the wedge.
    fn read(
        &self,
        body: &Brep,
        w: &Wedge,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Moved>, InsertError> {
        let zone = body.resolution().zone().mm();
        let (e, v) = self.pick;
        let (beyond, run, fold) = self.beyond;
        let at = |v| body.vertex(v).map(scx_brep::Vertex::point);
        let (Some(from), Some(low)) = (at(v), at(beyond)) else {
            return Ok(None);
        };
        // the four planes, in the order the wall, the other wall, the flat the edge ends on, the farther one
        let four = [self.wall.0, self.other.0, self.flats[0], self.flats[1]];
        let mut planes = Vec::with_capacity(4);
        for f in four {
            let Some(plane) = flat(body, f, budget, cx)? else {
                return Ok(None);
            };
            planes.push(plane);
        }
        let &[wall, other, near, far] = planes.as_slice() else {
            return Ok(None);
        };
        let [Some(end), Some(cross)] =
            [[wall, other, far], [wall, near, far]].map(three_planes_meet)
        else {
            return Ok(None);
        };
        // along the edge, out of its end: both flats face that way, and the other one lies farther on
        let out = if w.vertices[0] == v {
            -w.along
        } else {
            w.along
        };
        let slopes = [near, far].map(|(n, _)| n.dot(out));
        // (a level end beside which the part rises is the end style's to decide, row PF12983)
        let wide = (end - cross).length();
        let level = |n: UnitVec3| n.cross(out).length() * wide <= zone;
        if level(near.0) || level(far.0) {
            return Ok(None);
        }
        if slopes.iter().any(|&s| s <= 0.0) || (end - from).dot(out) <= zone {
            return Ok(None);
        }
        // the wall's foot and the other's are long enough to hold the wedge's corners
        let holds = |x: EdgeId, v: VertexId, p: Point3| {
            let far = body
                .edge(x)
                .and_then(|x| x.ends().into_iter().find(|&w| w != v));
            far.and_then(at).zip(at(v)).is_some_and(|(z, a)| {
                let way = (z - a).normalized();
                way.is_some_and(|d| {
                    let t = (p - a).dot(*d);
                    (p - (a + *d * t)).length() <= zone && t > zone && t < (z - a).length() - zone
                })
            })
        };
        let straight = |x: EdgeId| crate::outline::line_edge(body, x).is_some();
        if !holds(self.wall.1, v, cross)
            || !holds(run, beyond, end)
            || ![e, self.wall.1, self.other.1, run, fold]
                .into_iter()
                .all(straight)
        {
            return Ok(None);
        }
        let Some(room) = Extent3d::hull([from, low, end, cross]).and_then(|b| b.expanded(zone))
        else {
            return Ok(None);
        };
        body.read_boxes_by(|n| pay(n as u64, budget, cx.stop))?;
        let Some(wedge) = Tetra::new([from, low, end, cross]) else {
            return Ok(None);
        };
        for f in body.faces_meeting(room).filter(|f| !four.contains(&f.id())) {
            let Some(hull) = face_hull(f, budget, cx)? else {
                return Ok(None);
            };
            if !wedge.clear_of(&hull, zone) {
                return Ok(None);
            }
        }
        let mine = [e, self.wall.1, self.other.1, run, fold];
        for f in four.into_iter().filter_map(|f| body.face(f)) {
            for x in f.uses().map(scx_brep::Use::edge) {
                pay(1, budget, cx.stop)?;
                if mine.contains(&x.id())
                    || (x.bounding_box()).is_some_and(|b| b.are_disjoint(&room, 0.0))
                {
                    continue;
                }
                let mut hull = Vec::new();
                if !edge_hull(x, &mut hull, budget, cx)? || !wedge.clear_of(&hull, zone) {
                    return Ok(None);
                }
            }
        }
        // a net that grows is carried on as far as the wedge is wide
        let mut nets = Vec::new();
        for f in [self.wall.0, self.flats[1]] {
            if let Some(Surface::Nurbs(n)) = body.face(f).map(scx_brep::Face::surface) {
                pay(n.points().points().len() as u64, budget, cx.stop)?;
                let Some(on) = crate::net_wall::carried_on(body, f, room.size().length(), zone)
                else {
                    return Ok(None);
                };
                nets.push((f, on));
            }
        }
        Ok(Some(Moved {
            end,
            fold: cross,
            nets,
        }))
    }

    /// `body` with the wedge filled. `None` where the part does not hold with it.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop, in the new part's checks too.
    fn fill(
        &self,
        body: &Brep,
        to: &Moved,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<(Brep, Changes)>, InsertError> {
        let (e, v) = self.pick;
        let (w, run, fold) = self.beyond;
        let ((wall, foot), (other, side)) = (self.wall, self.other);
        for f in [wall, other, self.flats[0], self.flats[1]] {
            if let Some(f) = body.face(f) {
                pay_uses(f, budget, cx)?;
            }
        }
        // the first write copies the tables
        let slots = [
            body.edge_slots(),
            body.face_slots(),
            body.vertex_slots(),
            body.shell_slots(),
            body.region_slots(),
        ];
        pay(slots.iter().map(|&n| n as u64).sum(), budget, cx.stop)?;
        let Some(turned) = body
            .face(other)
            .and_then(|f| f.uses().find(|u| u.edge().id() == side))
            .map(|u| u.geom().clone())
        else {
            return Ok(None);
        };
        let Some(starts) = body.edge(side).map(|s| s.ends()[0]) else {
            return Ok(None);
        };
        let mut d = body.edit();
        let edit = || {
            *d.vertex_mut(v)? = VertexRecord::new(to.end);
            *d.vertex_mut(w)? = VertexRecord::new(to.fold);
            // each wall's foot starts at the other's old end
            for (x, old, new) in [(foot, v, w), (run, w, v)] {
                for end in &mut d.edge_mut(x)?.ends {
                    if *end == old {
                        *end = new;
                    }
                }
            }
            let point = |x: VertexId| match x {
                x if x == v => Some(to.end),
                x if x == w => Some(to.fold),
                x => body.vertex(x).map(scx_brep::Vertex::point),
            };
            for x in [e, foot, side, run, fold] {
                let edge = d.edge_mut(x)?;
                let [a, b] = [point(edge.ends[0])?, point(edge.ends[1])?];
                let way = (b - a).normalized()?;
                edge.shape = EdgeShape::Curve {
                    curve: Curve::Line(Line::new(a, *way).ok()?),
                    interval: Extent1d::new(0.0, (b - a).length())?,
                };
                edge.accuracy = None;
            }
            for f in [other, self.flats[0]] {
                d.edit_face(f, |f| {
                    for l in &mut f.loops {
                        l.uses.retain(|u| u.edge != side);
                    }
                })?;
            }
            // between the edge and the wall's foot, and between the fold and the other wall's foot
            for (f, [(x, at_x), (y, at_y)]) in [
                (wall, [(e, v), (foot, w)]),
                (self.flats[1], [(fold, w), (run, v)]),
            ] {
                let put = d.edit_face(f, |f| {
                    f.made_over = None;
                    for l in &mut f.loops {
                        let n = l.uses.len();
                        let next = |i: usize| l.uses.get((i + 1) % n).map(|u| u.edge);
                        let found = (l.uses.iter().enumerate()).find_map(|(i, u)| match next(i)? {
                            b if u.edge == x && b == y => Some((i, at_x)),
                            b if u.edge == y && b == x => Some((i, at_y)),
                            _ => None,
                        });
                        if let Some((i, from)) = found {
                            let sense = if from == starts {
                                Sense::Forward
                            } else {
                                Sense::Reversed
                            };
                            l.uses
                                .insert(i + 1, EdgeUse::new(side, sense, turned.clone()));
                            return true;
                        }
                    }
                    false
                })?;
                if !put {
                    return None;
                }
            }
            for (f, s) in &to.nets {
                d.face_mut(*f)?.surface = s.clone();
            }
            for f in [wall, other, self.flats[0], self.flats[1]] {
                d.write_pcurves_fitting(f, cx.doc, cx.settings.proofs, budget, cx.stop)
                    .ok()?;
            }
            Some(())
        };
        let done = { edit }();
        // (a fit that spent the budget or was stopped is that, not a part that does not hold)
        pay(0, budget, cx.stop)?;
        if done.is_none() {
            return Ok(None);
        }
        finished(d, budget, cx)
    }
}

/// `body` with the wedge filled at each end of a picked edge that has one, and what changed; `None` where there is none.
/// Every edge, face and vertex keeps its name, but not its neighbours: the triangle's side edge lies between the other
/// two faces after, and its two vertices have moved.
///
/// A pick that meets another at such an end is left as it is: the two make a corner there.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF14242: the edges at each end of a picked edge; where they are as at such a corner, the planes of four faces
// and one search of the part's boxes
pub(crate) fn filled(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, InsertError> {
    let mut made: Option<(Brep, Changes)> = None;
    for ask in asks {
        for &e in &ask.edges {
            let size = ask.size.scale().mm();
            if concave_edge(body, e, size, budget, cx)? != Some(true) {
                continue;
            }
            let outward = |f, budget: &mut Budget| Ok(flat(body, f, budget, cx)?.map(|(n, _)| *n));
            let Some(w) = wedge_read(body, e, size, outward, budget, cx)? else {
                continue;
            };
            for v in w.vertices {
                let now = made.as_ref().map_or(body, |(b, _)| b);
                for corner in corners(now, (e, v), budget, cx)? {
                    let (_, run, fold) = corner.beyond;
                    let near = [corner.wall.1, corner.other.1, run, fold];
                    let mut met = false;
                    for a in asks {
                        pay(1 + a.edges.len() as u64, budget, cx.stop)?;
                        met |= a.edges.iter().any(|x| near.contains(x));
                    }
                    if met {
                        continue;
                    }
                    let Some(to) = corner.read(now, &w, budget, cx)? else {
                        continue;
                    };
                    if let Some((part, changes)) = corner.fill(now, &to, budget, cx)? {
                        let first = made.take().map(|(_, c)| c);
                        let all = crate::past_opening::then(first, changes, &part);
                        made = Some((part, all));
                        break;
                    }
                }
            }
        }
    }
    Ok(made)
}
