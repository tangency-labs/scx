// Written for solidcorex. Apache-2.0.
//! What the edges nobody picked and the faces lead to where a blend runs past an opening
//! (tangency-labs/scx#3373, tangency-labs/scx#3475).
//!
//! An opening parts every edge and face it is cut through, not only the picked edge. Filling it makes
//! one edge or face of such pieces and cutting it again parts that one anew, so each piece would lead
//! to all of them, however far they lie from the blend, and the vertices between them to every piece.
//! The opening's own wall is gone with the filling, and the cut makes one that comes from nothing.
//!
//! Which edge of the part an edge of the result comes from is told by where it lies: one that lies on
//! one unpicked edge of the part comes from that edge alone, whole or cut short, and a vertex at a
//! vertex of the part from that vertex alone. Where a seam has a whole circle or ellipse start does
//! not count. What lies on a face of the blend, and on no edge of the part or on two, keeps what the
//! steps said of it.
//!
//! A face of the result comes from each face of the part that it lies on: one of the same surface that
//! holds a point inside it, or a point inside which it holds. The blend's own faces come from their
//! edges, and a face that lies on none of the part's keeps what the steps said of it. An edge or a
//! vertex made on a face names the face of the part that one comes from.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::face_contains_paid;
use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, Edge, EdgeId, EdgeShape, EntityChanges, Face, FaceId, Loop, Origin, Origins,
    Tracked, VertexId,
};
use scx_curve::circle_gap::conic_range;
use scx_curve::{Curve, CurveError};
use scx_num::budget::Budget;
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, same_surface};

use super::lone_piece::{pay_to_compose, rename, resolved};
use super::{Meter, ROUNDING, pay};
use crate::carry_on::{stopped, stops};
use crate::insert::{InsertError, MadeFace, NoItems};

/// What each entity of the result lies on, by its id there: entities of the same kind of the part, in
/// order.
type From<I> = BTreeMap<I, BTreeSet<I>>;

/// Where an edge or a vertex lies.
struct Place<'a> {
    /// Points along it, evenly in its parameter, the first and the last its ends.
    along: [Point3; 5],
    curve: Option<(&'a Curve, &'a Extent1d)>,
}

impl<'a> Place<'a> {
    fn of_edge(body: &'a Brep, e: EdgeId) -> Option<Self> {
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let [p, q] = edge.ends();
        let [p, q] = [body.vertex(p)?.point(), body.vertex(q)?.point()];
        let [r, s, t] = [0.25, 0.5, 0.75].map(|t| curve.point(interval.evaluate(t)));
        let along = [p, r, s, t, q];
        let curve = Some((curve, interval));
        Some(Self { along, curve })
    }

    fn of_vertex(body: &'a Brep, v: VertexId) -> Option<Self> {
        let along = [body.vertex(v)?.point(); 5];
        Some(Self { along, curve: None })
    }

    fn middle(&self) -> Point3 {
        let [_, _, middle, _, _] = self.along;
        middle
    }

    /// Between which `x` the middle of what lies on it is.
    fn reach(&self) -> [f64; 2] {
        let about = |c: Point3, r: f64| [c.x - r, c.x + r];
        match self.curve.map(|c| c.0) {
            Some(Curve::Line(_)) => {
                let [p, .., q] = self.along;
                [p.x.min(q.x), p.x.max(q.x)]
            }
            Some(Curve::Circle(c)) => about(c.frame().origin(), c.radius().mm()),
            Some(Curve::Ellipse(c)) => {
                about(c.frame().origin(), c.semi_x().mm().max(c.semi_y().mm()))
            }
            _ => about(self.middle(), 0.0),
        }
    }

    /// Whether `other` lies on it to `near`: on its line, circle or ellipse between its ends, else
    /// at the same points from end to end, whichever way each runs.
    fn holds(&self, other: &Self, near: f64) -> bool {
        if let Some((curve, over)) = self.curve
            && matches!(curve, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_))
        {
            return other.along.iter().all(|p| {
                let foot = curve.invert(*p, Some(over));
                foot.is_ok_and(|foot| curve.foot_within(over, *p, foot).distance <= near)
            });
        }
        let close = |(p, q): (&Point3, &Point3)| p.distance(*q) <= near;
        let (a, b) = (&self.along, &other.along);
        a.iter().zip(b).all(close) || a.iter().zip(b.iter().rev()).all(close)
    }
}

/// Has each edge and vertex of the result that lies on one of `body` come from that one alone, and each
/// face from those it lies on ([module docs](self)). `picked` are the edges blended and `made` its faces
/// in the result. `false` where the part with a new name for an edge or a face does not finish.
///
/// **Cost.** Every entry of the changes and the rims of the `made` faces, once. Each edge and vertex
/// of the part an entry tells of against those of the result within its reach along `x`. The changes
/// composed again for the splits, and all of it twice where an edge's name stayed on another's piece.
/// Where a face is told of more than one of the part's, or of none: its box and those of the part's faces the
/// changes tell of, and against each whose box meets its own the two surfaces, and on one surface
/// points inside either held against the other's edges.
///
/// The stop is asked for before each entry, edge, vertex and face is read.
///
/// # Errors
///
/// A spent budget, a stop, and edge or face ids that have run out.
pub(super) fn give_back(
    done: &mut Done<NoItems>,
    body: &Brep,
    picked: &[EdgeId],
    made: &[MadeFace],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let before = m.used();
    let given = given_back(done, body, (picked, made), &mut m.budget, cx);
    cx.scratch.note_charged(m.used().saturating_sub(before));
    given
}

/// [`give_back`] on `budget`.
fn given_back(
    done: &mut Done<NoItems>,
    body: &Brep,
    (picked, made): (&[EdgeId], &[MadeFace]),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mut edges = edges_from(done, body, picked, made, budget, cx)?;
    let misnamed: Vec<EdgeId> = edges
        .iter()
        .filter(|(now, was)| !was.contains(now) && body.edge(**now).is_some())
        .map(|(now, _)| *now)
        .collect();
    if !misnamed.is_empty() {
        // perf: PF3373: one more edit of the part and its changes composed again, only where the
        // joined edge's name stayed on another's piece
        if !rename(done, &misnamed, budget, cx)? {
            return Ok(false);
        }
        edges = edges_from(done, body, picked, made, budget, cx)?;
    }
    let vertices = vertices_from(done, body, budget, cx)?;
    let Some(faces) = faces_named(done, body, made, budget, cx)? else {
        return Ok(false);
    };
    let (out, changes) = (&done.body, &mut done.changes);
    // a vertex cut into the joined edge names every piece of it: it comes from those it ends
    let told: BTreeSet<EdgeId> = edges.values().flatten().copied().collect();
    let mut ends: BTreeSet<(VertexId, EdgeId)> = BTreeSet::new();
    for (now, was) in &edges {
        pay(1, budget, cx)?;
        let at = out.edge(*now).into_iter().flat_map(Edge::ends);
        ends.extend(at.flat_map(|v| was.iter().map(move |e| (v, *e))));
    }
    for (v, from) in &mut changes.vertices.created {
        pay(count(from.as_slice().len()), budget, cx)?;
        let ends_there = |o: &Origin| match o {
            Origin::Edge(e) => !told.contains(e) || ends.contains(&(*v, *e)),
            _ => true,
        };
        let left: Vec<Origin> = from.iter().copied().filter(ends_there).collect();
        if !left.is_empty() && left.len() < from.as_slice().len() {
            *from = Origins::new(left);
        }
    }
    made_on(out, changes, &faces, budget, cx)?;
    let mut any = come_from(&mut changes.edges, &edges, budget, cx)?;
    any |= come_from(&mut changes.vertices, &vertices, budget, cx)?;
    any |= come_from(&mut changes.faces, &faces, budget, cx)?;
    if any {
        pay_to_compose((out, changes), (&[], &[]), budget, cx)?;
        // an edit of nothing after it: the splits follow from the origins
        *changes = core::mem::take(changes).then(Changes::default(), out, |o| o);
    }
    Ok(true)
}

/// The unpicked edges of `body` that edges of the result off the blend's faces `made` lie on.
fn edges_from(
    done: &Done<NoItems>,
    body: &Brep,
    picked: &[EdgeId],
    made: &[MadeFace],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<From<EdgeId>, InsertError> {
    let out = &done.body;
    let (mut was, mut now) = told_of(&done.changes.edges, budget, cx)?;
    for e in picked {
        pay(1, budget, cx)?;
        was.remove(e);
    }
    let loops = made
        .iter()
        .filter_map(|f| out.face(f.face))
        .flat_map(Face::loops);
    for u in loops.flat_map(Loop::uses) {
        pay(1, budget, cx)?;
        now.remove(&u.edge().id());
    }
    let was = places(was, |e| Place::of_edge(body, e), budget, cx)?;
    let now = places(now, |e| Place::of_edge(out, e), budget, cx)?;
    lies_on(body, was, now, budget, cx)
}

/// The vertices of `body` that vertices of the result stand at. A vertex gets no new name: one whose
/// name stands elsewhere keeps the history it has.
fn vertices_from(
    done: &Done<NoItems>,
    body: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<From<VertexId>, InsertError> {
    let (was, now) = told_of(&done.changes.vertices, budget, cx)?;
    let was = places(was, |v| Place::of_vertex(body, v), budget, cx)?;
    let now = places(now, |v| Place::of_vertex(&done.body, v), budget, cx)?;
    let mut from = lies_on(body, was, now, budget, cx)?;
    from.retain(|now, was| was.contains(now) || body.vertex(*now).is_none());
    Ok(from)
}

/// Where each of `ids` lies, `of` it, but for those that lie nowhere.
fn places<'a, I: Tracked>(
    ids: BTreeSet<I>,
    of: impl Fn(I) -> Option<Place<'a>>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<(I, Place<'a>)>, InsertError> {
    let mut at = Vec::with_capacity(ids.len());
    for id in ids {
        pay(1, budget, cx)?;
        at.extend(of(id).map(|place| (id, place)));
    }
    Ok(at)
}

/// The entities of the part that `changes` tells of, and those of the result.
fn told_of<I: Tracked>(
    changes: &EntityChanges<I>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(BTreeSet<I>, BTreeSet<I>), InsertError> {
    pay(count(changes.removed.len()), budget, cx)?;
    let mut was: BTreeSet<I> = changes.removed.iter().copied().collect();
    let mut now = BTreeSet::new();
    for (id, origins) in &changes.created {
        pay(1 + count(origins.as_slice().len()), budget, cx)?;
        now.insert(*id);
    }
    for g in &changes.merged {
        pay(1 + count(g.absorbed.len() + g.taken.len()), budget, cx)?;
        was.insert(g.survivor);
        was.extend(&g.absorbed);
        now.insert(g.survivor);
    }
    for s in &changes.split {
        pay(1 + count(s.pieces.len()), budget, cx)?;
        was.insert(s.from);
        now.extend(&s.pieces);
    }
    Ok((was, now))
}

/// Which of `was`, entities of `body`, each of `now` lies on, where it is one.
fn lies_on<I: Tracked>(
    body: &Brep,
    was: Vec<(I, Place<'_>)>,
    mut now: Vec<(I, Place<'_>)>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<From<I>, InsertError> {
    now.sort_by(|a, b| a.1.middle().x.total_cmp(&b.1.middle().x));
    let mut from = From::new();
    for (id, place) in was {
        let mid = place.middle();
        let span = place.along.iter().map(|p| p.distance(mid));
        let near = resolved(body, mid, 2.0 * span.fold(0.0, f64::max), cx);
        let [low, high] = place.reach();
        let start = now.partition_point(|n| n.1.middle().x < low - near);
        let end = now.partition_point(|n| n.1.middle().x <= high + near);
        let within = now.get(start..end).unwrap_or_default();
        pay(1 + count(within.len()), budget, cx)?;
        for (n, _) in within.iter().filter(|n| place.holds(&n.1, near)) {
            from.entry(*n).or_default().insert(id);
        }
    }
    from.retain(|_, was| was.len() == 1);
    Ok(from)
}

/// Has each entity of the result in `from` come from what is told there alone; whether that is another
/// history than it had. The splits are left as they were. Every entry is paid for as it is read, those of
/// one merge too.
fn come_from<I: Tracked>(
    changes: &mut EntityChanges<I>,
    from: &From<I>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mut any = false;
    for (id, origins) in &mut changes.created {
        pay(count(origins.as_slice().len()), budget, cx)?;
        let Some(was) = from.get(id) else { continue };
        pay(count(was.len()), budget, cx)?;
        let own = Origins::new(was.iter().map(|w| w.origin()).collect());
        if *origins != own {
            *origins = own;
            any = true;
        }
    }
    // what was merged into one it does not lie on was not: its name is gone, and what lies on it, if
    // anything does, names it as an origin
    pay(count(changes.removed.len()), budget, cx)?;
    let mut gone: BTreeSet<I> = changes.removed.iter().copied().collect();
    let mut merged = Vec::with_capacity(changes.merged.len());
    for mut g in core::mem::take(&mut changes.merged) {
        pay(1, budget, cx)?;
        let Some(was) = from.get(&g.survivor) else {
            merged.push(g);
            continue;
        };
        let mut kept = BTreeSet::new();
        for a in &g.absorbed {
            pay(1, budget, cx)?;
            if was.contains(a) {
                kept.insert(*a);
            } else {
                gone.insert(*a);
                any = true;
            }
        }
        let mut taken = Vec::new();
        for w in was {
            pay(1, budget, cx)?;
            if *w != g.survivor && !kept.contains(w) {
                taken.push(w.origin());
            }
        }
        any |= taken != g.taken;
        (g.absorbed, g.taken) = (kept.into_iter().collect(), taken);
        if !(g.absorbed.is_empty() && g.taken.is_empty()) {
            merged.push(g);
        }
    }
    changes.merged = merged;
    changes.removed = gone.into_iter().collect();
    Ok(any)
}

/// The faces of `body` that faces of the result lie on which the changes tell of more than one or of none,
/// but for the blend's own, `made`; each that kept the name of one it does not lie on is named anew. `None`
/// where the part does not finish with them.
fn faces_named(
    done: &mut Done<NoItems>,
    body: &Brep,
    made: &[MadeFace],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<From<FaceId>>, InsertError> {
    let changes = &done.changes.faces;
    let (mut was, mut now) = told_of(changes, budget, cx)?;
    // the part's own wall may be left as it was, and what is cut again beside it lies on it too
    pay(count(changes.replaced.len()), budget, cx)?;
    was.extend(changes.replaced.iter().map(|(f, _)| *f));
    now.retain(|f| {
        changes.origins(*f).is_none_or(|from| {
            let faces = from.iter().filter(|o| matches!(o, Origin::Face(_)));
            faces.count() != 1 && !from.iter().any(|o| matches!(o, Origin::Edge(_)))
        })
    });
    for f in made {
        now.remove(&f.face);
    }
    let told = faces_told(changes, budget, cx)?;
    was.extend(told.values().flatten());
    let mut from = faces_under((&done.body, &now), (body, &was), &told, budget, cx)?;
    let misnamed: Vec<FaceId> = from
        .iter()
        .filter(|(now, was)| !was.contains(now) && body.face(**now).is_some())
        .map(|(now, _)| *now)
        .collect();
    if !misnamed.is_empty() {
        // perf: PF3475: one more edit of the part and its changes composed again, only where the
        // joined face's name stayed on another's piece
        let Some(named) = rename_faces(done, &misnamed, budget, cx)? else {
            return Ok(None);
        };
        for (old, new) in named {
            if let Some(was) = from.remove(&old) {
                from.insert(new, was);
            }
        }
    }
    Ok(Some(from))
}
/// The faces of the part that the steps say each face of the result is of: itself where it kept its name,
/// what it was made from or cut from, and what a merge took into it.
fn faces_told(
    changes: &EntityChanges<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<From<FaceId>, InsertError> {
    let mut told = From::new();
    let mut tell = |now: FaceId, was: &mut dyn Iterator<Item = Option<FaceId>>| {
        let of: &mut BTreeSet<FaceId> = told.entry(now).or_default();
        for f in was {
            pay(1, budget, cx)?;
            of.extend(f);
        }
        pay(1, budget, cx)
    };
    let face = |o: &Origin| match o {
        Origin::Face(f) => Some(*f),
        _ => None,
    };
    for (id, origins) in &changes.created {
        tell(*id, &mut origins.iter().map(face))?;
    }
    for g in &changes.merged {
        let joined = g.absorbed.iter().copied().chain([g.survivor]).map(Some);
        tell(g.survivor, &mut joined.chain(g.taken.iter().map(face)))?;
    }
    for s in &changes.split {
        for piece in &s.pieces {
            tell(*piece, &mut [Some(s.from)].into_iter())?;
        }
    }
    Ok(told)
}

/// The faces of `was`, faces of the part, that each face of `now` comes from: every one it shares a point
/// inside with, and of those `told` of it by the steps every one that is not proved to lie apart from it.
/// Points alone do not say that two faces share nothing. A face not found to lie on any is left out, and
/// so is one that nothing can be read of.
fn faces_under(
    (out, now): (&Brep, &BTreeSet<FaceId>),
    (body, was): (&Brep, &BTreeSet<FaceId>),
    told: &From<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<From<FaceId>, InsertError> {
    if now.is_empty() || was.is_empty() {
        return Ok(From::new());
    }
    let res = body.resolution();
    let mut old = Vec::with_capacity(was.len());
    for f in was.iter().filter_map(|f| body.face(*f)) {
        old.push((f, boxed(f, budget, cx)?));
    }
    let mut inside: BTreeMap<FaceId, Vec<Point3>> = BTreeMap::new();
    let mut from = From::new();
    'now: for face in now.iter().filter_map(|f| out.face(*f)) {
        let Some(over) = boxed(face, budget, cx)? else {
            continue;
        };
        pay(count(old.len()), budget, cx)?;
        let told = told.get(&face.id());
        let mut points = None;
        let mut on = BTreeSet::new();
        for (f, its) in &old {
            let Some(its) = its else { continue 'now };
            if its.are_disjoint(&over, 0.0) {
                continue;
            }
            let (f, whole) = (*f, its.union(over));
            let told = told.is_some_and(|told| told.contains(&f.id()));
            pay(compared(face, f), budget, cx)?;
            if !same_surface(face.surface(), f.surface(), &whole, res) {
                if told {
                    on.insert(f.id());
                }
                continue;
            }
            let points = match &points {
                Some(points) => points,
                None => points.insert(points_in(face, budget, cx)?),
            };
            let mut held = any_held((body, f.id()), points, budget, cx)?;
            if held != Some(true) {
                // it may be a small part of the face, which none of the points is on
                let theirs = match inside.entry(f.id()) {
                    Entry::Occupied(e) => e.into_mut(),
                    Entry::Vacant(e) => e.insert(points_in(f, budget, cx)?),
                };
                let back = any_held((out, face.id()), theirs, budget, cx)?;
                held = if back == Some(false) { held } else { back };
                if held != Some(true) && told {
                    // none of the points of either is on the other, and they may share a part all the same
                    let span = whole.min().distance(whole.max());
                    let zone = cx.doc.resolution().zone().mm().min(res.zone().mm());
                    let far = [whole.min(), whole.max()].map(|p| p.to_vec().length());
                    let rounding = ROUNDING * (far[0].max(far[1]) + span);
                    let of = [(face, points.as_slice()), (f, theirs.as_slice())];
                    let apart = lie_apart(of, [zone, rounding], budget, cx)?;
                    held = Some(!apart);
                }
            }
            match held {
                Some(true) => {
                    on.insert(f.id());
                }
                Some(false) => {}
                None => continue 'now,
            }
        }
        if !on.is_empty() {
            from.insert(face.id(), on);
        }
    }
    Ok(from)
}

/// About the shortest way from the points of the first face to those of the second, those inside them and the
/// ends and middles of their edges, each set taken with all that lies between its points: Gilbert's walk
/// towards the nearest, cut off after [`STEPS`]. Something to try, which proves nothing itself.
fn between(
    of: [(Face<'_>, &[Point3]); 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec3, InsertError> {
    const STEPS: usize = 48;
    let mut sets = [Vec::new(), Vec::new()];
    for (set, (f, inside)) in sets.iter_mut().zip(of) {
        pay(count(inside.len() + 3 * f.uses().count()), budget, cx)?;
        set.extend_from_slice(inside);
        for u in f.uses() {
            if let EdgeShape::Curve { curve, interval } = u.edge().shape() {
                let at = [interval.min(), interval.mid(), interval.max()];
                set.extend(at.map(|t| curve.point(t)));
            }
        }
    }
    let [from, to] = &sets;
    let ([a, ..], [b, ..]) = (from.as_slice(), to.as_slice()) else {
        return Ok(Vec3::ZERO);
    };
    let mut way = *b - *a;
    for _ in 0..STEPS {
        pay(count(from.len() + to.len()), budget, cx)?;
        let along = |p: &Point3| (*p - *a).dot(way);
        let last = from.iter().max_by(|p, q| along(p).total_cmp(&along(q)));
        let first = to.iter().min_by(|p, q| along(p).total_cmp(&along(q)));
        let (Some(last), Some(first)) = (last, first) else {
            break;
        };
        let next = *first - *last;
        let (all, left) = (way.dot(way), way.dot(way - next));
        // no point lies nearer by more than a part in a thousand
        if left <= 1e-3 * all {
            break;
        }
        let step = next - way;
        way += step * (left / step.dot(step)).min(1.0);
    }
    Ok(way)
}

/// How far the rim of `f` can lie off the curves of its edges by what is recorded of its images on the
/// surface, its edges and their ends. An image with no record is exact. `None` where a record says no
/// length.
fn rim_off(f: Face<'_>) -> Option<f64> {
    let off = |r: Option<&Recorded>| r.map_or(Some(0.0), |r| Some(r.stated()?.length().mm()));
    let mut most = 0.0_f64;
    for u in f.uses() {
        let e = u.edge();
        let ends = [off(e.start().accuracy())?, off(e.end().accuracy())?];
        most = most.max(off(u.bound())? + off(e.accuracy())? + ends[0].max(ends[1]));
    }
    Some(most)
}

/// How large the numbers are that the curve of `e` is worked from, where they can be larger than anything
/// on the edge: a shallow arc's centre and radius.
fn from_zero(e: Edge<'_>) -> f64 {
    let EdgeShape::Curve { curve, .. } = e.shape() else {
        return 0.0;
    };
    let of = |p: Point3| p.to_vec().length();
    match curve {
        Curve::Line(c) => of(c.origin()),
        Curve::Circle(c) => of(c.frame().origin()) + c.radius().mm(),
        Curve::Ellipse(c) => of(c.frame().origin()) + c.semi_x().mm().max(c.semi_y().mm()),
        Curve::Parabola(c) => of(c.frame().origin()),
        Curve::Hyperbola(c) => of(c.frame().origin()),
        Curve::Nurbs(_) => 0.0,
        // another kind is not told
        _ => f64::INFINITY,
    }
}

/// The least and the most of `e` along `n` from `o`, enclosed: no point of its curve lies outside, however
/// far away a centre is that a radius cancels. Its box is taken where that is `enough`, and where the curve
/// gives no answer; without a box nothing is known of it.
fn held(
    e: Edge<'_>,
    (o, n): (Point3, Vec3),
    enough: impl Fn([f64; 2]) -> bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<[f64; 2], InsertError> {
    let all = [f64::NEG_INFINITY, f64::INFINITY];
    let boxed = e.bounding_box().map_or(all, |b| {
        let at = b.corners().map(|p| (p - o).dot(n)).into_iter();
        at.fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], d| {
            [lo.min(d), hi.max(d)]
        })
    });
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(boxed);
    };
    if enough(boxed) {
        return Ok(boxed);
    }
    if matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
        // its exact sums, for up to five pieces
        pay(8, budget, cx)?;
        let range = conic_range(curve, *interval, o, n);
        return Ok(range.map_or(boxed, |r| [r.holds.lo, r.holds.hi]));
    }
    let over = (interval.min(), interval.max());
    match curve.reach_along_within(over, n, o, budget, cx.stop) {
        Ok(Some([lo, hi])) => Ok([lo.lo, hi.hi]),
        Err(CurveError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(CurveError::Stopped) => Err(stopped(scx_num::error::ErrorKind::Cancelled, cx)),
        Ok(None) | Err(_) => Ok(boxed),
    }
}

/// Whether two faces of one plane, cylinder or cone, each with the points inside it, are proved to share no
/// more than a rim: some direction has all of the one before all of the other. Along any direction a face
/// of these is widest on its rim, since each of its points lies on a straight piece of it from rim to rim.
/// The directions tried are the shortest way from the one to the other ([`between`]), a wall's axis, and
/// across each edge of the two.
///
/// How far they can run into each other is what their edges say, and what each rim can lie off its edges
/// and `rounding` besides. In a plane, and along a cylinder's axis, that has to stay below `zone`. Along
/// any other direction the surface can lie flat to it where they meet, and a strip far wider than `zone` be
/// no deeper than that: there a gap of `zone` has to be left. `false` says that no direction was found, not
/// that they share anything.
fn lie_apart(
    of: [(Face<'_>, &[Point3]); 2],
    [zone, rounding]: [f64; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let [(face, points), (_, theirs)] = of;
    let mut unsure = rounding;
    // the axis, and what stands on the surface at a point, as far as it turns round the axis
    let (axis, origin) = match face.surface() {
        Surface::Plane(p) => (*p.frame().z(), None),
        Surface::Cylinder(c) => (*c.frame().z(), Some(c.frame().origin())),
        Surface::Cone(c) => (*c.frame().z(), Some(c.frame().origin())),
        _ => return Ok(false),
    };
    let out = |p: Point3| {
        origin.map_or(axis, |o| {
            let d = p - o;
            d - axis * d.dot(axis)
        })
    };
    for (f, _) in &of {
        pay(count(f.uses().count()), budget, cx)?;
        let Some(off) = rim_off(*f) else {
            return Ok(false);
        };
        let far = f.uses().map(|u| from_zero(u.edge())).fold(0.0, f64::max);
        unsure += off + ROUNDING * far;
        // a cone's tip can be inside its face, and on no edge
        if let Surface::Cone(c) = f.surface()
            && f.bounding_box()
                .is_none_or(|b| b.contains_point(c.pole().point, 0.0))
        {
            return Ok(false);
        }
    }
    let flat = origin.is_none();
    let across_gap = between(of, budget, cx)?;
    let first = if flat {
        // across a plane everything on it is level, and of two about one middle nothing is left but rounding
        let within = across_gap - axis * across_gap.dot(axis);
        [Some(within).filter(|d| d.length() > zone), None]
    } else {
        [Some(across_gap), Some(axis)]
    };
    let upright = matches!(face.surface(), Surface::Cylinder(_));
    let across = of.iter().flat_map(|(f, _)| f.uses()).filter_map(|u| {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
        Some((b - a).cross(out(curve.point(interval.mid()))))
    });
    for d in first.into_iter().flatten().chain(across) {
        pay(1 + count(points.len() + theirs.len()), budget, cx)?;
        let Some(d) = d.normalized().map(|d| *d) else {
            continue;
        };
        let about = points.first().copied().unwrap_or(Point3::ORIGIN);
        let reach = |points: &[Point3]| {
            let at = points.iter().map(|p| (*p - about).dot(d));
            at.fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
                [lo.min(x), hi.max(x)]
            })
        };
        let [[lo, hi], [low, high]] = [reach(points), reach(theirs)];
        // so that the first is before the other, which the points inside them tell
        let d = match (hi <= low, high <= lo) {
            (true, _) => d,
            (_, true) => -d,
            _ => continue,
        };
        let [(before, _), (after, _)] = of;
        let level = flat || upright && d.cross(axis).length() < ROUNDING;
        let mut end = f64::NEG_INFINITY;
        for u in before.uses() {
            pay(1, budget, cx)?;
            let within = |r: [f64; 2]| r[1] <= end;
            let r = held(u.edge(), (about, d), within, budget, cx)?;
            end = end.max(r[1]);
        }
        let mut clear = end.is_finite();
        for u in after.uses() {
            pay(1, budget, cx)?;
            let past = |r: [f64; 2]| end - r[0] + unsure < if level { zone } else { -zone };
            clear = clear && past(held(u.edge(), (about, d), past, budget, cx)?);
            if !clear {
                break;
            }
        }
        if clear {
            return Ok(true);
        }
    }
    Ok(false)
}

/// What comparing the surfaces of two faces reads at most: the numbers either is held by.
fn compared(a: Face<'_>, b: Face<'_>) -> u64 {
    let held = |f: Face<'_>| f.uv_box().map_or(0, |uv| f.surface().box_work(uv));
    count(held(a).min(held(b)))
}

/// The box of `face`, paid for as its first reading: its region, its rim's records and its surface.
fn boxed(
    face: Face<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Extent3d>, InsertError> {
    match face.read_region_within(budget, cx.stop) {
        Ok(()) => {}
        Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
        Err(_) => return Ok(None),
    }
    let surface = face.uv_box().map_or(0, |uv| face.surface().box_work(uv));
    pay(count(face.uses().count() + surface), budget, cx)?;
    Ok(face.bounding_box())
}

/// Points inside `face`, over all of it, whose region [`boxed`] has read.
fn points_in(face: Face<'_>, budget: &mut Budget, cx: &Cx<'_>) -> Result<Vec<Point3>, InsertError> {
    let uvs = face.record().inner_uvs_by(|n| pay(n, budget, cx))?;
    Ok(uvs.into_iter().map(|uv| face.surface().point(uv)).collect())
}

/// Whether the face `f` of `body` holds one of `points`; `None` where one is not read and it holds none.
fn any_held(
    (body, f): (&Brep, FaceId),
    points: &[Point3],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<bool>, InsertError> {
    let mut held = Some(false);
    for p in points {
        match face_contains_paid(body, f, *p, budget, cx.stop) {
            Ok(true) => return Ok(Some(true)),
            Ok(false) => {}
            Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
            Err(_) => held = None,
        }
    }
    Ok(held)
}

/// Gives each of `faces`, which are in order, a new name in the part and in its changes, with the new for
/// the old; `None` where the part does not hold with them.
///
/// # Errors
///
/// A spent budget, a stop, and face ids that have run out.
fn rename_faces(
    done: &mut Done<NoItems>,
    faces: &[FaceId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<(FaceId, FaceId)>>, InsertError> {
    let body = &done.body;
    pay_to_compose((body, &done.changes), (&[], faces), budget, cx)?;
    // the first write copies the tables, and the end reads no more than the part once
    let slots = [
        body.edge_slots(),
        body.face_slots(),
        body.vertex_slots(),
        body.shell_slots(),
        body.region_slots(),
    ];
    pay(slots.map(count).iter().sum(), budget, cx)?;
    for f in body.faces() {
        pay(count(f.uses().count()), budget, cx)?;
    }
    let mut draft = body.edit();
    let mut named = Vec::with_capacity(faces.len());
    for &old in faces {
        // paid for above: the stop alone
        pay(0, budget, cx)?;
        let Some(face) = body.face(old) else { continue };
        let edges: BTreeSet<EdgeId> = face.uses().map(|u| u.edge().id()).collect();
        // their fins in the order they have, which the face's new name keeps its place in
        let fins: Vec<_> = edges
            .into_iter()
            .filter_map(|e| Some((e, draft.adjacency_mut(e)?.fins.clone())))
            .collect();
        let Some(record) = draft.remove_face(old) else {
            continue;
        };
        let new = draft.add_face(record)?;
        for (e, mut fins) in fins {
            for f in fins.iter_mut().filter(|f| f.face == old) {
                f.face = new;
            }
            if let Some(at) = draft.adjacency_mut(e) {
                at.fins = fins;
            }
        }
        draft.derive(new, Origin::Face(old))?;
        named.push((old, new));
    }
    pay(0, budget, cx)?;
    // no face moves, so the shells keep their sides
    let Ok((body, changes)) = draft.finish_sides_carried(cx.doc, &[body]) else {
        return Ok(None);
    };
    done.changes = super::then(Some(core::mem::take(&mut done.changes)), changes, &body);
    done.body = body;
    Ok(Some(named))
}

/// Has each new edge and vertex on a face of `from` name the faces of the part that one lies on in place
/// of those it was only told to come from, which the changes of the faces still do.
fn made_on(
    out: &Brep,
    changes: &mut Changes,
    from: &From<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), InsertError> {
    // what each face of the result comes from, and by what one was told to come from and does not lie
    // on those that were
    let mut comes = faces_told(&changes.faces, budget, cx)?;
    let mut lost: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for (now, was) in from {
        pay(count(was.len()), budget, cx)?;
        for f in comes.insert(*now, was.clone()).into_iter().flatten() {
            pay(1, budget, cx)?;
            if !was.contains(&f) {
                lost.entry(f).or_default().insert(*now);
            }
        }
    }
    if lost.is_empty() {
        return Ok(());
    }
    // the faces of the result each edge and vertex is on
    let mut on: BTreeMap<EdgeId, BTreeSet<FaceId>> = BTreeMap::new();
    let mut at: BTreeMap<VertexId, BTreeSet<FaceId>> = BTreeMap::new();
    for f in comes.keys().filter_map(|f| out.face(*f)) {
        pay(count(f.uses().count()), budget, cx)?;
        for e in f.uses().map(scx_brep::Use::edge) {
            on.entry(e.id()).or_default().insert(f.id());
            for v in e.ends() {
                at.entry(v).or_default().insert(f.id());
            }
        }
    }
    let mut own = |beside: Option<&BTreeSet<FaceId>>, origins: &mut Origins| {
        pay(count(origins.as_slice().len()), budget, cx)?;
        let Some(beside) = beside else { return Ok(()) };
        let mut now = Vec::new();
        for o in origins.iter().copied() {
            let before = now.len();
            if let Origin::Face(f) = o
                && let Some(not) = lost.get(&f)
            {
                pay(count(beside.len()), budget, cx)?;
                let from_it =
                    |b: &FaceId| *b == f || comes.get(b).is_some_and(|was| was.contains(&f));
                if !beside.iter().any(from_it) {
                    for was in beside.iter().filter(|b| not.contains(b)) {
                        for f in from.get(was).into_iter().flatten() {
                            pay(1, budget, cx)?;
                            now.push(Origin::Face(*f));
                        }
                    }
                }
            }
            if now.len() == before {
                now.push(o);
            }
        }
        *origins = Origins::new(now);
        Ok::<(), InsertError>(())
    };
    for (e, origins) in &mut changes.edges.created {
        own(on.get(e), origins)?;
    }
    for (v, origins) in &mut changes.vertices.created {
        own(at.get(v), origins)?;
    }
    Ok(())
}

fn count(n: usize) -> u64 {
    u64::try_from(n).unwrap_or(u64::MAX)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use core::f64::consts::{FRAC_PI_2, TAU};
    use std::sync::Arc;

    use scx_boolean::BooleanOp;
    use scx_brep::op::{NoTrace, Report, Scratch, Settings};
    use scx_brep::{Document, Merge};
    use scx_curve::{Circle, Ellipse, Line};
    use scx_num::budget::Stop;
    use scx_num::error::ErrorKind;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_testkit::bodies::made;

    use super::super::tests::fail_after;
    use super::*;

    fn place<'a>(curve: &'a Curve, over: &'a Extent1d) -> Place<'a> {
        Place {
            along: [0.0, 0.25, 0.5, 0.75, 1.0].map(|t| curve.point(over.evaluate(t))),
            curve: Some((curve, over)),
        }
    }

    /// Whether what of `other` lies over `to` lies on `one` over `from`, its middle within the reach.
    fn on(one: &Curve, from: [f64; 2], other: &Curve, to: [f64; 2]) -> bool {
        let [from, to] = [from, to].map(|[a, b]| Extent1d::new(a, b).unwrap());
        let (one, other) = (place(one, &from), place(other, &to));
        let held = one.holds(&other, 1e-9);
        let [low, high] = one.reach();
        assert!(!held || (low - 1e-9..=high + 1e-9).contains(&other.middle().x));
        held
    }

    #[test]
    fn a_place_holds_what_lies_between_its_ends() {
        let tilted = |turn: f64| {
            let (z, x) = (
                Vec3::new(1.0, 2.0, 2.0) / 3.0,
                Vec3::new(2.0, 1.0, -2.0) / 3.0,
            );
            let (s, c) = (fmath::sin(turn), fmath::cos(turn));
            Frame::new(Point3::new(3.0, -4.0, 5.0), z, x * c + z.cross(x) * s).unwrap()
        };
        let mm = Length::from_mm;
        let line = |a: f64, b: f64| {
            let at = |x: f64| Point3::new(x, 2.0 * x, 1.0);
            Curve::Line(Line::new(at(a), at(b) - at(a)).unwrap())
        };
        let circle =
            |turn| Curve::Circle(Circle::new(tilted(turn), mm(5.0), Sense::Forward).unwrap());
        let ellipse =
            |sense| Curve::Ellipse(Ellipse::new(tilted(0.0), mm(7.0), mm(5.0), sense).unwrap());

        // a line, and one that runs the other way
        assert!(on(&line(0.0, 8.0), [0.0, 1.0], &line(8.0, 0.0), [0.0, 1.0]));
        assert!(on(&line(0.0, 8.0), [0.0, 1.0], &line(8.0, 0.0), [0.0, 0.5]));
        assert!(!on(
            &line(0.0, 8.0),
            [0.0, 0.5],
            &line(8.0, 0.0),
            [0.0, 1.0]
        ));
        // an arc, cut short, past its end, and on the circle read from another start
        let arc = [0.0, FRAC_PI_2];
        assert!(on(&circle(0.0), arc, &circle(0.0), [0.2, 1.0]));
        assert!(!on(&circle(0.0), arc, &circle(0.0), [1.0, 2.0]));
        assert!(!on(&circle(0.0), arc, &circle(0.0), [2.0, 3.0]));
        assert!(on(&circle(0.0), arc, &circle(0.3), [0.0, 1.0]));
        // the whole of one, wherever each starts
        for start in [0.0, 1.0, -2.0] {
            let whole = [start, start + TAU];
            assert!(on(&circle(0.0), [0.0, TAU], &circle(0.3), whole));
            assert!(on(&circle(0.0), whole, &circle(0.3), [0.0, TAU]));
            let (one, other) = (ellipse(Sense::Forward), ellipse(Sense::Reversed));
            assert!(on(&one, [0.0, TAU], &other, whole));
            assert!(!on(&circle(0.0), [0.0, TAU], &one, whole));
        }
        // a spline only from end to end
        let bow = |mut at: Vec<[f64; 3]>, back: bool| {
            if back {
                at.reverse();
            }
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots, at, None).unwrap()))
        };
        let at = || vec![[0.0, 0.0, 0.0], [4.0, 6.0, 1.0], [9.0, 0.0, 3.0]];
        for back in [false, true] {
            assert!(on(
                &bow(at(), false),
                [0.0, 1.0],
                &bow(at(), back),
                [0.0, 1.0]
            ));
            assert!(!on(
                &bow(at(), false),
                [0.0, 1.0],
                &bow(at(), back),
                [0.0, 0.9]
            ));
        }
    }

    /// A face of the result that is two of the part's comes from both, also where the points inside it all
    /// lie on the larger one, and its changes stay as they are.
    #[test]
    fn a_face_that_is_two_of_the_parts_comes_from_both() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let block = |[x, y, z]: [f64; 3], size: [f64; 3]| {
            let (up, right) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
            let at = Frame::new(Point3::new(x, y, z), up, right).unwrap();
            let made = made::block(&at, size.map(Length::from_mm), &doc);
            made.unwrap().body
        };
        // the top in two, the last 2 of its 70 apart
        let whole = block([0.0; 3], [70.0, 25.0, 15.0]);
        let beyond = block([68.0, -5.0, -5.0], [10.0, 35.0, 25.0]);
        let edges = scx_boolean::Imprint::Edges;
        let body = scx_boolean::imprint(&whole, &beyond, edges, &mut cx);
        let body = body.unwrap().body;
        let across = body.edges().find(|e| {
            let ends = e.ends().map(|v| body.vertex(v).unwrap().point());
            ends.iter().all(|p| p.x == 68.0 && p.z == 15.0)
        });
        let across = across.unwrap();
        let mut both: Vec<FaceId> = across.fins().map(|f| f.face).collect();
        both.sort_unstable();
        let mut draft = body.edit();
        draft
            .merge_faces_across(across.id(), &BTreeSet::new(), &doc)
            .unwrap();
        let (out, mut changes) = draft.finish(&doc).unwrap();
        let [merge] = changes.faces.merged.as_slice() else {
            panic!("{:?}", changes.faces.merged);
        };
        let one = merge.survivor;
        let before = changes.faces.clone();
        let mut budget = Budget::new(1 << 20);
        let now = BTreeSet::from([one]);
        let was: BTreeSet<FaceId> = body.faces().map(Face::id).collect();
        let told = faces_told(&changes.faces, &mut budget, &cx).unwrap();
        let from = faces_under((&out, &now), (&body, &was), &told, &mut budget, &cx).unwrap();
        assert_eq!(from, From::from([(one, both.into_iter().collect())]));
        assert!(!come_from(&mut changes.faces, &from, &mut budget, &cx).unwrap());
        assert_eq!(changes.faces, before);
    }

    /// A face told to come from two that lie end to end, 68 and 2 long, and cut off somewhere past where they
    /// meet or there: it comes from both wherever it reaches onto the second, also by a strip that no point
    /// inside either tells of, and from the first alone where it ends with it. A flat one and a round one,
    /// however they are turned and as far out as 100 km, where the strip is one part in 10^13 of where it
    /// lies. Where the records of the rims let as much as the resolution lie between, it comes from both.
    #[test]
    fn a_face_leaves_out_only_what_it_is_proved_to_lie_apart_from() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let turned = [0.0, 0.5, 2.0].into_iter();
        let turned = turned.flat_map(|t| [(t, false), (t, true)]);
        for ((turn, round), out) in turned.flat_map(|t| [0.0, 1e6, 1e8].map(|out| (t, out))) {
            let origin = Point3::new(out, 0.0, 0.0);
            let up = Vec3::new(0.0, 0.0, 1.0);
            let along = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
            let bar = |long: f64| {
                if round {
                    let on = Frame::new(origin, along, up).unwrap();
                    made::cylinder(&on, mm(10.0), mm(long), &doc).unwrap().body
                } else {
                    let on = Frame::new(origin, up, along).unwrap();
                    made::block(&on, [long, 25.0, 15.0].map(mm), &doc)
                        .unwrap()
                        .body
                }
            };
            // its top or its wall, from one end to the other
            let sides = |b: &Brep| {
                let mut at: Vec<(f64, FaceId)> = Vec::new();
                for f in b.faces() {
                    let inside = f.record().inner_uvs();
                    let p = f.surface().point(inside[0]);
                    if matches!(f.surface(), Surface::Cylinder(_))
                        || !round && inside.iter().all(|uv| f.surface().point(*uv).z > 14.9)
                    {
                        at.push(((p - origin).dot(along), f.id()));
                    }
                }
                at.sort_by(|a, b| a.0.total_cmp(&b.0));
                at.into_iter().map(|(_, f)| f).collect::<Vec<_>>()
            };
            let corner = along * 68.0 - up.cross(along) * 30.0 - up * 30.0;
            let on = Frame::new(origin + corner, up, along).unwrap();
            let beyond = made::block(&on, [10.0, 60.0, 60.0].map(mm), &doc);
            let beyond = beyond.unwrap().body;
            let edges = scx_boolean::Imprint::Edges;
            let body = scx_boolean::imprint(&bar(70.0), &beyond, edges, &mut cx);
            let body = body.unwrap().body;
            let [first, second] = sides(&body)[..] else {
                panic!("{:?}", sides(&body));
            };
            let was = BTreeSet::from([first, second]);
            let came = |out: &Brep, both: bool, case: &str| {
                let one = sides(out)[0];
                let told = From::from([(one, was.clone())]);
                let mut budget = Budget::new(1 << 24);
                let now = BTreeSet::from([one]);
                let from = faces_under((out, &now), (&body, &was), &told, &mut budget, &cx);
                let want = if both {
                    was.clone()
                } else {
                    BTreeSet::from([first])
                };
                assert_eq!(
                    from.unwrap()[&one],
                    want,
                    "{turn} {round} {origin:?} {case}"
                );
            };
            for (long, both) in [
                (67.0, false),
                (68.0, false),
                (68.000_01, true),
                (68.000_010_01, true),
                (68.000_011, true),
                (68.01, true),
                (69.1, true),
            ] {
                came(&bar(long), both, &long.to_string());
            }
            // ending with the first, and every edge of it recorded to lie so far off
            for (off, both) in [(1e-6, false), (1e-5, true), (1.1e-5, true)] {
                let out = bar(68.0);
                let rim: BTreeSet<EdgeId> = out.edges().map(Edge::id).collect();
                let mut draft = out.edit();
                for e in rim {
                    draft.edge_mut(e).unwrap().accuracy = Recorded::measured(mm(off)).map(Arc::new);
                }
                let out = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
                came(&out, both, &format!("rim off by {off}"));
            }
        }
    }

    /// A flat face whose one side is an arc of a radius of 10 km, 20 long, so 5e-6 deep: its centre and radius
    /// cancel to what the face is. A rectangle that runs into it by a hair more than the resolution comes
    /// from it too, and it from the rectangle, wherever the rectangle starts.
    #[test]
    fn a_face_with_a_shallow_arc_keeps_what_runs_into_it() {
        use scx_planar::{Region, Segment};
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let on = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let on = on.unwrap();
        let p = Point2::new;
        let around = |at: [Point2; 4]| [0, 1, 2].map(|k| Segment::line(at[k], at[k + 1])).to_vec();
        let rect = |from: f64, to: f64| {
            let at = [p(from, -10.0), p(to, -10.0), p(to, 10.0), p(from, 10.0)];
            let mut side = around(at);
            side.push(Segment::line(at[3], at[0]));
            Region::new(side, Vec::new(), doc.resolution()).unwrap()
        };
        let far = 1e7_f64;
        let deep = 100.0 / (far + (far * far - 100.0).sqrt());
        let at = [
            p(68.0 + deep, -10.0),
            p(70.0, -10.0),
            p(70.0, 10.0),
            p(68.0 + deep, 10.0),
        ];
        let mut side = around(at);
        side.push(Segment::arc(
            p(far + 68.0, 0.0),
            at[3],
            at[0],
            Sense::Forward,
        ));
        let bowed = Region::new(side, Vec::new(), doc.resolution()).unwrap();
        let mut sheet = |of: &[Region]| scx_make::sheet(of, &on, &mut cx).unwrap().body;
        let two = sheet(&[rect(0.0, 30.0), bowed.clone()]);
        let alone = sheet(&[bowed]);
        let runs: Vec<Brep> = (0..40)
            .map(|i| sheet(&[rect(f64::from(i) * 1e-10, 68.000_010_000_8)]))
            .collect();
        let short = sheet(&[rect(0.0, 67.999_99)]);
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let all = |b: &Brep| b.faces().map(Face::id).collect::<BTreeSet<_>>();
        let from = |out: &Brep, body: &Brep| {
            let (now, was) = (all(out), all(body));
            let told: From<FaceId> = now.iter().map(|f| (*f, was.clone())).collect();
            let mut budget = Budget::new(1 << 24);
            let from = faces_under((out, &now), (body, &was), &told, &mut budget, &cx).unwrap();
            from.values().map(BTreeSet::len).sum::<usize>()
        };
        for (i, long) in runs.iter().enumerate() {
            assert_eq!(from(long, &two), 2, "{i}");
            assert_eq!(from(&alone, long), 1, "{i}");
        }
        // one that ends before it comes from the first alone
        assert_eq!(from(&short, &two), 1);
        assert_eq!(from(&alone, &short), 0);
    }

    /// One face made of many, half of them told rightly, and an edge told to come from one that was not: what
    /// it costs grows with how many there are and no faster, the grant is spent to the last unit, and the stop
    /// is heard within the one merge.
    #[test]
    fn a_merge_of_many_is_paid_for_by_the_entry() {
        let doc = Document::default();
        let size = [10.0; 3].map(Length::from_mm);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let on = Frame::new(Point3::ORIGIN, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let out = made::block(&on, size, &doc).unwrap().body;
        let one = out.faces().next().unwrap();
        let edge = one.uses().next().unwrap().edge().id();
        let one = one.id();
        let run = |many: u32, limit: u64, at: usize| {
            let f = |k: u32| FaceId::from_raw(1000 + k);
            let mut changes = Changes::default();
            changes.faces.merged = vec![Merge {
                survivor: one,
                absorbed: (0..many).map(f).collect(),
                taken: vec![],
            }];
            let last = Origin::Face(f(many - 1));
            changes.edges.created = vec![(edge, Origins::new(vec![last]))];
            let on = (0..many / 2).map(f).chain([one]).collect();
            let from = From::from([(one, on)]);
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut budget = Budget::new(limit);
            let fails = fail_after(&stop, ("pay", at));
            let done = made_on(&out, &mut changes, &from, &mut budget, &cx)
                .and_then(|()| come_from(&mut changes.faces, &from, &mut budget, &cx));
            if matches!(done, Ok(true)) {
                assert_eq!(changes.faces.merged[0].absorbed.len() as u32, many / 2);
                assert_eq!(changes.faces.removed.len() as u32, many - many / 2);
                let from = changes.edges.created[0].1.as_slice();
                assert_eq!(from.len() as u32, many / 2 + 1);
            }
            (done, budget.used(), usize::MAX - fails.left().unwrap_or(0))
        };
        let open = u64::MAX / 2;
        let (few, short, _) = run(100, open, usize::MAX);
        let (lots, long, _) = run(1600, open, usize::MAX);
        assert!(few.unwrap() && lots.unwrap());
        assert!(short >= 100 && long <= 16 * short, "{short} {long}");
        let (exact, spent, asked) = run(100, short, usize::MAX);
        assert!(exact.unwrap() && spent == short && asked > 300, "{asked}");
        assert!(matches!(
            run(100, short - 1, usize::MAX).0,
            Err(InsertError::Exhausted(_))
        ));
        for at in [0, 1, 50, 150, 250, asked - 1] {
            assert_eq!(
                run(100, open, at).0.unwrap_err().kind(),
                ErrorKind::Cancelled,
                "{at}"
            );
        }
        assert!(run(100, open, asked).0.unwrap());
    }

    /// Of what a merge took in stays what the one it made lies on, and what it did not name is added.
    #[test]
    fn a_merge_keeps_what_the_one_it_made_lies_on() {
        let f = FaceId::from_raw;
        let merge = |survivor, absorbed: &[u32], taken: &[u32]| Merge {
            survivor: f(survivor),
            absorbed: absorbed.iter().map(|x| f(*x)).collect(),
            taken: taken.iter().map(|x| Origin::Face(f(*x))).collect(),
        };
        let mut changes = EntityChanges::default();
        changes.created = vec![(f(9), Origins::new(vec![Origin::Face(f(1))]))];
        changes.merged = vec![merge(1, &[2, 3], &[]), merge(4, &[5], &[6])];
        changes.removed = vec![f(6), f(7)];
        let on = [(1, vec![1, 2, 7]), (4, vec![4]), (9, vec![3, 5])];
        let on = on.map(|(now, was)| (f(now), was.into_iter().map(f).collect()));
        let from = From::from(on);
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::new(1 << 10);
        assert!(come_from(&mut changes, &from, &mut budget, &cx).unwrap());
        assert_eq!(changes.merged, [merge(1, &[2], &[7])]);
        assert_eq!(changes.removed, [3, 5, 6, 7].map(f));
        let both = Origins::new(vec![Origin::Face(f(3)), Origin::Face(f(5))]);
        assert_eq!(changes.created, [(f(9), both)]);
        assert!(!come_from(&mut changes, &from, &mut budget, &cx).unwrap());
    }

    /// A block and two bores through its front face, filled and cut again: each piece of the front face and
    /// of its edges leads to itself, and each bore's wall. The stop is asked for before each entry of the
    /// changes is read, and wherever it is set no more is done; so is the budget's end.
    #[test]
    fn what_an_opening_parts_is_given_back_until_it_is_stopped() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let frame = |at| Frame::new(at, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let size = [70.0, 25.0, 15.0].map(Length::from_mm);
        let whole = made::block(&frame(Point3::ORIGIN), size, &doc);
        let whole = whole.unwrap().body;
        let bores = [20.0, 45.0].map(|x| {
            let [r, h] = [5.0, 80.0].map(Length::from_mm);
            let at = frame(Point3::new(x, 2.0, -25.0));
            made::cylinder(&at, r, h, &doc).unwrap().body
        });
        let mut op =
            |a: &Brep, b: &Brep, how| super::super::op(a, b, how, &mut cx).unwrap().unwrap();
        let body = bores.iter().fold(whole.clone(), |b, bore| {
            op(&b, bore, BooleanOp::Subtract).body
        });
        let (mut out, mut changes) = (body.clone(), None);
        for (how, by) in [(BooleanOp::Union, true), (BooleanOp::Subtract, false)] {
            for bore in &bores {
                let plug = by.then(|| op(&whole, bore, BooleanOp::Intersect).body);
                let step = op(&out, plug.as_ref().unwrap_or(bore), how);
                changes = Some(super::super::then(changes, step.changes, &step.body));
                out = step.body;
            }
        }
        let changes = crate::carry_on::own(changes.unwrap(), &[]);

        // how it goes, what it spends and how often it asks for the stop, set at the time `at`
        let run = |at: usize, limit: u64| {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut budget = Budget::new(limit);
            let mut done = Done::new(out.clone(), changes.clone(), Report::empty(0));
            let fails = fail_after(&stop, ("pay", at));
            let ok = given_back(&mut done, &body, (&[], &[]), &mut budget, &cx);
            (ok, done, budget.used(), fails.left())
        };
        let open = u64::MAX / 2;
        let (ok, done, spent, left) = run(usize::MAX, open);
        assert!(ok.unwrap());
        let asked = usize::MAX - left.unwrap();
        let entries = |k: [usize; 3]| k.iter().sum::<usize>();
        let (f, e, v) = (&changes.faces, &changes.edges, &changes.vertices);
        let told = entries([f.created.len(), e.created.len(), v.created.len()])
            + entries([f.merged.len(), e.merged.len(), v.merged.len()])
            + entries([f.split.len(), e.split.len(), v.split.len()]);
        assert!(told > 20 && asked > told, "{asked} for {told}");

        // three pieces of the front, two walls and the other five faces, each itself alone
        let k = &done.changes;
        assert_eq!(body.faces().count(), 10);
        assert!(k.faces.merged.is_empty() && k.faces.split.is_empty());
        let now: BTreeSet<FaceId> = body.faces().flat_map(|f| k.faces.kept(f.id())).collect();
        let all: BTreeSet<FaceId> = done.body.faces().map(Face::id).collect();
        assert_eq!(now, all);
        assert!(body.faces().all(|f| k.faces.kept(f.id()).len() == 1));
        assert!(body.edges().all(|e| k.edges.kept(e.id()).len() == 1));
        assert!(body.vertices().all(|v| k.vertices.kept(v.id()).len() == 1));

        for at in 0..asked {
            let kind = run(at, open).0.unwrap_err().kind();
            assert_eq!(kind, ErrorKind::Cancelled, "{at} of {asked}");
        }
        assert!(run(asked, open).0.unwrap());
        assert!(run(usize::MAX, spent).0.unwrap());
        for limit in [0, spent / 2, spent - 1] {
            let short = run(usize::MAX, limit).0;
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{limit}");
        }
    }
}
