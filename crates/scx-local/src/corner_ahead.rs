// Written for solidcorex. Apache-2.0.
//! The faces behind the corners an end reaches on its way (row PF9727).
//!
//! An end of a notch that starts short of its corner, or leans over it, reaches the corner on its
//! way and then does what [`crate::corner_stop`] says of one that starts there: it uses up the edge
//! between the notch's roof and the wall, and that edge would come back turned round. Between flat
//! faces [`posts`] names the face behind the corner. The offset crate stops the end on it; the
//! replacement and the swept space keep the faces they are given, so they refuse ([`passed_post`]).
//!
//! **Cost.** Only the two or three faces that share an edge with the end at one of its corners are
//! paired, and most pairs are passed over by one corner of the end off each plane ([`Sides::hint`]).
//! The whole outline is read against a plane once at most. Every reading is charged and the stop
//! polled ([`Meter`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, Vertex};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Plane;

use crate::error::LocalError;

/// What a search may still spend, and the stop it polls.
#[derive(Debug)]
pub struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl<'a> Meter<'a> {
    /// A search on `budget`.
    pub const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self { budget, stop }
    }

    /// Charges `work` items looked at.
    ///
    /// # Errors
    ///
    /// [`LocalError::Stopped`]; the budget's exhaustion, of that kind.
    pub fn spend(&mut self, work: usize) -> Result<(), LocalError> {
        self.stop.check().map_err(|_| LocalError::Stopped)?;
        self.budget
            .charge(work as u64)
            .map_err(|e| CurveError::Exhausted(e).into())
    }
}

/// The sides of its neighbours that the corners of the flat face `end` stand on ([`side_of`]), each
/// read once.
#[derive(Debug)]
pub struct Sides<'a> {
    body: &'a Brep,
    end: Face<'a>,
    known: BTreeMap<FaceId, Option<f64>>,
}

impl<'a> Sides<'a> {
    /// The sides of the neighbours of `end`, none read yet.
    #[must_use]
    pub const fn new(body: &'a Brep, end: Face<'a>) -> Self {
        let known = BTreeMap::new();
        Self { body, end, known }
    }

    /// The side the first corner off the plane of the flat face `wall` stands on: [`Self::of`]
    /// gives that one or none. `None` for a round face.
    ///
    /// # Errors
    ///
    /// The meter's.
    pub fn hint(&self, wall: FaceId, meter: &mut Meter<'_>) -> Result<Option<f64>, LocalError> {
        let Some((q, m)) = self.body.face(wall).and_then(Face::outward_flat) else {
            return Ok(None);
        };
        let zone = self.body.resolution().zone().mm();
        for u in self.end.uses() {
            meter.spend(1)?;
            let over = m.dot(u.start().point() - q);
            if over.abs() > zone {
                return Ok(Some(-over.signum()));
            }
        }
        Ok(None)
    }

    /// [`side_of`] for a flat face, and for a round one how its edge with the end bends.
    ///
    /// # Errors
    ///
    /// The meter's.
    pub fn of(&mut self, wall: FaceId, meter: &mut Meter<'_>) -> Result<Option<f64>, LocalError> {
        if let Some(&side) = self.known.get(&wall) {
            return Ok(side);
        }
        meter.spend(self.end.uses().count())?;
        let side = side_at(self.body, self.end, wall);
        self.known.insert(wall, side);
        Ok(side)
    }
}

/// A flat face behind a corner of a flat end with convex edges and concave ones (the end of a notch
/// or a rib), where a wall of the end stops: moved past the corner, the end stops on this face and
/// the wall no further than it ([`posts`]).
#[derive(Clone, Copy, Debug)]
pub struct Post {
    /// The face the end's edge runs along on its way, there already.
    pub held: FaceId,
    /// The wall that would be run on past its corner, or another face the end draws back along.
    pub wall: FaceId,
    /// The face behind the corner.
    pub post: FaceId,
    /// The corner.
    pub at: Point3,
    /// The far end of the edge between `held` and `post`.
    pub far: Point3,
    /// The edge between `held` and `wall` that the end would use up; where it stands at the
    /// corner already, its own edge on the wall.
    pub edge: EdgeId,
    /// The edge between `wall` and `post` at the corner.
    pub next: EdgeId,
    /// Whether `wall` is there already too: past a corner of two such faces the end meets the post,
    /// and nothing is run on.
    pub both_held: bool,
}

/// Which side of the flat neighbour `wall` the corners of the flat face `face` stand on: 1 under
/// it, so that the edge between them is convex, -1 over it, a concave one. `None` where they are on
/// both, or none of them is off it.
#[must_use]
pub fn side_of(body: &Brep, face: Face<'_>, wall: FaceId) -> Option<f64> {
    let zone = body.resolution().zone().mm();
    let (q, m) = body.face(wall)?.outward_flat()?;
    let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
    for u in face.uses() {
        let over = m.dot(u.start().point() - q);
        (lo, hi) = (lo.min(over), hi.max(over));
    }
    match (lo < -zone, hi > zone) {
        (true, false) => Some(1.0),
        (false, true) => Some(-1.0),
        _ => None,
    }
}

/// [`side_of`], a round neighbour read by how its edge with the face bends at its middle.
fn side_at(body: &Brep, face: Face<'_>, wall: FaceId) -> Option<f64> {
    if body.face(wall)?.outward_flat().is_some() {
        return side_of(body, face, wall);
    }
    let on = |e: Edge<'_>| e.fins().any(|x| x.face == wall);
    let edge = face.uses().map(scx_brep::Use::edge).find(|&e| on(e))?;
    match scx_bodyq::convex_mid(body, edge.id(), scx_num::math::EFF_ZERO_RAD).ok()? {
        scx_bodyq::Convexity::Convex => Some(1.0),
        scx_bodyq::Convexity::Concave => Some(-1.0),
        _ => None,
    }
}

/// The faces behind the corners of the flat end `end` moved out of the material (`way` 1) or into
/// it (-1).
///
/// The end draws back along some of its neighbours, `held`: the concave ones going out, the convex
/// ones going in. The others, the walls, run on with it. Where a held face and a wall share the
/// edge that a corner of the end runs along, the wall stops at that edge's far end, or at the
/// corner itself, and the face across its next edge there is the post. So it is where two held
/// faces end at one corner: past it the end meets the face behind. These are left out unless `both`.
///
/// # Errors
///
/// The meter's.
pub fn posts(
    body: &Brep,
    end: Face<'_>,
    (way, both): (f64, bool),
    sides: &mut Sides<'_>,
    meter: &mut Meter<'_>,
) -> Result<Vec<Post>, LocalError> {
    let zone = body.resolution().zone().mm();
    let mut out = Vec::new();
    let Some((_, normal)) = end.outward_flat() else {
        return Ok(out);
    };
    let ahead = normal * way;
    // The neighbours, in the order they come round the end.
    let mut round: BTreeMap<FaceId, usize> = BTreeMap::new();
    for (k, u) in end.uses().enumerate() {
        meter.spend(1)?;
        for x in u.edge().fins().filter(|x| x.face != end.id()) {
            round.entry(x.face).or_insert(k);
        }
    }
    let drawn = |side: f64| side * way < 0.0;
    for v in end.uses().map(scx_brep::Use::start) {
        let mut near: Vec<(FaceId, Edge<'_>)> = Vec::new();
        for e in v.edges() {
            meter.spend(1)?;
            if on(e, end.id()) {
                near.extend(e.fins().filter(|x| x.face != end.id()).map(|x| (x.face, e)));
            }
        }
        near.sort_by_key(|x| round.get(&x.0));
        near.dedup_by_key(|x| x.0);
        for (i, &a) in near.iter().enumerate() {
            for &b in near.iter().skip(i + 1) {
                if let (Some(p), Some(q)) = (sides.hint(a.0, meter)?, sides.hint(b.0, meter)?)
                    && drawn(p) == drawn(q)
                    && !(both && drawn(p))
                {
                    continue;
                }
                let (Some(p), Some(q)) = (sides.of(a.0, meter)?, sides.of(b.0, meter)?) else {
                    continue;
                };
                let ((h, _), (w, e)) = match (drawn(p), drawn(q)) {
                    (false, false) => continue,
                    (true, true) if !both => continue,
                    (true, _) => (a, b),
                    (false, true) => (b, a),
                };
                // The edge of a round wall is no line.
                let runs = |e: Edge<'_>| {
                    straight(e) || body.face(w).is_some_and(|w| w.outward_flat().is_none())
                };
                let from = Behind {
                    held: h,
                    wall: w,
                    edge: e.id(),
                    both_held: drawn(p) && drawn(q),
                };
                match v.edges().find(|&e| on(e, h) && on(e, w)) {
                    // Four faces at the corner: the wall stops here.
                    None => from.walk(v, (body, &round), sides, meter, &mut out)?,
                    Some(e) if runs(e) => {
                        let corner = across(e, v);
                        if (corner.point() - v.point()).dot(ahead) > zone {
                            from.walk(corner, (body, &round), sides, meter, &mut out)?;
                        }
                    }
                    Some(_) => {}
                }
            }
        }
    }
    Ok(out)
}

/// A held face and a wall whose shared corner an end reaches.
struct Behind {
    held: FaceId,
    wall: FaceId,
    edge: EdgeId,
    both_held: bool,
}

impl Behind {
    /// The posts behind the corner `v`, where one face lies across the next edge of both faces. A
    /// face there that turns back over the end's way is held as the first is: the wall goes on along
    /// it to the next one. No neighbour of the end (`round`) with a side of its own is a post.
    fn walk<'b>(
        &self,
        mut v: Vertex<'b>,
        (body, round): (&'b Brep, &BTreeMap<FaceId, usize>),
        sides: &mut Sides<'_>,
        meter: &mut Meter<'_>,
        out: &mut Vec<Post>,
    ) -> Result<(), LocalError> {
        let zone = body.resolution().zone().mm();
        let (mut h, w) = (self.held, self.wall);
        for _ in 0..body.face(w).map_or(0, |f| f.uses().count()) {
            let mut found = None;
            for e in v.edges() {
                meter.spend(1)?;
                if !on(e, h) || on(e, w) || !straight(e) {
                    continue;
                }
                let Some(post) = e.fins().map(|x| x.face).find(|&x| x != h) else {
                    continue;
                };
                meter.spend(v.edges().count())?;
                let next = v
                    .edges()
                    .find(|&g| on(g, post) && on(g, w) && !on(g, h))
                    .filter(|_| post != sides.end.id());
                let Some(next) = next else {
                    continue;
                };
                if !round.contains_key(&post) || sides.of(post, meter)?.is_none() {
                    found = Some((post, across(e, v), next));
                    break;
                }
            }
            let Some((post, far, next)) = found else {
                return Ok(());
            };
            out.push(Post {
                held: h,
                wall: w,
                post,
                at: v.point(),
                far: far.point(),
                edge: self.edge,
                next: next.id(),
                both_held: self.both_held,
            });
            // Does the wall's next edge run back over the end's side of `h`?
            let on_from = across(next, v);
            let side = sides.of(h, meter)?;
            let back = body
                .face(h)
                .and_then(Face::outward_flat)
                .zip(side)
                .is_some_and(|((_, m), side)| side * m.dot(on_from.point() - v.point()) < -zone);
            if self.both_held || !back || !straight(next) {
                return Ok(());
            }
            (v, h) = (on_from, post);
        }
        Ok(())
    }
}

fn on(e: Edge<'_>, f: FaceId) -> bool {
    e.fins().any(|x| x.face == f)
}

fn straight(e: Edge<'_>) -> bool {
    match e.shape() {
        EdgeShape::Curve { curve, .. } => curve.as_line().is_some(),
        EdgeShape::Collapsed => false,
    }
}

/// The other end of the edge `e` of `v`.
fn across<'a>(e: Edge<'a>, v: Vertex<'a>) -> Vertex<'a> {
    if e.start().id() == v.id() {
        e.end()
    } else {
        e.start()
    }
}

/// A plane: a point of it and its normal.
type At = (Point3, Vec3);

/// The post behind a corner of the flat end `end` that the end, moved onto `to`, would run a wall
/// on past ([`posts`]). None behind faces that `moves` say go along.
///
/// Between flat faces that is read from the wall's new corner. On a round one: the end passes the
/// corner and not the far end of the post's edge, so that it meets that edge between the two.
///
/// # Errors
///
/// The meter's.
pub(crate) fn passed_post(
    body: &Brep,
    end: Face<'_>,
    to: &Plane,
    moves: impl Fn(FaceId) -> bool,
    meter: &mut Meter<'_>,
) -> Result<Option<Post>, LocalError> {
    let Some((q, n)) = end.outward_flat() else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let (origin, z) = (to.frame().origin(), to.frame().z().as_vec());
    let rate = z.dot(n);
    if rate == 0.0 {
        return Ok(None);
    }
    let way = (z.dot(origin - q) / rate).signum();
    let ahead = z * (way * rate);
    let fine = body.resolution().xsect().mm();
    let beyond = |p: Point3| ahead.dot(p - origin);
    let plane = |f: FaceId| body.face(f).and_then(Face::outward_flat);
    let mut sides = Sides::new(body, end);
    for p in posts(body, end, (way, false), &mut sides, meter)? {
        // Passed whole, the wall runs on beside a step, as ever.
        if moves(p.held) || moves(p.wall) || moves(p.post) || beyond(p.far) <= zone {
            continue;
        }
        // Another moved face beside the wall or the post gives them other corners than these.
        let mut turned = false;
        for u in [p.wall, p.post]
            .into_iter()
            .filter_map(|f| body.face(f))
            .flat_map(Face::uses)
        {
            meter.spend(1)?;
            turned |= u.edge().fins().any(|x| x.face != end.id() && moves(x.face));
        }
        if turned {
            continue;
        }
        let (Some(wall), Some((on, m))) = (plane(p.wall), plane(p.post)) else {
            if beyond(p.at) < -fine {
                return Ok(Some(p));
            }
            continue;
        };
        // An end that stands on both sides of the post's plane does not run out at it. And what
        // lies behind the plane the end goes away from is what the way brings: the wall runs into
        // its own like.
        meter.spend(end.uses().count())?;
        let Some(side) = side_of(body, end, p.post).filter(|side| side * way >= 0.0) else {
            continue;
        };
        let round: BTreeSet<FaceId> = end
            .uses()
            .flat_map(|u| u.edge().fins())
            .map(|x| x.face)
            .filter(|&f| f != end.id() && f != p.wall)
            .collect();
        for &f in &round {
            meter.spend(1)?;
            let Some(at) = plane(f) else {
                continue;
            };
            // The wall's new corner stands past the post, and the wall run on to it is no thinner
            // than the resolution where it leaves the post.
            let Some(c) = meet(wall, at, (origin, z)).filter(|&c| side * m.dot(c - on) > zone)
            else {
                continue;
            };
            if meet(wall, at, (on, m)).is_some_and(|from| beyond(from) >= -fine) {
                continue;
            }
            // A corner of the moved end stands on the end's side of all its neighbours.
            let mut corner = true;
            for &g in round.iter().filter(|&&g| g != f) {
                meter.spend(1)?;
                let Some((q, m)) = plane(g) else {
                    continue;
                };
                corner = sides
                    .of(g, meter)?
                    .is_none_or(|side| side * m.dot(c - q) <= zone);
                if !corner {
                    break;
                }
            }
            if corner {
                return Ok(Some(p));
            }
        }
    }
    Ok(None)
}

/// Where three planes meet.
fn meet(a: At, b: At, (o, z): At) -> Option<Point3> {
    let d = a.1.cross(b.1).dot(z);
    (d.abs() > scx_num::math::EFF_ZERO_RAD).then(|| {
        let (i, j) = (a.1.dot(a.0 - o), b.1.dot(b.0 - o));
        o + (b.1.cross(z) * i + z.cross(a.1) * j) * (1.0 / d)
    })
}

#[cfg(test)]
mod tests;
