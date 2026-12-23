// Written for solidcorex. Apache-2.0.
//! Identify complete loss of a planar patch under parallel motion.
//! Each vertex follows its incident stationary line. Two consecutive
//! vertices meet when the length along their common edge reaches zero.
//! Only a whole patch reducing to a single ridge or apex is removed.
//! A corner lost from a larger surviving polygon is a different event.

use std::{borrow::Cow, collections::BTreeMap};

use super::{Brep, Cx, FaceId, Motion, OffsetError, Request, Surface, Vec3};
use crate::thin::outward_plane;
use scx_brep::{Edge, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::vector3d::Point3;

fn straight(edge: Edge<'_>) -> bool {
    matches!(
        edge.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    )
}

fn distance(request: Request<'_>, index: usize, p: Point3, n: Vec3) -> Option<f64> {
    match request {
        Request::Motion(Motion::Offset(d)) => Some(d.mm()),
        Request::Motion(Motion::Translate(v)) => Some(v.dot(n)),
        Request::Supports(with) => {
            let (_, Surface::Plane(q)) = with.get(index)? else {
                return None;
            };
            // Intersect the source normal with the actual target. An
            // almost parallel plane can have a very distant origin.
            let m = q.frame().z().as_vec();
            (m.cross(n).length() <= 64. * f64::EPSILON)
                .then(|| (q.frame().origin() - p).dot(m) / m.dot(n))
        }
        Request::Motion(_) => None,
    }
}

#[derive(Default)]
struct Contacts {
    // Junction target and number of its incident moving faces still to see.
    tips: BTreeMap<FaceId, (Point3, usize)>,
    // Projected loss of length at each end of a shared spoke.
    lengths: BTreeMap<scx_brep::EdgeId, [Option<f64>; 2]>,
}

impl Contacts {
    // Separate patches can share a spoke even if none of their
    // selected faces meet. Both kinds of patch report each end.
    fn spoke(
        &mut self,
        e: Edge<'_>,
        vertex: scx_brep::Vertex<'_>,
        q: Point3,
        ids: &BTreeMap<FaceId, usize>,
        zone: f64,
        tick: &mut impl FnMut() -> Option<()>,
    ) -> Option<()> {
        let from = vertex.point();
        let far = if e.start().id() == vertex.id() {
            e.end()
        } else {
            e.start()
        };
        let delta = far.point() - from;
        let len = delta.length();
        let projected = (q - from).dot(delta) / len;
        if !projected.is_finite() || len - projected <= zone {
            return None;
        }
        if ids.len() < 2 {
            return Some(());
        }
        let mut moves = false;
        for next in far.edges() {
            tick()?;
            if next.fins().len() != 2 {
                return None;
            }
            if next.fins().any(|f| ids.contains_key(&f.face)) {
                moves = true;
                break;
            }
        }
        if moves {
            // Each endpoint may move. Charge only the part of
            // each journey that shortens the original span.
            let lost = projected.max(0.);
            let [a, b] = self.lengths.entry(e.id()).or_default();
            let (this, other) = if vertex.id() == e.start().id() {
                (a, b)
            } else {
                (b, a)
            };
            if this.is_some_and(|prior| (prior - lost).abs() > zone)
                || other.is_some_and(|prior| prior + lost >= len - zone)
            {
                return None;
            }
            *this = Some(lost);
        }

        Some(())
    }
}

fn closes(
    b: &Brep,
    id: FaceId,
    ids: &BTreeMap<FaceId, usize>,
    request: Request<'_>,
    index: usize,
    contacts: &mut Contacts,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<bool> {
    let f = b.face(id)?;
    let (p, n) = outward_plane(f)?;
    let d = distance(request, index, p, n)?;
    let zone = b.resolution().zone().mm();
    if !d.is_finite() || d.abs() <= zone || f.loops().len() != 1 {
        return None;
    }
    let target = match request {
        Request::Supports(with) => {
            let (_, Surface::Plane(plane)) = with.get(index)? else {
                return None;
            };
            Some(plane)
        }
        Request::Motion(_) => None,
    };
    // A circular end can run arbitrarily fast near a tangency.
    // Allow only rounding in the contact calculation, capped at
    // a millionth of the zone, not a zone of normal travel.
    if let Some(RailMeeting { at, ends }) = rail_meeting(b, id, ids, p, n) {
        // After translation the coordinates of the two supports
        // have already been rounded. Count only the components
        // seen along the motion normal. A long cylinder by itself
        // must not relax the test for a tilted plane at either end.
        let scale = ends.map_or(0., |ends| {
            let projected = |q: Point3| q.to_vec().map(f64::abs).dot(n.map(f64::abs));
            ends.into_iter().map(projected).fold(projected(p), f64::max)
        });
        let rounding = (f64::EPSILON * (128. * at.abs() + 2. * scale)).min(zone * 1e-6);
        // The source normal tests travel at a single station. Along a
        // long generator, a tilted target can still miss either cap.
        if let (Some(target), Some(ends)) = (target, ends) {
            let m = target.frame().z().as_vec();
            for end in ends {
                let gap = (end - target.frame().origin()).dot(m) / m.dot(n);
                if !gap.is_finite() || gap * at.signum() > rounding {
                    return Some(false);
                }
            }
        }
        return Some(
            at.is_finite() && at * d > 0. && at.abs() > zone && at.abs() - d.abs() <= rounding,
        );
    }
    // A shared end can have four incident planes. Recognize it
    // before following the spokes of individual vertices.
    if f.loops().next()?.uses().len() == 4 {
        let mut edges = f.loops().next()?.uses();
        let mut uses = [edges.next()?, edges.next()?, edges.next()?, edges.next()?];
        let mut joint = None;
        let mut tip = None;
        for (i, u) in uses.iter().enumerate() {
            tick()?;
            if u.edge().fins().len() != 2 {
                return None;
            }
            let neighbor = u.edge().fins().find(|fin| fin.face != id)?.face;
            if ids.contains_key(&neighbor) {
                joint = Some(i);
                break;
            }
            let side = b.face(neighbor)?;
            if side.loops().len() == 1 && side.loops().next()?.uses().len() == 3 {
                // A short end patch can separate two selected bevels,
                // or terminate the chain against the old corner.
                let mut adjacent = false;
                for u in side.uses() {
                    tick()?;
                    if u.edge().fins().len() != 2 {
                        return None;
                    }
                    adjacent |= u
                        .edge()
                        .fins()
                        .any(|fin| fin.face != id && ids.contains_key(&fin.face));
                }
                if adjacent {
                    joint = Some(i);
                    continue;
                }
                let apex = side
                    .uses()
                    .map(scx_brep::Use::start)
                    .find(|v| v.id() != u.start().id() && v.id() != u.end().id())?;
                let travel = (apex.point() - p).dot(n);
                if travel * d > 0. && travel.abs() <= d.abs() + zone {
                    tip = Some(i);
                }
            }
        }
        if let Some(i) = joint.or(tip) {
            // An unrelated triangle may lie along an ordinary moving
            // polygon. Preserve that event if no spoke hits its far
            // endpoint before the polygon closes.
            if joint.is_none()
                && let Some(closed) = isolated(b, f, ids, n, d, target, contacts, tick)
            {
                return Some(closed);
            }
            uses.rotate_left(i);
            let one;
            let ids = if ids.is_empty() {
                one = BTreeMap::from([(id, index)]);
                &one
            } else {
                ids
            };
            return joined(b, id, ids, request, uses, contacts, tick);
        }
    }
    isolated(b, f, ids, n, d, target, contacts, tick)
}

fn isolated(
    b: &Brep,
    f: scx_brep::Face<'_>,
    ids: &BTreeMap<FaceId, usize>,
    n: Vec3,
    d: f64,
    target: Option<&scx_surface::Plane>,
    contacts: &mut Contacts,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<bool> {
    let id = f.id();
    let zone = b.resolution().zone().mm();
    let moves = n * d.signum();
    let mut ring = Vec::with_capacity(f.loops().next()?.uses().len());
    let mut next_vertex = f64::INFINITY;
    for u in f.uses() {
        tick()?;
        let edge = u.edge();
        let other = edge.fins().find(|a| a.face != id)?.face;
        if !straight(edge)
            || edge.fins().len() != 2
            || ids.contains_key(&other)
            || !matches!(b.face(other)?.surface(), Surface::Plane(_))
        {
            return None;
        }
        let v = u.start();
        let mut found = None;
        for e in v.edges() {
            tick()?;
            if e.fins().len() != 2 {
                return None;
            }
            if e.fins().all(|fin| fin.face != id) && (!straight(e) || found.replace(e).is_some()) {
                return None;
            }
        }
        let spoke = found?;
        let far = if spoke.start().id() == v.id() {
            spoke.end()
        } else {
            spoke.start()
        };
        let r = far.point() - v.point();
        let speed = r.dot(moves);
        // A re-entrant end can shorten a spoke even while both
        // supporting faces extend. Stop before any far endpoint.
        if speed.abs() <= zone {
            return None;
        }
        if speed > 0. {
            next_vertex = next_vertex.min(speed);
        }
        ring.push((v.point(), r / speed, v, spoke));
    }
    let mut first = f64::INFINITY;
    for (&(a, x, ..), &(b, y, ..)) in ring.iter().zip(ring.iter().cycle().skip(1)) {
        tick()?;
        let along = b - a;
        let rate = along.dot(x - y);
        if rate > 0. {
            first = first.min(along.dot(along) / rate);
        }
    }
    if !first.is_finite() || first <= zone || first + zone >= next_vertex {
        return None;
    }
    // A small gap along the normal need not be small along the
    // spokes of an oblique cap. Before contact, bound the whole
    // straight rim by its endpoints, including both ridge ends.
    let mut ends = [None, None];
    for &(q, v, ..) in &ring {
        tick()?;
        let at = q + v * first;
        // Intersect each spoke with the requested support. Even an
        // almost parallel target can stop short at the far end of
        // a long ridge. A reversed plane frame gives the same gap.
        let short = if let Some(plane) = target {
            let m = plane.frame().z().as_vec();
            let rate = v.dot(m);
            if rate * moves.dot(m) <= 0. {
                return Some(false);
            }
            (at - plane.frame().origin()).dot(m) / rate
        } else {
            first - d.abs()
        };
        if !short.is_finite() || (short > 0. && v.length() * short > zone) {
            return Some(false);
        }
        if ends
            .iter()
            .flatten()
            .all(|&end: &Point3| (at - end).length() > zone)
        {
            *ends.iter_mut().find(|x| x.is_none())? = Some(at);
        }
    }
    if !ids.is_empty() {
        for (p, velocity, vertex, edge) in ring {
            if contacts
                .spoke(edge, vertex, p + velocity * first, ids, zone, tick)
                .is_none()
            {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// Face IDs and replacement supports are in the same order. Index
/// neighbours once, even when the selection contains many separate
/// patches. A resource limit must propagate through a geometric miss.
pub(super) fn all<'a>(
    body: &Brep,
    faces: &'a [FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Cow<'a, [FaceId]>>, OffsetError> {
    if !matches!(
        request,
        Request::Motion(Motion::Translate(_) | Motion::Offset(_)) | Request::Supports(_)
    ) {
        return Ok(None);
    }
    let mut ids = BTreeMap::new();
    let mut tick = || {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        cx.scratch.note_charged(1);
        budget.charge(1).map_err(|_| OffsetError::Exhausted)
    };
    if faces.len() > 1 {
        for (i, &id) in faces.iter().enumerate() {
            tick()?;
            ids.insert(id, i);
        }
    }
    let mut contacts = Contacts::default();
    for (index, &id) in faces.iter().enumerate() {
        tick()?;
        let mut status = Ok(());
        let mut charge = || {
            if status.is_ok() {
                status = tick();
            }
            status.as_ref().ok().copied()
        };
        if closes(body, id, &ids, request, index, &mut contacts, &mut charge) != Some(true) {
            let extra = if ids.len() >= 2 {
                prism_rim(body, &ids, request, &mut charge)
            } else {
                None
            };
            status?;
            return Ok(extra.map(|ends| {
                let mut all = Cow::Borrowed(faces);
                if !ends.is_empty() {
                    all.to_mut().extend(ends);
                }
                all
            }));
        }
        status?;
    }
    if faces.is_empty()
        || contacts.lengths.values().flatten().any(Option::is_none)
        || contacts.tips.values().any(|&(_, left)| left != 0)
    {
        return Ok(None);
    }
    // Only the deletion consumes the additional faces. The motion
    // and the replacement list still refer to the selection.
    let mut remove = Cow::Borrowed(faces);
    if !contacts.tips.is_empty() {
        remove.to_mut().extend(contacts.tips.into_keys());
    }
    Ok(Some(remove))
}

struct RailMeeting {
    at: f64,
    ends: Option<[Point3; 2]>,
}

/// A cylindrical or spherical end can give the bevel a curved boundary and curved
/// spokes. Its two planar rails still meet on a straight line. Intersect
/// the supports in a section normal to that line. The ordinary deletion
/// must then certify the finite ends on the trimmed neighbouring faces.
fn rail_meeting(
    b: &Brep,
    id: FaceId,
    ids: &BTreeMap<FaceId, usize>,
    p: Point3,
    n: Vec3,
) -> Option<RailMeeting> {
    let f = b.face(id)?;
    let edges = f.loops().next()?.uses();
    if edges.len() != 4 {
        return None;
    }
    let mut rails = [None; 4];
    let mut curved = false;
    let mut generator = None;
    for (i, (rail, u)) in rails.iter_mut().zip(edges).enumerate() {
        let edge = u.edge();
        let other = edge.fins().find(|a| a.face != id)?.face;
        if edge.fins().len() != 2 || ids.contains_key(&other) {
            return None;
        }
        let face = b.face(other)?;
        match face.surface() {
            Surface::Plane(_) if straight(edge) => *rail = outward_plane(face),
            Surface::Sphere(_) => curved = true,
            Surface::Cylinder(c) => {
                let axis = c.frame().z().as_vec();
                if straight(edge) && axis.dot(n).abs() <= 128. * f64::EPSILON {
                    generator = Some((face, edge.start().point(), i));
                }
                curved = true;
            }
            _ => return None,
        }
    }
    if !curved {
        return None;
    }
    if let Some((wall, q, i)) = generator {
        rails.rotate_left(i);
        let [None, Some(a), Some(opposite), Some(b)] = rails else {
            return None;
        };
        return axial_meeting(wall, q, n, opposite, [a, b]);
    }
    let [a, b, c, d] = rails;
    let ((x, u), (y, v)) = match (a, b, c, d) {
        (Some(a), _, Some(c), _) => (a, c),
        (_, Some(b), _, Some(d)) => (b, d),
        _ => return None,
    };
    let at = planar_meeting(p, n, (x, u), (y, v))?;
    Some(RailMeeting { at, ends: None })
}

fn planar_meeting(
    p: Point3,
    n: Vec3,
    (x, u): (Point3, Vec3),
    (y, v): (Point3, Vec3),
) -> Option<f64> {
    let along = u.cross(v);
    let vv = along.dot(along);
    let eps = 128. * f64::EPSILON;
    if vv <= eps || along.dot(n).abs() > eps * vv.sqrt() {
        return None;
    }
    // The moving plane must separate the two supports as a bevel.
    let alpha = n.cross(v).dot(along) / vv;
    let beta = u.cross(n).dot(along) / vv;
    if alpha <= eps || beta <= eps {
        return None;
    }
    Some(alpha * (x - p).dot(u) + beta * (y - p).dot(v))
}

/// For a chain of planar bevels the two rails of each face stay on
/// fixed supports. A transverse end can itself be moving. At contact
/// its two vertices must reach one point on every stationary plane
/// incident at either vertex, including the next bevel's far wall.
fn joined(
    body: &Brep,
    id: FaceId,
    ids: &BTreeMap<FaceId, usize>,
    request: Request<'_>,
    [a, r, b, s]: [scx_brep::Use<'_>; 4],
    contacts: &mut Contacts,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<bool> {
    let f = body.face(id)?;
    let (p, n) = outward_plane(f)?;
    let d = distance(request, *ids.get(&id)?, p, n)?;
    let zone = body.resolution().zone().mm();
    let other = |u: scx_brep::Use<'_>| {
        let e = u.edge();
        if e.fins().len() != 2 || !straight(e) {
            return None;
        }
        e.fins().find(|fin| fin.face != id).map(|fin| fin.face)
    };
    let fixed = |u| {
        let k = other(u)?;
        if ids.contains_key(&k) {
            return None;
        }
        outward_plane(body.face(k)?)
    };
    let (x, u) = fixed(r)?;
    let (y, v) = fixed(s)?;
    let at = planar_meeting(p, n, (x, u), (y, v))?;
    if !at.is_finite() || at * d <= 0. || at.abs() <= zone {
        return None;
    }
    let time = at / d;
    if !time.is_finite() || time <= 0. {
        return None;
    }
    let along = u.cross(v);
    let mut meet = |end: scx_brep::Use<'_>| {
        let fid = other(end)?;
        let (z, w) = outward_plane(body.face(fid)?)?;
        let shift = if let Some(&j) = ids.get(&fid) {
            distance(request, j, z, w)? * time
        } else {
            0.
        };
        let base = end.start().point();
        let det = along.dot(w);
        if det.abs() <= 128. * f64::EPSILON {
            return None;
        }
        // Intersect both stationary rails with the transverse
        // plane at the instant they meet the moving bevel.
        let q = base
            + (v.cross(w) * (x - base).dot(u)
                + w.cross(u) * (y - base).dot(v)
                + along * ((z - base).dot(w) + shift))
                / det;
        let gap = (q - p).dot(n) - at;
        if !gap.is_finite() || gap.abs() > zone {
            return None;
        }
        // Both finite ends must reach their requested plane at the
        // predicted meeting time. A residual tilt can matter on a
        // long ridge even when the travel at the origin is exact.
        if let Request::Supports(with) = request {
            let (_, Surface::Plane(target)) = with.get(*ids.get(&id)?)? else {
                return None;
            };
            let m = target.frame().z().as_vec();
            let left = (q - target.frame().origin()).dot(m) / m.dot(n);
            let gap = (1. - time) * (q - p).dot(n) + time * left;
            if !gap.is_finite() || gap.abs() > zone {
                return None;
            }
        }
        // A triangular end vanishes only if its third vertex
        // is the stationary apex, or both moving sides reach the
        // same point at the same time. Account for each side once.
        let mut across = None;
        let mut tip = false;
        if !ids.contains_key(&fid) {
            let face = body.face(fid)?;
            if face.loops().len() == 1 && face.loops().next()?.uses().len() == 3 {
                let mut remaining = 0usize;
                let mut collapse = true;
                for u in face.uses() {
                    tick()?;
                    let edge = u.edge();
                    if !straight(edge) || edge.fins().len() != 2 {
                        return None;
                    }
                    let neighbor = edge.fins().find(|f| f.face != fid)?.face;
                    if ids.contains_key(&neighbor) {
                        remaining += 1;
                        if neighbor != id {
                            let (o, m) = outward_plane(body.face(neighbor)?)?;
                            let travel = distance(request, *ids.get(&neighbor)?, o, m)?;
                            let gap = (q - o).dot(m) - travel * time;
                            if !gap.is_finite() || gap.abs() > zone {
                                return None;
                            }
                            across = Some(neighbor);
                        }
                    }
                }
                if remaining == 1 {
                    let apex = face
                        .uses()
                        .map(scx_brep::Use::start)
                        .find(|v| v.id() != end.start().id() && v.id() != end.end().id())?;
                    collapse = (apex.point() - q).length() <= zone;
                }
                if collapse {
                    let (prior, left) = contacts.tips.entry(fid).or_insert((q, remaining));
                    if remaining == 0 || remaining > 2 || *left == 0 || (*prior - q).length() > zone
                    {
                        return None;
                    }
                    *left -= 1;
                    tip = true;
                }
            }
        }
        // Fixed supports must specify one corner even when the
        // neighbouring bevel is removed at the same time.
        let mut pinned = false;
        for vertex in [end.start(), end.end()] {
            let from = vertex.point();
            let mut independent = false;
            if time > 1. && (q - from).length() * (1. - 1. / time) > zone {
                return None;
            }
            for e in vertex.edges() {
                tick()?;
                if e.fins().len() != 2 || !straight(e) {
                    return None;
                }
                let mut fixed = true;
                for fin in e.fins() {
                    if ids.contains_key(&fin.face) {
                        if fin.face != id && fin.face != fid && Some(fin.face) != across {
                            return None;
                        }
                        fixed = false;
                    } else {
                        let (o, m) = outward_plane(body.face(fin.face)?)?;
                        let gap = (q - o).dot(m);
                        if !gap.is_finite() || gap.abs() > zone {
                            return None;
                        }
                        pinned |= along.dot(m).abs() > 128. * f64::EPSILON;
                        independent |= n.cross(w).dot(m).abs() > 128. * f64::EPSILON;
                    }
                }
                if fixed && (!tip || !e.fins().any(|f| f.face == fid)) {
                    contacts.spoke(e, vertex, q, ids, zone, tick)?;
                }
            }
            if !independent {
                return None;
            }
        }
        pinned.then_some(q)
    };
    let ridge = meet(b)? - meet(a)?;
    Some([r, s].into_iter().zip([ridge, -ridge]).all(|(edge, dir)| {
        let rail = edge.end().point() - edge.start().point();
        rail.dot(dir) > zone * rail.length()
    }))
}

/// A bevel running along the generator of a cylinder meets a plane
/// parallel to its axis. In a normal section the sharp corner is one
/// of two line-circle intersections. Keep the branch of the original
/// rail and require the moving normal between both support normals
/// throughout the sweep. The transverse caps stay fixed.
fn axial_meeting(
    wall: scx_brep::Face<'_>,
    q: Point3,
    n: Vec3,
    (x, u): (Point3, Vec3),
    ends: [(Point3, Vec3); 2],
) -> Option<RailMeeting> {
    use scx_brep::FaceSide;
    let Surface::Cylinder(c) = wall.surface() else {
        return None;
    };
    let axis = c.frame().z().as_vec();
    let origin = c.frame().origin();
    let eps = 128. * f64::EPSILON;
    if u.dot(axis).abs() > eps || ends.iter().any(|&(_, e)| e.cross(axis).length() > eps) {
        return None;
    }
    let solid = |side| wall.shell(side).region().is_solid();
    let sign = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => 1.,
        (true, false) => -1.,
        _ => return None,
    };
    let t = axis.cross(u);
    let at = (x - origin).dot(u);
    let r = c.radius().mm();
    let d = (r - at.abs()) * (r + at.abs());
    if d <= eps * r * r {
        return None;
    }
    let from = q - origin;
    let y = from.dot(t);
    if y.abs() <= eps * r {
        return None;
    }
    let to = u * at + t * d.sqrt().copysign(y);
    let between = |v: Vec3| {
        let v = v * (sign * c.sense().sign() / r);
        let direction = u.cross(v);
        u.cross(n).dot(direction) > eps && n.cross(v).dot(direction) > eps
    };
    if !between(from - axis * from.dot(axis)) || !between(to) {
        return None;
    }
    let foot = origin + to;
    let ends = ends.map(|(p, w)| foot + axis * ((p - foot).dot(w) / axis.dot(w)));
    Some(RailMeeting {
        at: (to - from).dot(n),
        ends: Some(ends),
    })
}

/// A clipped cut has more than two rails and two ends. Look for
/// a unique cap shared by all cuts before scanning the stock.
fn common_cap(
    body: &Brep,
    ids: &BTreeMap<FaceId, usize>,
    request: Request<'_>,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<FaceId> {
    let zone = body.resolution().zone().mm();
    let mut clipped = false;
    let mut counts = BTreeMap::new();
    for (&id, &index) in ids {
        tick()?;
        let f = body.face(id)?;
        let (p, n) = outward_plane(f)?;
        let d = distance(request, index, p, n)?;
        if !d.is_finite() || d <= zone || f.loops().len() != 1 {
            return None;
        }
        clipped |= f.loops().next()?.uses().len() > 4;
        for u in f.uses() {
            tick()?;
            let k = u.edge().fins().find(|fin| fin.face != id)?.face;
            if !ids.contains_key(&k) {
                *counts.entry(k).or_insert(0usize) += 1;
            }
        }
    }
    if !clipped {
        return None;
    }
    // Find a single shared support before pairing each sloping face
    // with an upright. A long clipped outline need not try every pair.
    let mut caps = counts
        .into_iter()
        .filter(|&(_, count)| count == ids.len())
        .map(|(id, _)| id);
    let first = caps.next()?;
    let Some(second) = caps.next() else {
        return Some(first);
    };
    // Two cuts may also share the unpicked wall between them.
    // A cap must have an opposite base and every cut must rise
    // towards it. Decline if more than one direction is possible.
    let eps = 128. * f64::EPSILON;
    let mut lid = None;
    'candidate: for id in [first, second].into_iter().chain(caps) {
        let Some((top, up)) = outward_plane(body.face(id)?) else {
            continue;
        };
        for &cut in ids.keys() {
            tick()?;
            if outward_plane(body.face(cut)?)?.1.dot(up) <= eps {
                continue 'candidate;
            }
        }
        for f in body.faces() {
            tick()?;
            if let Some((p, n)) = outward_plane(f)
                && (n + up).length() <= eps
                && (top - p).dot(up) > zone
            {
                if lid.replace(id).is_some() {
                    return None;
                }
                break;
            }
        }
    }
    lid
}

/// Bound roundoff on both rails of the bevel. For a replacement,
/// evaluate its actual plane, including any residual tilt.
fn reached_ridge(
    request: Request<'_>,
    index: usize,
    (p, n): (Point3, Vec3),
    d: f64,
    at: f64,
    (top, up): (Point3, Vec3),
    wall: Vec3,
    ends: &[Point3; 2],
    zone: f64,
    time: &mut Option<f64>,
) -> Option<()> {
    let eps = 128. * f64::EPSILON;
    // Compare both ends of the full restored ridge, including
    // the part beyond the short edge left after trimming.
    let (q, m, shift) = match request {
        Request::Supports(with) => {
            let (_, Surface::Plane(plane)) = with.get(index)? else {
                return None;
            };
            let z = plane.frame().z().as_vec();
            (plane.frame().origin(), z * z.dot(n).signum(), 0.)
        }
        Request::Motion(_) => (p, n, d),
    };
    let rate = m.dot(up).min(m.dot(wall));
    if rate <= eps {
        return None;
    }
    let scale = top.max_dimension() + p.max_dimension() + at;
    let noise = (eps * scale).min(zone * rate / 128.);
    for &end in ends {
        let gap = ((end - q) + up * (top - end).dot(up)).dot(m) - shift;
        if !gap.is_finite() || gap > noise {
            return None;
        }
    }
    // The end panels can vanish as a group only at a
    // common time on the requested path.
    let t = at / d;
    if !t.is_finite() || t <= 0. || time.is_some_and(|first| (t - first).abs() * d > noise) {
        return None;
    }
    time.get_or_insert(t);
    Some(())
}

/// A broad bevel can cross a gap before reaching contact. Its five
/// or more sides need not meet pairwise. Check for a single convex
/// prism under the cut. Its opposite cap and all its original walls
/// must still be present. Each destination half-space must contain
/// that entire prism by a positive combination of two fixed supports.
fn prism_rim(
    body: &Brep,
    ids: &BTreeMap<FaceId, usize>,
    request: Request<'_>,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<Vec<FaceId>> {
    use std::collections::BTreeSet;
    if body.shells().len() != 2
        || body.regions().len() != 2
        || body.regions().filter(|r| r.is_solid()).count() != 1
    {
        return None;
    }
    let zone = body.resolution().zone().mm();
    let eps = 128. * f64::EPSILON;
    let lid = common_cap(body, ids, request, tick)?;
    let (top, up) = outward_plane(body.face(lid)?)?;
    let mut base = None;
    for f in body.faces() {
        tick()?;
        let Some((p, n)) = outward_plane(f) else {
            continue;
        };
        if f.id() != lid
            && (n + up).length() <= eps
            && (top - p).dot(up) > zone
            && base.replace(f).is_some()
        {
            return None;
        }
    }
    let base = base?;
    // Only the outside loops of the two caps bound the prism.
    // Isolate interior features at complete inner loops. No face
    // of one of those features may also touch the edited rim.
    let mut rims = BTreeSet::new();
    let mut exterior = BTreeSet::from([lid, base.id()]);
    for f in [body.face(lid)?, base] {
        let mut outside = false;
        for lp in f.loops() {
            tick()?;
            let outer = f.loops().len() == 1 || lp.record().is_outer(f.surface())?;
            if outer && outside {
                return None;
            }
            outside |= outer;
            for u in lp.uses() {
                tick()?;
                if outer {
                    exterior.insert(u.edge().fins().find(|fin| fin.face != f.id())?.face);
                } else {
                    rims.insert(u.edge().id());
                }
            }
        }
        if !outside {
            return None;
        }
    }

    let mut boundary = BTreeMap::new();
    for u in base.uses() {
        tick()?;
        if rims.contains(&u.edge().id()) {
            continue;
        }
        let k = u.edge().fins().find(|fin| fin.face != base.id())?.face;
        if ids.contains_key(&k)
            || body.face(k)?.loops().len() != 1
            || boundary
                .insert(k, [u.start().point(), u.end().point()])
                .is_some()
            || outward_plane(body.face(k)?)?.1.dot(up).abs() > eps
        {
            return None;
        }
    }
    let mut crosses_corner = false;
    let mut bridges = BTreeSet::new();
    let mut walls = BTreeSet::new();
    let mut spans = BTreeMap::new();
    let mut time: Option<f64> = None;
    for (&id, &index) in ids {
        tick()?;
        if !exterior.contains(&id) {
            return None;
        }
        let f = body.face(id)?;
        let (p, n) = outward_plane(f)?;
        let d = distance(request, index, p, n)?;
        let mut at_lid = None;
        let mut side = None;
        let mut neighbours = Vec::new();
        for u in f.uses() {
            tick()?;
            let k = u.edge().fins().find(|fin| fin.face != id)?.face;
            neighbours.push(k);
            if k == lid {
                if at_lid.replace(neighbours.len() - 1).is_some() {
                    return None;
                }
            } else if let Some(ends) = boundary.get(&k) {
                let wall = outward_plane(body.face(k)?)?;
                let Some(at) = planar_meeting(p, n, (top, up), wall) else {
                    continue;
                };
                if side.replace(k).is_some() || !walls.insert(k) || !at.is_finite() || at <= zone {
                    return None;
                }
                reached_ridge(
                    request,
                    index,
                    (p, n),
                    d,
                    at,
                    (top, up),
                    wall.1,
                    ends,
                    zone,
                    &mut time,
                )?;
            }
        }
        let side = side?;
        neighbours.rotate_left(at_lid?);
        let [_, left, interior @ .., right] = neighbours.as_slice() else {
            return None;
        };
        if !interior.contains(&side) || !interior.iter().all(|k| boundary.contains_key(k)) {
            return None;
        }
        // A wide cut may reach a more distant wall. That case
        // requires the full convexity proof below, with no end panels.
        for &k in [left, right] {
            if let Some(ends) = boundary.get(&k) {
                if k == side {
                    return None;
                }
                crosses_corner |= !boundary.get(&side)?.iter().any(|e| ends.contains(e));
            }
        }
        spans.insert(id, side);
    }
    for f in body.faces() {
        tick()?;
        let id = f.id();
        if !exterior.contains(&id)
            || id == lid
            || id == base.id()
            || ids.contains_key(&id)
            || boundary.contains_key(&id)
        {
            continue;
        }
        if crosses_corner {
            return None;
        }
        // A short end panel can separate two cuts. The cap and one
        // stationary upright bound its opposite edges. Both cuts
        // must pass the corner at their common transverse plane.
        let (o, z) = outward_plane(f)?;
        if z.dot(up).abs() > eps
            || f.loops().len() != 1
            || !matches!(f.loops().next()?.uses().len(), 3 | 4)
        {
            return None;
        }
        let mut sides = Vec::with_capacity(4);
        for u in f.uses() {
            tick()?;
            sides.push(u.edge().fins().find(|fin| fin.face != id)?.face);
        }
        let i = sides.iter().position(|&s| s == lid)?;
        sides.rotate_left(i);
        // A triangle terminates one bevel at the stationary
        // corner. A quadrilateral separates two bevels.
        let (w, cuts) = match *sides.as_slice() {
            [_, a, w, b] if a != b => (w, [Some(a), Some(b)]),
            [_, a, w] if ids.contains_key(&a) => (w, [Some(a), None]),
            [_, w, a] => (w, [Some(a), None]),
            _ => return None,
        };
        let wall_ends = boundary.get(&w)?;
        let (x, m) = outward_plane(body.face(w)?)?;
        let along = m.cross(z);
        let det = along.dot(up);
        if det.abs() < 1e-6 {
            return None;
        }
        let q = o + (z.cross(up) * (x - o).dot(m) + along * (top - o).dot(up)) / det;
        let mut corner = false;
        if cuts[1].is_none() && !f.uses().any(|u| (u.start().point() - q).length() <= zone) {
            return None;
        }
        for k in cuts.into_iter().flatten() {
            let (p, n) = outward_plane(body.face(k)?)?;
            let d = distance(request, *ids.get(&k)?, p, n)?;
            let h = (q - p).dot(n);
            if !h.is_finite()
                || h <= zone
                || h - d > (eps * ((q - Point3::ORIGIN).length() + h)).min(zone / 128.)
            {
                return None;
            }
            let side = spans.get(&k)?;
            let (v, t) = outward_plane(body.face(*side)?)?;
            // The intersection on the transverse plane must be
            // the actual shared corner, not an extension of either
            // wall beyond the finite prism.
            if *side != w && t.cross(m).length() > 1e-6 && (q - v).dot(t).abs() <= zone {
                let ends = boundary.get(side)?;
                corner |= wall_ends.iter().any(|&end| {
                    ends.contains(&end) && ((q - end) - up * (top - end).dot(up)).length() <= zone
                });
            }
        }
        if !corner {
            return None;
        }
        bridges.insert(id);
    }
    // Every re-entrant turn must belong to a proven end panel.
    // In particular, the base contour and the stationary uprights
    // must all turn outwards.
    for e in body.edges() {
        tick()?;
        if e.fins().len() != 2 {
            return None;
        }
        let count = e.fins().filter(|fin| exterior.contains(&fin.face)).count();
        if rims.contains(&e.id()) {
            if count != 1 {
                return None;
            }
            continue;
        }
        if count == 0 {
            continue;
        }
        if count != 2 || !straight(e) {
            return None;
        }
        if !e.fins().any(|fin| bridges.contains(&fin.face))
            && !matches!(
                scx_bodyq::convex_mid(body, e.id(), scx_num::math::EFF_ZERO_RAD),
                Ok(scx_bodyq::Convexity::Convex)
            )
        {
            return None;
        }
    }
    Some(bridges.into_iter().collect())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
fn beveled_post(h: f64, cx: &mut Cx<'_>) -> (Brep, FaceId, Point3, Vec3, Point3) {
    use scx_num::{frame::Frame, units::Length};
    let frame = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let slab = scx_make::block(
        &frame(-11., -11.5, -h - 2.),
        [mm(22.), mm(23.), mm(2. * h + 4.)],
        cx,
    )
    .unwrap()
    .body;
    let post = scx_make::cylinder(&frame(-1., 1., -h), mm(11.), mm(2. * h), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&slab, &post, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let q = v.point();
                (q.y - 11.5).abs() < 1e-8 && q.x < -1.
            })
        })
        .unwrap();
    let corner = edge.start().point();
    let ask = scx_blend::BlendAsk {
        edges: vec![edge.id()],
        size: scx_blend::Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
        section: scx_surface::blend::Section::Chord,
    };
    let b = scx_blend::blend(&stock, &[ask], cx).unwrap().done.body;
    let (id, p, n) = b
        .faces()
        .find_map(|f| {
            let (p, n) = outward_plane(f)?;
            (n.x.abs() > 0.1 && n.y.abs() > 0.1).then_some((f.id(), p, n))
        })
        .unwrap();
    let q = Point3::new(corner.x, corner.y, p.z);
    (b, id, p, n, q)
}

#[test]
#[allow(clippy::unwrap_used)]
fn translated_bevel_closes_at_the_same_station() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{frame::Frame, math::Affine, units::Length};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, id, p, n, q) = beveled_post(8.5, cx);
    let travel = (q - p).dot(n);
    for shift in [Vec3::Y * 100., Vec3::X * 1000., Vec3::Y * 1000.] {
        let mut draft = b.edit();
        draft.transform(&Affine::translation(shift), &doc).unwrap();
        let moved = draft.finish(&doc).unwrap().0;
        for (past, expected) in [(-1e-8, false), (0., true), (1e-8, true)] {
            let frame = Frame::new(q + shift + n * past, n, Vec3::Z).unwrap();
            let with = [(id, Surface::Plane(scx_surface::Plane::new(frame)))];
            for ask in [
                Request::Supports(&with),
                Request::Motion(Motion::Offset(Length::from_mm(travel + past))),
            ] {
                let remove = all(&moved, &[id], ask, cx, &mut Budget::unlimited())
                    .unwrap()
                    .is_some();
                assert_eq!(remove, expected, "{shift:?} {past}");
            }
        }
    }
}

#[test]
#[allow(clippy::unwrap_used)]
fn a_tilted_target_must_clear_both_caps_of_a_cylinder() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::frame::Frame;
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, id, _, n, q) = beveled_post(1e9, cx);
    for sign in [-1., 1.] {
        for (tilt, past, expected) in [
            (0., 0., true),
            // The endpoint miss fits within the normal zone. Near
            // tangency that is not a bound on remaining rail length.
            (-9e-16, 0., false),
            (9e-16, 0., false),
            (9e-16, 2e-6, true),
            (-1.3e-14, 0., false),
            (1.3e-14, 0., false),
            (1.3e-14, 2e-5, true),
        ] {
            let frame = Frame::new(q + n * past, (n + Vec3::Z * tilt) * sign, Vec3::Z).unwrap();
            let with = [(id, Surface::Plane(scx_surface::Plane::new(frame)))];
            let remove = all(
                &b,
                &[id],
                Request::Supports(&with),
                cx,
                &mut Budget::unlimited(),
            )
            .unwrap()
            .is_some();
            assert_eq!(remove, expected, "{sign} {tilt} {past}");
        }
    }
}
