// Written for solidcorex. Apache-2.0.
//! Identify complete loss of a planar patch under parallel motion.
//! Each vertex follows its incident stationary line. Two consecutive
//! vertices meet when the length along their common edge reaches zero.
//! Only a whole patch reducing to a single ridge or apex is removed.
//! A corner lost from a larger surviving polygon is a different event.

use std::collections::{BTreeMap, BTreeSet};

use super::{Brep, Cx, FaceId, Motion, OffsetError, Request, Surface, Vec3};
use crate::thin::outward_plane;
use scx_brep::op::{Closure, Mm, UsedUp};
use scx_brep::{Edge, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::expansion::Expansion;
use scx_num::interval::Ivl;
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

/// How far `p` lies past the plane through `q`, times the length of
/// its normal `m`. The stored coordinates are subtracted and multiplied
/// exactly and rounded once. The origin of a plane can lie far out along
/// it, where a rounded difference loses the whole height of a bevel.
fn over(p: Point3, (q, m): (Point3, Vec3)) -> f64 {
    let term = |a: f64, b: f64, c: f64| Expansion::difference(a, b).mul(&Expansion::of(c));
    let d = p - q;
    if ![d, m].iter().all(|v| v.dot(*v).is_finite()) {
        return f64::NAN;
    }
    term(p.x, q.x, m.x)
        .add(&term(p.y, q.y, m.y))
        .add(&term(p.z, q.z, m.z))
        .quotient(&Expansion::of(1.))
}

/// [`outward_plane`] with its origin moved to the foot of one of the
/// face's own corners, so that plain arithmetic on it rounds no more
/// than the coordinates of the body do.
fn local_plane(face: scx_brep::Face<'_>) -> Option<(Point3, Vec3)> {
    let (p, n) = outward_plane(face)?;
    let q = face.uses().next()?.start().point();
    let foot = q - n * over(q, (p, n));
    foot.to_vec().dot(n).is_finite().then_some((foot, n))
}

/// The point of the line through `o` along the unit `axis` beside `q`,
/// however far out along the line `o` lies.
fn beside(o: Point3, axis: Vec3, q: Point3) -> Point3 {
    let s = over(q, (o, axis));
    let at = |o: f64, a: f64| {
        Expansion::of(o)
            .add(&Expansion::of(a).mul(&Expansion::of(s)))
            .quotient(&Expansion::of(1.))
    };
    if !s.is_finite() {
        return o;
    }
    Point3::new(at(o.x, axis.x), at(o.y, axis.y), at(o.z, axis.z))
}

/// `a . b` of stored numbers, enclosed to a double.
fn along(a: Vec3, b: Vec3) -> Ivl {
    super::rim::height((Point3::ORIGIN, b), Point3::ORIGIN, a)
}

/// `a . (b x c)` of stored numbers, enclosed to a double. Over a long ridge the
/// rounding of a plain product is itself a tilt that counts.
fn triple(a: Vec3, b: Vec3, c: Vec3) -> Ivl {
    let x = Expansion::of;
    let minor = |p: f64, q: f64, r: f64, s: f64| x(p).mul(&x(s)).sub(&x(q).mul(&x(r)));
    x(a.x)
        .mul(&minor(b.y, b.z, c.y, c.z))
        .add(&x(a.y).mul(&minor(b.z, b.x, c.z, c.x)))
        .add(&x(a.z).mul(&minor(b.x, b.y, c.x, c.y)))
        .enclosure()
}

pub(super) fn distance(request: Request<'_>, index: usize, p: Point3, n: Vec3) -> Option<f64> {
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
                .then(|| -over(p, (q.frame().origin(), m)) / m.dot(n))
        }
        Request::Motion(_) => None,
    }
}

/// Where a patch closes: the middle of the edge or the vertex, the faces that meet there, and
/// how far the patch had gone.
struct Place {
    at: Point3,
    met: Vec<FaceId>,
    after: f64,
}

impl Place {
    /// The loss of `face`, itself asked to go `asked` along its outward normal, or not at all.
    fn of(self, face: FaceId, asked: Option<f64>) -> (UsedUp, f64) {
        let used = UsedUp {
            face,
            at: [self.at.x, self.at.y, self.at.z].map(Mm::new),
            met: self.met,
            asked: asked.map(Mm::new),
        };
        (used, asked.map_or(self.after, |d| self.after.min(d.abs())))
    }
}

/// What a ring of spokes that is followed to its end comes to.
enum Ring {
    Closes(Place),
    Stays,
}

/// A triangular end panel between two bevels, or between one and the old corner.
struct Tip {
    at: Point3,
    /// Its incident moving faces still to see.
    left: usize,
    /// The stationary faces through the point.
    met: BTreeSet<FaceId>,
    /// How far the last of its bevels had gone.
    after: f64,
}

#[derive(Default)]
struct Contacts {
    tips: BTreeMap<FaceId, Tip>,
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
) -> Option<(UsedUp, f64)> {
    let f = b.face(id)?;
    let (o, n) = outward_plane(f)?;
    let asked = super::rim::target(request, index, id, o, n)?;
    let travel = asked.travel(f, o, n, tick)?;
    // The least the plane surely travels, and which way.
    let (least, way) = if travel.lo > 0. {
        (travel.lo, 1.)
    } else {
        (-travel.hi, -1.)
    };
    let zone = b.resolution().zone().mm();
    if !least.is_finite() || least <= zone || f.loops().len() != 1 {
        return None;
    }
    let (p, n) = local_plane(f)?;
    let d = distance(request, index, p, n)?;
    if !d.is_finite() || d * way <= 0. {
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
    let went = Some(least * way);
    if let Some((m, met)) = rail_meeting(b, id, ids, p, n) {
        let at = m.on.dot(n);
        // The middle of its corners, carried to where the rails meet: the edge between the
        // two is found from there.
        let mut middle = Vec3::ZERO;
        for u in f.uses() {
            middle += u.start().point().to_vec();
        }
        #[allow(clippy::cast_precision_loss)]
        let middle = middle / f.uses().count() as f64 + n * at;
        let place = Place {
            at: middle.to_point(),
            met: met.to_vec(),
            after: at.abs(),
        };
        return m
            .reached(&asked, p, n, way, zone)
            .then(|| place.of(id, went));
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
                && let Some(ring) = isolated(b, f, ids, n, d, target, contacts, tick)
            {
                return match ring {
                    Ring::Closes(place) => Some(place.of(id, went)),
                    Ring::Stays => None,
                };
            }
            uses.rotate_left(i);
            let one;
            let ids = if ids.is_empty() {
                one = BTreeMap::from([(id, index)]);
                &one
            } else {
                ids
            };
            return Some(joined(b, id, ids, request, uses, contacts, tick)?.of(id, went));
        }
    }
    match isolated(b, f, ids, n, d, target, contacts, tick)? {
        Ring::Closes(place) => Some(place.of(id, went)),
        Ring::Stays => None,
    }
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
) -> Option<Ring> {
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
        ring.push((v.point(), r / speed, other, v, spoke));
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
                return Some(Ring::Stays);
            }
            over(at, (plane.frame().origin(), m)) / rate
        } else {
            first - d.abs()
        };
        if !short.is_finite() || (short > 0. && v.length() * short > zone) {
            return Some(Ring::Stays);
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
        for &(p, velocity, _, vertex, edge) in &ring {
            if contacts
                .spoke(edge, vertex, p + velocity * first, ids, zone, tick)
                .is_none()
            {
                return Some(Ring::Stays);
            }
        }
    }
    let [Some(one), two] = ends else { return None };
    let (at, met) = if let Some(two) = two {
        // Along a ridge the two faces meet whose edges run from one end of it to the other.
        let end =
            |&(q, v, ..): &(Point3, Vec3, FaceId, _, _)| (q + v * first - one).length() <= zone;
        let met = ring
            .iter()
            .zip(ring.iter().cycle().skip(1))
            .filter(|(a, b)| end(a) != end(b))
            .map(|(a, _)| a.2)
            .collect();
        (one + (two - one) * 0.5, met)
    } else {
        (one, ring.iter().map(|r| r.2).collect())
    };
    Some(Ring::Closes(Place {
        at,
        met,
        after: first,
    }))
}

/// The selected patches that close and the ones that keep moving.
type OffsetGroups = (Vec<FaceId>, Vec<FaceId>);

/// The planes of a uniform offset that close, each on its own, apart from those that go on. A
/// patch that closes shares no vertex with another selected one: the faces it closes between stand
/// still beside it. Leave a coupled junction to the simultaneous edit. Those that go on may meet
/// one another, as they move together afterwards. The closing subset is checked together again
/// for any shared spokes.
pub(super) fn separate(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<OffsetGroups>, OffsetError> {
    if faces.len() < 2 || !matches!(request, Request::Motion(Motion::Offset(_))) {
        return Ok(None);
    }
    // How many of the selected faces have a corner at each vertex.
    let mut met = BTreeMap::new();
    for &id in faces {
        let Some(face) = body.face(id) else {
            return Ok(None);
        };
        if !matches!(face.surface(), Surface::Plane(_)) {
            return Ok(None);
        }
        let mut own = BTreeSet::new();
        for u in face.uses() {
            super::tick(cx, budget)?;
            own.insert(u.start().id());
        }
        for v in own {
            *met.entry(v).or_insert(0_usize) += 1;
        }
    }
    let mut gone = Vec::new();
    let mut keep = Vec::new();
    for &id in faces {
        let Some(closed) = all(body, &[id], request, cx, budget)? else {
            keep.push(id);
            continue;
        };
        if closed.len() != 1 || closed.iter().any(|event| event.faces.len() != 1) {
            return Ok(None);
        }
        let coupled = |face: scx_brep::Face<'_>| {
            let mut corners = face.uses();
            corners.any(|u| met.get(&u.start().id()).is_none_or(|&n| n > 1))
        };
        if body.face(id).is_none_or(coupled) {
            return Ok(None);
        }
        gone.push(id);
    }
    Ok((!gone.is_empty() && !keep.is_empty()).then_some((gone, keep)))
}

/// Whether the planes `faces`, all offset by `d`, keep every edge at them. Asked only where two of
/// them share a vertex: the simultaneous edit does not see a face that closes between a standing
/// and a moving one, and can build it turned round (research 88, PF9952). Each corner goes to the meet of its
/// three planes; an edge is kept while it runs the way it did. `false` too where a corner is not
/// of three planes.
pub(super) fn holds(
    body: &Brep,
    faces: &[FaceId],
    d: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    let mut corners = BTreeSet::new();
    let mut coupled = false;
    for &id in faces {
        let mut own = BTreeSet::new();
        for u in body.face(id).into_iter().flat_map(scx_brep::Face::uses) {
            super::tick(cx, budget)?;
            // A whole ring has no corner: its edge starts where it ends.
            if u.edge().start().id() != u.edge().end().id() {
                own.insert(u.start().id());
            }
        }
        for v in own {
            coupled |= !corners.insert(v);
        }
    }
    if !coupled {
        return Ok(true);
    }
    let zone = body.resolution().zone().mm();
    // How far the corner goes. Its planes all pass through it, so no origin is needed.
    let shift = |v: scx_brep::Vertex<'_>| {
        let met: BTreeSet<_> = v.edges().flat_map(|e| e.fins().map(|f| f.face)).collect();
        if faces.iter().all(|f| !met.contains(f)) {
            return Some(Vec3::ZERO);
        }
        let mut planes = Vec::with_capacity(3);
        for f in met {
            let (_, n) = outward_plane(body.face(f)?)?;
            planes.push((n, if faces.contains(&f) { d } else { 0. }));
        }
        let [(a, x), (b, y), (c, z)] = planes[..] else {
            return None;
        };
        let det = a.dot(b.cross(c));
        let by = (b.cross(c) * x + c.cross(a) * y + a.cross(b) * z) / det;
        by.dot(by).is_finite().then_some(by)
    };
    for &v in &corners {
        for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
            super::tick(cx, budget)?;
            let (a, b) = (e.start(), e.end());
            let (Some(p), Some(q)) = (shift(a), shift(b)) else {
                return Ok(false);
            };
            let old = b.point() - a.point();
            if !straight(e) || (old + q - p).dot(old) <= zone * old.length() {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Face IDs and replacement supports are in the same order. Index
/// neighbours once, even when the selection contains many separate
/// patches. A resource limit must propagate through a geometric miss.
/// The events the patches close in, with the end panels between them that
/// go too, though nothing was asked of those. `None` where a patch stays.
pub(super) fn all(
    body: &Brep,
    faces: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Vec<Closure>>, OffsetError> {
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
    let zone = body.resolution().zone().mm();
    let mut contacts = Contacts::default();
    let mut gone = Vec::with_capacity(faces.len());
    for (index, &id) in faces.iter().enumerate() {
        tick()?;
        let mut status = Ok(());
        let mut charge = || {
            if status.is_ok() {
                status = tick();
            }
            status.as_ref().ok().copied()
        };
        let closed = closes(body, id, &ids, request, index, &mut contacts, &mut charge);
        let Some(closed) = closed else {
            let rim = if ids.len() >= 2 {
                prism_rim(body, &ids, request, &mut charge)
            } else {
                None
            };
            status?;
            return Ok(rim.map(|gone| Closure::events(body, gone, zone)));
        };
        status?;
        gone.push(closed);
    }
    if faces.is_empty()
        || contacts.lengths.values().flatten().any(Option::is_none)
        || contacts.tips.values().any(|tip| tip.left != 0)
    {
        return Ok(None);
    }
    let tips: BTreeSet<_> = contacts.tips.keys().copied().collect();
    for (id, tip) in contacts.tips {
        let place = Place {
            at: tip.at,
            met: tip.met.difference(&tips).copied().collect(),
            after: tip.after,
        };
        gone.push(place.of(id, None));
    }
    Ok(Some(Closure::events(body, gone, zone)))
}

/// A face a rail of the bevel lies on, as it is stored.
#[derive(Clone, Copy, Debug)]
enum Support {
    Plane(Point3, Vec3),
    /// About the axis through the point, of this radius: below 0 for the wall of a hole, whose
    /// outward normal points to the axis.
    Round(Point3, Vec3, f64),
}

fn stored(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// `v` without its part along `axis`.
fn square_to(axis: Vec3, v: Vec3<Ivl>) -> Vec3<Ivl> {
    let axis = stored(axis);
    let along = v.dot(axis) / axis.norm_squared();
    v - axis.map(|a| a * along)
}

/// From `c` to the point `off` from `p`.
fn apart(c: Point3, p: Point3, off: Vec3) -> Vec3<Ivl> {
    let at = |e| super::rim::height((c, e), p, off);
    Vec3::new(at(Vec3::X), at(Vec3::Y), at(Vec3::Z))
}

/// From the axis through `o` square to it to the point `off` from `p`. Most of the way along
/// the axis is taken off before anything is rounded, so a far section reads as a near one.
fn radial((o, axis): (Point3, Vec3), p: Point3, off: Vec3) -> Vec3<Ivl> {
    let s = super::rim::height((o, axis), p, off).mid();
    let at = |p: f64, o: f64, off: f64, a: f64| {
        Expansion::difference(p, o)
            .add(&Expansion::of(off))
            .sub(&Expansion::of(a).mul(&Expansion::of(s)))
            .enclosure()
    };
    let near = Vec3::new(
        at(p.x, o.x, off.x, axis.x),
        at(p.y, o.y, off.y, axis.y),
        at(p.z, o.z, off.z, axis.z),
    );
    square_to(axis, near)
}

impl Support {
    /// `(g, c)`: the step `v` from the point `off` from `p` that leads onto the support has
    /// `g . v = c`, and `g . v = c - |v|^2 / 2` on a round one, where it is square to the axis.
    fn step(self, p: Point3, off: Vec3) -> (Vec3<Ivl>, Ivl) {
        match self {
            Self::Plane(x, u) => {
                let h = super::rim::height((x, u), p, off);
                (stored(u), Ivl::new(-h.hi, -h.lo))
            }
            Self::Round(o, axis, r) => {
                let out = radial((o, axis), p, off);
                let c = (Ivl::from(r).square() - out.norm_squared()) * Ivl::from(0.5);
                (out, c)
            }
        }
    }
}

/// What a bevel ends on.
#[derive(Clone, Copy, Debug)]
enum Cap {
    Plane(Point3, Vec3),
    Ball(Point3, f64),
    Rod(Point3, Vec3, f64),
}

/// One end of a bevel. No cap: a surface the line is not intersected with.
#[derive(Clone, Copy, Debug)]
struct End {
    cap: Option<Cap>,
    /// The two corners the bevel has there.
    rim: [Point3; 2],
}

impl End {
    fn new((face, rim): (scx_brep::Face<'_>, [Point3; 2])) -> Self {
        let cap = match face.surface() {
            Surface::Plane(_) => outward_plane(face).map(|(z, w)| Cap::Plane(z, w)),
            Surface::Sphere(s) => Some(Cap::Ball(s.frame().origin(), s.radius().mm())),
            Surface::Cylinder(c) => {
                let axis = c.frame().z().as_vec();
                Some(Cap::Rod(c.frame().origin(), axis, c.radius().mm()))
            }
            _ => None,
        };
        Self { cap, rim }
    }

    /// About how far along the unit `d` the line through `o` leaves the bevel, and on which
    /// side of the middle of a round cap: such a line meets it twice. The distance of lines
    /// along `d` from the axis is convex, so between the rails and the ridge none turns
    /// tangent, and the corners tell which meeting is kept. They are read from the cap's own
    /// centre along `dir`, which encloses the line's direction: from a centre moved beside a
    /// far `o` the rounding could turn both signs. Where they do not surely agree, both count.
    fn stops(&self, o: Point3, d: Vec3, dir: Vec3<Ivl>) -> Option<[(f64, f64); 2]> {
        let eps = 128. * f64::EPSILON;
        let clear = (dir.norm() * Ivl::from(eps)).hi;
        let round = |corners: [Vec3<Ivl>; 2], w: Vec3, d: Vec3, r: f64| {
            let dd = d.dot(d);
            let mid = -w.dot(d) / dd;
            let near = w + d * mid;
            let half = ((r - near.length()) * (r + near.length()) / dd).sqrt();
            let [a, b] = corners.map(|w| w.dot(dir));
            let clear = clear * r;
            let at = |side: f64| (mid + side * half, side);
            (dd > eps && half.is_finite()).then(|| {
                if a.lo > clear && b.lo > clear {
                    [at(1.); 2]
                } else if a.hi < -clear && b.hi < -clear {
                    [at(-1.); 2]
                } else {
                    [at(-1.), at(1.)]
                }
            })
        };
        let at = match self.cap? {
            Cap::Plane(z, w) => {
                let rate = d.dot(w);
                if rate.abs() <= eps {
                    return None;
                }
                [(-over(o, (z, w)) / rate, 0.); 2]
            }
            Cap::Ball(c, r) => round(self.rim.map(|q| apart(c, q, Vec3::ZERO)), o - c, d, r)?,
            Cap::Rod(c, axis, r) => {
                let flat = |v: Vec3| v - axis * v.dot(axis);
                let corners = self.rim.map(|q| radial((c, axis), q, Vec3::ZERO));
                round(corners, flat(o - beside(c, axis, o)), flat(d), r)?
            }
        };
        at.iter().all(|(t, _)| t.is_finite()).then_some(at)
    }

    /// How far on along `dir` the line really leaves by that `side`, from its point `step` from
    /// the rounded one `off` from `p`. That one is where [`End::stops`] puts the end, but in a
    /// long bevel its coordinate can be rounded by more than the whole cap is wide.
    fn rest(
        &self,
        side: f64,
        p: Point3,
        off: Vec3,
        step: Vec3<Ivl>,
        dir: Vec3<Ivl>,
    ) -> Option<Ivl> {
        let zero = Ivl::from(0.);
        let round = |w: Vec3<Ivl>, d: Vec3<Ivl>, r: f64| {
            let dd = d.norm_squared();
            let mid = zero - w.dot(d) / dd;
            let near = w + d.map(|x| x * mid);
            let room = Ivl::from(r).square() - near.norm_squared();
            (room.hi >= 0.).then(|| mid + (room / dd).sqrt() * Ivl::from(side))
        };
        let rest = match self.cap? {
            Cap::Plane(z, w) => {
                let short = super::rim::height((z, w), p, off) + step.dot(stored(w));
                (zero - short) / dir.dot(stored(w))
            }
            Cap::Ball(c, r) => round(apart(c, p, off) + step, dir, r)?,
            Cap::Rod(c, axis, r) => {
                let w = radial((c, axis), p, off) + square_to(axis, step);
                round(w, square_to(axis, dir), r)?
            }
        };
        rest.is_finite().then_some(rest)
    }
}

/// The line two rails of a bevel meet on, read at one section.
struct Section {
    /// How far it stands proud of the asked plane.
    over: Ivl,
    /// The most it may, see [`Meeting::section`].
    most: f64,
    /// From the rounded point to the line.
    step: Vec3<Ivl>,
    /// Along the line, and how fast it rises over the asked plane by that.
    dir: Vec3<Ivl>,
    slope: Ivl,
    /// On a round support, for the way the line bends round it: how fast it closes on the flat
    /// support's normal, and how far out it runs.
    bow: Option<(f64, f64, f64)>,
}

impl Section {
    /// The most the line leaves its tangent over a run of `length`. A flat support that leans
    /// from the axis by `lean` cuts the wall at `a` from the axis, which changes by
    /// `lean * length`. There the wall stands `sqrt(r^2 - a^2)` out, with the second derivative
    /// `r^2 / (r^2 - a^2)^(3/2)`, largest furthest out.
    fn bend(&self, length: f64) -> Option<f64> {
        let Some((lean, a, r)) = self.bow else {
            return Some(0.);
        };
        if lean == 0. {
            return Some(0.);
        }
        let r = Ivl::from(r.abs());
        let shift = Ivl::from(lean) * Ivl::from(length);
        let far = Ivl::from(a) + shift;
        let least = (r - far) * (r + far);
        if least.lo <= 128. * f64::EPSILON * r.hi * r.hi {
            return None;
        }
        let bend = shift.square() * r.square() / (least * least.sqrt() * Ivl::from(2.));
        bend.is_finite().then_some(bend.hi)
    }
}

/// The line two rails of a bevel meet on.
struct Meeting {
    /// A point of it from the bevel's own origin, and its direction, both rounded.
    on: Vec3,
    along: Vec3,
    /// What the line is: where these two meet. A section is square to `across`.
    supports: [Support; 2],
    across: Vec3,
    /// The faces the bevel ends on.
    ends: [End; 2],
}

impl Meeting {
    /// The way the line runs, any length. Between two flat supports it is their normals' own
    /// cross product, which on a narrow wedge `along` holds only roughly. On a round support
    /// both ends are flat, and take no side.
    fn direction(&self) -> Vec3<Ivl> {
        match self.supports {
            [Support::Plane(_, u), Support::Plane(_, v)] => stored(u).cross(stored(v)),
            _ => stored(self.along),
        }
    }

    /// The line in the section through the point `off`
    /// from `p`, a rounded point of it. The step from there onto the two stored supports is
    /// enclosed with it, so what rounding lost in finding the point is not lost here.
    ///
    /// With it, the most the line may stand proud while no more than `length` is left of either
    /// rail. The asked plane's own slope on each support gives that: its normal may differ from
    /// the old one by rounding, which on a shallow bevel can be most of the slope. `None` where
    /// it does not surely lie between the two supports as a bevel. The rails left run into the
    /// old bevel's side of the plane, `way` along the plane's normal.
    fn section(
        &self,
        target: &super::rim::Target,
        p: Point3,
        off: Vec3,
        length: f64,
        way: f64,
    ) -> Option<Section> {
        if !off.length().is_finite() {
            return None;
        }
        let [(g, a), (h, b)] = self.supports.map(|s| s.step(p, off));
        let across = stored(self.across);
        // The step is `(a h x across + b across x g) / det`.
        let (e, f) = (h.cross(across), across.cross(g));
        let det = g.dot(e);
        let (one, two) = (a / det, b / det);
        let reach = Ivl::from(one.mag()) * e.norm() + Ivl::from(two.mag()) * f.norm();
        let reach = reach.hi.max(1e-150);
        // A round support bends away by the step's own square. Where that adds less than the
        // step again, there is one within twice the length.
        let radius = match self.supports[1] {
            Support::Round(_, _, r) => Some(r),
            Support::Plane(..) => None,
        };
        let bend = if radius.is_some() {
            let most = (Ivl::from(reach).square() * Ivl::from(2.) / det).mag();
            if (Ivl::from(most) * f.norm()).hi > reach {
                return None;
            }
            Ivl::new(-most, most)
        } else {
            Ivl::from(0.)
        };
        let out = target.out();
        let by = two + bend;
        let step = one * e.dot(out) + by * f.dot(out);
        let over = target.under(p, off) + step;
        let step = e.map(|x| x * one) + f.map(|x| x * by);
        // The rails run along `f` and `e`. On a round support `e` turns with the step.
        let mut wall = h;
        let (e, outward, bent) = match radius {
            Some(r) => {
                let near = Ivl::new(-2. * reach, 2. * reach);
                let h = h.map(|x| x + near);
                wall = h;
                // Over `length` the tangent turns by this much at most, always towards the axis,
                // so the slope loses no more. It loses nothing where that turn is surely steeper
                // against the plane: `s cos + w sin >= s` for a turn up to 1 and `w` no less.
                let size = Ivl::from(out.norm().hi);
                let turn = Ivl::from(length) / Ivl::from(r.abs());
                let loss = (turn * size).hi;
                let steeper = h.dot(out) / h.norm() * Ivl::from(way);
                let bent = if turn.hi <= 1. && steeper.lo >= loss {
                    0.
                } else {
                    loss
                };
                (h.cross(across), r.signum(), bent)
            }
            None => (e, 1., 0.),
        };
        let det = g.dot(e);
        let (on_two, on_one) = (e.dot(out), f.dot(out));
        if (on_two / det).lo <= 0. || (on_one / det * Ivl::from(outward)).lo <= 0. {
            return None;
        }
        let one = Ivl::from(on_one.mig()) / f.norm();
        let two = Ivl::from(on_two.mig()) / e.norm() - Ivl::from(bent);
        let most = (Ivl::from(one.lo.min(two.lo)) * Ivl::from(length)).lo;
        let to = target.normal();
        let (dir, slope, bow) = match self.supports {
            [Support::Plane(_, u), Support::Plane(_, v)] => (g.cross(h), triple(to, u, v), None),
            [Support::Plane(_, u), Support::Round(_, axis, r)] => {
                // `wall` is square to the axis, so the line leaves the axis only by the
                // lean of the flat support, across `wall`.
                let lean = along(u, axis);
                let a = stored(axis);
                let turn = a.cross(wall);
                let rate = lean / a.dot(g.cross(wall));
                (
                    a + turn.map(|x| x * rate),
                    along(to, axis) + rate * out.dot(turn),
                    Some((lean.mag(), g.dot(wall).mag(), r)),
                )
            }
            [Support::Round(..), _] => return None,
        };
        (over.is_finite() && slope.is_finite()).then_some(Section {
            over,
            most,
            step,
            dir,
            slope,
            bow,
        })
    }

    /// Whether the asked plane reaches the line everywhere between the bevel's two ends. The
    /// bevel and the plane may each lean along it within rounding, so nothing is read once for
    /// the whole line: the plane is held against the line itself at both ends.
    ///
    /// What rounding leaves open counts against the bevel's going, all of it. What may be left
    /// of the bevel is a length: half the zone along either rail, so no more than a zone from
    /// rail to rail. A circular end can run arbitrarily fast near a tangency, so a millionth of the
    /// zone in travel bounds it as well.
    fn reached(
        &self,
        target: &super::rim::Target,
        p: Point3,
        n: Vec3,
        way: f64,
        zone: f64,
    ) -> bool {
        self.left(target, p, n, way, zone).unwrap_or(false)
    }

    fn left(
        &self,
        target: &super::rim::Target,
        p: Point3,
        n: Vec3,
        way: f64,
        zone: f64,
    ) -> Option<bool> {
        let mut found = Vec::with_capacity(4);
        let (mut lo, mut hi, mut more) = (f64::INFINITY, f64::NEG_INFINITY, 0.);
        for end in &self.ends {
            let Some(stops) = end.stops(p + self.on, self.along, self.direction()) else {
                // The end cannot be placed. A plane that stands equally far off everywhere
                // along the line needs no end.
                let at = self.section(target, p, self.on, zone * 0.5, way)?;
                if at.slope != Ivl::from(0.) {
                    return None;
                }
                found.push((self.on, at, Ivl::from(0.)));
                continue;
            };
            for (t, side) in stops {
                let q = self.on + self.along * t;
                let at = self.section(target, p, q, zone * 0.5, way)?;
                let rest = end.rest(side, p, q, at.step, at.dir)?;
                (lo, hi) = (lo.min(t), hi.max(t));
                more += rest.mag();
                found.push((q, at, rest));
            }
        }
        // Between its ends a line round a wall can stand further out than at either.
        let length = (hi - lo).max(0.) + more;
        for (q, at, rest) in found {
            // How far the bevel had to go here, and the most the plane can leave of it.
            let far = (q.dot(n) + at.dir.map(Ivl::mid).dot(n) * rest.mid()) * way;
            let over = at.over + at.slope * rest;
            let left = if way > 0. { over.hi } else { -over.lo };
            let left = left + 2. * at.bend(length)?;
            if !(far > zone && left <= at.most.min(zone * 1e-6)) {
                return Some(false);
            }
        }
        Some(true)
    }
}

/// A cylindrical or spherical end can give the bevel a curved boundary and curved
/// spokes. Its two planar rails still meet on a straight line. Intersect
/// the supports in a section normal to that line. The ordinary deletion
/// must then certify the finite ends on the trimmed neighbouring faces.
/// With the line, the two faces that meet.
fn rail_meeting(
    b: &Brep,
    id: FaceId,
    ids: &BTreeMap<FaceId, usize>,
    p: Point3,
    n: Vec3,
) -> Option<(Meeting, [FaceId; 2])> {
    let f = b.face(id)?;
    let edges = f.loops().next()?.uses();
    if edges.len() != 4 {
        return None;
    }
    let mut rails = [None; 4];
    let mut sides = [None; 4];
    let mut curved = false;
    let mut generator = None;
    for (i, ((rail, side), u)) in rails.iter_mut().zip(&mut sides).zip(edges).enumerate() {
        let edge = u.edge();
        let other = edge.fins().find(|a| a.face != id)?.face;
        if edge.fins().len() != 2 || ids.contains_key(&other) {
            return None;
        }
        let face = b.face(other)?;
        *side = Some((
            other,
            End::new((face, [u.start().point(), u.end().point()])),
        ));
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
        sides.rotate_left(i);
        let [None, Some((_, a)), Some(opposite), Some((_, b))] = rails else {
            return None;
        };
        let [round, one, across, two] = sides;
        let met = [round?.0, across?.0];
        let ends = [one?.1, two?.1];
        return Some((axial_meeting(wall, q, p, n, opposite, [a, b], ends)?, met));
    }
    let [a, b, c, d] = rails;
    let [fa, fb, fc, fd] = sides;
    let ((x, u), (y, v), met, ends) = match (a, b, c, d) {
        (Some(a), _, Some(c), _) => (a, c, [fa?, fc?], [fb?, fd?]),
        (_, Some(b), _, Some(d)) => (b, d, [fb?, fd?], [fa?, fc?]),
        _ => return None,
    };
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
    // An origin far out along a support would round away the height of the bevel.
    let (s, t) = (-over(p, (x, u)), -over(p, (y, v)));
    let on = (v.cross(along) * s + along.cross(u) * t) / vv;
    let along = along / vv.sqrt();
    let line = Meeting {
        on,
        along,
        supports: [Support::Plane(x, u), Support::Plane(y, v)],
        across: along,
        ends: ends.map(|(_, end)| end),
    };
    Some((line, met.map(|(id, _)| id)))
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
    Some(-(alpha * over(p, (x, u)) + beta * over(p, (y, v))))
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
) -> Option<Place> {
    let f = body.face(id)?;
    let (p, n) = local_plane(f)?;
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
        local_plane(body.face(k)?)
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
    let after = at.abs().min(d.abs());
    let along = u.cross(v);
    let mut meet = |end: scx_brep::Use<'_>| {
        let fid = other(end)?;
        let (z, w) = local_plane(body.face(fid)?)?;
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
            let left = over(q, (target.frame().origin(), m)) / m.dot(n);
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
                            let (o, m) = local_plane(body.face(neighbor)?)?;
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
                    let prior = contacts.tips.entry(fid).or_insert_with(|| Tip {
                        at: q,
                        left: remaining,
                        met: BTreeSet::new(),
                        after,
                    });
                    if remaining == 0
                        || remaining > 2
                        || prior.left == 0
                        || (prior.at - q).length() > zone
                    {
                        return None;
                    }
                    prior.left -= 1;
                    prior.after = prior.after.max(after);
                    tip = true;
                }
            }
        }
        // Fixed supports must specify one corner even when the
        // neighbouring bevel is removed at the same time.
        let mut pinned = false;
        let mut met = BTreeSet::new();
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
                        let (o, m) = local_plane(body.face(fin.face)?)?;
                        let gap = (q - o).dot(m);
                        if !gap.is_finite() || gap.abs() > zone {
                            return None;
                        }
                        met.insert(fin.face);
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
        if tip && let Some(tip) = contacts.tips.get_mut(&fid) {
            met.remove(&fid);
            tip.met.append(&mut met);
        }
        pinned.then_some(q)
    };
    let (far, near) = (meet(b)?, meet(a)?);
    let ridge = far - near;
    let runs = [r, s].into_iter().zip([ridge, -ridge]).all(|(edge, dir)| {
        let rail = edge.end().point() - edge.start().point();
        rail.dot(dir) > zone * rail.length()
    });
    runs.then_some(Place {
        at: near + ridge * 0.5,
        met: vec![other(r)?, other(s)?],
        after,
    })
}

/// A bevel running along the generator of a cylinder meets a plane
/// parallel to its axis. In a normal section the sharp corner is one
/// of two line-circle intersections. Keep the branch of the original
/// rail and require the moving normal between both support normals
/// throughout the sweep. The transverse caps stay fixed.
fn axial_meeting(
    wall: scx_brep::Face<'_>,
    q: Point3,
    p: Point3,
    n: Vec3,
    (x, u): (Point3, Vec3),
    square: [Vec3; 2],
    ends: [End; 2],
) -> Option<Meeting> {
    use scx_brep::FaceSide;
    let Surface::Cylinder(c) = wall.surface() else {
        return None;
    };
    let axis = c.frame().z().as_vec();
    let origin = beside(c.frame().origin(), axis, q);
    let eps = 128. * f64::EPSILON;
    if u.dot(axis).abs() > eps || square.iter().any(|e| e.cross(axis).length() > eps) {
        return None;
    }
    let solid = |side| wall.shell(side).region().is_solid();
    let sign = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => 1.,
        (true, false) => -1.,
        _ => return None,
    };
    let t = axis.cross(u);
    let at = -over(origin, (x, u));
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
    // The rail lies on both supports. The plane is parallel to the axis within rounding only,
    // and the line follows it.
    let along = u.cross(to);
    let along = along / along.length();
    let on = to - from + (q - p);
    Some(Meeting {
        on: on - along * on.dot(along),
        along,
        supports: [
            Support::Plane(x, u),
            Support::Round(c.frame().origin(), axis, r * sign * c.sense().sign()),
        ],
        across: axis,
        ends,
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
        let (p, n) = local_plane(f)?;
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

/// Where three planes meet, reckoned from the first one's point.
/// Planes without one well-placed common point give none.
fn corner(
    (o, z): (Point3, Vec3),
    (x, m): (Point3, Vec3),
    (y, u): (Point3, Vec3),
) -> Option<Point3> {
    let along = m.cross(z);
    let det = along.dot(u);
    if det.abs() < 1e-6 {
        return None;
    }
    Some(o + (z.cross(u) * (x - o).dot(m) + along * (y - o).dot(u)) / det)
}

/// The lid of the convex prism the bevels were cut from. Its corners
/// are where the lid's plane meets each two actual walls.
/// An upright may lean by a few rounding units. On a tall prism that
/// moves its top by more than the zone, so no base corner is carried
/// up along the lid's normal.
struct Prism {
    /// Each wall's two corners, over its ends in the base.
    tops: BTreeMap<FaceId, [Point3; 2]>,
    /// Every two of the lid's corners lie within this distance. The
    /// base is as wide, up to the lean of the walls.
    span: f64,
}

impl Prism {
    /// From the walls in order round the base.
    fn new(
        body: &Brep,
        lid: (Point3, Vec3),
        walls: &[FaceId],
        tick: &mut impl FnMut() -> Option<()>,
    ) -> Option<Self> {
        let mut before = local_plane(body.face(*walls.last()?)?)?;
        let mut corners = Vec::with_capacity(walls.len());
        for &id in walls {
            tick()?;
            let wall = local_plane(body.face(id)?)?;
            corners.push(corner(before, wall, lid)?);
            before = wall;
        }
        let first = *corners.first()?;
        let reach = corners
            .iter()
            .map(|&q| (q - first).length())
            .fold(0., f64::max);
        let next = corners.iter().cycle().skip(1);
        let tops = walls
            .iter()
            .zip(corners.iter().zip(next))
            .map(|(&id, (&a, &b))| (id, [a, b]))
            .collect();
        Some(Self {
            tops,
            span: 2. * reach,
        })
    }
}

/// The bevel's destination must hold every corner of the restored
/// prism, up to the roundoff of the contact and a small part of the
/// zone for a tilt over the lid's whole length. For a replacement,
/// evaluate its actual plane, including any residual tilt.
fn reached_ridge(
    request: Request<'_>,
    index: usize,
    (p, n): (Point3, Vec3),
    d: f64,
    at: f64,
    (top, up): (Point3, Vec3),
    (side, wall): (Point3, Vec3),
    prism: &Prism,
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
    // The prism lies under the lid and inside the wall, so only a
    // tilt along their ridge can bring another corner further out.
    let along = up.cross(wall);
    let vv = along.dot(along);
    let (rise, run) = (m.cross(wall).dot(along), up.cross(m).dot(along));
    if rise <= eps * vv
        || run <= eps * vv
        || m.dot(along).abs() * prism.span > zone * rate / 128. * vv.sqrt()
    {
        return None;
    }
    let scale = top.max_dimension() + p.max_dimension() + at;
    let noise = (eps * scale).min(zone * rate / 128.);
    for &end in ends {
        // The corner is rounded. Take off what it lies past the lid
        // and the wall itself, so that the gap is the ridge's own.
        let off = (over(end, (top, up)) * rise + over(end, (side, wall)) * run) / vv;
        let gap = over(end, (q, m)) - shift - off;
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
/// Each bevel closes along its wall's whole edge of the lid, each end
/// panel between them at the corner of the lid it stood off.
fn prism_rim(
    body: &Brep,
    ids: &BTreeMap<FaceId, usize>,
    request: Request<'_>,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<Vec<(UsedUp, f64)>> {
    if body.shells().len() != 2
        || body.regions().len() != 2
        || body.regions().filter(|r| r.is_solid()).count() != 1
    {
        return None;
    }
    let zone = body.resolution().zone().mm();
    let eps = 128. * f64::EPSILON;
    let lid = common_cap(body, ids, request, tick)?;
    let (top, up) = local_plane(body.face(lid)?)?;
    let mut base = None;
    for f in body.faces() {
        tick()?;
        let Some((p, n)) = outward_plane(f) else {
            continue;
        };
        if f.id() != lid
            && (n + up).length() <= eps
            && over(top, (p, up)) > zone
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
    let mut walls_round = Vec::new();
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
        walls_round.push(k);
    }
    let prism = Prism::new(body, (top, up), &walls_round, tick)?;
    let mut crosses_corner = false;
    let mut bridges = BTreeSet::new();
    let mut walls = BTreeSet::new();
    let mut spans = BTreeMap::new();
    let mut time: Option<f64> = None;
    let mut gone = Vec::with_capacity(ids.len());
    for (&id, &index) in ids {
        tick()?;
        if !exterior.contains(&id) {
            return None;
        }
        let f = body.face(id)?;
        let (p, n) = local_plane(f)?;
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
            } else if boundary.contains_key(&k) {
                let wall = local_plane(body.face(k)?)?;
                let Some(at) = planar_meeting(p, n, (top, up), wall) else {
                    continue;
                };
                if side.replace((k, at)).is_some()
                    || !walls.insert(k)
                    || !at.is_finite()
                    || at <= zone
                {
                    return None;
                }
                reached_ridge(
                    request,
                    index,
                    (p, n),
                    d,
                    at,
                    (top, up),
                    wall,
                    &prism,
                    prism.tops.get(&k)?,
                    zone,
                    &mut time,
                )?;
            }
        }
        let (side, after) = side?;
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
        let &[one, two] = prism.tops.get(&side)?;
        let place = Place {
            at: one + (two - one) * 0.5,
            met: vec![lid, side],
            after,
        };
        gone.push(place.of(id, Some(d)));
        spans.insert(id, (side, after));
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
        let (o, z) = local_plane(f)?;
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
        let wall_tops = prism.tops.get(&w)?;
        let (x, m) = local_plane(body.face(w)?)?;
        let q = corner((o, z), (x, m), (top, up))?;
        let mut shared = false;
        let mut met = BTreeSet::from([lid, w]);
        let mut last = 0f64;
        if cuts[1].is_none() && !f.uses().any(|u| (u.start().point() - q).length() <= zone) {
            return None;
        }
        for k in cuts.into_iter().flatten() {
            let (p, n) = local_plane(body.face(k)?)?;
            let d = distance(request, *ids.get(&k)?, p, n)?;
            let h = (q - p).dot(n);
            if !h.is_finite()
                || h <= zone
                || h - d > (eps * ((q - Point3::ORIGIN).length() + h)).min(zone / 128.)
            {
                return None;
            }
            let (side, after) = spans.get(&k)?;
            last = last.max(after.min(d));
            let (v, t) = local_plane(body.face(*side)?)?;
            // The intersection on the transverse plane must be
            // the actual shared corner, not an extension of either
            // wall beyond the finite prism.
            if *side != w && t.cross(m).length() > 1e-6 && (q - v).dot(t).abs() <= zone {
                let ends = boundary.get(side)?;
                // A broad cut from beyond `w` ends here too: its own wall is not at the corner.
                if wall_ends
                    .iter()
                    .zip(wall_tops)
                    .any(|(end, &top)| ends.contains(end) && (q - top).length() <= zone)
                {
                    shared = true;
                    met.insert(*side);
                }
            }
        }
        if !shared {
            return None;
        }
        bridges.insert(id);
        let place = Place {
            at: q,
            met: met.into_iter().collect(),
            after: last,
        };
        gone.push(place.of(id, None));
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
    Some(gone)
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

/// A bevel 2e9 long from a round post to a flat end. Its own plane is turned by 1.3e-14, inside
/// what counts as parallel to the ridge: moved out by a little over sqrt 2 it passes the ridge at
/// the post and is 2.3e-5 short of it at the far end. An offset, a translation and the same plane
/// as a replacement must all see that, whichever corner the bevel's loop starts at.
///
/// This asks the decision alone. The whole move is refused at the real ridge too, by the gate on
/// the finished body: it does not take a flat face with an arc in a loop of this length.
#[test]
#[allow(clippy::unwrap_used)]
fn a_long_bevel_is_measured_at_both_ends_of_its_ridge() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{frame::Frame, math::Affine, units::Length};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let l = 2e9;
    let drop = 2f64.sqrt() * 1.3e-14 * l;
    let points = [
        (0., 0., 0.),
        (0., -10., 0.),
        (0., -10., 8.),
        (0., -8., 10.),
        (0., 0., 10.),
        (l, 0., 0.),
        (l, -10., 0.),
        (l, -10., 8. - drop),
        (l, -8. + drop, 10.),
        (l, 0., 10.),
    ]
    .map(|(x, y, z)| Point3::new(x, y, z));
    let mut loops = vec![vec![0, 1, 2, 3, 4], vec![9, 8, 7, 6, 5]];
    for i in 0..5 {
        let j = (i + 1) % 5;
        loops.push(vec![i, i + 5, j + 5, j]);
    }
    let bar = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
    // It meets both walls at x = 12.
    let foot = Frame::new(Point3::new(0., -5., -5.), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let post = scx_make::cylinder(&foot, mm(13.), mm(20.), cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&bar, &post, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let (id, n) = b
        .faces()
        .find_map(|f| {
            let (_, n) = outward_plane(f)?;
            (n.y < -0.1 && n.z > 0.1).then_some((f.id(), n))
        })
        .unwrap();
    assert_eq!(b.face(id).unwrap().uses().count(), 4);
    assert!(n.x > 1.2e-14 && n.x < 1.4e-14, "{n:?}");
    let reach = 2f64.sqrt() + 1.3e-14 * l;
    for turn in 0..4 {
        let mut draft = b.edit();
        draft
            .edit_face(id, |r| r.loops[0].uses.rotate_left(turn))
            .unwrap();
        let b = draft.finish(&doc).unwrap().0;
        for (d, expected) in [(2f64.sqrt() + 3e-6, false), (reach + 1e-6, true)] {
            let shift = Affine::translation(n * d);
            let plane = b.face(id).unwrap().surface().transformed(&shift).unwrap().0;
            let with = [(id, plane)];
            for (route, ask) in [
                Request::Motion(Motion::Offset(mm(d))),
                Request::Motion(Motion::Translate(n * d)),
                Request::Supports(&with),
            ]
            .into_iter()
            .enumerate()
            {
                let remove = all(&b, &[id], ask, cx, &mut Budget::unlimited())
                    .unwrap()
                    .is_some();
                assert_eq!(remove, expected, "start {turn}, route {route}, {d}");
            }
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_brep::{Brep, Document, FaceId, op::PlainCx};
    use scx_num::{
        frame::Frame,
        units::Length,
        vector3d::{Point3, Vec3},
    };
    use scx_surface::{Plane, Surface};

    use super::super::{Request, rim};
    use super::{Cap, End, Meeting, Support, axial_meeting};

    /// A pin about the z axis through y = 1000: its wall is a round end across the y axis, and a
    /// plane face of the block beside it a flat one.
    fn ends() -> [(Brep, FaceId); 2] {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(0., 1000., -5.), Vec3::Z, Vec3::X).unwrap();
        let pin = scx_make::cylinder(&at, mm(100.), mm(10.), cx).unwrap().body;
        let block = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx)
            .unwrap()
            .body;
        let wall = pin
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let flat = block
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().y.abs() > 0.5)
            })
            .unwrap()
            .id();
        [(pin, wall), (block, flat)]
    }

    /// Whether the plane with normal `(-slope, 0, up)` that the y axis stands `short` proud of
    /// reaches that axis, for a bevel of slope `old` it stood `deep` proud of. Both lengths below
    /// 0: the bevel comes from the other side.
    fn reached(
        supports: [Support; 2],
        up: f64,
        [old, deep]: [f64; 2],
        [slope, short]: [f64; 2],
    ) -> bool {
        let ends = ends();
        let id = ends[0].1;
        let p = Point3::new(0., 0., -up * deep);
        let n = Vec3::new(-old, 0., up);
        let at = Point3::new(0., 0., -up * short);
        let asked = Frame::new(at, Vec3::new(-slope, 0., up), Vec3::Y).unwrap();
        let asked = [(id, Surface::Plane(Plane::new(asked)))];
        let target = rim::target(Request::Supports(&asked), 0, id, p, n).unwrap();
        let meeting = Meeting {
            on: Vec3::Z * (up * deep),
            along: Vec3::Y,
            supports,
            across: Vec3::Y,
            ends: ends
                .each_ref()
                .map(|(b, id)| End::new((b.face(*id).unwrap(), [Point3::new(0., 1000., 0.); 2]))),
        };
        let zone = Document::default().resolution().zone().mm();
        meeting.reached(&target, p, n, deep.signum(), zone)
    }

    /// What is left of a bevel 2e9 wide is read by the slope of the plane asked for. The old
    /// one is over three times as steep, and by it one and a half zones of the top would count
    /// as half of one.
    #[test]
    fn what_is_left_of_a_rail_is_read_by_the_asked_slope() {
        let top = Support::Plane(Point3::ORIGIN, Vec3::Z);
        let side = Support::Plane(Point3::ORIGIN, Vec3::new(-0.6, 0., 0.8));
        for (old, asked, gone) in [
            (2e-14, [6e-15, 9e-20], false),
            (2e-14, [6e-15, 2e-20], true),
            (2e-14, [2e-14, 9e-20], true),
            (2e-14, [2e-14, 1.1e-19], false),
            // Turned past the top it is no bevel, however far it stands out.
            (1e-14, [-1e-15, 0.], false),
            (1e-14, [-1e-15, -1e-6], false),
        ] {
            let got = reached([side, top], 1., [old, 4e-5], asked);
            assert_eq!(got, gone, "{old:e} {asked:?}");
        }
    }

    /// The same on a round support of radius 10 whose tangent at the line is that top. Over half
    /// a zone it bends by up to half of the slope 1e-6. On a bar that shortens the rail for a
    /// bevel moving out and lengthens it for one moving in, in a hole the other way round.
    #[test]
    fn what_is_left_of_a_round_rail_is_read_by_the_way_it_bends() {
        let side = Support::Plane(Point3::ORIGIN, Vec3::new(-0.6, 0., 0.8));
        let bar = Support::Round(Point3::new(0., 0., -10.), Vec3::Y, 10.);
        let hole = Support::Round(Point3::new(0., 0., 10.), Vec3::Y, -10.);
        for (support, way, bends_on) in [
            (bar, 1., true),
            (bar, -1., false),
            (hole, 1., false),
            (hole, -1., true),
        ] {
            for (slope, short, gone) in [
                (1e-6, 2e-12, true),
                (1e-6, 4e-12, bends_on),
                (1e-6, 6e-12, false),
                (1e-6, 0., true),
                // Within half a zone the wall can bend past a plane this shallow.
                (1e-7, 0., bends_on),
            ] {
                let old = [slope, way * 4e-5];
                let got = reached([side, support], 1., old, [slope, way * short]);
                assert_eq!(got, gone, "{support:?} {way} {slope:e} {short:e}");
            }
        }
    }

    /// In a sharp wedge the asked plane can face against the round support, and then the same bar
    /// bends the other way against it.
    #[test]
    fn a_plane_facing_a_bar_turns_its_bend_round() {
        let side = Support::Plane(Point3::ORIGIN, Vec3::new(-1e-7, 0., -1.));
        let bar = Support::Round(Point3::new(0., 0., -10.), Vec3::Y, 10.);
        for (way, short, gone) in [
            (1., 2e-12, true),
            (1., 4e-12, false),
            (-1., 4e-12, true),
            (-1., 6e-12, false),
        ] {
            let old = [1e-6, way * 4e-5];
            let got = reached([side, bar], -1., old, [1e-6, way * short]);
            assert_eq!(got, gone, "{way} {short:e}");
        }
    }

    /// A bevel `y = 0.01` along the generator of a cylinder at `-x`, stored from `start` along
    /// the axis: whether it reaches the ridge at a flat rail when asked to go to `to`.
    fn closes_on_a_wall(
        (axis, x, r): (Vec3, Vec3, f64),
        rail: (Point3, Vec3),
        caps: [(Point3, Vec3); 2],
        start: f64,
        to: (Point3, Vec3),
    ) -> bool {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let frame = Frame::new(Point3::ORIGIN, axis, x).unwrap();
        // Only its wall is asked for. The caps are given apart.
        let [r_, h] = [r, 64.].map(Length::from_mm);
        let b = scx_make::cylinder(&frame, r_, h, cx).unwrap().body;
        let wall = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let q = Point3::ORIGIN - x * (r * r - 1e-4).sqrt() + Vec3::Y * 0.01 + axis * start;
        let q = Point3::new(q.x, 0.01, q.z);
        let ends = caps.map(|(z, w)| End {
            cap: Some(Cap::Plane(z, w)),
            rim: [q; 2],
        });
        let met = axial_meeting(wall, q, q, Vec3::Y, rail, caps.map(|c| c.1), ends).unwrap();
        met.reached(&asked(wall.id(), q, Vec3::Y, to), q, Vec3::Y, 1., zone())
    }

    fn zone() -> f64 {
        Document::default().resolution().zone().mm()
    }

    /// The plane through `at` with normal `m`, asked of a bevel through `p` with normal `n`.
    fn asked(id: FaceId, p: Point3, n: Vec3, (at, m): (Point3, Vec3)) -> rim::Target {
        let frame = Frame::new(at, m, m.cross(Vec3::new(0.3, 0.5, 0.7))).unwrap();
        let with = [(id, Surface::Plane(Plane::new(frame)))];
        rim::target(Request::Supports(&with), 0, id, p, n).unwrap()
    }

    /// A rail that leans from the axis by 2e-14 moves the ridge round the wall. Near tangency
    /// over 2e9 that is by 0.008, in a curve that is not bounded well enough: the bevel stays,
    /// from whichever cap it is stored, though 0.053 clears it. With no lean, or away from
    /// tangency, the bevel goes just where it reaches the ridge at both caps.
    #[test]
    fn a_ridge_round_a_wall_is_reached_at_both_caps_from_either() {
        let near = ((10f64 - 9.9999) * (10. + 9.9999)).sqrt();
        for (h, lean, plane, y, gone) in [
            (2e9, 2e-14, 9.9999, 0.053, false),
            (2e9, 0., 9.9999, 0.053, true),
            (2e9, 0., 9.9999, near + 1e-9, true),
            (2e9, 0., 9.9999, near - 1e-9, false),
            // Over 1e8 the ridge rises by 1.5e-6 to the far cap.
            (1e8, 2e-14, 6., 8. + 1.6e-6, true),
            (1e8, 2e-14, 6., 8. + 1.4e-6, false),
        ] {
            let caps = [0., h].map(|z| (Point3::new(0., 0., z), Vec3::Z));
            let rail = (Point3::new(-plane, 0., 0.), Vec3::new(1., 0., -lean));
            for start in [0., h] {
                let to = (Point3::new(0., y, 0.), Vec3::Y);
                let got = closes_on_a_wall((Vec3::Z, Vec3::X, 10.), rail, caps, start, to);
                assert_eq!(got, gone, "{h} {lean} {y} from {start}");
            }
        }
    }

    /// The same on an axis turned to (0.6, 0, 0.8), 2^31 long, where coordinates are rounded by
    /// up to 2^-23 and the wall magnifies that 200 times. The ridge rises by 6.68e-5 to the far
    /// cap. Read from the rounded cap point that was 5.5e-5 or 7.9e-5, by the sign of a quarter
    /// step in the rail.
    #[test]
    fn far_coordinates_on_a_turned_wall_do_not_hide_a_gap() {
        let (axis, x) = (Vec3::new(0.6, 0., 0.8), Vec3::new(0.8, 0., -0.6));
        let half = f64::EPSILON / 2.;
        let u = Vec3::new(0.8 - half, 0., -0.6 - half);
        let (r, h) = (100_001.25, 2_147_483_648.);
        for quarter in [-1. / 16_777_216., 1. / 16_777_216.] {
            let a = 1e5 + quarter;
            let rail = (Point3::ORIGIN - x * a, u);
            let caps = [0., h].map(|t| (Point3::ORIGIN + axis * t, axis));
            let low = ((r - a) * (r + a)).sqrt();
            for (rise, gone) in [(5.52e-5, false), (6.5e-5, false), (6.9e-5, true)] {
                for start in [0., h] {
                    let to = (Point3::new(0., low + rise, 0.), Vec3::Y);
                    let got = closes_on_a_wall((axis, x, r), rail, caps, start, to);
                    assert_eq!(got, gone, "{quarter:e} {rise:e} from {start}");
                }
            }
        }
    }

    /// Ends at -2^32 and 2^88: from the far one the near one is rounded to 0, and a plane tilted
    /// by 2^-47 along the ridge looked reached there while 2^-15 short. On a wall with two flat
    /// caps, and between two flat rails with a ball at the near end, or from 2^91 a leaning rod,
    /// whose far side the corners seemed to be on. A plane parallel to the ridge does not see
    /// the rounding, and one 2^-14 further out clears it.
    #[test]
    fn a_tilted_plane_is_held_to_an_end_that_a_far_start_rounds_away() {
        let near = 4_294_967_296.;
        let far = near * near * 16_777_216.;
        let tilt = 1. / (near * 32_768.);
        for (out, lean, gone) in [
            (0., tilt, false),
            (0., 0., true),
            (2. * near * tilt, tilt, true),
        ] {
            for start in [-near, far] {
                let caps = [-near, far].map(|z| (Point3::new(0., 0., z), Vec3::Z));
                let rail = (Point3::new(-6., 0., 0.), Vec3::X);
                let to = (Point3::new(0., 8. + out, 0.), Vec3::new(0., 1., -lean));
                let got = closes_on_a_wall((Vec3::Z, Vec3::X, 10.), rail, caps, start, to);
                assert_eq!(got, gone, "wall: {out:e} {lean:e} from {start}");

                let ball = (Cap::Ball(Point3::ORIGIN, near), far, [-near; 2]);
                // The ridge leaves the rod at z = -13 r / 12.
                let axis = Vec3::new(12. / 13., 0., 5. / 13.);
                let low = |x: f64, y: f64| (5. * x - 13. * (near * near - y * y).sqrt()) / 12.;
                let rod = Cap::Rod(Point3::ORIGIN, axis, near);
                let rod = (rod, 8. * far, [low(-1., 0.), low(0., -1.)]);
                for (cap, far, [a, b]) in [ball, rod] {
                    let start = if start > 0. { far } else { a };
                    let n = Vec3::new(1., 1., 0.) / 2f64.sqrt();
                    let p = Point3::new(-1., 0., start);
                    let id = ends()[0].1;
                    let asked = asked(id, p, n, (Point3::ORIGIN + n * out, n - Vec3::Z * lean));
                    let flat = Cap::Plane(Point3::new(0., 0., far), Vec3::Z);
                    for along in [Vec3::Z, -Vec3::Z] {
                        let (u, v) = if along.z > 0. {
                            (Vec3::X, Vec3::Y)
                        } else {
                            (Vec3::Y, Vec3::X)
                        };
                        let meeting = Meeting {
                            on: Vec3::X,
                            along,
                            supports: [u, v].map(|u| Support::Plane(Point3::ORIGIN, u)),
                            across: along,
                            ends: [(cap, a, b), (flat, far, far)].map(|(cap, a, b)| End {
                                cap: Some(cap),
                                rim: [Point3::new(-1., 0., a), Point3::new(0., -1., b)],
                            }),
                        };
                        let got = meeting.reached(&asked, p, n, 1., zone());
                        assert_eq!(got, gone, "{cap:?}: {out:e} {lean:e} {start} {along:?}");
                    }
                }
            }
        }
    }
}

/// A prism's rim with the edges of the lid but every `period`-th chamfered by `width`, one by
/// one: the blank, the bevelled body and its bevels.
#[cfg(test)]
#[allow(clippy::unwrap_used)]
fn bevelled_rim(
    (sides, ripple): (u32, f64),
    period: usize,
    width: f64,
    cx: &mut Cx<'_>,
) -> (Brep, Brep, Vec<FaceId>) {
    use scx_num::fmath::{cos, sin};
    let mut points = vec![];
    for z in [-10., 10.] {
        for k in 0..sides {
            let t = f64::from(k) / f64::from(sides) * std::f64::consts::TAU;
            let r = 24. * (1. + ripple * sin(2. * t));
            points.push(Point3::new(r * cos(t), r * sin(t), z));
        }
    }
    let n = sides as usize;
    let mut rings: Vec<Vec<_>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    rings.extend((0..n).map(|i| vec![i, (i + 1) % n, (i + 1) % n + n, i + n]));
    let blank = scx_make::polyhedron(&points, &rings, cx).unwrap().body;
    let lid = blank
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 9.))
        .unwrap();
    let edges: Vec<_> = lid.uses().map(|u| u.edge().id()).collect();
    let mut cut = blank.clone();
    for (i, &edge) in edges.iter().enumerate() {
        if (i + 1) % period == 0 {
            continue;
        }
        let ask = scx_blend::BlendAsk {
            edges: vec![edge],
            size: scx_blend::Size::Chamfer(scx_blend::Chamfer::Equal(
                scx_num::units::Length::from_mm(width),
            )),
            section: scx_surface::blend::Section::Chord,
        };
        let one = scx_blend::blend(&blank, &[ask], cx).unwrap().done.body;
        cut = scx_boolean::boolean(&cut, &one, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body;
    }
    let cut = cut.compact().0;
    let ids = cut
        .faces()
        .filter(|&f| outward_plane(f).is_some_and(|(_, n)| n.z > 0.1 && n.z < 0.9))
        .map(scx_brep::Face::id)
        .collect();
    (blank, cut, ids)
}

/// Every patch a chain or a broad rim uses up is stated with its place and the faces that met
/// there: a bevel at the middle of the lid's restored edge, between the lid and its wall, an end
/// panel at the restored corner, between the lid and the walls there.
#[test]
#[allow(clippy::unwrap_used)]
fn every_patch_of_a_rim_states_where_it_closed() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::units::Length;
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    // Bevels in a chain that meet each other, or end panels between them, and broad bevels
    // without and with such panels.
    for (rim, period, width, broad, panels) in [
        ((4, 0.), 5, 2., false, false),
        ((50, 0.), 50, 0.1, false, true),
        ((25, 0.), 2, 0.8, true, false),
        ((36, 0.08), 3, 1.4, true, true),
    ] {
        let (blank, cut, ids) = bevelled_rim(rim, period, width, cx);
        let clipped = |&id: &FaceId| cut.face(id).unwrap().uses().count() > 4;
        assert_eq!(ids.iter().any(clipped), broad, "{rim:?}");
        let d = width / 2f64.sqrt();
        let request = Request::Motion(Motion::Offset(Length::from_mm(d)));
        let events = all(&cut, &ids, request, cx, &mut Budget::unlimited())
            .unwrap()
            .unwrap();
        for e in &events {
            assert!((e.after.unwrap().mm() - d).abs() < 1e-7, "{e:?}");
        }
        let used: Vec<_> = events.iter().flat_map(|e| &e.faces).collect();
        let gone: BTreeSet<_> = used.iter().map(|u| u.face).collect();
        assert_eq!(gone.len(), used.len());
        assert_eq!(gone.len(), cut.faces().len() - blank.faces().len());
        assert_eq!(gone.len() > ids.len(), panels, "{rim:?}");
        assert!(ids.iter().all(|id| gone.contains(id)));
        let top = |p: Point3| p.z > 9.;
        let near = |p: Point3, q: Point3| (p - q).length() < 1e-6;
        let mut places: Vec<Point3> = vec![];
        for u in used {
            let [x, y, z] = u.at.map(Mm::mm);
            let at = Point3::new(x, y, z);
            assert!(places.iter().all(|&p| !near(p, at)), "{u:?}");
            places.push(at);
            // The faces named stay, and all pass through the place.
            let mut up = 0;
            for &f in &u.met {
                assert!(!gone.contains(&f), "{u:?}");
                let plane = outward_plane(cut.face(f).unwrap()).unwrap();
                assert!(over(at, plane).abs() < 1e-6, "{u:?}");
                up += usize::from(plane.1.z > 0.9);
            }
            assert_eq!(up, 1, "{u:?}");
            if ids.contains(&u.face) {
                assert!((u.asked.unwrap().mm() - d).abs() < 1e-7);
                assert_eq!(u.met.len(), 2);
                assert!(blank.edges().any(|e| {
                    let (a, b) = (e.start().point(), e.end().point());
                    top(a) && top(b) && near(a + (b - a) * 0.5, at)
                }));
            } else {
                assert_eq!(u.asked, None);
                assert!(u.met.len() > 2, "{u:?}");
                assert!(blank.vertices().any(|v| near(v.point(), at)));
            }
        }
    }
}
