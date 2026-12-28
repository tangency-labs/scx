// Written for solidcorex. Apache-2.0.
//! Moving a flat on a round bar. Its two end chords can disappear
//! together, or one at a time. After the first loss the wall meets the
//! flat along an elliptic arc. Moving back can grow the chord again.

use super::{Brep, FaceId, FaceSide, Surface};
use crate::thin::outward_plane;
use scx_brep::op::{Removal, Removed};
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use support::{Round, Side, Wall};

pub(super) mod net;
pub(super) mod ring;
pub(super) mod support;

pub(super) enum Event {
    /// Recut only the connected material on the selected bevel.
    Isolated,
    /// The flat ends on a net, which may stand for a cylinder.
    Net,
    /// As `Gone`, off the wall of a ball or a ring, whose seam the flat may
    /// part: it is joined again where the flat was.
    Leaves(FaceId, Option<Removed>),
    /// No chord is left. Unless the plane is known to miss the wall, the
    /// segment it still cuts, no higher than the resolution anywhere.
    Gone(Option<Removed>),
    Shorten,
    Inward,
    /// The picked end moves on the stock without this other end, which
    /// is then cut again where it was.
    Lift(FaceId),
    /// As `Lift`, and nothing of the picked end is left, as in `Gone`.
    /// A stored plane for it that is known to stand clear of the other end.
    Clear(FaceId, Surface, Option<Removed>),
    /// The flat goes this far along its normal with the moving cap first, so
    /// that both chords stand, and from there to its own plane.
    Slide(f64),
    /// The picked cap passes the chord this flat has on it.
    PastFlat(FaceId),
}

const EPS: f64 = 64. * f64::EPSILON;

/// Whether a plane of normal `n` runs along `axis`.
pub(super) fn along(n: Vec3, axis: Vec3) -> bool {
    n.dot(axis).abs() <= EPS
}

// A plane's chart origin can lie far along it. Carry the differences
// and products together until the one rounding.
fn projection(x: Point3, p: Point3, n: Vec3) -> Expansion {
    let term = |a, b, w| Expansion::difference(a, b).mul(&Expansion::of(w));
    term(x.x, p.x, n.x)
        .add(&term(x.y, p.y, n.y))
        .add(&term(x.z, p.z, n.z))
}

/// Subtracting world coordinates first can round a short chord away
/// when a replacement chart starts far along the plane. Round only
/// the normal component, after the tangential terms cancel.
pub(in crate::direct) fn travel(target: Point3, old: Point3, n: Vec3) -> f64 {
    projection(target, old, n).quotient(&Expansion::of(1.))
}

/// A flat on the outer wall of a ball or of a frustum between two square
/// ends, clear of every other side cut. A ball has one reach in the
/// direction of the cut. On a frustum it is affine along the axis, so its
/// two end disks suffice. What the flat leaves is read as on a bar.
fn outer_flat(
    b: &Brep,
    id: FaceId,
    wall: scx_brep::Face<'_>,
    [from, to]: [Side; 2],
    d: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    if d <= 0. {
        return None;
    }
    let zone = b.resolution().zone().mm();
    let sense = match wall.surface() {
        Surface::Sphere(s) => s.sense().sign(),
        Surface::Cone(c) => c.sense().sign(),
        _ => return None,
    };
    let patch = |f: scx_brep::Face<'_>| {
        f.surface() == wall.surface()
            && f.shell(FaceSide::Front).region().is_solid() != (sense > 0.)
            && f.shell(FaceSide::Back).region().is_solid() == (sense > 0.)
    };
    if !patch(wall) {
        return None;
    }
    // Short of the centre, as any cut here is short of the axis.
    let short = |[most, rim]: [Ivl; 2]| most.is_finite() && most.hi + zone < rim.lo;
    if let Surface::Sphere(s) = wall.surface() {
        let ball = Round::ball(s.frame(), s.radius().mm());
        if !short(ball.height(from)) {
            return None;
        }
        return ring::leave(b, id, wall, &ball, [from, to], patch, tick);
    }
    let Surface::Cone(c) = wall.surface() else {
        return None;
    };
    let axis = c.frame().z().as_vec();
    let mut caps = [None, None];
    for f in b.faces() {
        tick()?;
        if f.id() == id || patch(f) {
            continue;
        }
        let end = outward_plane(f)?;
        if axis.cross(end.1).length() > EPS {
            continue;
        }
        let disk = Wall::taper(c.frame(), [c.radius().mm(), c.slope_along_z()], end);
        let slot = caps.get_mut(usize::from(axis.dot(end.1) > 0.))?;
        if disk.radius().lo <= zone || slot.replace((f.id(), end, disk)).is_some() {
            return None;
        }
    }
    let [Some(lo), Some(hi)] = &caps else {
        return None;
    };
    let ends = [lo, hi];
    if (hi.1.0 - lo.1.0).dot(axis) <= zone {
        return None;
    }
    let mut left = Ivl::from(f64::NEG_INFINITY);
    let mut change = false;
    for (cap, end, disk) in ends {
        let [h, _] = disk.height(*end, to);
        if !h.is_finite() || !short(disk.height(*end, from)) {
            return None;
        }
        left = Ivl::new(left.lo.max(h.lo), left.hi.max(h.hi));
        // A chord stands until the plane touches the end's rim. Beside that
        // point the cut runs on past the end by its height over the slope, far
        // more than the resolution, so there is no half zone here as on a bar.
        if h.lo <= 0. {
            for u in b.face(id)?.uses() {
                tick()?;
                change |= u.edge().fins().any(|fin| fin.face == *cap);
            }
        }
    }
    let gone = left.hi <= zone;
    if !gone && !change {
        return None;
    }
    for f in b.faces() {
        tick()?;
        if f.id() == id || patch(f) {
            continue;
        }
        if f.loops().len() != 1 {
            return None;
        }
        if ends.iter().any(|e| e.0 == f.id()) {
            continue;
        }
        let other = outward_plane(f)?;
        let disks = ends.iter().map(|(_, end, disk)| (disk, *end));
        if !support::separated(disks, axis, from, other, zone) {
            return None;
        }
    }
    Some(if gone {
        // The wider end's disk holds the wall's section at every station.
        let wide = if lo.2.radius().hi >= hi.2.radius().hi {
            &lo.2
        } else {
            &hi.2
        };
        Event::Gone(ring::removed(left, wide.segment(left, to.1, [lo.1, hi.1]))?)
    } else {
        Event::Shorten
    })
}

/// A bevel can consume the last arc across the end of an outer round. At
/// contact two trim vertices coincide. Beyond it the bevel meets the plane at
/// the other side of the arc instead. Every round the bevel runs across is
/// read, whichever of them passes first.
///
/// Contact is read along the arc and along the ruling: a height over the bevel
/// says little where they run level with it.
fn passes_arc(
    b: &Brep,
    face: scx_brep::Face<'_>,
    (p, n): Side,
    d: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    use std::collections::BTreeSet;
    let zone = b.resolution().zone().mm();
    let mut walls = BTreeSet::new();
    let mut picked = BTreeSet::new();
    let mut flat = Vec::new();
    let mut plain = face.loops().len() == 1;
    for u in face.uses() {
        tick()?;
        let edge = u.edge();
        let wall = b.face(edge.fins().find(|f| f.face != face.id())?.face)?;
        picked.extend(edge.ends());
        match wall.surface() {
            Surface::Cylinder(c)
                if wall.shell(FaceSide::Front).region().is_solid() == (c.sense().sign() > 0.) =>
            {
                // A bore. The section cuts it like any other wall.
                plain = false;
            }
            Surface::Cylinder(c)
                if c.frame().z().as_vec().dot(n).abs() > scx_local::TANGENT_ANGLE =>
            {
                walls.insert(wall.id());
            }
            // A net has no extension to heal the bevel over.
            Surface::Nurbs(_) if d < 0. => {
                walls.insert(wall.id());
            }
            Surface::Plane(pl)
                if pl.frame().z().as_vec().cross(n).length() > scx_local::TANGENT_ANGLE =>
            {
                flat.push(wall);
            }
            _ => return None,
        }
    }
    if walls.is_empty() || flat.len() < 2 || flat.len() + walls.len() < 4 {
        return None;
    }
    // Two patches of one bar are not two rounds.
    let mut seen: Vec<&Surface> = Vec::new();
    for w in &walls {
        let s = b.face(*w)?.surface();
        if seen.contains(&s) {
            return None;
        }
        seen.push(s);
    }
    // The bevel's chart can start far along it: heights are read from a
    // point of its plane beside the part.
    let near = b.vertex(*picked.first()?)?.point();
    let p = near + n * travel(p, near, n);
    let mut corners = picked.clone();
    let mut transition = false;
    let mut touching = 0_usize;
    let mut past = false;
    for wall in &walls {
        let wall = b.face(*wall)?;
        for u in wall.uses() {
            tick()?;
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return None;
            };
            let (joint, other) = match edge.ends().map(|v| picked.contains(&v)) {
                [true, false] => (edge.start(), edge.end()),
                [false, true] => (edge.end(), edge.start()),
                _ => continue,
            };
            let across = b.face(edge.fins().find(|f| f.face != wall.id())?.face)?;
            let radius = match curve {
                Curve::Circle(c) => Some(c.radius().mm()),
                Curve::Ellipse(e) => Some(e.semi_x().mm().max(e.semi_y().mm())),
                _ => None,
            };
            if let Some(radius) = radius
                && d < 0.
            {
                if matches!(wall.surface(), Surface::Nurbs(_)) && !bulges(b, wall, edge, tick)? {
                    return None;
                }
                // All of the arc but the last resolution, at its far end.
                let step = zone / radius;
                let (lo, hi) = (interval.min(), interval.max());
                let most = if other.id() == edge.end().id() {
                    Extent1d::new(lo, (hi - step).max(lo))
                } else {
                    Extent1d::new((lo + step).min(hi), hi)
                }?;
                let (low, _) = scx_curve::circle_gap::distance_range(curve, most, p, n)?;
                let (_, high) = scx_curve::circle_gap::distance_range(curve, *interval, p, n)?;
                if low >= d && high <= zone {
                    corners.insert(other.id());
                    transition = true;
                    past |= (other.point() - p).dot(n) > d + zone;
                }
            }
            if !matches!(curve, Curve::Line(_)) {
                continue;
            }
            // At exact contact the ruling already ends on the picked face
            // and the end wall. On the return stroke extend the ruling to
            // that wall across just the newly introduced straight side.
            let flank = across.id();
            let Some((_, side)) = outward_plane(across) else {
                continue;
            };
            let run = (joint.point() - other.point()).normalized()?.as_vec();
            if run.dot(n) <= scx_local::TANGENT_ANGLE {
                continue;
            }
            let mut link = None;
            for a in face.uses() {
                tick()?;
                let e = a.edge();
                if e.ends().contains(&joint.id()) && e.fins().any(|f| f.face == flank) {
                    link = [e.start(), e.end()]
                        .into_iter()
                        .find(|v| v.id() != joint.id());
                }
            }
            for a in face.uses() {
                tick()?;
                let end = a.edge();
                let w = end.fins().find(|f| f.face != face.id())?.face;
                if w == wall.id() || w == flank {
                    continue;
                }
                let Some((origin, m)) = outward_plane(b.face(w)?) else {
                    continue;
                };
                if m.dot(run) <= scx_local::TANGENT_ANGLE
                    || side.cross(m).length() <= scx_local::TANGENT_ANGLE
                {
                    continue;
                }
                let dist = travel(origin, joint.point(), m) / m.dot(run);
                // The straight side shrinks in proportion as the bevel goes
                // back. The local edit closes one to a point, and reads one
                // under two resolutions as a loop that crosses itself.
                let short = |v: scx_brep::Vertex<'_>| {
                    let left =
                        (1. - d / (run.dot(n) * dist)) * (v.point() - joint.point()).length();
                    left <= 2. * zone && left.abs() > 0.5 * zone
                };
                let at = dist.abs() <= zone && end.ends().contains(&joint.id());
                touching += usize::from(at);
                // From contact any move in goes past it.
                past |= at;
                transition |= at
                    || (d > 0.
                        && dist > zone
                        && link.is_some_and(|v| end.ends().contains(&v.id()) && short(v)));
            }
        }
    }
    if !transition {
        return None;
    }
    if d < 0. && !past {
        // At contact alone the local edit leaves what stands in the bevel's
        // way whole, over the bevel, as it does short of the contact.
        for g in &flat {
            for u in g.uses() {
                tick()?;
                let e = u.edge();
                if !e.ends().iter().any(|v| corners.contains(v))
                    && super::edge_height(e, p, n)? > d + zone
                {
                    return None;
                }
            }
        }
    }
    if d > 0. {
        // The bevel is healed over first. A boss that stands in it, or a
        // bore, leaves nothing to close, and the closure keeps one corner
        // at contact, not two: those edits stay local.
        if !plain || touching > 1 {
            return None;
        }
        for u in face.uses() {
            tick()?;
            if scx_bodyq::convex_mid(b, u.edge().id(), scx_num::math::EFF_ZERO_RAD).ok()?
                != scx_bodyq::Convexity::Convex
            {
                return None;
            }
        }
    }
    // No other patch may be clipped. Height peaks on the boundary
    // of a plane or a cylinder transverse to the cut. Bound whole
    // curves, including their interiors.
    let limit = d.min(0.) - zone;
    for f in b.faces() {
        tick()?;
        if f.id() == face.id() {
            continue;
        }
        let ruled = matches!(f.surface(), Surface::Cylinder(_)) && walls.contains(&f.id());
        if !ruled && !matches!(f.surface(), Surface::Plane(_)) {
            if let Surface::Torus(t) = f.surface() {
                let h = (t.frame().origin() - p).dot(n)
                    + t.major().mm() * t.frame().z().as_vec().cross(n).length()
                    + t.minor().mm();
                if h < limit {
                    continue;
                }
            }
            for _ in f.uses() {
                tick()?;
            }
            if f.bounding_box()?.span_along(p, n)[1] < limit {
                continue;
            }
            return Some(Event::Isolated);
        }
        for u in f.uses() {
            tick()?;
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return Some(Event::Isolated);
            };
            let hi = scx_curve::circle_gap::distance_range(curve, *interval, p, n)
                .map(|(_, hi)| hi)
                .or_else(|| Some(e.curve_box()?.span_along(p, n)[1]))?;
            if !hi.is_finite() {
                return None;
            }
            if hi > zone {
                return Some(Event::Isolated);
            }
            if hi < limit {
                continue;
            }
            if !e.ends().iter().any(|v| corners.contains(v)) {
                return Some(Event::Isolated);
            }
            for v in [e.start(), e.end()] {
                if !corners.contains(&v.id()) && (v.point() - p).dot(n) >= limit {
                    return Some(Event::Isolated);
                }
            }
        }
    }
    Some(if d > 0. {
        Event::Shorten
    } else {
        Event::Inward
    })
}

/// Whether the round `wall` written as a net bulges out of the body: its end
/// `arc` leaves its chord on the outer side of the flat walls it runs into.
fn bulges(
    b: &Brep,
    wall: scx_brep::Face<'_>,
    arc: scx_brep::Edge<'_>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<bool> {
    let scx_brep::EdgeShape::Curve { curve, interval } = arc.shape() else {
        return None;
    };
    let mid = curve.point(0.5 * (interval.min() + interval.max()));
    let (a, z) = (arc.start().point(), arc.end().point());
    let out = (mid - a) + (mid - z);
    let mut flat = false;
    for u in wall.uses() {
        tick()?;
        let e = u.edge();
        if !matches!(
            e.shape(),
            scx_brep::EdgeShape::Curve {
                curve: scx_curve::Curve::Line(_),
                ..
            }
        ) {
            continue;
        }
        if let Some((_, m)) = outward_plane(b.face(e.fins().find(|f| f.face != wall.id())?.face)?) {
            if out.dot(m) <= 0. {
                return Some(false);
            }
            flat = true;
        }
    }
    Some(flat)
}

/// Read a single trimmed outer cylinder. A through flat can also leave
/// between oblique ends when the entire wall comes back.
/// At a cap centre x the last point in direction n is at signed height
/// (x-p).n + r |axis x n|. Between the caps this bound is affine.
/// The flat moves by d from the plane `from` to the plane `to`, and what
/// it leaves is read off `to` as stored.
pub(super) fn event(
    b: &Brep,
    id: FaceId,
    from: Side,
    to: Side,
    d: f64,
    moving: Option<(FaceId, Side)>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    let (p, n) = from;
    let face = b.face(id)?;
    if moving.is_none() {
        // A spent budget or a stop ends the scan here, not in the next one.
        let mut ended = false;
        let mut tick = || {
            let go = tick();
            ended |= go.is_none();
            go
        };
        let event = passes_arc(b, face, from, d, &mut tick);
        if ended || event.is_some() {
            return event;
        }
    }
    if face.loops().len() != 1 || b.lumps().take(2).count() != 1 {
        return None;
    }
    let mut cylinder = None;
    let mut ends = Vec::new();
    for u in face.uses() {
        tick()?;
        let edge = u.edge();
        if edge.fins().len() != 2 {
            return None;
        }
        let g = b.face(edge.fins().find(|f| f.face != id)?.face)?;
        match g.surface() {
            Surface::Nurbs(_) if moving.is_none() && d > 0. => return Some(Event::Net),
            Surface::Torus(_) if moving.is_none() => {
                return ring::restore(b, id, g, [from, to], d, tick);
            }
            Surface::Cylinder(c) => cylinder = Some(c),
            Surface::Cone(c)
                if moving.is_none() && c.frame().z().as_vec().cross(n).length() <= EPS =>
            {
                return rim(b, id, g, from, to, d, tick);
            }
            Surface::Cone(_) | Surface::Sphere(_) if moving.is_none() => {
                return outer_flat(b, id, g, [from, to], d, tick);
            }
            Surface::Plane(_) if ends.len() < 3 => ends.push(g.id()),
            Surface::Plane(_) => {}
            _ => return None,
        }
    }
    let c = cylinder?;
    let axis = c.frame().z().as_vec();
    let r = c.radius().mm();
    let wall = Wall::new(c.frame(), r);
    let zone = b.resolution().zone().mm();
    let span = r * axis.cross(n).length();
    if ends.is_empty() {
        return None;
    }
    // The roundoff of a stored vertex read against a plane. It chooses
    // between routes and takes nothing away.
    let round = |xs: &[Point3]| {
        let far = xs.iter().map(|x| x.to_vec().length());
        EPS * (r + far.fold(0., f64::max))
    };
    // The same contact can occur in a later edit of the cap alone.
    // If its disk loses an oblique flat's chord, evaluate the flat
    // against the moved disk with its own support held still.
    if moving.is_none() && d > zone && axis.cross(n).length() <= EPS {
        // Use the same final disk and support comparison as below.
        // Subtracting the stroke from an already rounded centre can
        // classify the same contact differently after a translation.
        // Only where that plan holds: any other move keeps the readings
        // below. perf: the caller reads the plan a second time.
        for &side in &ends {
            let (q, m) = outward_plane(b.face(side)?)?;
            if m.dot(n) < -EPS
                && m.cross(n).length() > EPS
                && wall.height(to, (q, m))[0].mid() <= 0.5 * zone
                && matches!(
                    event(b, side, (q, m), (q, m), 0., Some((id, to)), tick),
                    Some(Event::Shorten | Event::Gone(_) | Event::Slide(_))
                )
            {
                return Some(Event::PastFlat(side));
            }
        }
    }
    let mut caps = [None; 2];
    let mut original = None;
    for g in b.faces() {
        tick()?;
        match g.surface() {
            Surface::Cylinder(s)
                if s.frame() == c.frame()
                    && s.radius() == c.radius()
                    && g.shell(FaceSide::Front).region().is_solid() != (s.sense().sign() > 0.)
                    && g.shell(FaceSide::Back).region().is_solid() == (s.sense().sign() > 0.) => {}
            Surface::Plane(_) if g.loops().len() == 1 => {
                let (q, m) = outward_plane(g)?;
                if m.cross(axis).length() <= EPS {
                    let end = caps.get_mut(usize::from(m.dot(axis) > 0.))?;
                    let now = match moving {
                        Some((id, target)) if g.id() == id => {
                            original = Some((q, m));
                            target
                        }
                        _ => (q, m),
                    };
                    if end.replace((g.id(), now)).is_some() {
                        return None;
                    }
                }
            }
            _ => return None,
        }
    }
    if d < 0. && inward(b, id, p, n, d, round(&[p]), tick).is_some() {
        return Some(Event::Inward);
    }
    // A flat between two oblique end cuts can also leave the wall.
    // Read the caps from its chords only for a complete removal.
    // They must face opposite ways and miss each other on the bar,
    // so the two end disks still bound every ruling.
    let oblique = caps.iter().any(Option::is_none);
    if oblique && moving.is_none() && d > 0. && ends.len() == 2 && along(n, axis) {
        for &id in &ends {
            let cap = outward_plane(b.face(id)?)?;
            let dot = cap.1.dot(axis);
            if dot.abs() <= EPS {
                return None;
            }
            let slot = caps.get_mut(usize::from(dot > 0.))?;
            if slot.is_some_and(|(other, _)| other != id) {
                return None;
            }
            *slot = Some((id, cap));
        }
    }
    let [Some(a), Some(z)] = caps else {
        return None;
    };
    // Both chord tests use the *final* axial interval. The old
    // end also participates in the clearance test below.
    if let Some((end, _)) = moving {
        let station = |(q, m): Side| travel(q, c.frame().origin(), m) / axis.dot(m);
        if !ends.contains(&end)
            || original.is_none()
            || station(z.1) - station(a.1) <= zone
            || ends.iter().any(|&e| e != a.0 && e != z.0)
        {
            return None;
        }
    }
    let up = if n.dot(axis) > 0. { z.0 } else { a.0 };
    let round = round(&[p, a.1.0, z.1.0]);
    if ends.len() > 2 || ends.iter().any(|&e| e != a.0 && e != z.0) {
        return lift(b, id, up, d, (&wall, to), round, tick);
    }
    if span <= zone {
        return None;
    }
    // The height of the segment left at the higher end.
    // perf: the enclosures cost every move of a flat on a bar about
    // 49,000 instructions, 1.2% of a plain move.
    let mut left = Ivl::from(f64::NEG_INFINITY);
    let along = moving
        .zip(original)
        .and_then(|((_, target), cap)| slide(b, id, n, cap, target))
        .filter(|by| {
            // Short of the axis, as any cut here.
            [a.1, z.1].into_iter().all(|end| {
                let [most, rim] = wall.height(end, (p + n * *by, n));
                most.hi < rim.lo
            })
        });
    let deep = match along {
        Some(by) => (p + n * by, n),
        None if d < 0. => to,
        None => from,
    };
    let mut change = false;
    for (cap, end) in [a, z] {
        // The deeper cut stays short of the axis.
        let [most, rim] = wall.height(end, deep);
        let [h, _] = wall.height(end, to);
        if !most.is_finite() || !h.is_finite() || most.hi >= rim.lo {
            return None;
        }
        left = Ivl::new(left.lo.max(h.lo), left.hi.max(h.hi));
        // Beside the rim, on either side, the local edit reads a chord and
        // a wall edge as one and its loop crosses itself. The section
        // reads the plane asked for there, so the choice moves no geometry.
        // Half the resolution: a whole one off the rim the local edit holds,
        // and an edge the section joins would lie at the full allowance.
        // A flat held still, d = 0, can only lose a chord to the moved cap.
        change |= if d >= 0. {
            ends.contains(&cap) && h.mid() <= 0.5 * zone
        } else {
            !ends.contains(&cap) && h.mid() >= -0.5 * zone
        };
    }
    // Gone at both ends within the resolution is an event wherever the
    // chord that goes last still stands. All of the enclosure is within
    // it: where the rounding reaches past, the flat stays.
    let gone = d >= 0. && left.hi <= zone;
    if oblique {
        let reach = wall.height(a.1, z.1)[0];
        if !gone || !reach.is_finite() || reach.hi >= -zone {
            return None;
        }
    }
    if !change && !gone && moving.is_some() {
        return None;
    }
    if !change && !gone && !shared_tip(b, id, tick)? {
        return lift(b, id, up, d, (&wall, to), round, tick);
    }
    // Other flats must miss the entire swept segment. A point cut
    // by both planes would exceed the disk's support in their summed
    // direction. Prove separation at both ends for the deeper cut.
    for g in b.faces() {
        tick()?;
        if [id, a.0, z.0].contains(&g.id()) {
            continue;
        }
        if let Some(other) = outward_plane(g) {
            let disks = [a.1, z.1]
                .into_iter()
                .chain(original)
                .map(|end| (&wall, end));
            if !support::separated(disks, axis, deep, other, zone) {
                return None;
            }
        }
    }
    Some(if let Some(by) = along {
        Event::Slide(by)
    } else if d < 0. {
        Event::Inward
    } else if gone {
        // Silent only where the plane is known to touch the wall or miss
        // it. Anything else is material the result adds, or may add: its
        // record says so, from above.
        Event::Gone(ring::removed(left, wall.segment(left, to.1, [a.1, z.1]))?)
    } else {
        Event::Shorten
    })
}

/// How far the flat `id` goes along `n` before its own move, for a cap that
/// moves from `cap` to `target`: with the cap, where the cap alone would lose
/// the chord. None where other faces part the wall, or the cap comes in. A wall
/// that only the flat opens closes on the flat's old edge when the flat goes,
/// and that edge does not run on to every place the cap can go out to.
fn slide(b: &Brep, id: FaceId, n: Vec3, cap: Side, target: Side) -> Option<f64> {
    let mut wall = None;
    for u in b.face(id)?.uses() {
        let g = b.face(u.edge().fins().find(|f| f.face != id)?.face)?;
        if matches!(g.surface(), Surface::Cylinder(_))
            && wall.replace(g.id()).is_some_and(|w| w != g.id())
        {
            return None;
        }
    }
    let (q, m) = cap;
    let out = travel(target.0, q, m);
    (out > 0.).then(|| (out * m.dot(n)).min(0.))
}

/// At first contact a fixed chord can end in a single vertex
/// shared by both patches of the wall. Retrimming only one patch
/// would read the other end of its trim as a self touch. Section
/// the cylinder instead, even when the moving chord still fits.
fn shared_tip(b: &Brep, id: FaceId, tick: &mut dyn FnMut() -> Option<()>) -> Option<bool> {
    for u in b.face(id)?.uses() {
        tick()?;
        let wall = b.face(u.edge().fins().find(|f| f.face != id)?.face)?;
        if !matches!(wall.surface(), Surface::Cylinder(_)) {
            continue;
        }
        for side in wall.uses() {
            tick()?;
            let edge = side.edge();
            for v in [edge.start(), edge.end()] {
                if v.edges().take(5).count() != 4 {
                    continue;
                }
                // A four-way corner where several planes meet a
                // single patch does not split the cylindrical wall.
                let mut neighbours = v.edges().flat_map(|e| e.fins().map(|f| f.face));
                if !neighbours.clone().any(|f| f == id)
                    && neighbours.any(|f| {
                        f != wall.id()
                            && b.face(f)
                                .is_some_and(|g| matches!(g.surface(), Surface::Cylinder(_)))
                    })
                {
                    return Some(true);
                }
            }
        }
    }
    Some(false)
}

/// A plane crossing a vertex or an extremum on a rim cannot in
/// general keep its old neighbours. On convex stock the new solid
/// is precisely the portion behind the translated support. Convexity
/// is constant along each regular plane/plane or plane/cylinder edge:
/// the normals are never parallel on a transverse section.
fn inward(
    b: &Brep,
    id: FaceId,
    p: Point3,
    n: Vec3,
    d: f64,
    round: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<()> {
    let zone = b.resolution().zone().mm();
    let mut hit = false;
    let mut kept = false;
    for e in b.edges() {
        tick()?;
        if e.fins().len() != 2 {
            return None;
        }
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let (low, high) = scx_curve::circle_gap::distance_range(curve, *interval, p, n)?;
        if high > zone {
            return None;
        }
        kept |= low < d - zone;
        // A chord tip can already be incident to four faces.
        // Leaving it changes the neighbourhood without crossing
        // another vertex. Only inspect the selected boundary.
        if !hit && e.fins().any(|f| f.face == id) {
            hit = [e.start(), e.end()]
                .iter()
                .any(|v| v.edges().take(4).count() == 4);
        }
        // A short chord of the neighbouring plane, or its arc on the
        // wall, can be long in space yet rise less than a zone. Its free
        // tip is a separate vertex. Crossing it consumes the edge just as
        // surely as crossing a vertex farther below the old end.
        if !hit
            && d < -zone
            && low >= -zone
            && e.fins().all(|u| {
                u.face != id
                    && b.face(u.face).is_some_and(|f| {
                        outward_plane(f).is_some() || matches!(f.surface(), Surface::Cylinder(_))
                    })
            })
        {
            let a = e.start();
            let z = e.end();
            let mut on = false;
            let mut past = false;
            for v in [a, z] {
                let mut boundary = false;
                for edge in v.edges() {
                    tick()?;
                    boundary |= edge.fins().any(|u| u.face == id);
                }
                on |= boundary;
                let h = travel(v.point(), p, n);
                let x = v.point();
                let scale = |q: Point3| q.x.abs().max(q.y.abs()).max(q.z.abs());
                let acc = scx_num::tol::rounding_of_copies(scale(x).max(scale(p))).mm()
                    + v.accuracy().map_or(0., |a| a.acc.length().mm());
                past |= !boundary && h < -acc && h - d > zone + acc;
            }
            hit = on && past;
        }
        for h in [
            low,
            high,
            (e.start().point() - p).dot(n),
            (e.end().point() - p).dot(n),
        ] {
            hit |= h < -zone && h - d >= -round;
        }
    }
    if !kept || (!hit && !shared_tip(b, id, tick)?) {
        return None;
    }
    convex(b, tick)
}

/// On a convex bar with a tapering end, a cap section is a disk
/// clipped by fixed axial planes. The radius is affine until the
/// cylinder is reached. A wall can enter at tangency or at a vertex
/// shared with another wall. Going out, a chord disappears when
/// the disk no longer reaches the closest point of that segment, and
/// two chords part when it no longer reaches their common end.
fn rim(
    b: &Brep,
    id: FaceId,
    rim: scx_brep::Face<'_>,
    (p, n): Side,
    to: Side,
    d: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    let Surface::Cone(c) = rim.surface() else {
        return None;
    };
    let axis = c.frame().z().as_vec();
    if axis.cross(n).length() > EPS || c.slope() * axis.dot(n) >= 0. {
        return None;
    }
    let origin = c.frame().origin();
    let height = (p - origin).dot(n) / axis.dot(n);
    let o = origin + axis * height;
    let r = c.radius().mm() + height * c.slope();
    let target = r + d * c.slope() / axis.dot(n);
    let zone = b.resolution().zone().mm();
    if !r.is_finite() || !target.is_finite() || r <= zone || target <= zone {
        return None;
    }
    // As for a flat, an event within the resolution counts: the section
    // reads the requested plane or the same cone on either side of it.
    let far = p.to_vec().length().max(o.to_vec().length());
    let round = EPS * (r + far);
    let near = 0.5 * zone + round;
    // The rim runs `slope` times as far as the cap does: a cap this much short of a corner
    // leaves a band under the resolution both ways. The height is enclosed, so nothing is added
    // for where the bar stands: on a steep taper that would allow a wide band.
    let steep = Ivl::from(c.slope().abs().max(1.));
    let close = |over: Ivl| (Ivl::from(-over.lo) * steep).hi <= 0.5 * zone;
    let mut hit = false;
    let mut base = false;
    let mut barrel = false;
    for f in b.faces() {
        tick()?;
        let sense = match f.surface() {
            // Walls can part the taper. The section leaves every piece its
            // face; going out, one lifted piece would not reunite the rest.
            Surface::Cone(s)
                if f.id() == rim.id()
                    || d < 0.
                        && s.frame() == c.frame()
                        && s.radius() == c.radius()
                        && s.slope() == c.slope() =>
            {
                s.sense().sign()
            }
            Surface::Cylinder(s)
                if s.frame().z().as_vec().cross(n).length() <= EPS
                    && (s.frame().origin() - o).cross(n).length() <= zone
                    && s.radius().mm() > r =>
            {
                barrel = true;
                s.sense().sign()
            }
            Surface::Plane(_) if f.loops().len() == 1 => {
                if f.id() == id {
                    continue;
                }
                let (q, m) = outward_plane(f)?;
                if m.dot(n).abs() <= EPS {
                    let h = (q - o).dot(m);
                    if h <= zone {
                        return None;
                    }
                    hit |= d < 0. && h >= r - near && h <= target + near;
                } else if !base
                    && m.cross(n).length() <= EPS
                    && m.dot(n) < 0.
                    && (q - p).dot(n) < d - zone
                {
                    base = true;
                } else {
                    return None;
                }
                continue;
            }
            _ => return None,
        };
        if f.shell(FaceSide::Front).region().is_solid() == (sense > 0.)
            || f.shell(FaceSide::Back).region().is_solid() != (sense > 0.)
        {
            return None;
        }
    }
    if !base || !barrel {
        return None;
    }
    if d < 0. {
        // Cone/plane rails need not be ellipses. Their interior
        // extrema are the tangencies tested above.
        for v in b.vertices() {
            tick()?;
            let h = (v.point() - p).dot(n);
            // Over the plane the section cuts at, enclosed: an oblique travel can lose more
            // to rounding than is left of the band.
            let over = support::over(v.point(), to);
            if !over.is_finite() {
                return None;
            }
            hit |= h < -zone && close(over);
            hit |= h.abs() <= near && v.edges().take(4).count() == 4;
            // Exactly one resolution off a vertex the section joins it to
            // an edge at the full allowance, which no check can decide.
            if h < -zone && (over.mid().abs() - zone).abs() <= round {
                return None;
            }
        }
    } else {
        for u in b.face(id)?.uses() {
            tick()?;
            let e = u.edge();
            if e.fins().len() != 2 {
                return None;
            }
            let wall = b.face(e.fins().find(|f| f.face != id)?.face)?;
            if wall.id() == rim.id() {
                continue;
            }
            let (_, m) = outward_plane(wall)?;
            let a = e.start().point() - o;
            let z = e.end().point() - o;
            // Its closest point is an end or the foot of the axis. An end
            // on the rim is at r already, and stays on it.
            hit |= (a - z).dot(a) > 0. && (z - a).dot(z) > 0. && a.dot(m).abs() >= target - near;
            for (v, x) in [(e.start(), a), (e.end(), z)] {
                let rides = v.edges().any(|e| e.fins().any(|f| f.face == rim.id()));
                hit |= !rides && x.length() >= target - near;
            }
        }
    }
    if !hit {
        return None;
    }
    convex(b, tick)?;
    // On the way out lift the taper, move the cap over the
    // reunited walls and section with the very same cone.
    Some(if d < 0. {
        Event::Inward
    } else {
        Event::Lift(rim.id())
    })
}

fn convex(b: &Brep, tick: &mut dyn FnMut() -> Option<()>) -> Option<()> {
    for e in b.edges() {
        tick()?;
        // Both uses of a periodic seam belong to the same face.
        if e.fins().len() != 2 {
            return None;
        }
        let mut fins = e.fins();
        if fins.next()?.face == fins.next()?.face {
            continue;
        }
        if scx_bodyq::convex_mid(b, e.id(), scx_num::math::EFF_ZERO_RAD).ok()?
            != scx_bodyq::Convexity::Convex
        {
            return None;
        }
    }
    Some(())
}

/// A second end plane clips a chord off the square end. A side
/// parallel to the axis meets one end first, then the other, as
/// the end moves out. Test its actual chord at the new station.
fn lift(
    b: &Brep,
    id: FaceId,
    up: FaceId,
    d: f64,
    (wall, to): (&Wall, Side),
    round: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    let face = b.face(id)?;
    let (_, axis) = outward_plane(b.face(up)?)?;
    let (p, n) = outward_plane(face)?;
    let zone = b.resolution().zone().mm();
    if d <= 0. || n.dot(axis) <= n.cross(axis).length() {
        return None;
    }
    let mut other = None;
    let mut ends = Vec::new();
    for u in face.uses() {
        tick()?;
        let e = u.edge();
        let g = b.face(e.fins().find(|f| f.face != id)?.face)?;
        if let Some((q, m)) = outward_plane(g) {
            if m.dot(axis).abs() <= EPS {
                ends.push(([e.start(), e.end()], m));
            } else if m.dot(axis) > m.cross(axis).length()
                && other
                    .replace((g.id(), q, m, [e.start(), e.end()]))
                    .is_some()
            {
                return None;
            }
        }
    }
    let (partner, q, m, seam) = other?;
    if id != up && partner != up {
        return None;
    }
    let shift = axis * (d / n.dot(axis));
    // A chord the picked end holds whole, or in part beside the other
    // end, or the vertex where it meets a chord the other holds whole.
    let mut whole = false;
    let mut shared = false;
    let mut tip = false;
    for v in &seam {
        let mut round_wall = false;
        let mut side = false;
        for e in v.edges() {
            tick()?;
            if e.fins().len() != 2 {
                return None;
            }
            for fin in e.fins() {
                let g = b.face(fin.face)?;
                round_wall |= matches!(g.surface(), Surface::Cylinder(_));
                side |= outward_plane(g).is_some_and(|(_, w)| w.dot(axis).abs() <= EPS);
            }
        }
        tip |= round_wall && side;
    }
    for (pair, side) in &ends {
        tick()?;
        let at_seam = pair.iter().any(|v| seam.iter().any(|w| w.id() == v.id()));
        // Before the seam reaches the chord, it shortens an arc on
        // the wall. Only ask the splitter to resolve a near contact
        // if the endpoints of that arc, or of the piece of the chord
        // it meets, approach within a zone.
        let mut crossed = false;
        for (v, far) in [(&pair[0], &pair[1]), (&pair[1], &pair[0])] {
            let h = travel(v.point(), q, m);
            if h >= -zone {
                continue;
            }
            let over = h + shift.dot(m);
            if over >= -round {
                crossed = true;
                break;
            }
            if over < -zone {
                continue;
            }
            // Where the partner is reached along the chord itself, what
            // is left of the chord is the short edge.
            let run = far.point() - v.point();
            crossed |= -over * run.length() <= zone * run.dot(m);
            for e in v.edges() {
                tick()?;
                for u in e.fins() {
                    if let Surface::Cylinder(c) = b.face(u.face)?.surface() {
                        let from = v.point() - c.frame().origin();
                        // Behind the side the arc is cut away, and
                        // no corner of the end stands there.
                        crossed |= short_arc(from, axis, n, m, over, zone)
                            .is_some_and(|step| step.dot(*side) <= 0.);
                    }
                }
            }
        }
        shared |= crossed && at_seam && !tip;
        whole |= if tip { at_seam } else { crossed && !at_seam };
    }
    if !whole && !shared && !tip {
        return None;
    }
    convex(b, tick)?;
    // What the plane asked for leaves of the partner's section of the
    // wall, enclosed: it goes only where all of that is within the
    // resolution.
    let [left, full] = reach(b, (wall, axis), (q, m), to, 0., tick)?;
    // An end that holds none of the chord can go, and leaves the other
    // its whole loop. Where both hold a part, the square end takes the
    // chord whole again when the oblique cut goes.
    let oblique = if id == up { partner } else { id };
    let end = if shared {
        oblique
    } else if whole {
        partner
    } else {
        id
    };
    if left.hi > zone {
        return Some(Event::Lift(end));
    }
    let clear = clear_of(face.surface(), (p, n), d + left.hi, zone, |to| {
        reach(b, (wall, axis), (q, m), to, -2. * zone, tick).map(|[left, _]| left)
    });
    // Silent only where the plane is known to touch the section or miss it.
    let left = if left.hi > 0. {
        Some(closed(wall.wedge([left, full], (q, m), to.1)?))
    } else {
        None
    };
    Some(if end == id {
        Event::Gone(left)
    } else {
        Event::Clear(end, clear?, left)
    })
}

/// The record of a piece left out, from the upper bounds of its area and its volume.
fn closed([area, bound]: [f64; 2]) -> Removed {
    Removed {
        how: Removal::Closed,
        area,
        bound,
        owed: None,
    }
}

/// How far the end `cap` reaches past the plane `to` between the side
/// flats, and how far its whole disk does. Flats are read until the
/// reach is at most `low`.
fn reach(
    b: &Brep,
    (wall, axis): (&Wall, Vec3),
    cap: Side,
    to: Side,
    low: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<[Ivl; 2]> {
    let [full, _] = wall.height(cap, to);
    if !full.is_finite() {
        return None;
    }
    // A side flat can exclude the disk's support point. On the clipped
    // disk the maximum is then at a chord tip. Each flat alone gives an
    // upper bound, also when other cuts shorten its chord.
    let mut left = full;
    for side in b.faces() {
        if left.hi <= low {
            break;
        }
        tick()?;
        let Some(side) = outward_plane(side) else {
            continue;
        };
        if side.1.dot(axis).abs() <= EPS
            && let Some(h) = wall.clipped(cap, to, side)
        {
            left = Ivl::new(left.lo.min(h.lo), left.hi.min(h.hi));
        }
    }
    Some([left, full])
}

/// The plane `surface` moved along its normal by `by`, just past what `reach` measures over a
/// plane, by more than `zone` once it is stored. A stored plane is off by the roundoff of its
/// coordinates, so that is added to the travel, and the plane is read back as it is stored.
fn clear_of(
    surface: &Surface,
    (p, n): Side,
    by: f64,
    zone: f64,
    reach: impl FnOnce(Side) -> Option<Ivl>,
) -> Option<Surface> {
    let by = by + 2. * zone + EPS * (p.to_vec().length() + by.abs());
    let moved = surface
        .transformed(&scx_num::math::Affine::translation(n * by))
        .ok()?
        .0;
    let Surface::Plane(plane) = &moved else {
        return None;
    };
    let z = plane.frame().z().as_vec();
    let m = if z.dot(n) > 0. { z } else { -z };
    (reach((plane.frame().origin(), m))?.hi < -zone).then_some(moved)
}

// Project the partner onto the moving end along the rulings.
// In the radial disk its intersection is a line of constant x.
// Get the change of y from the difference of the squares, then
// lift the displacement back onto the moving end. The step to that
// point, where it is within the zone.
fn short_arc(from: Vec3, axis: Vec3, n: Vec3, m: Vec3, over: f64, zone: f64) -> Option<Vec3> {
    let w = m - n * (m.dot(axis) / n.dot(axis));
    let rate = w.length();
    if rate == 0. || -over > zone * rate {
        return None;
    }
    let across = w / rate;
    let x = from.dot(across);
    let y = from.dot(axis.cross(across));
    let dx = -over / rate;
    let square = -dx * (2. * x + dx);
    let next = y * y + square;
    if next < 0. {
        return None;
    }
    let denom = y + next.sqrt().copysign(y);
    if denom == 0. {
        return None;
    }
    let radial = across * dx + axis.cross(across) * (square / denom);
    let step = radial - axis * (radial.dot(n) / n.dot(axis));
    (step.length() <= zone).then_some(step)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_num::frame::Frame;

    /// At a height of 2^39 stored heights stand 2^-13 apart. The other end's highest point is
    /// 0.75 and a quarter of that up: a plane asked for 2e-5 over it is stored under it.
    #[test]
    fn a_plane_is_clear_of_the_other_end_as_it_is_stored() {
        let (high, zone) = (scx_num::fmath::powi(2., 39), 1e-5);
        let top = 0.75 + scx_num::fmath::powi(2., -15);
        for up in [high, -1.5 * high] {
            let o = Point3::new(0., 0., up);
            let wall = Wall::new(&Frame::new(o, Vec3::Z, Vec3::X).unwrap(), 11.);
            let tilted = (o, Vec3::new(-top / 11., 0., 1.));
            let plane = Surface::Plane(scx_surface::Plane::new(
                Frame::new(o, Vec3::Z, Vec3::X).unwrap(),
            ));
            let reach = |to| wall.height(tilted, to)[0];
            let asked = o + Vec3::Z * (top + 2. * zone);
            assert!(reach((asked, Vec3::Z)).lo > 3e-5);
            let by = reach((o, Vec3::Z)).hi;
            let Some(Surface::Plane(clear)) =
                clear_of(&plane, (o, Vec3::Z), by, zone, |to| Some(reach(to)))
            else {
                panic!()
            };
            assert!(reach((clear.frame().origin(), Vec3::Z)).hi < -zone);
        }
    }

    #[test]
    fn an_end_s_place_holds_wherever_its_chart_starts_along_it() {
        let u = core::f64::consts::FRAC_1_SQRT_2;
        let axis = Vec3::new(u, 0., u);
        let at = Frame::new(Point3::new(-1., 0., 0.), axis, Vec3::Y).unwrap();
        let wall = Wall::new(&at, 11.);
        // The end through (-0.5, 0, 0.5), read against a plane along the bar, 11 off its axis.
        let side = Vec3::new(-u, 0., u);
        let tangent = Point3::new(-0.5, 0., 0.5) + side * 11.;
        for d in [0., 1e9, -1e9] {
            for n in [axis, -axis] {
                let [past, _] = wall.height((Point3::new(d, 0., -d), n), (tangent, side));
                // Enclosed, and by no more than the rounding of a start that far away.
                assert!(past.lo <= 1e-14 && past.hi >= -1e-14, "{past:?}");
                assert!(past.hi - past.lo <= 1e-6, "{past:?}");
            }
        }
    }
}
