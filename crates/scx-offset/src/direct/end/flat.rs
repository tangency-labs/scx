// Written for solidcorex. Apache-2.0.
//! Moving a flat on a round bar. Its two end chords can disappear
//! together, or one at a time. After the first loss the wall meets the
//! flat along an elliptic arc. Moving back can grow the chord again.

use super::{Brep, FaceId, FaceSide, Surface};
use crate::thin::outward_plane;
use scx_brep::op::{Removal, Removed};
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use support::{Side, Wall};

mod support;

pub(super) enum Event {
    /// Recut only the connected material on the selected bevel.
    Isolated,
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
}

const EPS: f64 = 64. * f64::EPSILON;

/// A bevel can consume the last arc across the end of an outer
/// cylinder. At contact two trim vertices coincide. Beyond it the
/// bevel meets the plane at the other side of the arc instead.
fn passes_arc(
    b: &Brep,
    face: scx_brep::Face<'_>,
    p: Point3,
    n: Vec3,
    d: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    use std::collections::BTreeSet;
    let zone = b.resolution().zone().mm();
    let mut cylinder = None;
    let mut picked = BTreeSet::new();
    for u in face.uses() {
        tick()?;
        let edge = u.edge();
        let wall = b.face(edge.fins().find(|f| f.face != face.id())?.face)?;
        picked.extend(edge.ends());
        match wall.surface() {
            Surface::Cylinder(c)
                if cylinder.replace(wall).is_none()
                    && c.frame().z().as_vec().dot(n).abs() > scx_local::TANGENT_ANGLE
                    && wall.shell(FaceSide::Front).region().is_solid()
                        != (c.sense().sign() > 0.) => {}
            Surface::Plane(pl)
                if pl.frame().z().as_vec().cross(n).length() > scx_local::TANGENT_ANGLE => {}
            _ => return None,
        }
    }
    let wall = cylinder?;
    let mut corners = picked.clone();
    let mut transition = false;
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
        if matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) && d < 0. {
            let (lo, hi) = scx_curve::circle_gap::distance_range(curve, *interval, p, n)?;
            if lo >= d - zone && hi <= zone {
                corners.insert(other.id());
                transition = true;
            }
        }
        if !matches!(curve, Curve::Line(_)) {
            continue;
        }
        // At exact contact the ruling already ends on the picked face
        // and the end wall. On the return stroke extend the ruling to
        // that wall across just the newly introduced straight side.
        let flank = edge.fins().find(|f| f.face != wall.id())?.face;
        let (_, side) = outward_plane(b.face(flank)?)?;
        let run = (joint.point() - other.point()).normalized()?.as_vec();
        if run.dot(n) <= scx_local::TANGENT_ANGLE {
            continue;
        }
        let mut link = None;
        for a in face.uses() {
            tick()?;
            let e = a.edge();
            if e.ends().contains(&joint.id()) && e.fins().any(|f| f.face == flank) {
                link = e.ends().into_iter().find(|&v| v != joint.id());
            }
        }
        for a in face.uses() {
            tick()?;
            let end = a.edge();
            let w = end.fins().find(|f| f.face != face.id())?.face;
            if w == wall.id() || w == flank {
                continue;
            }
            let (origin, m) = outward_plane(b.face(w)?)?;
            if m.dot(run) <= scx_local::TANGENT_ANGLE
                || side.cross(m).length() <= scx_local::TANGENT_ANGLE
            {
                continue;
            }
            let dist = (origin - joint.point()).dot(m) / m.dot(run);
            if (dist.abs() <= zone && end.ends().contains(&joint.id()))
                || (d > 0.
                    && dist > zone
                    && dist * run.dot(n) <= d + zone
                    && link.is_some_and(|v| end.ends().contains(&v)))
            {
                transition = true;
            }
        }
    }
    if !transition {
        return None;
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
        if f.id() != wall.id() && !matches!(f.surface(), Surface::Plane(_)) {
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

/// Read a single trimmed outer cylinder. Healing on an outward
/// stroke also needs two square ends.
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
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    let face = b.face(id)?;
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
            Surface::Cylinder(c) => cylinder = Some(c),
            Surface::Plane(_) if ends.len() < 3 => ends.push(g.id()),
            Surface::Plane(_) => {}
            _ => return None,
        }
    }
    let c = cylinder?;
    if ends.len() >= 3
        && let Some(event) = passes_arc(b, face, from.0, from.1, d, tick)
    {
        return Some(event);
    }

    let axis = c.frame().z().as_vec();
    let r = c.radius().mm();
    let wall = Wall::new(c.frame(), r);
    let (p, n) = from;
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
    let mut caps = [None; 2];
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
                    if end.replace((g.id(), (q, m))).is_some() {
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
    let [Some(a), Some(z)] = caps else {
        return None;
    };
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
    let deep = if d < 0. { to } else { from };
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
        change |= if d > 0. {
            ends.contains(&cap) && h.mid() <= 0.5 * zone
        } else {
            !ends.contains(&cap) && h.mid() >= -0.5 * zone
        };
    }
    // Gone at both ends within the resolution is an event wherever the
    // chord that goes last still stands. All of the enclosure is within
    // it: where the rounding reaches past, the flat stays.
    let gone = d > 0. && left.hi <= zone;
    if !change && !gone {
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
            // A near-axial flat has a shorter projection into the
            // section. Also test the direction bisecting the projected
            // normals. Cross multiply to avoid dividing by a small sine.
            let separate = |u: f64, v: f64| {
                [a.1, z.1]
                    .into_iter()
                    .all(|end| wall.apart(end, deep, other, [u, v], zone))
            };
            let m = other.1;
            if !separate(1., 1.) && !separate(axis.cross(m).length(), axis.cross(n).length()) {
                return None;
            }
        }
    }
    Some(if d < 0. {
        Event::Inward
    } else if gone {
        // Silent only where the plane is known to touch the wall or miss
        // it. Anything else is material the result adds, or may add: its
        // record says so, from above.
        Event::Gone((left.hi > 0.).then(|| {
            let [area, bound] = wall.segment(left, to.1, [a.1, z.1]);
            Removed {
                how: Removal::Closed,
                area,
                bound,
            }
        }))
    } else {
        Event::Shorten
    })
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
        for h in [
            low,
            high,
            (e.start().point() - p).dot(n),
            (e.end().point() - p).dot(n),
        ] {
            hit |= h < -zone && h - d >= -round;
        }
    }
    if !hit || !kept {
        return None;
    }
    convex(b, tick)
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
                ends.push([e.start(), e.end()]);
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
    for pair in &ends {
        tick()?;
        let at_seam = pair.iter().any(|v| seam.iter().any(|w| w.id() == v.id()));
        let passed = pair.iter().any(|v| {
            let h = (v.point() - q).dot(m);
            h < -zone && h + shift.dot(m) >= -round
        });
        shared |= passed && at_seam && !tip;
        whole |= if tip { at_seam } else { passed && !at_seam };
    }
    if !whole && !shared && !tip {
        return None;
    }
    convex(b, tick)?;
    // What the plane asked for leaves of the partner's section of the
    // wall, enclosed: it goes only where all of that is within the
    // resolution.
    let [left, _] = wall.height((q, m), to);
    if !left.is_finite() {
        return None;
    }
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
        wall.height((q, m), to)[0]
    });
    // Silent only where the plane is known to touch the section or miss it.
    let left = (left.hi > 0.).then(|| {
        let [area, bound] = wall.wedge(left, (q, m), to.1);
        Removed {
            how: Removal::Closed,
            area,
            bound,
        }
    });
    Some(if end == id {
        Event::Gone(left)
    } else {
        Event::Clear(end, clear?, left)
    })
}

/// The plane `surface` moved along its normal by `by`, just past what `reach` measures over a
/// plane, by more than `zone` once it is stored. A stored plane is off by the roundoff of its
/// coordinates, so that is added to the travel, and the plane is read back as it is stored.
fn clear_of(
    surface: &Surface,
    (p, n): Side,
    by: f64,
    zone: f64,
    reach: impl FnOnce(Side) -> Ivl,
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
    (reach((plane.frame().origin(), m)).hi < -zone).then_some(moved)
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
            let Some(Surface::Plane(clear)) = clear_of(&plane, (o, Vec3::Z), by, zone, reach)
            else {
                panic!()
            };
            assert!(reach((clear.frame().origin(), Vec3::Z)).hi < -zone);
        }
    }
}
