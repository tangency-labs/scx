// Written for solidcorex. Apache-2.0.
//! Moving a flat on a round bar. Its two end chords can disappear
//! together, or one at a time. After the first loss the wall meets the
//! flat along an elliptic arc. Moving back can grow the chord again.

use super::{Brep, FaceId, FaceSide, Surface};
use crate::thin::outward_plane;
use scx_num::{
    expansion::Expansion,
    vector3d::{Point3, Vec3},
};

pub(super) mod net;
mod ring;

pub(super) enum Event {
    Net,
    Ring(Box<scx_brep::Draft>),
    Gone,
    Shorten,
    Advance(Vec3),
    Inward,
    Lift(FaceId),
    PastFlat(FaceId),
}

const EPS: f64 = 64. * f64::EPSILON;

/// A normal offset fixes the plane, not the position of its chart
/// along it. Rounding three world coordinates independently can lose
/// enough of the stroke to miss the next contact. Solve the residual
/// along each coordinate and use only a strictly closer placement.
/// Never shift the chart by a zone or change an explicit support.
pub(super) fn displacement(p: Point3, n: Vec3, d: f64, zone: f64) -> Vec3 {
    let delta = n * d;
    let residual = |v: Vec3| d - ((p + v) - p).dot(n);
    let error = residual(delta);
    let mut best = delta;
    for (axis, w) in [(Vec3::X, n.x), (Vec3::Y, n.y), (Vec3::Z, n.z)] {
        if w != 0. {
            let correction = error / w;
            if correction.abs() < zone {
                let trial = delta + axis * correction;
                if residual(trial).abs() < residual(best).abs() {
                    best = trial;
                }
            }
        }
    }
    best
}

// A plane's chart origin can lie far along it. Carry the differences
// and products together until the comparison or the axial division.
fn projection(x: Point3, p: Point3, n: Vec3) -> Expansion {
    let term = |a, b, w| Expansion::difference(a, b).mul(&Expansion::of(w));
    term(x.x, p.x, n.x)
        .add(&term(x.y, p.y, n.y))
        .add(&term(x.z, p.z, n.z))
}

/// Subtracting world coordinates first can round a short chord away
/// when a replacement chart starts far along the plane. Round only
/// the normal component, after the tangential terms cancel.
pub(super) fn travel(target: Point3, old: Point3, n: Vec3) -> f64 {
    projection(target, old, n).quotient(&Expansion::of(1.))
}

fn cap_centre(o: Point3, axis: Vec3, p: Point3, n: Vec3) -> Point3 {
    o + axis * projection(p, o, n).quotient(&Expansion::of(axis.dot(n)))
}

/// Compare (x - p) . n + span <= d + slack without losing the last chord.
fn at_support(x: Point3, p: Point3, n: Vec3, span: f64, d: f64, slack: f64) -> bool {
    projection(x, p, n)
        .add(&Expansion::difference(span, d))
        .sub(&Expansion::of(slack))
        .sign()
        <= 0
}

fn spacing(x: Point3, n: Vec3, r: f64, zone: f64) -> f64 {
    let noise = (EPS * r).min(zone * 1e-6);

    // Translating a bar rounds the centre of each disk to world
    // coordinates before the support comparison. Account for one
    // representable step projected onto the normal, never a full
    // zone. A large translation along the flat must not count.
    let step = |t: f64| t.abs().next_up() - t.abs();
    let spacing = step(x.x) * n.x.abs() + step(x.y) * n.y.abs() + step(x.z) * n.z.abs();
    noise.max(spacing.min(zone * 1e-4))
}

/// A sphere has a single support value in the direction of the cut.
/// On a frustum the support is affine in the axial station, so its
/// two end disks suffice. Only handle a flat isolated from all other
/// side cuts. The existing wall repair can then recover the stock.
fn outer_flat(
    b: &Brep,
    id: FaceId,
    wall: scx_brep::Face<'_>,
    p: Point3,
    n: Vec3,
    d: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    if d <= 0. {
        return None;
    }
    let zone = b.resolution().zone().mm();
    let (sense, axis) = match wall.surface() {
        Surface::Sphere(s) => (s.sense().sign(), None),
        Surface::Cone(c) => (c.sense().sign(), Some(c.frame().z().as_vec())),
        _ => return None,
    };
    let patch = |f: scx_brep::Face<'_>| {
        f.surface() == wall.surface()
            && f.shell(FaceSide::Front).region().is_solid() != (sense > 0.)
            && f.shell(FaceSide::Back).region().is_solid() == (sense > 0.)
    };
    let reach = |m: Vec3| axis.map_or_else(|| m.length(), |a| a.cross(m).length());
    let mut caps = [None; 2];
    if let Surface::Cone(c) = wall.surface() {
        let a = axis?;
        let o = c.frame().origin();
        for f in b.faces() {
            tick()?;
            if f.id() == id || patch(f) {
                continue;
            }
            let (q, m) = outward_plane(f)?;
            if a.cross(m).length() > EPS {
                continue;
            }
            let h = (q - o).dot(m) / a.dot(m);
            let r = c.radius().mm() + c.slope() * h;
            let end = caps.get_mut(usize::from(a.dot(m) > 0.))?;
            if !r.is_finite() || r <= zone || end.replace((f.id(), o + a * h, r)).is_some() {
                return None;
            }
        }
        let [Some(lo), Some(hi)] = caps else {
            return None;
        };
        if (hi.1 - lo.1).dot(a) <= zone {
            return None;
        }
    }
    let clear = |x: Point3, r: f64, tick: &mut dyn FnMut() -> Option<()>| {
        if (p - x).dot(n) <= zone {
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
            if caps.iter().flatten().any(|c| c.0 == f.id()) {
                continue;
            }
            let (q, m) = outward_plane(f)?;
            // A point in both removed caps would exceed the support
            // in the sum direction. This gap is affine on the cone.
            let gap = (p - x).dot(n) + (q - x).dot(m) - r * reach(n + m);
            if !gap.is_finite() || gap <= zone {
                return None;
            }
        }
        Some(at_support(x, p, n, r * reach(n), d, spacing(x, n, r, zone)))
    };
    if let Surface::Sphere(s) = wall.surface() {
        return clear(s.frame().origin(), s.radius().mm(), tick)?.then_some(Event::Gone);
    }
    let mut gone = true;
    let mut change = false;
    for (cap, x, r) in caps.into_iter().flatten() {
        let reached = clear(x, r, tick)?;
        gone &= reached;
        if reached {
            for u in b.face(id)?.uses() {
                tick()?;
                change |= u.edge().fins().any(|fin| fin.face == cap);
            }
        }
    }
    if gone {
        Some(Event::Gone)
    } else {
        change.then_some(Event::Shorten)
    }
}

/// Read a single trimmed outer cylinder. Healing on an outward
/// stroke also needs two square ends.
/// At a cap centre x the last point in direction n is at signed height
/// (x-p).n + r |axis x n|. Between the caps this bound is affine.
pub(super) fn event(
    b: &Brep,
    id: FaceId,
    p: Point3,
    n: Vec3,
    (d, destination, recovered): (f64, Point3, bool),
    moving: Option<(FaceId, Point3)>,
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
            Surface::Nurbs(_) if moving.is_none() && d > 0. => return Some(Event::Net),
            Surface::Torus(_) if moving.is_none() => {
                return ring::restore(b, id, g, p, n, d, tick).map(|r| Event::Ring(Box::new(r)));
            }
            Surface::Cylinder(c) => cylinder = Some(c),
            Surface::Cone(c)
                if moving.is_none() && c.frame().z().as_vec().cross(n).length() <= EPS =>
            {
                return rim(b, id, g, p, n, d, tick);
            }
            Surface::Cone(_) | Surface::Sphere(_) if moving.is_none() => {
                return outer_flat(b, id, g, p, n, d, tick);
            }
            Surface::Plane(_) if ends.len() < 3 => ends.push(g.id()),
            Surface::Plane(_) => {}
            _ => return None,
        }
    }
    let c = cylinder?;
    let axis = c.frame().z().as_vec();
    let r = c.radius().mm();
    let o = c.frame().origin();
    let zone = b.resolution().zone().mm();
    let span = r * axis.cross(n).length();
    if ends.is_empty() {
        return None;
    }
    let noise = (EPS * r).min(zone * 1e-6);
    let slack = |x: Point3, n: Vec3| spacing(x, n, r, zone);
    // The same contact can occur in a later edit of the cap alone.
    // If its disk loses an oblique flat's chord, evaluate the flat
    // against the moved disk with its own support held still.
    if moving.is_none() && d > zone && axis.cross(n).length() <= EPS {
        // Use the same final disk and support comparison as below.
        // Subtracting the stroke from an already rounded centre can
        // classify the same contact differently after a translation.
        let centre = cap_centre(o, axis, destination, n);
        for &side in &ends {
            let (q, m) = outward_plane(b.face(side)?)?;
            if m.dot(n) < -EPS
                && m.cross(n).length() > EPS
                && at_support(
                    centre,
                    q,
                    m,
                    r * axis.cross(m).length(),
                    0.,
                    slack(centre, m),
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
                if d < 0. {
                    continue;
                }
                if m.cross(axis).length() <= EPS {
                    let centre = |p: Point3| cap_centre(o, axis, p, m);
                    let x = if let Some((end, target)) = moving
                        && g.id() == end
                    {
                        original = Some(centre(q));
                        centre(target)
                    } else {
                        centre(q)
                    };
                    let end = caps.get_mut(usize::from(m.dot(axis) > 0.))?;
                    if end.replace((g.id(), x)).is_some() {
                        return None;
                    }
                }
            }
            _ => return None,
        }
    }
    if d < 0. {
        return inward(b, id, p, n, d, noise, tick);
    }
    let [Some(a), Some(z)] = caps else {
        return None;
    };
    // Both chord tests use the *final* axial interval. The old
    // end also participates in the clearance test below.
    if moving.is_some_and(|(end, _)| !ends.contains(&end))
        || moving.is_some()
            && (original.is_none()
                || (z.1 - a.1).dot(axis) <= zone
                || ends.iter().any(|&e| e != a.0 && e != z.0))
    {
        return None;
    }
    let up = if n.dot(axis) > 0. { z.0 } else { a.0 };
    if ends.len() > 2 || ends.iter().any(|&e| e != a.0 && e != z.0) {
        return lift(b, id, up, d, (o, r), tick);
    }
    if span <= zone {
        return None;
    }
    let mut gone = true;
    let mut change = false;
    // Permit roundoff in the cap support comparison, never a modelling
    // tolerance of travel before contact.
    for (cap, x) in [a, z] {
        let h = (x - p).dot(n) + span;
        if !h.is_finite() || h >= span {
            return None;
        }
        let reached = at_support(x, p, n, span, d, slack(x, n));
        gone &= reached;
        change |= ends.contains(&cap) && reached;
    }
    if !change && moving.is_some() {
        return None;
    }
    if !change && !recovered && !shared_tip(b, id, tick)? {
        return lift(b, id, up, d, (o, r), tick);
    }
    // Other flats must miss the entire swept segment. A point cut
    // by both planes would exceed the disk's support in their summed
    // direction. Prove separation at both ends of the original cut.
    for g in b.faces() {
        tick()?;
        if [id, a.0, z.0].contains(&g.id()) {
            continue;
        }
        if let Some((q, m)) = outward_plane(g) {
            // A near-axial flat has a shorter projection into the
            // section. Also test the direction bisecting the projected
            // normals. Cross multiply to avoid dividing by a small sine.
            let separate = |u: f64, v: f64| {
                let reach = r * axis.cross(n * u + m * v).length();
                [a.1, z.1].into_iter().chain(original).all(|x| {
                    let gap = (p - x).dot(n) * u + (q - x).dot(m) * v - reach;
                    gap.is_finite() && gap > zone
                })
            };
            if !separate(1., 1.) && !separate(axis.cross(m).length(), axis.cross(n).length()) {
                return None;
            }
        }
    }
    if gone {
        return Some(Event::Gone);
    }
    // A split builds both solids. Near the last support its discarded
    // sliver can be thinner than the intersection bands, although the
    // chord and the elliptic arc on the retained wall are distinct.
    // Establish the one-chord topology inside its open interval first.
    // The other flats have just been proved clear for the entire sweep.
    let end = if up == z.0 { z.1 } else { a.1 };
    let step = (z.1 - a.1).dot(n).abs().min(d) * 0.25;
    if change && step > zone && at_support(end, p, n, span, d, step) {
        // The provisional plane is between one and two steps from
        // the last support and strictly past the first. Only the
        // requested plane will be used as the final support.
        return Some(Event::Advance(-n * step));
    }
    Some(Event::Shorten)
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
    noise: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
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
            hit |= h < -zone && h - d >= -noise;
        }
    }
    if !kept || (!hit && !shared_tip(b, id, tick)?) {
        return None;
    }
    convex(b, tick)?;
    Some(Event::Inward)
}

/// On a convex bar with a tapering end, a cap section is a disk
/// clipped by fixed axial planes. The radius is affine until the
/// cylinder is reached. A wall can enter at tangency or at a vertex
/// shared with another wall. Going out, a chord disappears when
/// the disk no longer reaches the closest point of that segment.
fn rim(
    b: &Brep,
    id: FaceId,
    rim: scx_brep::Face<'_>,
    p: Point3,
    n: Vec3,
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
    let noise = (EPS * r).min(zone * 1e-6);
    let mut hit = false;
    let mut base = false;
    let mut barrel = false;
    for f in b.faces() {
        tick()?;
        let sense = match f.surface() {
            Surface::Cone(_) if f.id() == rim.id() => c.sense().sign(),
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
                    hit |= d < 0. && h >= r - noise && h <= target + noise;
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
            hit |= h < -zone && h - d >= -noise;
            hit |= h.abs() <= noise && v.edges().take(4).count() == 4;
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
            let nearest = if (z - a).dot(a) > 0. {
                a.length()
            } else if (a - z).dot(z) > 0. {
                z.length()
            } else {
                a.dot(m).abs()
            };
            hit |= nearest >= target - noise;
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
    disk: (Point3, f64),
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    let face = b.face(id)?;
    let (_, axis) = outward_plane(b.face(up)?)?;
    let (p, n) = outward_plane(face)?;
    let zone = b.resolution().zone().mm();
    if n.dot(axis) <= n.cross(axis).length() {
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
    let (o, r) = disk;
    let noise = (EPS * r).min(zone * 1e-6);
    let mut passed = false;
    let mut shared = false;
    // At a tip one plane owns the full chord. The other meets
    // the side only at this vertex, with no common edge yet.
    let mut tip = false;
    for v in seam {
        let mut wall = false;
        let mut side = false;
        for e in v.edges() {
            tick()?;
            if e.fins().len() != 2 {
                return None;
            }
            for fin in e.fins() {
                let g = b.face(fin.face)?;
                wall |= matches!(g.surface(), Surface::Cylinder(_));
                side |= outward_plane(g).is_some_and(|(_, w)| w.dot(axis).abs() <= EPS);
            }
        }
        tip |= wall && side;
    }
    for pair in ends {
        tick()?;
        if pair.iter().any(|v| {
            let h = (v.point() - q).dot(m);
            h < -zone && h + shift.dot(m) >= -noise
        }) {
            passed = true;
            shared |= pair.iter().any(|v| seam.iter().any(|w| w.id() == v.id()));
        }
    }
    if !passed && !tip {
        return None;
    }
    convex(b, tick)?;
    // On the partner plane the component of n along m is
    // constant. Bound the remaining radial term on the disk.
    let x = o + axis * ((q - o).dot(m) / axis.dot(m));
    let radial = n - m * (n.dot(axis) / m.dot(axis));
    let center = (x - p).dot(n);
    let reach = radial.length();
    let mut limit = center + r * reach;
    // When both planes already own part of this chord, the
    // oblique cut ends on the side. Lift that cut to recover
    // the complete chord of the square end. Lifting the square
    // end instead can leave two continuations of the side loop.
    let oblique = if id == up { partner } else { id };
    let remove = if shared && !tip { oblique } else { up };
    if id == up || remove == id {
        // A side flat can exclude the disk's support point. Project
        // its constraint onto the disk along the partner plane, just
        // as for n. On the clipped disk the maximum is then at a
        // chord tip. Each flat alone gives an upper bound, also
        // when other cuts shorten its chord.
        for side in b.faces() {
            if limit - d <= noise {
                break;
            }
            tick()?;
            let Some((point, w)) = outward_plane(side) else {
                continue;
            };
            if w.dot(axis).abs() > EPS {
                continue;
            }
            let a = w - m * (w.dot(axis) / m.dot(axis));
            let length = a.length();
            let h = (point - x).dot(w) / length;
            let normal = a / length;
            let along = normal.dot(radial);
            if h.abs() < r && r * along > h * reach {
                let half = ((r - h) * (r + h)).sqrt();
                limit = limit.min(center + h * along + half * normal.cross(radial).length());
            }
        }
        if limit - d <= noise {
            return Some(Event::Gone);
        }
    }
    Some(Event::Lift(remove))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_cap_centre_is_independent_of_the_chart_origin() {
        let u = core::f64::consts::FRAC_1_SQRT_2;
        let axis = Vec3::new(u, 0., u);
        let o = Point3::new(-1., 0., 0.);
        let target = Point3::new(-0.5, 0., 0.5);
        for d in [0., 1e9, -1e9] {
            let p = Point3::new(d, 0., -d);
            for n in [axis, -axis] {
                let centre = cap_centre(o, axis, p, n);
                assert!((centre - target).length() <= 4. * f64::EPSILON);
            }
        }
    }

    #[test]
    fn moving_the_plane_origin_along_the_flat_does_not_spend_the_last_chord() {
        let unit = core::f64::consts::FRAC_1_SQRT_2;
        let n = Vec3::new(unit, 0., unit);
        let x = Point3::new(-unit, 0., -unit);
        for distance in [0., 1e8, -1e8] {
            let p = Point3::new(distance, 0., -distance);
            assert!(!at_support(x, p, n, 2., 1. - 1e-10, 2. * EPS));
            assert!(at_support(x, p, n, 2., 1., 2. * EPS));
        }
    }

    #[test]
    fn an_offset_can_recover_displacement_lost_by_rounding_the_chart() {
        let p = Point3::new(630000., -220500., 693000.);
        let n = Vec3::new(0.8, 0., 0.6);
        let d = 0.5;
        let v = displacement(p, n, d, 1e-5);
        let error = |u: Vec3| (d - ((p + u) - p).dot(n)).abs();
        assert!(error(v) < error(n * d));
        assert!((v - n * d).length() < 1e-9);
    }
}
