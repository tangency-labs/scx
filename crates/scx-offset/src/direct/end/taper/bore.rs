// Written for solidcorex. Apache-2.0.
//! A countersink shifted sideways can run out on one side of the
//! hole. Its two closed rims then become two arcs meeting at their
//! ends. The old seam cannot be stretched into that boundary.
use super::super::flat::support::{V, add, cross, dot, length, mul, plus, scaled, stored, sub};
use super::{Brep, EdgeId, FaceId, FaceSide, Surface};
use scx_num::expansion::Expansion;
use scx_num::fmath::hypot;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Plane};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Ring {
    Full,
    Touch,
    Open,
}

pub(super) struct Mouth {
    pub wall: FaceId,
    pub lips: Vec<EdgeId>,
    pub rim: EdgeId,
    pub state: Ring,
}

/// A single band bounded by one edge on the lid and a chain on
/// the cylindrical bore, which may be split at the wall seam. Skip only a seam used twice by the band itself.
pub(super) fn read(
    b: &Brep,
    bevel: FaceId,
    lid: FaceId,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Mouth> {
    let band = b.face(bevel)?;
    let Surface::Cone(c) = band.surface() else {
        return None;
    };
    if band.loops().len() != 1
        || band.shell(FaceSide::Front).region().is_solid() != (c.sense().sign() > 0.)
    {
        return None;
    }
    let mut rim = None;
    let mut wall = None;
    let mut lips = Vec::new();
    for u in band.uses() {
        tick()?;
        let e = u.edge();
        if e.fins().len() != 2 {
            return None;
        }
        let Some(side) = e.fins().find(|f| f.face != bevel) else {
            continue;
        };
        let closed = e.start().id() == e.end().id();
        if side.face == lid {
            if rim.replace((e.id(), closed)).is_some() {
                return None;
            }
        } else {
            if wall.replace(side.face).is_some_and(|id| id != side.face) {
                return None;
            }
            lips.push(e.id());
        }
    }
    let (rim, closed) = rim?;
    let wall = wall?;
    let side = b.face(wall)?;
    let Surface::Cylinder(w) = side.surface() else {
        return None;
    };
    if side.shell(FaceSide::Front).region().is_solid() != (w.sense().sign() > 0.) {
        return None;
    }
    // At an internal tangency the two rims share a vertex, but
    // the bore and the lid do not yet share an arc.
    let mut state = Ring::Open;
    if closed {
        state = Ring::Full;
        let v = b.edge(rim)?.start().id();
        for &id in &lips {
            tick()?;
            let e = b.edge(id)?;
            if e.start().id() == v || e.end().id() == v {
                state = Ring::Touch;
                break;
            }
        }
    }
    Some(Mouth {
        wall,
        lips,
        rim,
        state,
    })
}

/// Test the bore at the cap, where the cone is widest. A leaning
/// cap changes the cone radius across the rim. Bound that change
/// over the whole disk, including the offset of the axes. Resolve
/// a close call by bounding the extreme point on the bore.
fn target(
    w: &Cylinder,
    c: &Cone,
    p: &Plane,
    n: Vec3,
    zone: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Ring> {
    let z = c.frame().z().as_vec();
    let m = p.frame().z().as_vec();
    let k = c.slope() * c.sense().sign();
    if z.cross(w.frame().z().as_vec()).length() > 64. * f64::EPSILON
        || m.dot(z).abs() <= 0.5
        || m.cross(n).length() > 64. * f64::EPSILON
        || z.dot(n) * k <= 0.
    {
        return None;
    }
    let meet = Meet::new(w, c, p);
    let radius = meet.radius;
    let z = stored(z);
    let m = stored(m);
    let off = length(meet.across).div_ulp(length(z));
    let r = Ivl::from(w.radius().mm());
    if !off.is_finite() || off.hi >= r.lo - zone {
        return None;
    }
    let far = add(r, off);
    let lean = length(cross(m, z)).div_ulp(dot(m, z)).mag();
    let variation = mul(mul(far, lean.into()), k.abs().into());
    let slack = 128. * f64::EPSILON * (1. + k.abs()) * (off.hi + far.hi + radius.mag());
    let clearance = zone * scx_num::vector3d::sqrt(1. + k * k) + slack;
    let band = add(variation, clearance.into()).hi;
    let near = sub(r, off);
    if !radius.is_finite() || !band.is_finite() {
        return None;
    }
    if far.hi + band < radius.lo {
        return Some(Ring::Full);
    }
    if near.hi + band >= radius.lo {
        return None;
    }
    if far.lo > radius.hi + band {
        return Some(Ring::Open);
    }
    // The rounding of the stored places counts, or far from the origin no
    // move would ever meet the bore.
    let placed = meet.rounding(w, c, p);
    if lean > 64. * f64::EPSILON {
        // Along a leaning cap the axes' distance counts by its slope too.
        let placed = placed * (1. + k.abs() * lean);
        let square = |v| scaled(cross(z, v), Ivl::from(1.).div_ulp(dot(z, z)));
        let q = square(meet.across);
        let t = scaled(square(cross(m, z)), Ivl::from(k).div_ulp(dot(m, z)));
        let reach = reach(q, t, r, tick)?;
        if add(reach, clearance.into()).hi < radius.lo {
            return Some(Ring::Full);
        }
        if sub(reach, clearance.into()).lo > radius.hi {
            return Some(Ring::Open);
        }
        // Both lengths must be known to less than the places are rounded by.
        if (reach.hi - reach.lo) + (radius.hi - radius.lo) <= placed
            && reach.lo <= radius.hi + placed
            && reach.hi >= radius.lo - placed
            && slack + placed < zone
        {
            return Some(Ring::Touch);
        }
        return None;
    }
    // The projected end is a circle. Do not turn a small overlap
    // into a contact by comparing with the modelling resolution.
    // What the two lengths are not known by must be less than the rounding
    // of the places, or their overlap says nothing.
    let known = (far.hi - far.lo) + (radius.hi - radius.lo) <= placed;
    let meets = far.lo <= radius.hi + placed && far.hi >= radius.lo - placed;
    if known && meets && slack + placed < zone {
        return Some(Ring::Touch);
    }
    None
}

/// Where the bore's axis meets the cap, seen from the cone's stored point.
/// Worked out exactly from the stored numbers and rounded once at the end:
/// a cap's point moved along the cap, or a bore's along its axis, drops out.
struct Meet {
    /// The cone's radius where its own axis meets the cap.
    radius: Ivl,
    /// From the cone's point to the meeting place, crossed with the cone's axis.
    across: V,
    /// From the cone's point to the meeting place.
    gap: V,
    /// The meeting place itself.
    at: [f64; 3],
}

impl Meet {
    fn new(w: &Cylinder, c: &Cone, p: &Plane) -> Self {
        type E3 = [Expansion; 3];
        let of = |v: Vec3| [v.x, v.y, v.z].map(Expansion::of);
        let from = |a: Point3, b: Point3| {
            [(b.x, a.x), (b.y, a.y), (b.z, a.z)].map(|(b, a)| Expansion::difference(b, a))
        };
        let dot = |[a, b, c]: &E3, [x, y, z]: &E3| a.mul(x).add(&b.mul(y)).add(&c.mul(z));
        let (cone, bore, cap) = (c.frame(), w.frame(), p.frame());
        let [z, axis, m] = [cone, bore, cap].map(|f| of(f.z().as_vec()));
        // R + k h for the height h = (P - C).m / z.m of the cap, all over z.m.
        let over = dot(&z, &m);
        let k = Expansion::of(c.slope() * c.sense().sign());
        let radius = Expansion::of(c.radius().mm())
            .mul(&over)
            .add(&k.mul(&dot(&from(cone.origin(), cap.origin()), &m)))
            .enclosure()
            .div_ulp(over.enclosure());
        // Times `by`, or there would be a quotient to round.
        let by = dot(&axis, &m);
        let way = dot(&from(bore.origin(), cap.origin()), &m);
        let [x, y, u] = from(cone.origin(), bore.origin());
        let [i, j, l] = &axis;
        let gap = [(x, i), (y, j), (u, l)].map(|(g, a)| g.mul(&by).add(&a.mul(&way)));
        let [x, y, u] = &gap;
        let [i, j, l] = &z;
        let minor =
            |a: &Expansion, b: &Expansion, c: &Expansion, d: &Expansion| a.mul(b).sub(&c.mul(d));
        let across = [minor(y, l, u, j), minor(u, i, x, l), minor(x, j, y, i)];
        let o = cone.origin();
        let [x, y, u] = &gap;
        let at = [(o.x, x), (o.y, y), (o.z, u)].map(|(o, g)| Expansion::of(o).mul(&by).add(g));
        let by = by.enclosure();
        let whole = |g: &Expansion| g.enclosure().div_ulp(by);
        Self {
            radius,
            across: across.each_ref().map(whole),
            gap: gap.each_ref().map(whole),
            at: at.each_ref().map(|g| whole(g).mid()),
        }
    }

    /// What the rounding of stored places may move a contact by. The contact
    /// lies within the bore's radius of the meeting place. Each coordinate
    /// there counts by its part along the cap's normal, which moves the cone's
    /// radius, and across the axis, which moves the axes apart, once for each
    /// of the two surfaces that meet so.
    fn rounding(&self, w: &Cylinder, c: &Cone, p: &Plane) -> f64 {
        let z = c.frame().z().as_vec();
        let m = p.frame().z().as_vec();
        let r = w.radius().mm();
        let across = [hypot(z.y, z.z), hypot(z.x, z.z), hypot(z.x, z.y)];
        let sum = |by: [f64; 3]| -> f64 {
            self.at
                .iter()
                .zip(by)
                .map(|(x, by)| (x.abs() + r) * by.abs())
                .sum()
        };
        let height = sum([m.x, m.y, m.z]) / m.dot(z).abs();
        8. * f64::EPSILON * (c.slope().abs() * height + sum(across))
    }
}

/// In the plane normal to the axis, q is the offset of the axes and
/// t the gradient of the loss of cone radius on the cap. On the bore,
/// x = q + r u for unit u. Writing |x| = max v.x over unit v gives
/// max (|x| + t.x) = max ((v+t).q + r|v+t|).
///
/// For any s > 0, |v+t| <= (s + (1+2v.t+|t|²)/s)/2. The resulting
/// linear function is largest along q + r t/s. Its value bounds the
/// maximum from above. Evaluating the original function at that same
/// direction bounds it from below. Iteration just tightens the bounds:
/// no decision relies on convergence. The best s is |v+t| for its own v; the
/// steps go to it by the secant, as plain ones may take hundreds. The direction
/// is a plain vector and not made unit, so it carries no rounding of its own.
fn reach(q: V, t: V, r: Ivl, tick: &mut dyn FnMut() -> Option<()>) -> Option<Ivl> {
    let constant = add(1.0.into(), dot(t, t));
    let offset = dot(q, t);
    let mut s = 1.;
    let mut last: Option<(f64, f64)> = None;
    let mut best = Ivl::whole();
    for _ in 0..12 {
        tick()?;
        let at = Ivl::from(s);
        let axis = plus(q, scaled(t, r.div_ulp(at)));
        let upper = add(
            add(length(axis), offset),
            mul(mul(0.5.into(), r), add(at, constant.div_ulp(at))),
        );
        let v = axis.map(|x| Ivl::from(x.mid()));
        let size = length(v);
        if !size.is_finite() || size.lo <= 0. {
            return None;
        }
        let next = length(plus(v, scaled(t, size)));
        let lower = add(add(dot(v, q), mul(r, next)).div_ulp(size), offset);
        if !lower.is_finite() || !upper.is_finite() {
            return None;
        }
        best = Ivl::new(best.lo.max(lower.lo), best.hi.min(upper.hi));
        let plain = next.div_ulp(size).mid();
        if !plain.is_finite() || plain <= 0. || plain == s {
            break;
        }
        // Any s > 0 will do. One far off the plain step is not taken.
        let secant = last.map_or(plain, |(from, to)| {
            s + (plain - s) / (1. - (plain - to) / (s - from))
        });
        last = Some((s, plain));
        s = if secant > 0.25 * plain && secant < 4. * plain {
            secant
        } else {
            plain
        };
    }
    (best.lo <= best.hi).then_some(best)
}

/// A subdivision of the lip alone does not establish a seam.
/// Require two uses of the same wall at the common endpoint.
fn split_at_seam(b: &Brep, mouth: &Mouth, tick: &mut dyn FnMut() -> Option<()>) -> Option<bool> {
    let [a, d] = mouth.lips[..] else {
        return Some(false);
    };
    let (a, d) = (b.edge(a)?, b.edge(d)?);
    for v in [a.start(), a.end()] {
        if v.id() != d.start().id() && v.id() != d.end().id() {
            continue;
        }
        for e in v.edges() {
            tick()?;
            if e.fins().len() == 2 && e.fins().all(|u| u.face == mouth.wall) {
                return Some(true);
            }
        }
    }
    Some(false)
}

/// At the wall's chart seam the cap can change from meeting the
/// cone to meeting the cylinder directly, even with both rims open.
/// The lower chain must then split or rejoin at the seam.
fn seam_on_cone(w: &Cylinder, c: &Cone, p: &Plane, zone: f64) -> Option<bool> {
    let z = stored(c.frame().z().as_vec());
    let m = stored(p.frame().z().as_vec());
    let axis = stored(w.frame().z().as_vec());
    // From where the axis meets the cap, out to the seam and along it.
    let out = scaled(stored(w.frame().x().as_vec()), w.radius().mm().into());
    let at = plus(Meet::new(w, c, p).gap, out);
    let h = sub(0.0.into(), dot(out, m)).div_ulp(dot(axis, m));
    let point = plus(at, scaled(axis, h));
    let k = c.slope() * c.sense().sign();
    let radius = add(c.radius().mm().into(), mul(dot(point, z), k.into()));
    let radial = length(cross(point, z)).div_ulp(length(z));
    let slack =
        128. * f64::EPSILON * (1. + k.abs()) * (length(at).hi + h.mag() + radial.hi + radius.mag());
    let clearance = zone * scx_num::vector3d::sqrt(1. + k * k) + slack;
    let gap = sub(radius, radial);
    if !gap.is_finite() {
        return None;
    }
    if gap.lo > clearance {
        Some(true)
    } else if gap.hi < -clearance {
        Some(false)
    } else {
        None
    }
}

/// Whether both corners of an open mouth on a square cap lie nearer to their
/// own new place than to the other corner's. The ordinary replacement ends an
/// edge at the crossing nearest its old end, and does not close where the
/// mouth has turned so far that this is the other corner. In doubt, `false`.
/// All is measured from where the bore's axis meets the cap, before and after,
/// so it does not matter which points of the cap and the axes are stored.
fn corners_keep(
    corners: [Point3; 2],
    [old, w]: [&Cylinder; 2],
    [before, c]: [&Cone; 2],
    p: &Plane,
    zone: f64,
) -> bool {
    let z = c.frame().z().as_vec();
    if z.cross(p.frame().z().as_vec()).length() > 64. * f64::EPSILON {
        return false;
    }
    let (was, now) = (Meet::new(old, before, p), Meet::new(w, c, p));
    let turned = |m: &Meet| {
        let [x, y, u] = m.across.map(Ivl::mid);
        Vec3::new(x, y, u)
    };
    // `f` lies along the cap across the line of the axes, `e` along it.
    let across = turned(&now);
    let d = across.length();
    let f = across * (1. / d);
    let e = f.cross(z);
    let (r, rim) = (w.radius().mm(), now.radius.mid());
    let x = (r * r + d * d - rim * rim) / (2. * d);
    let y = scx_num::vector3d::sqrt(r * r - x * x);
    corners.iter().all(|q| {
        let from = |m: &Meet| Vec3::new(q.x - m.at[0], q.y - m.at[1], q.z - m.at[2]);
        let side = turned(&was).dot(from(&was)).signum();
        let v = from(&now);
        let (along, across) = (v.dot(e) - x, v.dot(f) * side);
        // Not a number where the circles do not cross.
        hypot(along, across + y) - hypot(along, across - y) > zone
    })
}

pub(super) fn event(
    b: &Brep,
    bevel: FaceId,
    lid: FaceId,
    cut: &Surface,
    end: &Surface,
    wall: Option<(FaceId, Cylinder)>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<(Mouth, Ring)> {
    let mouth = read(b, bevel, lid, tick)?;
    let Surface::Cylinder(old_wall) = b.face(mouth.wall)?.surface() else {
        return None;
    };
    let w = match &wall {
        Some((id, to)) if *id == mouth.wall && to.sense() == old_wall.sense() => to,
        Some(_) => return None,
        None => old_wall,
    };
    let (Surface::Cone(c), Surface::Plane(p)) = (cut, end) else {
        return None;
    };
    let Surface::Plane(old) = b.face(lid)?.surface() else {
        return None;
    };
    if old.frame().z().as_vec().dot(p.frame().z().as_vec()) <= 0. {
        return None;
    }
    let (_, n) = crate::thin::outward_plane(b.face(lid)?)?;
    let next = target(w, c, p, n, b.resolution().zone().mm(), tick)?;
    if mouth.state == next {
        if next != Ring::Open || wall.is_none() {
            return None;
        }
        let was = split_at_seam(b, &mouth, tick)?;
        let Surface::Cone(before) = b.face(bevel)?.surface() else {
            return None;
        };
        let zone = b.resolution().zone().mm();
        if was != seam_on_cone(old_wall, before, old, zone)? || was == seam_on_cone(w, c, p, zone)?
        {
            return None;
        }
        // perf: where the lower edge is a single one and every corner finds its own
        // place again, the ordinary replacement builds the same body in half
        // the time. An edge split at the seam it does not always follow.
        if let &[_] = &mouth.lips[..]
            && old == p
        {
            let rim = b.edge(mouth.rim)?;
            let ends = [rim.start().point(), rim.end().point()];
            if corners_keep(ends, [old_wall, w], [before, c], p, zone) {
                return None;
            }
        }
    }
    if b.lumps().take(2).count() != 1 {
        return None;
    }
    Some((mouth, next))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    /// A bore of 3 and a 45 degree cone of 3.5 at the cap, `d` off its axis.
    /// The bore stays inside the rim by 1e-6 or 1e-9, or passes it by as much,
    /// or meets it, wherever the cap and the bore have their stored points.
    #[test]
    fn a_far_stored_point_makes_no_contact() {
        let mm = Length::from_mm;
        let at = |x: f64, z: f64| Frame::new(Point3::new(x, 0., z), Vec3::Z, Vec3::X).unwrap();
        let told = |d: f64, cap: f64, bore: f64| {
            let w = Cylinder::new(at(0., bore), mm(3.), Sense::Forward).unwrap();
            let c = Cone::new(
                at(d, 0.),
                mm(3.5),
                core::f64::consts::FRAC_PI_4,
                Sense::Forward,
            );
            let p = Plane::new(at(cap, 0.));
            target(&w, &c.unwrap(), &p, Vec3::Z, 1e-5, &mut || Some(()))
        };
        let far = 1_073_741_824.;
        for (step, places) in [
            (1. / 1_048_576., [(0., 0.), (far, 0.), (-far, 0.)]),
            (1. / 1_073_741_824., [(0., 0.), (far, 0.), (0., 1_048_576.)]),
        ] {
            for (cap, bore) in places {
                assert!(told(0.5 - step, cap, bore).is_none(), "{step} {cap} {bore}");
                assert!(matches!(told(0.5, cap, bore), Some(Ring::Touch)));
                assert!(told(0.5 + step, cap, bore).is_none(), "{step} {cap} {bore}");
            }
        }
    }

    /// The bore's axis leans by 2^-47 and its stored point lies 2^20 down.
    /// At the cap it stands 2^-27 aside, and the contact goes with it.
    #[test]
    fn a_far_point_on_a_leaning_axis_moves_the_contact() {
        let mm = Length::from_mm;
        let step = 1. / 134_217_728.;
        let told = |d: f64| {
            let lean = Vec3::new(step / 1_048_576., 0., 1.);
            let low = Point3::new(0., 0., -1_048_576.);
            let w = Frame::new(low, lean, Vec3::X).unwrap();
            assert_eq!(w.z().as_vec().x, lean.x);
            let w = Cylinder::new(w, mm(3.), Sense::Forward).unwrap();
            let at = |x: f64| Frame::new(Point3::new(x, 0., 0.), Vec3::Z, Vec3::X).unwrap();
            let turn = core::f64::consts::FRAC_PI_4;
            let c = Cone::new(at(d), mm(3.5), turn, Sense::Forward).unwrap();
            target(&w, &c, &Plane::new(at(0.)), Vec3::Z, 1e-5, &mut || Some(()))
        };
        assert!(told(0.5).is_none());
        assert!(matches!(told(0.5 + step), Some(Ring::Touch)));
        assert!(told(0.5 + 2. * step).is_none());
    }

    /// The cone's point stands 2^20 over the cap and its radius is 2^20 + 3.5
    /// there. The stored slope is a last bit under 1, so at the cap the radius
    /// is 1.2e-10 over 3.5, far more than places round by: no contact.
    #[test]
    fn a_radius_known_less_well_than_the_places_makes_no_contact() {
        let mm = Length::from_mm;
        let at = |x: f64, z: f64| Frame::new(Point3::new(x, 0., z), Vec3::Z, Vec3::X).unwrap();
        let w = Cylinder::new(at(0., 0.), mm(3.), Sense::Forward).unwrap();
        let (up, turn) = (1_048_576., core::f64::consts::FRAC_PI_4);
        let c = Cone::new(at(0.5, up), mm(up + 3.5), turn, Sense::Forward).unwrap();
        assert_eq!(
            target(
                &w,
                &c,
                &Plane::new(at(0., 0.)),
                Vec3::Z,
                1e-5,
                &mut || Some(())
            ),
            None
        );
    }

    /// The bore of 3 and the cone of 3.5, all along (1, 1, 0). The cap's point
    /// runs along the cap and the bore's along its axis, both without rounding.
    #[test]
    fn a_far_point_on_a_turned_cap_or_axis_makes_no_contact() {
        let mm = Length::from_mm;
        let at = |o: Point3| Frame::new(o, Vec3::new(1., 1., 0.), Vec3::Z).unwrap();
        let told = |d: f64, cap: Point3, bore: Point3| {
            let w = Cylinder::new(at(bore), mm(3.), Sense::Forward).unwrap();
            let turn = core::f64::consts::FRAC_PI_4;
            let c = Cone::new(at(Point3::new(0., 0., d)), mm(3.5), turn, Sense::Forward).unwrap();
            let p = Plane::new(at(cap));
            target(&w, &c, &p, p.frame().z().as_vec(), 1e-5, &mut || Some(()))
        };
        let o = Point3::ORIGIN;
        let (a, b) = (1_073_741_824., 1_048_576.);
        for (step, cap, bore) in [
            (1. / b, o, o),
            (1. / b, Point3::new(a, -a, 0.), o),
            (1. / b, Point3::new(-a, a, 0.), o),
            (1. / a, o, o),
            (1. / a, o, Point3::new(b, b, 0.)),
            (1. / a, o, Point3::new(-b, -b, 0.)),
        ] {
            assert_eq!(told(0.5 - step, cap, bore), None, "{cap:?} {bore:?}");
            assert_eq!(told(0.5, cap, bore), Some(Ring::Touch), "{cap:?} {bore:?}");
            assert_eq!(told(0.5 + step, cap, bore), None, "{cap:?} {bore:?}");
        }
    }

    /// Whichever point of a cap or of an axis is stored, the answer stays. In
    /// each of 240 trials the points moved without rounding give what the near ones
    /// give. Those that rounding takes off the cap or the axis, by less than
    /// the step beside the contact, never make one.
    #[test]
    fn the_stored_point_of_a_cap_or_an_axis_does_not_matter() {
        let mm = Length::from_mm;
        let o = Point3::ORIGIN;
        for i in 0..240_i32 {
            let part = |k: i32| f64::from((i * k + 5) % 23 - 11);
            let dir = Vec3::new(part(7), part(13), part(9) + 0.5);
            let base = Frame::new(o, dir, Vec3::new(part(3) + 0.25, part(5), part(11))).unwrap();
            let (z, x) = (base.z().as_vec(), base.x().as_vec());
            let y = z.cross(x);
            let flip = |on: bool| if on { -1. } else { 1. };
            let put = |q: Vec3, s: f64| Frame::new(o + q, z * s, x).unwrap();
            let told = |d: f64, cap: Vec3, bore: Vec3| {
                let w = put(bore, flip(i % 2 == 1));
                let w = Cylinder::new(w, mm(3.), Sense::Forward).unwrap();
                let turn = core::f64::consts::FRAC_PI_4;
                let c = Cone::new(put(x * d, 1.), mm(3.5), turn, Sense::Forward).unwrap();
                let p = Plane::new(put(cap, flip(i % 3 == 1)));
                target(&w, &c, &p, z, 1e-5, &mut || Some(()))
            };
            let near = Vec3::new(0., 0., 0.);
            // As stored: a frame makes its axis unit again.
            let n = put(near, flip(i % 3 == 1)).z().as_vec();
            let axis = put(near, flip(i % 2 == 1)).z().as_vec();
            let (fine, wide) = (1. / 1_073_741_824., 1. / 1_048_576.);
            let far = scx_num::fmath::powi(2., 8 + i % 23);
            for (d, want) in [
                (0.2, Some(Ring::Full)),
                (0.5 - wide, None),
                (0.5 - fine, None),
                (0.5, Some(Ring::Touch)),
                (0.5 + fine, None),
                (0.5 + wide, None),
                (0.8, Some(Ring::Open)),
            ] {
                assert_eq!(told(d, near, near), want, "{i} {d}");
                // Square to the stored normal, and along the stored axis, to the last digit.
                for q in [
                    Vec3::new(n.y, -n.x, 0.),
                    Vec3::new(0., n.z, -n.y),
                    Vec3::new(-n.z, 0., n.x),
                ] {
                    for by in [far, -far] {
                        assert_eq!(told(d, q * by, near), want, "{i} {d} cap {by}");
                        assert_eq!(told(d, near, axis * by), want, "{i} {d} bore {by}");
                        assert_eq!(told(d, q * by, axis * -by), want, "{i} {d} both {by}");
                    }
                }
            }
            for (step, far) in [(wide, 1e8), (fine, 1e5)] {
                let (s, c) = scx_num::fmath::sin_cos(f64::from(i));
                let (cap, bore) = ((x * c + y * s) * far, z * (far * s));
                for d in [0.5 - step, 0.5 + step] {
                    assert_eq!(told(d, cap, bore), None, "{i} {d} {far}");
                }
            }
        }
    }

    /// A cap leaning by 1 in 32, the cone's point in it or 2^20 over it. The
    /// clearance at the far side is i/2^32, and with the point far away also
    /// what the stored slope lacks of 1 over that height, 1.2e-10. So the far
    /// cone meets the bore in no row: it is clear of it at i = 0 and past it at -1.
    #[test]
    fn a_leaning_cap_is_met_only_where_both_lengths_are_known() {
        let mm = Length::from_mm;
        let at = |x: f64, z: f64| Frame::new(Point3::new(x, 0., z), Vec3::Z, Vec3::X).unwrap();
        let w = Cylinder::new(at(0., 0.), mm(3.), Sense::Forward).unwrap();
        let m = Vec3::new(-1. / 32., 0., 1.);
        let p = Plane::new(Frame::new(Point3::ORIGIN, m, Vec3::Y).unwrap());
        for (high, met) in [(0., Some(Ring::Touch)), (1_048_576., None)] {
            for i in -3..=3_i32 {
                let radius = high + 3.593_75 + f64::from(i) / 4_294_967_296.;
                let turn = core::f64::consts::FRAC_PI_4;
                let c = Cone::new(at(0.5, high), mm(radius), turn, Sense::Forward).unwrap();
                let told = target(&w, &c, &p, p.frame().z().as_vec(), 1e-5, &mut || Some(()));
                assert_eq!(told, if i == 0 { met } else { None }, "{high} {i}");
            }
        }
    }

    /// Contacts on caps that lean every way: each is met, and 2^-30 to either side none is. With the cap's or the bore's
    /// point moved along its cap or axis by a stored length nothing changes.
    /// The farthest place of the rim is asked of a fine search, not of `reach`.
    #[test]
    fn a_leaning_contact_does_not_ask_which_points_are_stored() {
        use scx_num::fmath::sin_cos;
        let mm = Length::from_mm;
        for i in 0..60_i32 {
            let (s, c) = sin_cos(f64::from(i));
            let (lean, d) = match i % 6 {
                0 => (0.02, 0.2),
                1 => (0.1, 0.5),
                2 => (0.3, 1.4),
                3 => (0.3, 2.5),
                4 => (0.02, 1.4),
                _ => (0.1, 2.5),
            };
            let m = Vec3::new(-lean * c, -lean * s, 1.);
            let p = Frame::new(Point3::ORIGIN, m, Vec3::Y).unwrap();
            let n = p.z().as_vec();
            // On x = (3 cos a, 3 sin a) the cap stands at lean (c, s).x.
            let loss = |a: f64| {
                let (sin, cos) = sin_cos(a);
                hypot(3. * cos - d, 3. * sin) - lean * 3. * (c * cos + s * sin)
            };
            let (mut best, mut step) = (0., 0.1);
            for j in 0..64 {
                let a = f64::from(j) * 0.1;
                if loss(a) > loss(best) {
                    best = a;
                }
            }
            for _ in 0..60 {
                step *= 0.5;
                for a in [best - step, best + step] {
                    if loss(a) > loss(best) {
                        best = a;
                    }
                }
            }
            let told = |by: f64, cap: Vec3, bore: f64| {
                let at = |q: Vec3| Frame::new(Point3::ORIGIN + q, Vec3::Z, Vec3::X).unwrap();
                let w = Cylinder::new(at(Vec3::Z * bore), mm(3.), Sense::Forward).unwrap();
                let turn = core::f64::consts::FRAC_PI_4;
                let c = Cone::new(at(Vec3::X * d), mm(loss(best) + by), turn, Sense::Forward);
                let p = Plane::new(Frame::new(Point3::ORIGIN + cap, m, Vec3::Y).unwrap());
                target(&w, &c.unwrap(), &p, n, 1e-5, &mut || Some(()))
            };
            let near = Vec3::new(0., 0., 0.);
            let fine = 1. / 1_073_741_824.;
            for (by, want) in [(0., Some(Ring::Touch)), (fine, None), (-fine, None)] {
                assert_eq!(told(by, near, 0.), want, "{i} {by}");
                for far in [1_048_576., -1_073_741_824.] {
                    let q = Vec3::new(n.z, 0., -n.x) * far;
                    assert_eq!(told(by, q, 0.), want, "{i} {by} cap {far}");
                    assert_eq!(told(by, near, far), want, "{i} {by} bore {far}");
                }
            }
        }
    }

    /// A bore of 3 turns 2.95 while the cone goes about it, on an axis along
    /// (1, 1, 0). At 30 degrees the corners keep their places, at 45 not,
    /// with the points of the cap, the bores or the cones near or far.
    #[test]
    fn far_stored_points_do_not_move_the_corners() {
        let mm = Length::from_mm;
        let base = Frame::new(Point3::ORIGIN, Vec3::new(1., 1., 0.), Vec3::Z).unwrap();
        let (z, x) = (base.z().as_vec(), base.x().as_vec());
        let y = z.cross(x);
        let put = |q: Vec3| Frame::new(Point3::ORIGIN + q, z, x).unwrap();
        let far = 1_048_576.;
        let bore = |r: f64, up: f64| {
            Cylinder::new(put(Vec3::new(up, up, 0.)), mm(r), Sense::Forward).unwrap()
        };
        let cone = |deg: f64, up: f64| {
            let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
            let turn = core::f64::consts::FRAC_PI_4;
            let q = (x * c + y * s) * 0.6 + z * up;
            Cone::new(put(q), mm(3.5 + up), turn, Sense::Forward).unwrap()
        };
        let along = 2.89 / 3.6;
        let ends = [1., -1.].map(|side| {
            let side = side * scx_num::vector3d::sqrt(1. - along * along);
            Point3::ORIGIN + (x * -along + y * side) * 3.
        });
        for turn in [30., -30., 36.6, 36.61, 45., -45., 90.] {
            let keep = f64::abs(turn) < 36.603;
            for (cap, up, high) in [
                (0., 0., 0.),
                (far, 0., 0.),
                (0., far, 0.),
                (-far, -far, 0.),
                (0., 0., far),
                (far, -far, far),
            ] {
                let p = Plane::new(put(Vec3::new(cap, -cap, 0.)));
                let (old, w) = (bore(3., up), bore(2.95, -up));
                let (before, c) = (cone(0., high), cone(turn, high));
                let told = corners_keep(ends, [&old, &w], [&before, &c], &p, 1e-5);
                assert_eq!(told, keep, "{turn} {cap} {up} {high}");
            }
        }
    }
}
