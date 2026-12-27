// Written for solidcorex. Apache-2.0.
//! A countersink shifted sideways can run out on one side of the
//! hole. Its two closed rims then become two arcs meeting at their
//! ends. The old seam cannot be stretched into that boundary.
use super::super::flat::support::{
    V, add, between, cross, dot, length, mul, plus, scaled, stored, sub,
};
use super::{Brep, EdgeId, FaceId, FaceSide, Surface};
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_surface::{Cone, Cylinder, Plane};

#[derive(PartialEq, Eq)]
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
fn target(w: &Cylinder, c: &Cone, p: &Plane, n: Vec3, zone: f64) -> Option<Ring> {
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
    let z = stored(z);
    let m = stored(m);
    let origin = c.frame().origin();
    let h = dot(between(origin, p.frame().origin()), m).div_ulp(dot(m, z));
    let radius = add(c.radius().mm().into(), mul(h, k.into()));
    let gap = between(origin, w.frame().origin());
    let off = length(cross(gap, z)).div_ulp(length(z));
    let r = Ivl::from(w.radius().mm());
    if !off.is_finite() || off.hi >= r.lo - zone {
        return None;
    }
    let far = add(r, off);
    let lean = length(cross(m, z)).div_ulp(dot(m, z)).mag();
    let variation = mul(mul(far, lean.into()), k.abs().into());
    let slack =
        128. * f64::EPSILON * (1. + k.abs()) * (length(gap).hi + h.mag() + far.hi + radius.mag());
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
    if lean > 64. * f64::EPSILON {
        let project = |v| scaled(cross(z, cross(v, z)), Ivl::from(1.).div_ulp(dot(z, z)));
        let q = project(gap);
        let t = scaled(project(m), Ivl::from(k).div_ulp(dot(m, z)));
        let reach = reach(q, t, r)?;
        if add(reach, clearance.into()).hi < radius.lo {
            return Some(Ring::Full);
        }
        if sub(reach, clearance.into()).lo > radius.hi {
            return Some(Ring::Open);
        }
        if reach.hi - reach.lo <= slack
            && reach.lo <= radius.hi
            && reach.hi >= radius.lo
            && slack < zone
        {
            return Some(Ring::Touch);
        }
        return None;
    }
    // The projected end is a circle. Do not turn a small overlap
    // into a contact by comparing with the modelling resolution.
    if far.lo <= radius.hi && far.hi >= radius.lo && slack < zone {
        return Some(Ring::Touch);
    }
    None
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
/// no decision relies on convergence.
fn reach(q: V, t: V, r: Ivl) -> Option<Ivl> {
    let constant = add(1.0.into(), dot(t, t));
    let offset = dot(q, t);
    let mut s = Ivl::from(1.);
    let mut best = Ivl::whole();
    for _ in 0..12 {
        let axis = plus(q, scaled(t, r.div_ulp(s)));
        let size = length(axis);
        if !size.is_finite() || size.lo <= 0. {
            return None;
        }
        let upper = add(
            add(size, offset),
            mul(mul(0.5.into(), r), add(s, constant.div_ulp(s))),
        );
        let v = scaled(axis, Ivl::from(1.).div_ulp(size));
        let next = length(plus(v, t));
        let lower = add(add(dot(v, q), offset), mul(r, next));
        if !lower.is_finite() || !upper.is_finite() {
            return None;
        }
        best = Ivl::new(best.lo.max(lower.lo), best.hi.min(upper.hi));
        if !next.is_finite() || next.lo <= 0. || next.mid() == s.lo {
            break;
        }
        s = Ivl::from(next.mid());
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
    let base = c.frame().origin();
    let z = stored(c.frame().z().as_vec());
    let m = stored(p.frame().z().as_vec());
    let axis = stored(w.frame().z().as_vec());
    let at = plus(
        between(base, w.frame().origin()),
        scaled(stored(w.frame().x().as_vec()), w.radius().mm().into()),
    );
    let h = sub(dot(between(base, p.frame().origin()), m), dot(at, m)).div_ulp(dot(axis, m));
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
    let next = target(w, c, p, n, b.resolution().zone().mm())?;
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
    }
    if b.lumps().take(2).count() != 1 {
        return None;
    }
    Some((mouth, next))
}
