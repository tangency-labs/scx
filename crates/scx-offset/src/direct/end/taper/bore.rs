// Written for solidcorex. Apache-2.0.
//! A countersink shifted sideways can run out on one side of the
//! hole. Its two closed rims then become two arcs meeting at their
//! ends. The old seam cannot be stretched into that boundary.
use super::super::flat::support::{add, between, cross, dot, length, mul, stored};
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
/// over the whole disk, including the offset of the axes. Only
/// handle tangency for a square cap, to rounding alone.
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
    let band = add(
        variation,
        (zone * scx_num::vector3d::sqrt(1. + k * k) + slack).into(),
    )
    .hi;
    let near = super::super::flat::support::sub(r, off);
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
    // The projected end is a circle. Do not turn a small overlap
    // into a contact by comparing with the modelling resolution.
    if lean <= 64. * f64::EPSILON && far.lo <= radius.hi && far.hi >= radius.lo && slack < zone {
        return Some(Ring::Touch);
    }
    None
}

pub(super) fn event(
    b: &Brep,
    bevel: FaceId,
    lid: FaceId,
    cut: &Surface,
    end: &Surface,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<(Mouth, Ring)> {
    let mouth = read(b, bevel, lid, tick)?;
    let Surface::Cylinder(w) = b.face(mouth.wall)?.surface() else {
        return None;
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
    if mouth.state == next || b.lumps().take(2).count() != 1 {
        return None;
    }
    Some((mouth, next))
}
