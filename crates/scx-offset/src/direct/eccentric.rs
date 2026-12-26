// Written for solidcorex. Apache-2.0.
//! Moving a cylindrical wall across a conical bevel can expose a new
//! arc on the end plane. Keep the cone on its own axis. Its intersection
//! with the moved cylinder bounds only the part of the bevel still present.
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Origin, Request, Surface, Vec3};
use crate::thin::outward_plane;
use scx_brep::{
    Face, FaceSide,
    op::{Closure, Mm, Report, UsedUp},
};
use scx_num::{frame::Frame, units::Length};
use std::collections::BTreeMap;

mod disk;

const EPS: f64 = 64. * f64::EPSILON;

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Support {
    Wall,
    Cap(bool),
    Bevel(bool),
}

// The sign identifies the high end even on a reversed chart. Only
// outward radial normals bound the intersection of convex supports.
fn support(f: Face<'_>, z: Vec3) -> Option<Support> {
    let exterior = |sign: f64| {
        f.shell(FaceSide::Back).region().is_solid() == (sign > 0.)
            && f.shell(FaceSide::Front).region().is_solid() == (sign < 0.)
    };
    match f.surface() {
        Surface::Cylinder(c) if exterior(c.sense().sign()) => Some(Support::Wall),
        Surface::Plane(_) => {
            let (_, n) = outward_plane(f)?;
            (n.cross(z).length() <= EPS).then_some(Support::Cap(n.dot(z) > 0.))
        }
        Surface::Cone(c) if exterior(c.sense().sign()) => {
            let axis = c.frame().z().as_vec() * c.sense().sign();
            (axis.cross(z).length() <= EPS).then_some(Support::Bevel(axis.dot(z) * c.slope() < 0.))
        }
        _ => None,
    }
}

struct Frustum {
    frame: Frame,
    radii: [Length; 2],
}

struct Plan {
    sources: BTreeMap<Support, FaceId>,
    wall: Frame,
    radius: Length,
    height: Length,
    bands: Vec<Frustum>,
    span: Length,
    disk: Option<disk::Disk>,
    closed: Vec<(UsedUp, f64)>,
}

fn plan(b: &Brep, ids: &[FaceId], motion: Motion) -> Option<Plan> {
    if b.shells().len() != 2 || b.regions().len() != 2 {
        return None;
    }
    let (wall, cylinder) = b.faces().find_map(|f| match f.surface() {
        Surface::Cylinder(c) => Some((f.id(), c)),
        _ => None,
    })?;
    let z = cylinder.frame().z().as_vec();
    let mut x = cylinder.frame().x().as_vec();
    let zone = b.resolution().zone().mm();
    let mut sources = BTreeMap::new();
    for f in b.faces() {
        let kind = support(f, z)?;
        if sources.insert(kind, f.id()).is_some()
            || (matches!(kind, Support::Bevel(_)) && ids.contains(&f.id()))
        {
            return None;
        }
    }
    let (shift, by) = match motion {
        Motion::Translate(v) => (v, 0.),
        Motion::Offset(d) => (Vec3::ZERO, d.mm()),
        _ => return None,
    };
    let old = cylinder.frame().origin();
    let mut centre = old;
    let mut radius = cylinder.radius().mm();
    if ids.contains(&wall) {
        centre += shift;
        radius += by;
    }
    let cap = |high| {
        let id = *sources.get(&Support::Cap(high))?;
        let (p, n) = outward_plane(b.face(id)?)?;
        let at = if ids.contains(&id) {
            p + shift + n * by
        } else {
            p
        };
        Some((at - centre).dot(z))
    };
    let low = cap(false)?;
    let high = cap(true)?;
    let height = high - low;
    if height <= zone || radius <= zone {
        return None;
    }
    let mut change = false;
    let mut bands = Vec::new();
    let mut disk = None;
    let mut closed = Vec::new();
    let mut start = low;
    let mut end = high;
    for (upper, station) in [(false, low), (true, high)] {
        let Some(&id) = sources.get(&Support::Bevel(upper)) else {
            continue;
        };
        let Surface::Cone(c) = b.face(id)?.surface() else {
            return None;
        };
        let axis = c.frame().z().as_vec() * c.sense().sign();
        let origin = c.frame().origin();
        let distance = (centre - origin).cross(z).length();
        // Use the widest generator for the periodic seams. At the
        // opposite generator the new arc first appears. A seam there
        // would split a vanishingly short boundary at first contact.
        if distance > zone {
            x = z.cross((centre - origin).cross(z)) / distance;
        }
        let previous = (old - origin).cross(z).length();
        let plane = centre + z * station;
        let v = (plane - origin).dot(axis);
        let small = c.radius().mm() + v * c.slope();
        let slope = c.slope().abs();
        let point = origin + axis * v;
        // Certify a full circular section halfway along the bar. At
        // the cap both disks must have interior in common, and the
        // axes must stay parallel over the length of the bar.
        if small <= zone
            || distance + zone >= small + radius
            || small + slope * height * 0.5 <= radius + distance + zone
            || (point - plane).dot(z).abs() + axis.cross(z).length() * height * 2. > zone
        {
            return None;
        }
        let cap_id = *sources.get(&Support::Cap(upper))?;
        let (p, n) = outward_plane(b.face(cap_id)?)?;
        let before = c.radius().mm() + (p - origin).dot(axis) * c.slope();
        // The last point of an eccentric land is on the generator
        // farthest from the cone axis. Once the entire wall disk fits
        // at the cap, it fits at every wider section farther in.
        let reach = radius + distance;
        if small + zone >= reach {
            if distance <= zone || !ids.contains(&cap_id) || ids.contains(&wall) {
                return None;
            }
            let after = (reach - before) / slope;
            let travel = -shift.dot(n) - by;
            let at = old + z * ((p - old).dot(z) - n.dot(z) * after) + x * radius;
            // As for full rings, allow only coordinate rounding at the
            // contact. Bound the shortfall both axially and radially.
            let step = |v: f64| v.abs().next_up() - v.abs();
            let space = step(at.x) * (n.x.abs() + x.x.abs())
                + step(at.y) * (n.y.abs() + x.y.abs())
                + step(at.z) * (n.z.abs() + x.z.abs());
            let noise = (EPS * radius).max(space).min(zone * 1e-4);
            if after.is_finite() && after > 0. && (after - travel) * slope.max(1.) <= noise {
                let used = UsedUp {
                    face: id,
                    at: [at.x, at.y, at.z].map(Mm::new),
                    met: vec![cap_id, wall],
                    asked: None,
                };
                closed.push((used, after));
                if ids.len() == 1 {
                    disk = Some(disk::Disk {
                        wall,
                        cap: cap_id,
                        bevel: id,
                        centre: plane,
                    });
                }
                sources.remove(&Support::Bevel(upper));
                change = true;
                continue;
            }
            return None;
        }
        // A previously opened bevel can close into a full ring again.
        change |= (distance > zone && small + distance >= radius - zone)
            || (previous > zone && before + previous >= cylinder.radius().mm() - zone);
        let inward = if upper { -z } else { z };
        bands.push(Frustum {
            frame: Frame::new(point, inward, x)?,
            radii: [small, small + 2. * height * slope].map(Length::from_mm),
        });
        // Only the cone's narrow end trims this cap. Keep every
        // auxiliary closing plane strictly beyond the requested part.
        if upper {
            end += height * 0.5;
        } else {
            start -= height * 0.5;
        }
    }
    change.then_some(Plan {
        sources,
        wall: Frame::new(centre + z * start, z, x)?,
        radius: Length::from_mm(radius),
        height: Length::from_mm(end - start),
        bands,
        span: Length::from_mm(2. * height),
        disk,
        closed,
    })
}

pub(super) fn trim(
    b: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Request::Motion(motion @ (Motion::Translate(_) | Motion::Offset(_))) = request else {
        return Ok(None);
    };
    if !(4..=5).contains(&b.faces().len()) || ids.len() > 3 {
        return Ok(None);
    }
    let Some(p) = plan(b, ids, motion) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    if let Some(end) = p.disk
        && let Some(cut) = super::end::scan(cx, &mut budget, |tick| end.cut(b, tick))?
    {
        let draft = cut.apply(b, cx)?;
        let (mut body, changes) = draft
            .finish(cx.doc)
            .map_err(|u| OffsetError::Defect(crate::OffsetDefect::Finish(u.cause)))?;
        let pairs = scx_check::pairs_since(&body, b);
        cx.metered(&mut budget, |cx| {
            crate::join::gate_since(b, &mut body, &pairs, &std::collections::BTreeSet::new(), cx)
        })?;
        let mut report = Report::empty(budget.used());
        report.closed = Closure::events(b, p.closed, b.resolution().zone().mm());
        return Ok(Some(Done::new(body, changes, report)));
    }
    let mut solid = cx
        .metered(&mut budget, |cx| {
            scx_make::cylinder(&p.wall, p.radius, p.height, cx)
        })
        .map_err(|e| super::feature::construction(&e))?
        .body;
    let mut report = Report::empty(0);
    for band in p.bands {
        let tool = cx
            .metered(&mut budget, |cx| {
                scx_make::cone(&band.frame, band.radii, p.span, cx)
            })
            .map_err(|e| super::feature::construction(&e))?;
        let step = super::stage(
            cx,
            &mut budget,
            |cx| {
                crate::shell::solid_boolean(
                    &solid,
                    &tool.body,
                    scx_boolean::BooleanOp::Intersect,
                    cx,
                )
                .map_err(OffsetError::Boolean)
            },
            |d| Some(&d.report),
        )?;
        solid = step.body;
        report = report.then(step.report.kind());
    }
    let invalid = || super::topology(ids);
    let mut left = p.sources;
    let mut origins = Vec::new();
    for f in solid.faces() {
        super::tick(cx, &mut budget)?;
        let kind = support(f, p.wall.z().as_vec()).ok_or_else(invalid)?;
        let from = left.remove(&kind).ok_or_else(invalid)?;
        origins.push((f.id(), vec![Origin::Face(from)]));
    }
    if !left.is_empty() {
        return Err(invalid());
    }
    let (mut body, changes) =
        crate::regions::transplant(b, &solid, &origins, cx).map_err(OffsetError::Defect)?;
    cx.metered(&mut budget, |cx| crate::join::gate_moved(&mut body, cx))?;
    report.closed = Closure::events(b, p.closed, b.resolution().zone().mm());
    report.work = budget.used();
    Ok(Some(Done::new(body, changes, report)))
}
