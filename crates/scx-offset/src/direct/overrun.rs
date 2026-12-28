// Written for solidcorex. Apache-2.0.
//! A convex round carried on one wall can run out against the other.
//! While any part of the contact line is left the cylinder must be
//! trimmed in place. Once both ends of that line lie outside the fixed
//! wall, the sharp intersection comes first along the moving wall.

use super::{Brep, FaceId, Surface, Vec3};
use scx_brep::{Face, FaceSide};
use scx_num::{
    expansion::{Expansion, difference3, dot3, vec3},
    vector3d::Point3,
};
use scx_surface::Cylinder;
use std::collections::BTreeSet;

type Flat = (Point3, Vec3);

fn flat(face: Face<'_>) -> Option<Flat> {
    let Surface::Plane(p) = face.surface() else {
        return None;
    };
    let n = p.frame().z().as_vec();
    let out = match (
        face.shell(FaceSide::Front).region().is_solid(),
        face.shell(FaceSide::Back).region().is_solid(),
    ) {
        (false, true) => n,
        (true, false) => -n,
        _ => return None,
    };
    Some((p.frame().origin(), out))
}

// Signed height of o + r*m + t*d over a plane, as intercept and slope.
// Keep both exact so a zero at an end needs no extra distance allowance.
fn line((p, n): Flat, o: Point3, r: &Expansion, m: Vec3, d: Vec3) -> (Expansion, Expansion) {
    let n = vec3(n);
    let at = dot3(&difference3(o, p), &n);
    (at.add(&r.mul(&dot3(&vec3(m), &n))), dot3(&vec3(d), &n))
}

pub(super) enum Reach<'a> {
    Trim,
    Spent(&'a (FaceId, Surface), FaceId),
}

/// Where the contact line of an isolated round stands at its two ends.
/// The caller has identified the round and its two supports.
pub(super) fn read<'a>(
    body: &Brep,
    round: FaceId,
    supports: &BTreeSet<FaceId>,
    cylinder: &Cylinder,
    with: &'a [(FaceId, Surface)],
) -> Option<Reach<'a>> {
    let wall = match with {
        [(id, _), _] if *id == round => with.last()?,
        [_, (id, _)] if *id == round => with.first()?,
        _ => return None,
    };
    let (pick, Surface::Plane(target)) = wall else {
        return None;
    };
    if supports.len() != 2 || !supports.contains(pick) {
        return None;
    }
    let fixed = *supports.iter().find(|f| *f != pick)?;
    let stop = flat(body.face(fixed)?)?;
    let (_, before) = flat(body.face(*pick)?)?;
    let face = body.face(round)?;
    let Surface::Cylinder(old) = face.surface() else {
        return None;
    };
    let zone = body.resolution().zone().mm();
    if face.shell(FaceSide::Front).region().is_solid()
        || !face.shell(FaceSide::Back).region().is_solid()
        || face.loops().len() != 1
        || face.uses().take(5).count() != 4
        || (old.radius().mm() - cylinder.radius().mm()).abs() > zone
    {
        return None;
    }
    let mut m = target.frame().z().as_vec();
    if m.dot(before) < 0. {
        m = -m;
    }
    let o = cylinder.frame().origin();
    let d = cylinder.frame().z().as_vec();
    let r = Expansion::of(cylinder.radius().mm());
    let (gap, lean) = line((target.frame().origin(), m), o, &r, m, d);
    if lean.enclosure().mag() > scx_local::TANGENT_ANGLE {
        return None;
    }
    let (rise, grade) = line(stop, o, &r, m, d);
    let mut spent = true;
    let (mut low, mut high) = (None, None);
    for u in face.uses() {
        let peer = u.edge().fins().find(|f| f.face != round)?.face;
        if supports.contains(&peer) {
            continue;
        }
        let (h, s) = line(flat(body.face(peer)?)?, o, &r, m, d);
        let end = match s.sign() {
            1 => &mut high,
            -1 => &mut low,
            _ => return None,
        };
        let t = -h.enclosure() / s.enclosure();
        // The rail still touches the picked plane. Signed distance
        // from the unpicked wall is affine along it, so its smaller
        // endpoint value proves the bound for every section.
        let error = gap.enclosure() + t * lean.enclosure();
        if !t.is_finite() || !error.is_finite() || error.mag() > zone {
            return None;
        }
        // t = -h/s at this stop. Test rise + t*grade without a
        // rounded division, including a contact at exactly zero.
        let side = rise.mul(&s).sub(&grade.mul(&h));
        if !side.enclosure().is_finite() {
            return None;
        }
        if side.sign() * s.sign() < 0 {
            // A transformed axis origin can be rounded a coordinate
            // step short of contact. Bound the strip left on the
            // moving plane, not just its projection on the fixed one.
            // As for the conical land, never spend a modelling zone.
            let p = o + d * t.mid() + m * cylinder.radius().mm();
            let n = stop.1;
            let noise = super::rim::contact_roundoff(p, n, cylinder.radius().mm(), zone);
            let short = (side.enclosure() / s.enclosure()).mag();
            spent &= short <= noise * n.cross(m).length();
        }
        *end = Some(t);
    }
    if low?.hi >= high?.lo {
        return None;
    }
    Some(if spent {
        Reach::Spent(wall, fixed)
    } else {
        Reach::Trim
    })
}

/// Heal just this round, then edit its wall without constraining the
/// other rounds on the part. Keep both histories and close on the
/// actual intersection of the surviving walls.
pub(super) fn sharpen(
    body: &Brep,
    round: FaceId,
    wall: &(FaceId, Surface),
    fixed: FaceId,
    noted: &mut Vec<super::Relied>,
    cx: &mut super::Cx<'_>,
) -> Result<super::Done<super::Moved>, super::OffsetError> {
    use super::{OffsetError, Request, edit, stage, tick, validate};
    use scx_brep::op::{Closure, Mm, UsedUp};
    let mut budget = cx.budget();
    let healed = stage(
        cx,
        &mut budget,
        |cx| {
            scx_local::delete_picks_alone(body, &[round], cx).map_err(|error| match error {
                scx_local::LocalError::Stopped => OffsetError::Stopped,
                other => OffsetError::Local(other),
            })
        },
        |d| Some(&d.report),
    )?;
    let request = Request::Supports(std::slice::from_ref(wall));
    validate(&healed.body, &[wall.0], cx)?;
    let moved = cx.metered(&mut budget, |cx| {
        edit(&healed.body, &[wall.0], request, noted, cx)
    })?;
    let mut done = healed.kind().then(moved);
    let invalid = || super::invalid_corner(round);
    let one = |id| match done.changes.faces.kept(id).as_slice() {
        [f] => Some(*f),
        _ => None,
    };
    let other = one(fixed).ok_or_else(invalid)?;
    let side = done
        .body
        .face(one(wall.0).ok_or_else(invalid)?)
        .ok_or_else(invalid)?;
    let mut meet = None;
    for u in side.uses() {
        tick(cx, &mut budget)?;
        if u.edge().fins().any(|f| f.face == other) {
            let a = u.start().point();
            let at = a + (u.end().point() - a) * 0.5;
            if meet.replace(at).is_some() {
                return Err(invalid());
            }
        }
    }
    let at = meet.ok_or_else(invalid)?;
    done.report.closed.push(Closure {
        faces: vec![UsedUp {
            face: round,
            at: [at.x, at.y, at.z].map(Mm::new),
            met: vec![wall.0, fixed],
            asked: None,
        }],
        after: None,
    });
    Ok(done)
}
