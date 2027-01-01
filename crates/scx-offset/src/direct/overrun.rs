// Written for solidcorex. Apache-2.0.
//! A convex round carried on one wall can run out against the other.
//! While any part of the contact line is left the cylinder must be
//! trimmed in place. Once both ends of that line lie outside the fixed
//! wall, or inside it by less than the resolution, the sharp
//! intersection comes first along the moving wall.

use super::rim::{contact_roundoff, spacing};
use super::{Brep, FaceId, Motion, Surface, Vec3};
use scx_brep::{Face, FaceSide};
use scx_num::{
    expansion::difference3,
    frame::Frame,
    interval::Ivl,
    trig::Trig,
    vector3d::{Point3, UnitVec3},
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

fn ivl(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// `q - p`, enclosed: as narrow far from the origin as near it.
fn between(q: Point3, p: Point3) -> Vec3<Ivl> {
    let [x, y, z] = difference3(q, p).map(|e| e.enclosure());
    Vec3::new(x, y, z)
}

/// `v` turned by `angle` about `axis`, enclosed.
fn turned(v: Vec3<Ivl>, axis: UnitVec3, angle: f64) -> Option<Vec3<Ivl>> {
    let k = ivl(axis.as_vec()).unit()?;
    let (s, c) = Ivl::from(angle).sin_cos();
    let along = k * k.dot(v);
    Some(along + (v - along) * c + k.cross(v) * s)
}

/// The line along which a round touches the plane carried with it: the points `from + by + t * dir`.
/// `from` is a stored point and `by` is short, so that a height over a plane near by does not lose the
/// width of a coordinate step far from the origin.
struct Contact {
    from: Point3,
    by: Vec3<Ivl>,
    dir: Vec3<Ivl>,
}

impl Contact {
    /// Of a round on `axis`, a plane of the outward normal `n` touching it.
    fn of(axis: &Frame, radius: f64, n: Vec3) -> Self {
        Self {
            from: axis.origin(),
            by: ivl(n) * Ivl::from(radius),
            dir: ivl(axis.z().as_vec()),
        }
    }

    /// Where `by` takes it: what the motion promises, not what the surfaces it is stored as say. Those
    /// are rounded to a coordinate step, wider than the resolution is fine far enough out.
    fn moved(self, by: Motion) -> Option<Self> {
        let turn = |point, axis, angle, shift| {
            Some(Self {
                from: point,
                by: turned(between(self.from, point) + self.by, axis, angle)? + ivl(shift),
                dir: turned(self.dir, axis, angle)?,
            })
        };
        match by {
            Motion::Translate(v) => Some(Self {
                by: self.by + ivl(v),
                ..self
            }),
            Motion::Rotate { point, axis, angle } => turn(point, axis, angle, Vec3::ZERO),
            Motion::TurnThenShift {
                point,
                axis,
                angle,
                shift,
            } => turn(point, axis, angle, shift),
            Motion::Offset(_) => None,
        }
    }

    /// Its height over a plane at `t = 0`, and the slope along it.
    fn over(&self, (p, n): Flat) -> [Ivl; 2] {
        let n = ivl(n);
        [(between(self.from, p) + self.by).dot(n), self.dir.dot(n)]
    }

    /// How far inside `wall` it is where it meets `end`.
    fn inside(&self, wall: Flat, end: Flat) -> Ivl {
        let ([h, s], [rise, grade]) = (self.over(end), self.over(wall));
        grade * (h / s) - rise
    }

    /// Its height over `lid` where it meets `end`.
    fn off(&self, lid: Flat, end: Flat) -> Ivl {
        let ([h, s], [gap, lean]) = (self.over(end), self.over(lid));
        gap - lean * (h / s)
    }
}

/// A round of which a strip about as wide as the resolution is left at an end.
pub(super) struct Hair {
    pub(super) round: FaceId,
    /// The surface the round is put on in place of the moved one, whose rounding took the strip below the
    /// resolution where the motion leaves that much: the same moved in by no more than [`PLACED`] lets it.
    pub(super) put: Option<Surface>,
}

pub(super) enum Reach<'a> {
    /// Trimmed in place. A `Hair` is to be held to the body built.
    Trim(Option<Hair>),
    Spent(&'a (FaceId, Surface), FaceId),
    /// The motion does not take the round away, and no stored surface within [`PLACED`] of the motion leaves
    /// a strip sure to be an edge: too far out, or the motion is not known that finely.
    Unplaced,
}

/// The coordinate steps by which a strip read from the surfaces and one between two stored corners may
/// differ: two for each corner. A strip over the resolution by that is an edge, and is left as it is.
const SURE: f64 = 4.;

/// The steps over the resolution at which a round is put in that has less than [`SURE`]: the least at which
/// the check tells the arcs across the strip from edges too short as well. It encloses them to a few steps.
const CLEAR: f64 = 8.;

/// How far a round put in along its plane may stand from where the motion takes it, as a share of the
/// resolution: 1e-9 mm. What storing it adds and what is not known of the motion count as well, so
/// neither a body far out nor a surface whose frame stands far off gets more.
const PLACED: f64 = 1e-4;

/// An end of the round: the plane it stops at, and what is left there of the strip.
struct End {
    plane: Flat,
    /// The strip the motion promises, along the carried plane; without a motion the stored one.
    promised: Ivl,
    /// No thinner than the resolution.
    stays: bool,
    /// The strip a round put in is to leave ([`CLEAR`]).
    enough: f64,
    /// A coordinate step at the corners.
    step: f64,
}

/// `cylinder` moved `by` along `inward`, a direction of the carried plane `lid`, which is what the strip over
/// `stop` lacks of [`End::enough`] at an end where it stays, and by the next steps where storing it takes
/// some of that away. `None` unless the first that leaves enough stands within [`PLACED`] of the motion at
/// both ends and as close to `lid`: every strip is read again from the surface as stored.
fn placed(
    cylinder: &Cylinder,
    (inward, scale): (Vec3, f64),
    (lid, stop): (Flat, Flat),
    ends: &[End],
    (mut by, zone): (f64, f64),
) -> Option<Surface> {
    let most = PLACED * zone;
    let r = cylinder.radius().mm();
    for _ in 0..8 {
        let map = scx_num::math::Affine::translation(inward * by);
        let to = Surface::Cylinder(*cylinder).transformed(&map).ok()?.0;
        let Surface::Cylinder(put) = &to else {
            return None;
        };
        let line = Contact::of(put.frame(), r, lid.1);
        let (mut lacks, mut step) = (0_f64, 0_f64);
        for end in ends {
            let left = line.inside(stop, end.plane) / Ivl::from(scale);
            let off = (left - end.promised).mag();
            if off.max(line.off(lid, end.plane).mag()) > most || off.is_nan() {
                return None;
            }
            if end.stays && left.lo < end.enough {
                lacks = lacks.max(end.enough - left.lo);
                step = step.max(end.step);
            }
        }
        if lacks <= 0. {
            return Some(to);
        }
        // Less than half a step may be lost again.
        by += lacks.max(0.5 * step);
    }
    None
}

/// Where the contact line of an isolated round stands at its two ends.
/// The caller has identified the round and its two supports.
///
/// With a motion `by`, whose stored surfaces `with` are, what is left is read from the motion. Without
/// one the surfaces are what was asked for.
pub(super) fn read<'a>(
    body: &Brep,
    round: FaceId,
    supports: &BTreeSet<FaceId>,
    cylinder: &Cylinder,
    (with, by): (&'a [(FaceId, Surface)], Option<Motion>),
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
    let r = cylinder.radius().mm();
    let stored = Contact::of(cylinder.frame(), r, m);
    let asked = match by {
        Some(by) => Some(Contact::of(old.frame(), old.radius().mm(), before).moved(by)?),
        None => None,
    };
    let [gap, lean] = stored.over((target.frame().origin(), m));
    if lean.mag() > scx_local::TANGENT_ANGLE {
        return None;
    }
    // A strip lies along the carried plane, at this sine to the wall.
    let scale = stop.1.cross(m).length();
    // In from the wall along the carried plane.
    let inward = (m * stop.1.dot(m) - stop.1) / scale;
    let (mut hair, mut thin) = (false, false);
    let mut ends = Vec::new();
    let mut short = 0_f64;
    let (mut low, mut high) = (None, None);
    for u in face.uses() {
        let peer = u.edge().fins().find(|f| f.face != round)?.face;
        if supports.contains(&peer) {
            continue;
        }
        let end = flat(body.face(peer)?)?;
        let [h, s] = stored.over(end);
        let side = if s.lo > 0. {
            &mut high
        } else if s.hi < 0. {
            &mut low
        } else {
            return None;
        };
        let t = -h / s;
        // The rail still touches the picked plane. Signed distance
        // from the unpicked wall is affine along it, so its smaller
        // endpoint value proves the bound for every section.
        let error = gap + t * lean;
        let left = stored.inside(stop, end);
        let promised = asked.as_ref().map_or(left, |a| a.inside(stop, end));
        if !(t.is_finite() && error.is_finite() && left.is_finite() && promised.is_finite())
            || error.mag() > zone
        {
            return None;
        }
        hair |= left.mag() < 2. * zone * scale;
        // The round goes only where the strip is thinner than the
        // resolution at both ends, so all along. One of just the
        // resolution stays (D190): the numbers asked for are themselves
        // rounded, which is all the allowance is for. What a motion lost
        // on the way is in the width of `promised`.
        let at = cylinder.frame().origin() + cylinder.frame().z().as_vec() * t.mid() + m * r;
        let noise = 4. * contact_roundoff(at, stop.1, r, zone);
        let step = spacing(at, inward).max(f64::EPSILON * r);
        let end = End {
            plane: end,
            promised: promised / Ivl::from(scale),
            stays: promised.hi >= (zone - noise) * scale,
            enough: zone + CLEAR * step,
            step,
        };
        // It stays, and what it is stored as may be less.
        if end.stays && by.is_some() {
            let left = left.lo / scale;
            thin |= left < zone + SURE * step;
            short = short.max(end.enough - left);
        }
        ends.push(end);
        *side = Some(t);
    }
    if low?.hi >= high?.lo {
        return None;
    }
    if !ends.iter().any(|e| e.stays) {
        return Some(Reach::Spent(wall, fixed));
    }
    let put = if thin {
        let lid = (target.frame().origin(), m);
        match placed(cylinder, (inward, scale), (lid, stop), &ends, (short, zone)) {
            Some(to) => Some(to),
            None => return Some(Reach::Unplaced),
        }
    } else {
        None
    };
    let hair = hair || put.is_some();
    Some(Reach::Trim(hair.then_some(Hair { round, put })))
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
    let local = |error| match error {
        scx_local::LocalError::Stopped => OffsetError::Stopped,
        other => OffsetError::Local(other),
    };
    let (healed, left) = stage(
        cx,
        &mut budget,
        |cx| scx_local::delete_as_step(body, &[round], cx).map_err(local),
        |d| Some(&d.0.report),
    )?;
    let request = Request::Supports(std::slice::from_ref(wall));
    validate(&healed.body, &[wall.0], cx)?;
    let moved = cx.metered(&mut budget, |cx| {
        edit(&healed.body, &[wall.0], request, noted, cx)
    })?;
    // the sharp corner is read where the wall has come to (row PF13934)
    cx.metered(&mut budget, |cx| left.hold(&moved.body, &moved.changes, cx))
        .map_err(local)?;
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

#[cfg(test)]
mod tests;
