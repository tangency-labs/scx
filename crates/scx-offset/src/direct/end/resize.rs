// Written for solidcorex. Apache-2.0.
//! Recut a flat when resizing the wall takes one end chord off a bar.
//! At contact its two vertices become one. Beyond contact the two
//! wall arcs meet each other before the opposite end.
use super::{Brep, Cx, Done, FaceId, FaceSide, Moved, OffsetError, Surface, scan, section};
use crate::direct::{Request, stage, topology};
use crate::thin::outward_plane;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Cylinder;
use std::collections::BTreeMap;

type Side = (Point3, Vec3);
struct Plan<'a> {
    flat: &'a (FaceId, Surface),
    through: Option<Surface>,
}
const PARALLEL: f64 = 64. * f64::EPSILON;

fn height(wall: &Cylinder, cap: Side, side: Side) -> f64 {
    super::flat::support::Wall::new(wall.frame(), wall.radius().mm()).height(cap, side)[0].mid()
}

// A positive combination of the two half-space inequalities is
// impossible on either end disk, and thus on their convex hull.
fn apart(wall: &Cylinder, ends: [Side; 2], first: Side, other: Side, zone: f64) -> bool {
    let disk = super::flat::support::Wall::new(wall.frame(), wall.radius().mm());
    ends.into_iter()
        .all(|cap| disk.apart(cap, first, other, [1., 1.], zone))
}

fn chords(
    b: &Brep,
    f: scx_brep::Face<'_>,
    ends: [FaceId; 2],
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<(FaceId, Point3)>> {
    let mut lines = Vec::new();
    for u in f.uses() {
        tick()?;
        let edge = u.edge();
        if edge.fins().len() != 2 {
            return None;
        }
        let other = edge.fins().find(|fin| fin.face != f.id())?.face;
        if ends.contains(&other) {
            lines.push((other, u.start().point()));
        } else if !matches!(b.face(other)?.surface(), Surface::Cylinder(_)) {
            return None;
        }
    }
    match lines.as_slice() {
        [_] => Some(lines),
        [(a, _), (z, _)] if a != z => Some(lines),
        _ => None,
    }
}

// Two square ends, an outer circular wall (possibly in pieces)
// and separate flats. A through hole or a corner joining two flats
// is not a section of this kind.
fn plan<'a>(
    b: &Brep,
    with: &'a [(FaceId, Surface)],
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Plan<'a>> {
    let (id, new) = with
        .iter()
        .find(|(_, s)| matches!(s, Surface::Cylinder(_)))?;
    let (Surface::Cylinder(wall), Surface::Cylinder(to)) = (b.face(*id)?.surface(), new) else {
        return None;
    };
    let axis = wall.frame().z().as_vec();
    let direction = to.frame().z().as_vec();
    if wall.radius() == to.radius()
        || direction.cross(axis).length() > PARALLEL
        || direction.dot(axis) < 0.
        || wall.sense() != to.sense()
        || b.lumps().take(2).count() != 1
    {
        return None;
    }
    let mut asked = BTreeMap::new();
    for pair in with {
        tick()?;
        asked.insert(pair.0, pair);
    }
    let mut ends = [None; 2];
    let mut flats = Vec::new();
    for f in b.faces() {
        tick()?;
        if f.loops().len() != 1 {
            return None;
        }
        let ask = asked.get(&f.id()).copied();
        if let Surface::Cylinder(c) = f.surface() {
            let back = c.sense().sign() > 0.;
            if c != wall
                || &ask?.1 != new
                || f.shell(FaceSide::Back).region().is_solid() != back
                || f.shell(FaceSide::Front).region().is_solid() == back
            {
                return None;
            }
            continue;
        }
        let (_, n) = outward_plane(f)?;
        let Surface::Plane(p) = ask.map_or_else(|| f.surface(), |item| &item.1) else {
            return None;
        };
        let behind = f.shell(FaceSide::Back).region().is_solid();
        let m = p.frame().z().as_vec() * if behind { 1. } else { -1. };
        if m.dot(n) <= 0. {
            return None;
        }
        let target = (p.frame().origin(), m);
        if n.cross(axis).length() <= PARALLEL {
            if m.cross(direction).length() > PARALLEL {
                return None;
            }
            let slot = ends.get_mut(usize::from(axis.dot(n) > 0.))?;
            if slot.replace((f.id(), target)).is_some() {
                return None;
            }
        } else {
            flats.push((f, ask, target));
        }
    }
    let [Some(a), Some(z)] = ends else {
        return None;
    };
    let zone = b.resolution().zone().mm();
    let old = [outward_plane(b.face(a.0)?)?, outward_plane(b.face(z.0)?)?];
    let mut chosen = None;
    for &(f, ask, side) in &flats {
        let lines = chords(b, f, [a.0, z.0], tick)?;
        let left = height(to, a.1, side);
        let right = height(to, z.1, side);
        // Only choose a construction here. The actual intersection,
        // including exact contact, is made by the surface split.
        if !left.is_finite()
            || !right.is_finite()
            || left.max(right) <= zone
            || left.max(right) + zone >= to.radius().mm() * direction.cross(side.1).length()
        {
            return None;
        }
        if lines.len() == 2 && left.min(right) > zone {
            continue;
        }
        if chosen.is_some() {
            return None;
        }
        let mut through = None;
        if let &[(end, at)] = lines.as_slice() {
            let opposite = if end == a.0 { z.0 } else { a.0 };
            'tip: for u in f.uses() {
                for e in u.start().edges() {
                    tick()?;
                    if e.fins().any(|fin| fin.face == opposite) {
                        let (_, n) = outward_plane(f)?;
                        let out = axis.cross(n).cross(axis);
                        through = Some(scx_num::frame::Frame::new(at, out, axis)?);
                        break 'tip;
                    }
                }
            }
        }
        // Neither the temporary cut nor the final cut may trim a neighbour.
        for &(other, _, plane) in &flats {
            tick()?;
            if other.id() == f.id() {
                continue;
            }
            if !apart(to, [a.1, z.1], side, plane, zone) {
                return None;
            }
            if let Some(frame) = &through
                && !apart(
                    wall,
                    old,
                    (frame.origin(), frame.z().as_vec()),
                    outward_plane(other)?,
                    zone,
                )
            {
                return None;
            }
        }
        chosen = Some(Plan {
            flat: ask?,
            through: through.map(|frame| Surface::Plane(scx_surface::Plane::new(frame))),
        });
    }
    chosen
}

pub(in crate::direct) fn resize(
    b: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    let Some(Plan { flat, through }) = scan(cx, &mut budget, |tick| plan(b, with, tick))? else {
        return Ok(None);
    };
    let (id, target) = flat;
    let invalid = || topology(&[*id]);
    let behind = b
        .face(*id)
        .ok_or_else(invalid)?
        .shell(FaceSide::Back)
        .region()
        .is_solid();
    let local = |e| match e {
        scx_local::LocalError::Stopped => OffsetError::Stopped,
        other => OffsetError::Local(other),
    };
    // At first contact the flat and the end share only a vertex.
    // Take the through section along the remaining chord first:
    // the temporary flat has two chords and leaves a straight seam
    // when healed. The cylinder can carry that ruling to its new radius.
    let short = if let Some(plane) = through {
        let full: Done<Moved> = Done::new(
            b.clone(),
            scx_brep::Changes::default(),
            scx_brep::op::Report::empty(0),
        );
        let cut = stage(
            cx,
            &mut budget,
            |cx| section(full, *id, &plane, true, None, cx, cx.budget()),
            |v| v.as_ref().map(|r| &r.report),
        )?
        .ok_or_else(invalid)?;
        Some(cut)
    } else {
        None
    };
    let (stock, remove) = if let Some(cut) = &short {
        let kept = cut.changes.faces.kept(*id);
        let [k] = kept.as_slice() else {
            return Err(invalid());
        };
        (&cut.body, *k)
    } else {
        (b, *id)
    };
    let healed: Done<Moved> = stage(
        cx,
        &mut budget,
        |cx| scx_local::delete_faces(stock, &[remove], cx).map_err(local),
        |v| Some(&v.report),
    )?
    .kind();
    let held = if let Some(cut) = short {
        cut.then(healed)
    } else {
        healed
    };
    let mut next = Vec::new();
    for (f, s) in with {
        if f == id {
            continue;
        }
        let kept = held.changes.faces.kept(*f);
        let [k] = kept.as_slice() else {
            return Err(invalid());
        };
        next.push((*k, s.clone()));
    }
    let moved: Done<Moved> = stage(
        cx,
        &mut budget,
        |cx| scx_local::replace_faces(&held.body, &next, cx).map_err(local),
        |v| Some(&v.report),
    )?
    .kind();
    let cap = Request::Supports(std::slice::from_ref(flat));
    section(
        held.then(moved),
        *id,
        target,
        behind,
        Some((cap, None)),
        cx,
        budget,
    )
}
