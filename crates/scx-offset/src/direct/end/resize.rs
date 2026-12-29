// Written for solidcorex. Apache-2.0.
//! A flat of a bar that gains or loses an end chord when the wall is given
//! another radius, whether the flat moves too or stays. Take it off, resize
//! the bar and cut it again where it was asked for, or where it was.
//! At contact its two vertices become one. Beyond contact the two
//! wall arcs meet each other before the opposite end.
use super::{Brep, Cx, Done, FaceId, FaceSide, Moved, OffsetError, Surface, scan, section};
use crate::direct::{Request, stage, topology};
use crate::thin::outward_plane;
use scx_brep::VertexId;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Cylinder;
use std::collections::{BTreeMap, BTreeSet};

mod names;

type Side = (Point3, Vec3);
struct Plan {
    /// The flat, and the plane it goes on: the one asked for, or its own.
    flat: (FaceId, Surface),
    through: Option<Surface>,
    /// The bar's ends, and the cylinder its wall goes on.
    ends: [FaceId; 2],
    to: Cylinder,
}
const PARALLEL: f64 = 64. * f64::EPSILON;

fn height(wall: &Cylinder, cap: Side, side: Side) -> Ivl {
    super::flat::support::Wall::new(wall.frame(), wall.radius().mm()).height(cap, side)[0]
}

// A positive combination of the two half-space inequalities is
// impossible on either end disk, and thus on their convex hull.
fn apart(wall: &Cylinder, ends: [Side; 2], first: Side, other: Side, zone: f64) -> bool {
    let disk = super::flat::support::Wall::new(wall.frame(), wall.radius().mm());
    let disks = ends.into_iter().map(|cap| (&disk, cap));
    super::flat::support::separated(disks, wall.frame().z().as_vec(), first, other, zone)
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
fn plan(
    b: &Brep,
    with: &[(FaceId, Surface)],
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Plan> {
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
        let most = left.mid().max(right.mid());
        if !left.is_finite()
            || !right.is_finite()
            || most <= zone
            || most + zone >= to.radius().mm() * direction.cross(side.1).length()
        {
            return None;
        }
        // The ends the flat stands on now, by a chord or by a point of its rim.
        let [mut low, mut high] = [false; 2];
        for e in f.uses().flat_map(|u| u.start().edges()) {
            tick()?;
            for fin in e.fins() {
                low |= fin.face == a.0;
                high |= fin.face == z.0;
            }
        }
        let chord = |end| lines.iter().any(|&(at, _)| at == end);
        // The local edit keeps the edges it is given: it stands where every
        // chord stays and an end without one stays clear of the plane. The
        // plane leaves the wall at a tip. Contact is a tip within the
        // resolution of the end along the axis, not a shallow chord: that is
        // far longer than it is deep.
        let slope = direction.dot(side.1).abs();
        if [(a.0, low, left), (z.0, high, right)]
            .into_iter()
            .all(|(end, on, h)| {
                if chord(end) {
                    h.lo / slope > zone
                } else {
                    !on && h.hi / slope < -zone
                }
            })
        {
            continue;
        }
        if chosen.is_some() {
            return None;
        }
        // Healing closes the wall along the flat's own side edges. Where they
        // reach from end to end on a leaning flat they are no rulings, and a
        // wall of another radius has no seam to put there.
        let mut through = None;
        let (_, n) = outward_plane(f)?;
        if low && high && n.dot(axis).abs() > PARALLEL {
            let out = axis.cross(n).cross(axis);
            // The chord nearer the axis.
            let (_, at) = lines.iter().min_by(|(_, p), (_, q)| {
                let [p, q] = [p, q].map(|x| (*x - wall.frame().origin()).dot(out));
                p.total_cmp(&q)
            })?;
            through = Some(scx_num::frame::Frame::new(*at, out, axis)?);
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
            flat: ask
                .cloned()
                .unwrap_or_else(|| (f.id(), f.surface().clone())),
            through: through.map(|frame| Surface::Plane(scx_surface::Plane::new(frame))),
            ends: [a.0, z.0],
            to: *to,
        });
    }
    chosen
}

/// The healed bar with each rim that starts at the wall's seam in one piece.
/// Healing leaves such a rim in two arcs of one circle, and the vertex between
/// them has nothing to hold it when the radius changes: it can come out past
/// the seam, depending on where the cylinder's frame starts.
// perf: the healed bar is finished a second time where a rim joins.
fn joined(
    held: Done<Moved>,
    corners: &BTreeSet<VertexId>,
    cx: &Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    let body = &held.body;
    let between: Vec<_> = body
        .vertices()
        .filter(|v| corners.contains(&v.id()))
        .filter(|v| {
            let mut around = v.edges().map(|e| {
                let mut faces: Vec<_> = e.fins().map(|fin| fin.face).collect();
                faces.sort_unstable();
                (e.id(), faces)
            });
            let (Some((a, f)), Some((b, g)), None) = (around.next(), around.next(), around.next())
            else {
                return false;
            };
            a != b && f == g
        })
        .map(scx_brep::Vertex::id)
        .collect();
    let mut draft = body.edit();
    let mut any = false;
    for v in between {
        // Only two pieces of one curve join. Any other vertex stays as it is.
        any |= draft.join_edges_at_anew(v, cx.doc).is_ok();
    }
    if !any {
        return Ok(held);
    }
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(|u| OffsetError::Defect(crate::OffsetDefect::Finish(u.cause)))?;
    Ok(held.then(Done::new(body, changes, scx_brep::op::Report::empty(0))))
}

pub(in crate::direct) fn resize(
    b: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    let Some(Plan {
        flat,
        through,
        ends,
        to,
    }) = scan(cx, &mut budget, |tick| plan(b, with, tick))?
    else {
        return Ok(None);
    };
    let (id, target) = (flat.0, &flat.1);
    let invalid = || topology(&[id]);
    let behind = b
        .face(id)
        .ok_or_else(invalid)?
        .shell(FaceSide::Back)
        .region()
        .is_solid();
    let local = |e| match e {
        scx_local::LocalError::Stopped => OffsetError::Stopped,
        other => OffsetError::Local(other),
    };
    // The through section along the deeper chord first: the temporary flat
    // has two chords and leaves a straight seam when healed, which the
    // cylinder can carry to its new radius.
    let short = if let Some(plane) = through {
        let full: Done<Moved> = Done::new(
            b.clone(),
            scx_brep::Changes::default(),
            scx_brep::op::Report::empty(0),
        );
        let cut = stage(
            cx,
            &mut budget,
            |cx| section(full, id, &plane, true, None, cx, cx.budget()),
            |v| v.as_ref().map(|r| &r.report),
        )?
        .ok_or_else(invalid)?;
        Some(cut)
    } else {
        None
    };
    let (stock, remove) = if let Some(cut) = &short {
        let kept = cut.changes.faces.kept(id);
        let [k] = kept.as_slice() else {
            return Err(invalid());
        };
        (&cut.body, *k)
    } else {
        (b, id)
    };
    let corners = stock
        .face(remove)
        .ok_or_else(invalid)?
        .uses()
        .map(|u| u.start().id())
        .collect();
    let healed: Done<Moved> = stage(
        cx,
        &mut budget,
        |cx| scx_local::delete_faces(stock, &[remove], cx).map_err(local),
        |v| Some(&v.report),
    )?
    .kind();
    let healed = joined(healed, &corners, cx)?;
    let held = match short {
        Some(cut) => cut.then(healed),
        None => healed,
    };
    let mut next = Vec::new();
    for (f, s) in with {
        if *f == id {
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
    let cap = Request::Supports(std::slice::from_ref(&flat));
    let made = stage(
        cx,
        &mut budget,
        |cx| {
            let own = cx.budget();
            section(
                held.then(moved),
                id,
                target,
                behind,
                Some((cap, super::Stock::Rebuilt)),
                cx,
                own,
            )
        },
        |v| v.as_ref().map(|r| &r.report),
    )?
    .ok_or_else(invalid)?;
    let Some(Surface::Cylinder(wall)) = b
        .faces()
        .map(scx_brep::Face::surface)
        .find(|s| matches!(s, Surface::Cylinder(_)))
    else {
        return Err(invalid());
    };
    let doc = *cx.doc;
    let mut made = scan(cx, &mut budget, |tick| {
        names::own_pieces(b, id, ends, [wall, &to], made, doc, tick)
    })?
    .ok_or_else(invalid)??;
    made.report = scx_brep::op::Report {
        work: budget.used(),
        ..made.report
    };
    Ok(Some(made))
}
