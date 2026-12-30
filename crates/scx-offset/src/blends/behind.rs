// Written for solidcorex. Apache-2.0.
//! The rounds behind a carried round (row PF7800, pin #37215 and #37279). A bent sheet has a round
//! on each side of its bend. A face moved into the sheet takes the inside round off with it, and
//! the sharp corner left there until that round is back may reach past the outside round, which
//! stays: the move would then cross it, though the finished sheet does not. Such an outside round
//! is taken off first and put back last ([`super::carried_offset`]).
//!
//! It is chosen from the geometry, before the move. The pin moves the face first and, where that is
//! refused for crossing loops, tries again with the rounds behind off too.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{AskSize, Carried, Links, Moves, Route, analytic};
use crate::error::OffsetError;
use crate::margin::outward_sign;
use crate::thin::outward_plane;

/// How far apart two unit directions may turn and still count as parallel: the rounding of a unit
/// vector's components.
const PARALLEL: f64 = 1e-12;

/// The rounds behind those of `carried` that the sharp corner of one of these passes, where it
/// stands or where the faces `asked` move it, none of them in `open`.
///
/// Read for cylinder rounds between planes. A round behind stands on every face the carried one
/// ends on, rolls on neither of its supports, runs along it on a convex edge, and is clean (one
/// that is not stays where it is, as the pin leaves it).
///
/// # Errors
///
/// A read that ran out of budget or was stopped ([`OffsetError::spent`]): it says nothing of the round.
pub(super) fn passed(
    body: &Brep,
    carried: &[Carried],
    asked: &BTreeMap<FaceId, Length>,
    open: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Vec<Carried>, OffsetError> {
    let mut out: Vec<Carried> = Vec::new();
    for c in carried
        .iter()
        .filter(|c| !matches!(c.route, Route::Moved(_) | Route::Stays(_)))
    {
        let Some((corners, ends)) = corners(body, c, asked) else {
            continue;
        };
        let Some(end) = ends.first().and_then(|&e| body.face(e)) else {
            continue;
        };
        let beside: BTreeSet<FaceId> = end
            .uses()
            .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
            .collect();
        for f in beside {
            if carried.iter().chain(&out).any(|o| o.face == f)
                || c.supports.contains(&f)
                || asked.contains_key(&f)
                || open.contains(&f)
                || !passes(body, f, &corners, &ends)
            {
                continue;
            }
            let Some(Surface::Cylinder(round)) = body.face(f).map(scx_brep::Face::surface) else {
                continue;
            };
            let (mut linked, mut split) = (Links::default(), BTreeSet::new());
            let read = analytic(
                body,
                f,
                round.radius(),
                (
                    asked,
                    Moves::Offset,
                    (&mut linked, &mut split),
                    (true, true),
                ),
                cx,
            );
            // (a face the read refuses, one of a chain or one beside a face in pieces is no clean round
            // alone)
            let read = match read {
                Err(e) if e.spent() => return Err(e),
                read => read.ok().flatten(),
            };
            if let Some((supports, size @ AskSize::Radius(_), Section::Circle)) = read
                && linked.is_empty()
                && split.is_empty()
            {
                out.push(Carried {
                    face: f,
                    supports,
                    size,
                    section: Section::Circle,
                    route: Route::Reblend,
                    linked: false,
                    picked: false,
                    stretches: None,
                });
            }
        }
    }
    Ok(out)
}

/// A point of the line two planes meet in, and its direction.
type Line = (Point3, Vec3);

/// The sharp corner of the round `c` between its two planes, where they stand and where they move
/// to, and the faces the round ends on; `None` for any other blend.
fn corners(
    body: &Brep,
    c: &Carried,
    asked: &BTreeMap<FaceId, Length>,
) -> Option<([Line; 2], Vec<FaceId>)> {
    let face = body.face(c.face)?;
    let Surface::Cylinder(round) = face.surface() else {
        return None;
    };
    let axis = round.frame().z().as_vec();
    let [s1, s2] = c.supports;
    let [(p1, n1), (p2, n2)] = [
        outward_plane(body.face(s1)?)?,
        outward_plane(body.face(s2)?)?,
    ];
    if n1.dot(axis).abs() > PARALLEL || n2.dot(axis).abs() > PARALLEL {
        return None;
    }
    let o = round.frame().origin();
    let cos = n1.dot(n2);
    let square = 1.0 - cos * cos;
    if square <= PARALLEL {
        return None;
    }
    let by = |s: FaceId| asked.get(&s).map_or(0.0, |d| d.mm());
    let meet = |d1: f64, d2: f64| {
        let (h1, h2) = ((p1 - o).dot(n1) + d1, (p2 - o).dot(n2) + d2);
        let along = |a: f64, b: f64| (a - cos * b) / square;
        (o + n1 * along(h1, h2) + n2 * along(h2, h1), axis)
    };
    let ends: BTreeSet<FaceId> = face
        .uses()
        .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
        .filter(|g| *g != c.face && !c.supports.contains(g))
        .collect();
    Some((
        [meet(0.0, 0.0), meet(by(s1), by(s2))],
        ends.into_iter().collect(),
    ))
}

/// Whether face `f` is a cylinder on a convex edge along the lines `corners`, standing on every
/// face of `ends`, and one of the lines lies past it: outside its cylinder, between its rails.
fn passes(body: &Brep, f: FaceId, corners: &[Line; 2], ends: &[FaceId]) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    let Surface::Cylinder(c) = face.surface() else {
        return false;
    };
    let (o, axis, r) = (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm());
    if c.sense().sign() * outward_sign(face) < 0.0 {
        return false;
    }
    let mut sides: Vec<Vec3> = Vec::new();
    let mut across: BTreeSet<FaceId> = BTreeSet::new();
    for u in face.uses() {
        for g in u.edge().fins().map(|n| n.face).filter(|&g| g != f) {
            across.insert(g);
            let plane = body.face(g).and_then(outward_plane);
            if let Some((_, n)) = plane.filter(|(_, n)| n.dot(axis).abs() <= PARALLEL)
                && sides.iter().all(|s| (*s - n).length() > PARALLEL)
            {
                sides.push(n);
            }
        }
    }
    let &[a, b] = sides.as_slice() else {
        return false;
    };
    if !ends.iter().all(|e| across.contains(e)) {
        return false;
    }
    let cos = a.dot(b);
    let zone = body.resolution().zone().mm();
    corners.iter().any(|&(p, along)| {
        let w = p - o;
        let w = w - axis * w.dot(axis);
        let (wa, wb) = (w.dot(a), w.dot(b));
        along.cross(axis).length() <= PARALLEL
            && w.length() > r - zone
            && wa - cos * wb > 0.0
            && wb - cos * wa > 0.0
    })
}
