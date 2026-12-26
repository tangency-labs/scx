// Written for solidcorex. Apache-2.0.
//! The tip of a tapered boss or pocket with another part of the body in its way (row `PF7500`).
//!
//! A flat face pushed out between walls that lean to each other sweeps what its neighbours' planes
//! leave over it. Short of where they close it, that is joined to whatever it runs into: a boss
//! goes into the arm over it, and a pocket into the hollow under it. To the closing and past it the
//! sweep is the whole tip, so the answer is the body with the tip, or less it for a pocket:
//!
//! ```text
//! T = { x : n . x >= n . f,  m_i . x <= c_i for every neighbour i },   body + T  or  body - T
//! ```
//!
//! with `n` out of the solid, or into it for a pocket. It goes on through an arm thinner than
//! itself, as a straight boss does.
//!
//! **When.** Only the face itself moves, its neighbours are flat and close it by the end of the
//! move, its edges all bend one way, and some other face is not shown clear of the tip
//! ([`crate::lens::clear_of`]). All of that is read from the planes before anything is built. A tip that
//! stands alone is made by deleting the face (`crate::lens`), which needs no Boolean and gives the
//! same body. Not taken: other faces moved with it, whose own way may cross the tip's; the deletion
//! then refuses by name.
//!
//! **What is said.** The face closed where its walls' planes meet, though that point may be inside the
//! arm, or in the hollow. A pocket that comes out through the far side of the body short of the
//! point ends in nothing, and nothing is said, as short of the closing: no face of the body that
//! reaches deeper than the point has it within its bounds seen along the way. So a foot beside the
//! opening does not count, and one all round it does, though the way through it is free. A point that just reaches
//! another part shares one vertex with it, as the Boolean joins every exact touch, and it is not said.
//!
//! **The tip.** Two planes bound it together along the part of their line that the others leave; its
//! corners are the ends of those edges, one where they are within the resolution, and each plane's
//! ring is its corners in order round their middle. No corner may stand past the face's moved plane
//! by more than the resolution, or the move is refused by the face's name: walls that lean as good as
//! evenly close at one end of a long ridge and not yet at the other.

use std::collections::BTreeSet;

use scx_bodyq::ConvexAlong;
use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, Done, Mm};
use scx_brep::{Brep, Entity, Face, FaceId, Origin};
use scx_make::MakeError;
use scx_num::fmath::atan2;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::consumed::extent;
use crate::error::OffsetError;
use crate::join::Offset;
use crate::lens::{apart, bends, clear_of, dot, enclosed, length, refused, shut};
use crate::shell::{operands_as, solid_boolean};
use crate::used_up::shut_among_planes;

/// `body` with the tip over the one face `asks` moves joined to it, or cut from it, where that face
/// closes by the end of the move and the tip does not stand alone (module docs); `None` elsewhere.
///
/// # Errors
///
/// [`crate::OffsetUnsupported::TopologyChanges`] naming the face where the Boolean refuses;
/// [`OffsetError::Boolean`] for its defect; [`OffsetError::Stopped`]; [`OffsetError::Exhausted`].
// perf: one closing test for each move of a single face (its own neighbours' planes), and the
// tip's corners where it closes: the square of the neighbours times their number.
pub(crate) fn joined(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let mut moved = asks.iter().filter(|a| a.1.mm() != 0.0);
    let (Some(&(id, d)), None) = (moved.next(), moved.next()) else {
        return Ok(None);
    };
    let Some(face) = body.face(id) else {
        return Ok(None);
    };
    let tol = body.resolution().xsect().mm();
    let Some(shape) = shut_among_planes(body, face, asks, tol) else {
        return Ok(None);
    };
    let side = shape.side;
    let Some(tip) = Tip::over(body, face, side) else {
        return Ok(None);
    };
    let (way, op) = if side > 0.0 {
        (ConvexAlong::Convex, BooleanOp::Union)
    } else {
        (ConvexAlong::Concave, BooleanOp::Subtract)
    };
    let beside: BTreeSet<FaceId> = tip.walls.iter().copied().collect();
    let foot = (tip.on, shape.n);
    if clear_of(body, id, foot, &beside, &tip.planes, &tip.corners, side)
        || crate::passes::closes(body, asks, id, cx.stop)
        || !bends(body, face, way, cx)?
    {
        return Ok(None);
    }
    // The closing is read within a rounding of each plane's slope, which over a long ridge is a
    // height. So no corner of the tip itself may stand past the moved plane.
    if !tip.within(d.mm() * side, tol) {
        return Err(refused(id));
    }
    let made = scx_make::polyhedron(&tip.corners, &tip.rings, cx).map_err(|e| match e {
        MakeError::Stopped(_) => OffsetError::Stopped,
        _ => refused(id),
    })?;
    let done = solid_boolean(body, &made.body, op, cx).map_err(|e| match e {
        BooleanError::Cancelled => OffsetError::Stopped,
        BooleanError::Exhausted { .. } => OffsetError::Exhausted,
        BooleanError::Refused(_) | BooleanError::Unsupported(_) => refused(id),
        e => OffsetError::Boolean(e),
    })?;
    let mut done: Done<Offset> = done.kind();
    // A piece of the tip's side is one of the wall it runs on from.
    done.changes = operands_as(done.changes, |x| {
        let Entity::Face(f) = x else {
            return vec![Origin::Free];
        };
        let ring = made.faces.faces.iter().position(|&g| g == f);
        let wall = ring.and_then(|k| tip.walls.get(k.checked_sub(1)?).copied());
        vec![wall.map_or(Origin::Free, Origin::Face)]
    });
    done.report.closed = shut(body, face, asks).into_iter().collect();
    // Walls that met in a point no longer do where it is inside the arm, or out in the open.
    let level = |at: Point3| shape.n.dot(at.to_vec()) + tol;
    let mut left = false;
    for used in done.report.closed.iter_mut().flat_map(|c| &mut c.faces) {
        let [x, y, z] = used.at.map(Mm::mm);
        let at = Point3::new(x, y, z);
        let stands = |v: scx_brep::Vertex<'_>| (v.point() - at).length() <= tol;
        if used.met.len() > 2 && !done.body.vertices().any(stands) {
            used.met.clear();
        }
        // A pocket that comes out through the far side of the body ends in nothing: no part of the
        // body goes on under where its walls would meet.
        let (u, v) = across(shape.n);
        let holds = |f: Face<'_>, w: Vec3| {
            let on = w.dot(at.to_vec());
            extent(f, w).is_none_or(|(lo, hi)| lo <= on + tol && on - tol <= hi)
        };
        let behind = |f: Face<'_>| {
            extent(f, shape.n).is_none_or(|(_, hi)| hi > level(at)) && holds(f, u) && holds(f, v)
        };
        left |= side < 0.0 && used.met.is_empty() && !body.faces().any(behind);
    }
    if left {
        done.report.closed.clear();
    }
    Ok(Some(done))
}

/// Two directions square to `n` and to each other.
fn across(n: Vec3) -> (Vec3, Vec3) {
    let hint = if n.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
    let u = n.cross(hint);
    (u, n.cross(u))
}

/// The tip over a flat face, as a polyhedron: the face's own ring first, turned to look down,
/// then one for each of `walls`.
struct Tip {
    /// A point of the face.
    on: Point3,
    /// The face's plane, its unit normal toward the tip.
    plane: (Point3, Vec3),
    /// The faces round it, one for each of its edges, and their planes, normals to `side`.
    walls: Vec<FaceId>,
    planes: Vec<(Point3, Vec3)>,
    corners: Vec<Point3>,
    rings: Vec<Vec<usize>>,
}

impl Tip {
    /// The tip that the neighbours of `face` bound over it (`side` 1, out of the solid) or under it
    /// (-1). `None` where one is not flat or bounds the face twice, or no solid is found.
    fn over(body: &Brep, face: Face<'_>, side: f64) -> Option<Self> {
        let tol = body.resolution().xsect().mm();
        let (plane, n) = face.outward_flat().map(|(q, n)| (q, n * side))?;
        let mut corners: Vec<Point3> = face.uses().map(|u| u.start().point()).collect();
        let on = *corners.first()?;
        let foot = corners.len();
        let mut walls = Vec::with_capacity(foot);
        for u in face.uses() {
            let wall = u.edge().fins().map(|x| x.face).find(|&f| f != face.id())?;
            if walls.contains(&wall) {
                return None;
            }
            walls.push(wall);
        }
        let planes = walls
            .iter()
            .map(|&f| body.face(f)?.outward_flat().map(|(q, m)| (q, m * side)))
            .collect::<Option<Vec<_>>>()?;
        // each wall's corners, its two on the face first
        let mut rings: Vec<Vec<usize>> = (0..foot).map(|k| vec![k, (k + 1) % foot]).collect();
        for (i, a) in planes.iter().enumerate() {
            for (j, b) in planes.iter().enumerate().skip(i + 1) {
                let others = planes
                    .iter()
                    .enumerate()
                    .filter(|(k, _)| *k != i && *k != j)
                    .map(|(_, p)| *p)
                    .chain([(on, -n)]);
                let Some(ends) = shared(*a, *b, others, tol) else {
                    continue;
                };
                for end in ends {
                    let at = |p: &Point3| (*p - end).length() <= tol;
                    let k = corners.iter().position(at).unwrap_or_else(|| {
                        corners.push(end);
                        corners.len() - 1
                    });
                    for ring in [i, j] {
                        let ring = rings.get_mut(ring)?;
                        if !ring.contains(&k) {
                            ring.push(k);
                        }
                    }
                }
            }
        }
        for (ring, (_, m)) in rings.iter_mut().zip(&planes) {
            round(ring, &corners, *m)?;
        }
        let mut all = vec![(0..foot).collect::<Vec<_>>()];
        round(all.first_mut()?, &corners, -n)?;
        all.append(&mut rings);
        Some(Self {
            on,
            plane: (plane, n),
            walls,
            planes,
            corners,
            rings: all,
        })
    }

    /// Whether every corner is shown no more than `tol` past the face's plane moved `by` toward the
    /// tip, the rounding of the reading counted.
    fn within(&self, by: f64, tol: f64) -> bool {
        let n = enclosed(self.plane.1);
        let end = length(n) * Ivl::from(by);
        let past = |c: &Point3| (dot(apart(*c, self.plane.0), n) - end).hi;
        self.corners.iter().all(|c| past(c) <= tol)
    }
}

/// The ends of the part of the line of the planes `a` and `b` that the half-spaces under `others`
/// leave; `None` where the two are parallel, or it is no longer than `tol`.
fn shared(
    a: (Point3, Vec3),
    b: (Point3, Vec3),
    others: impl Iterator<Item = (Point3, Vec3)>,
    tol: f64,
) -> Option<[Point3; 2]> {
    let u = a.1.cross(b.1);
    let square = u.dot(u);
    if square <= EFF_ZERO_RAD * EFF_ZERO_RAD {
        return None;
    }
    // from `a`'s own point, so that where the part lies in space does not count
    let level = b.1.dot(b.0 - a.0);
    let from = a.0 + u.cross(a.1) * (level / square);
    let along = u * (1.0 / square.sqrt());
    let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
    for (q, m) in others {
        let (left, rate) = (m.dot(q - from), m.dot(along));
        if rate.abs() <= EFF_ZERO_RAD {
            if left < -tol {
                return None;
            }
        } else if rate > 0.0 {
            hi = hi.min(left / rate);
        } else {
            lo = lo.max(left / rate);
        }
    }
    let length = hi - lo;
    (length.is_finite() && length > tol).then(|| [from + along * lo, from + along * hi])
}

/// Puts `ring`, corners of a convex face with the outward normal `m`, in order round it,
/// counter-clockwise seen from outside. `None` for fewer than three.
fn round(ring: &mut [usize], corners: &[Point3], m: Vec3) -> Option<()> {
    let first = *corners.get(*ring.first()?)?;
    if ring.len() < 3 {
        return None;
    }
    let mut middle = Vec3::ZERO;
    for &k in ring.iter() {
        middle += *corners.get(k)? - first;
    }
    #[allow(clippy::cast_precision_loss)]
    let middle = first + middle * (1.0 / ring.len() as f64);
    let x = first - middle;
    let y = m.cross(x);
    let angle = |k: &usize| {
        let d = corners.get(*k).map_or(Vec3::ZERO, |p| *p - middle);
        atan2(d.dot(y), d.dot(x))
    };
    ring.sort_by(|a, b| angle(a).total_cmp(&angle(b)));
    Some(())
}
