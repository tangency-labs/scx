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
//!
//! **Some edges bent one way, some the other**: the end of a notch, or of a rib ([`end`], row `PF10599`).

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::ConvexAlong;
use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, Done, Mm};
use scx_brep::{Brep, Entity, Face, FaceId, Origin};
use scx_local::{LocalError, Meter};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::atan2;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::bend_holes::paid;
use crate::consumed::extent;
use crate::error::OffsetError;
use crate::join::{Offset, counted, settled};
use crate::lens::{apart, bends, clear_of, dot, enclosed, length, refused, shut};
use crate::shell::{operands_as, solid_boolean};
use crate::used_up::{End, Tip as Shape, shut_among_planes};

pub(crate) mod end;

/// `body` with the tip over the one face `asks` moves joined to it, or cut from it, where that face
/// closes by the end of the move and the tip does not stand alone (module docs); `None` elsewhere.
///
/// The looks at the face and its tip, and what is made, come out of `budget`, however it ends. The body made
/// reports all that is on it.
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
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let before = budget.used();
    joined_on(body, asks, budget, cx)
        .inspect_err(|_| cx.scratch.note_unreported(budget.used() - before))
}

/// [`joined`], what a failure spent not yet noted as in no report.
fn joined_on(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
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
    let mut end = End::of(body, asks);
    let stop = cx.stop;
    let found = paid(cx, budget, |b| closing_tip(&mut end, face, tol, b, stop))?;
    let Some((shape, tip)) = found else {
        return Ok(None);
    };
    let side = shape.side;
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
    let (mut done, _) = counted(
        budget,
        cx,
        |cx| tip.with(body, id, op, cx),
        |(done, _)| Some(&done.report),
    )??;
    let closed = paid(cx, budget, |b| shut(&mut end, face, b, stop))?;
    done.report.closed = closed.into_iter().collect();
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
    settled(done, budget).map(Some)
}

/// Where the move that `end` is of closes the flat face `face`, how ([`shut_among_planes`]), and the tip over
/// it. The closing test and the walk over the tip are both on `budget`.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]; the closing test's.
fn closing_tip(
    end: &mut End<'_>,
    face: Face<'_>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Shape, Tip)>, OffsetError> {
    let Some(shape) = shut_among_planes(end, face, tol, budget, stop)? else {
        return Ok(None);
    };
    let tip = Tip::over(end.body, face, shape.side, &mut Meter::new(budget, stop));
    let tip = tip.map_err(OffsetError::of_read)?;
    Ok(tip.map(|tip| (shape, tip)))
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
    fn over(
        body: &Brep,
        face: Face<'_>,
        side: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Self>, LocalError> {
        let tol = body.resolution().xsect().mm();
        let Some((plane, n)) = face.outward_flat().map(|(q, n)| (q, n * side)) else {
            return Ok(None);
        };
        let corners: Vec<Point3> = face.uses().map(|u| u.start().point()).collect();
        let mut walls = Vec::with_capacity(corners.len());
        for u in face.uses() {
            meter.spend(1 + walls.len())?;
            let wall = u.edge().fins().map(|x| x.face).find(|&f| f != face.id());
            let Some(wall) = wall.filter(|f| !walls.contains(f)) else {
                return Ok(None);
            };
            walls.push(wall);
        }
        let planes = walls
            .iter()
            .map(|&f| body.face(f)?.outward_flat().map(|(q, m)| (q, m * side)))
            .collect::<Option<Vec<_>>>();
        let Some(planes) = planes else {
            return Ok(None);
        };
        Self::among(corners, (plane, n), walls, planes, tol, meter)
    }

    /// The solid that `planes` (normals out of it) leave over the ring `corners` of a flat face, whose own
    /// plane is `plane`, its normal toward the solid. The first of `planes` go through the edges of that ring, in order.
    /// Those after them that do not reach the solid are left out. `None` where no solid is found.
    ///
    /// Each two planes are met, and the line cut by all the others: paid for and the stop asked at each pair.
    fn among(
        mut corners: Vec<Point3>,
        (plane, n): (Point3, Vec3),
        mut walls: Vec<FaceId>,
        mut planes: Vec<(Point3, Vec3)>,
        tol: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Self>, LocalError> {
        let Some(&on) = corners.first() else {
            return Ok(None);
        };
        let foot = corners.len();
        // each wall's corners, its two on the face first
        let mut rings: Vec<Vec<usize>> = (0..foot).map(|k| vec![k, (k + 1) % foot]).collect();
        rings.resize(planes.len(), Vec::new());
        for (i, a) in planes.iter().enumerate() {
            for (j, b) in planes.iter().enumerate().skip(i + 1) {
                meter.spend(planes.len())?;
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
                    meter.spend(corners.len())?;
                    let at = |p: &Point3| (*p - end).length() <= tol;
                    let k = corners.iter().position(at).unwrap_or_else(|| {
                        corners.push(end);
                        corners.len() - 1
                    });
                    for ring in [i, j] {
                        let Some(ring) = rings.get_mut(ring) else {
                            continue;
                        };
                        meter.spend(ring.len())?;
                        if !ring.contains(&k) {
                            ring.push(k);
                        }
                    }
                }
            }
        }
        for k in (foot..rings.len()).rev() {
            meter.spend(rings.len())?;
            if rings.get(k).is_some_and(|r| r.len() < 3) {
                rings.remove(k);
                walls.remove(k);
                planes.remove(k);
            }
        }
        for (ring, (_, m)) in rings.iter_mut().zip(&planes) {
            meter.spend(ring.len())?;
            if round(ring, &corners, *m).is_none() {
                return Ok(None);
            }
        }
        let mut under: Vec<usize> = (0..foot).collect();
        meter.spend(foot)?;
        if round(&mut under, &corners, -n).is_none() {
            return Ok(None);
        }
        rings.insert(0, under);
        Ok(Some(Self {
            on,
            plane: (plane, n),
            walls,
            planes,
            corners,
            rings,
        }))
    }

    /// Whether its rings close: each edge is run through once each way.
    fn closes_up(&self, meter: &mut Meter<'_>) -> Result<bool, LocalError> {
        let mut edges = BTreeSet::new();
        for ring in &self.rings {
            meter.spend(ring.len())?;
            for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
                if !edges.insert((a, b)) {
                    return Ok(false);
                }
            }
        }
        meter.spend(edges.len())?;
        Ok(edges.iter().all(|&(a, b)| edges.contains(&(b, a))))
    }

    /// `body` with the tip over its face `id` joined to it or cut from it, and those of `walls` in whose planes
    /// a side of the tip made a new face.
    fn with(
        &self,
        body: &Brep,
        id: FaceId,
        op: BooleanOp,
        cx: &mut Cx<'_>,
    ) -> Result<(Done<Offset>, BTreeSet<FaceId>), OffsetError> {
        let made = scx_make::polyhedron(&self.corners, &self.rings, cx)
            .map_err(|e| OffsetError::of_spent(e.kind()).unwrap_or_else(|| refused(id)))?;
        let done = solid_boolean(body, &made.body, op, cx).map_err(|e| match e {
            BooleanError::Cancelled => OffsetError::Stopped,
            BooleanError::Exhausted { .. } => OffsetError::Exhausted,
            BooleanError::Refused(_) | BooleanError::Unsupported(_) => refused(id),
            e => OffsetError::Boolean(e),
        })?;
        let mut done: Done<Offset> = done.kind();
        let sides = made.faces.faces.iter().skip(1).copied();
        let sides: BTreeMap<FaceId, FaceId> = sides.zip(self.walls.iter().copied()).collect();
        let wall = |x: Entity| {
            let Entity::Face(f) = x else {
                return None;
            };
            sides.get(&f).copied()
        };
        let created = done.changes.faces.created.iter().flat_map(|(_, from)| from);
        let new = created
            .filter_map(|o| match *o {
                Origin::Operand(_, x) => wall(x),
                _ => None,
            })
            .collect();
        // A piece of the tip's side is one of the wall it runs on from.
        done.changes = operands_as(done.changes, |x| {
            vec![wall(x).map_or(Origin::Free, Origin::Face)]
        });
        Ok((done, new))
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;

    use super::*;
    use crate::join::Join;

    /// The walk over a tip is on the caller's balance with the test that the face closes: the offset
    /// reports it, and a grant short of it or a set stop ends the look as such, never as a face with no
    /// tip over it.
    #[test]
    fn the_walk_over_a_tip_is_paid_from_the_callers_balance() {
        let doc = Document::default();
        let mut own = PlainCx::new();
        let cx = &mut own.cx(&doc);
        let mm = Length::from_mm;
        // a pyramid cut off at 6 of its 10 under a block that its point would stand in
        let at = |w: f64, z: f64| [[-w, -w], [w, -w], [w, w], [-w, w]].map(|[x, y]| [x, y, z]);
        let corners: Vec<Point3> = [at(5.0, 0.0), at(2.0, 6.0)]
            .concat()
            .into_iter()
            .map(Point3::from)
            .collect();
        let sides = (0..4).map(|k| vec![k, (k + 1) % 4, 4 + (k + 1) % 4, 4 + k]);
        let rings: Vec<_> = [vec![3, 2, 1, 0], vec![4, 5, 6, 7]]
            .into_iter()
            .chain(sides)
            .collect();
        let boss = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
        let mut block = |from: [f64; 3], size: [f64; 3]| {
            let at = Frame::new(from.into(), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, size.map(mm), cx).unwrap().body
        };
        let parts = [
            block([-20.0, -20.0, -5.0], [40.0, 40.0, 5.0]),
            block([12.0, -5.0, 0.0], [5.0, 10.0, 12.0]),
            block([-5.0, -5.0, 8.0], [17.0, 10.0, 4.0]),
        ];
        let body = parts.iter().fold(boss, |body, part| {
            let both = scx_boolean::boolean(&body, part, BooleanOp::Union, cx);
            both.unwrap().body
        });
        let top = (body.faces()).find(|f| {
            let on = f.outward_flat();
            on.is_some_and(|(o, n)| n.z > 0.9 && (o.z - 6.0).abs() < 1e-9)
        });
        let top = top.unwrap();
        let asks = [(top.id(), mm(9.0))];
        let tol = body.resolution().xsect().mm();

        let (go, set) = (Stop::new(), Stop::new());
        set.set();
        let look = |grant: u64, stop: &Stop| {
            let mut left = Budget::new(grant);
            let found = closing_tip(&mut End::of(&body, &asks), top, tol, &mut left, stop);
            (found.map(|t| t.is_some()), left.used())
        };
        let (found, cost) = look(u64::MAX, &go);
        assert_eq!(found, Ok(true));
        let test = &mut Budget::unlimited();
        let end = &mut End::of(&body, &asks);
        assert!(
            shut_among_planes(end, top, tol, test, &go)
                .unwrap()
                .is_some()
        );
        assert!(cost > test.used(), "{cost}: the walk costs nothing");
        assert_eq!(look(cost, &go).0, Ok(true));
        for grant in 0..cost {
            let short = look(grant, &go).0;
            assert_eq!(short, Err(OffsetError::Exhausted), "{grant} of {cost}");
        }
        assert_eq!(look(u64::MAX, &set).0, Err(OffsetError::Stopped));

        // and through the offset
        let run = |grant: u64, stop: &Stop| {
            let mut own = PlainCx::with_budget(grant);
            let cx = &mut own.cx_stopping(&doc, stop);
            let made = crate::offset_faces(&body, &asks, Join::Extend, cx);
            // counted only: nothing is made of the report here
            made.map(|Done { report, .. }| report.work)
                .map_err(|e| e.kind())
        };
        let whole = run(u64::MAX, &go).unwrap();
        assert!(whole > cost);
        assert_eq!(run(whole, &go), Ok(whole));
        for grant in (0..20).map(|k| whole * k / 20).chain([whole - 1]) {
            let short = run(grant, &go);
            let spent = Err(scx_num::error::ErrorKind::Exhausted);
            assert_eq!(short, spent, "{grant} of {whole}");
        }
    }
}
