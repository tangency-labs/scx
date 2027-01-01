// Written for solidcorex. Apache-2.0.
//! A straight edge across two folds (#2667). One fold crosses the edge itself. The
//! next pierces the edge's wall a resolution inside it. The boundary test sees the
//! second fold on the edge too, from either operand. The midpoints then join and the
//! section across the strip is lost, even though its ends are past coincidence.
//!
//! The distance square to the two lines tells whether the fold reaches the edge.
//! At the resolution (D190), keep the wall hit where the opposite fold crosses
//! the edge and the strip measured square to its folds is wider than the reach.
//! The edge then crosses the strip's plane at just one point. Tell stage 4 by
//! [`Apart`], or the section, all within reach of the edge, is read along it.

use scx_brep::{Brep, Edge, EdgeShape, FaceId, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::tol::{least_apart_along, rounding_of_copies};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Axis, Vec3};
use scx_surface::Surface;

use super::{Apart, Contact, Found, Member, On, Scanned, wider_than_resolution};
use crate::error::BooleanError;
use crate::geom::{Operands, Side};
use crate::points::as_vertex;

/// The direction of a straight edge without a fit.
fn direction(edge: Edge<'_>) -> Option<Vec3> {
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        ..
    } = edge.shape()
    else {
        return None;
    };
    if edge.accuracy().is_some() {
        return None;
    }
    Some(*line.direction().normalized()?)
}

/// The wall of `edge` pierced squarely by `fold` at its own point.
fn pierced(
    body: &Brep,
    edge: Edge<'_>,
    fold: Member,
    along: Vec3,
    rounding: f64,
) -> Option<Member> {
    for fin in edge.fins() {
        let wall = body.face(fin.face)?;
        let Surface::Plane(plane) = wall.surface() else {
            continue;
        };
        let frame = plane.frame();
        if wall.accuracy().is_some()
            || along.cross(*frame.z()).length() > rounding_of_copies(1.0).mm()
        {
            continue;
        }
        let d = fold.point - frame.origin();
        let uv = Point2::new(d.dot(*frame.x()), d.dot(*frame.y()));
        let point = plane.point(uv);
        if point.distance(fold.point) <= rounding && wall.contains_uv(uv) == Some(UvSide::Inside) {
            return Some(Member {
                on: On::Face {
                    face: wall.id(),
                    uv,
                },
                point,
            });
        }
    }
    None
}

/// An edge meeting away from either end.
fn interior(ops: Operands<'_>, c: &Contact) -> bool {
    !c.tangent
        && c.off_end.is_none()
        && !c.closing
        && !wider_than_resolution(ops, c.reach)
        && Side::BOTH
            .into_iter()
            .all(|side| as_vertex(ops, side, c).is_none())
}

/// The planar strip between the near fold and the one that actually crosses the
/// edge. Both crossings must be inside their edges. Only straight, parallel
/// opposite sides of a four-sided plane qualify.
fn strip(
    ops: Operands<'_>,
    side: Side,
    near: [Member; 2],
    other: &Contact,
    reach: f64,
    rounding: f64,
) -> Option<FaceId> {
    let [p, q] = near;
    let [a, b] = other.members;
    let [r, s] = match side {
        Side::A => [a, b],
        Side::B => [b, a],
    };
    let (On::Edge { edge: g, .. }, On::Edge { edge: h, .. }) = (q.on, s.on) else {
        return None;
    };
    if g == h
        || p.on.key() != r.on.key()
        || r.point.distance(s.point) > rounding
        || p.point.distance(r.point) > reach
        || !interior(ops, other)
    {
        return None;
    }
    let body = ops.of(side.other());
    let (g, h) = (body.edge(g)?, body.edge(h)?);
    let (u, v) = (direction(g)?, direction(h)?);
    if u.cross(v).length() > rounding_of_copies(1.0).mm()
        || (s.point - q.point).cross(u).length() <= reach
    {
        return None;
    }
    g.fins().map(|fin| fin.face).find(|&f| {
        h.fins().any(|fin| fin.face == f)
            && body.face(f).is_some_and(|w| {
                matches!(w.surface(), Surface::Plane(_))
                    && w.accuracy().is_none()
                    && w.uses().take(5).count() == 4
            })
    })
}

/// Read both reports of the near pair as the same edge-face hit. Look for an
/// opposite crossing only for straight edges at the resolution, away from ends.
pub(super) fn separate(
    ops: Operands<'_>,
    found: &mut Found,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let (Some(a), Some(b)) = (ops.a.bounding_box(), ops.b.bounding_box()) else {
        return Ok(());
    };
    let bounds = a.union(b);
    let at = Axis::ALL.map(|i| bounds.min_at(i).abs().max(bounds.max_at(i).abs()));
    let rounding = rounding_of_copies(ops.size()).mm();
    let mut scanned = Scanned::default();
    let mut changes = Vec::new();
    for (i, c) in found.contacts.iter().enumerate() {
        stop.check()?;
        let [p, q] = c.members;
        let (On::Edge { edge: a, .. }, On::Edge { edge: b, .. }) = (p.on, q.on) else {
            continue;
        };
        if p.point.distance(q.point) <= rounding || !interior(ops, c) {
            continue;
        }
        let (Some(e), Some(g)) = (ops.a.edge(a), ops.b.edge(b)) else {
            continue;
        };
        let (Some(u), Some(v)) = (direction(e), direction(g)) else {
            continue;
        };
        let n = u.cross(v);
        let Some(limit) = least_apart_along(ops.a.resolution(), n, at) else {
            continue;
        };
        if (p.point - q.point).dot(n).abs() < limit.mm() * n.length() {
            continue;
        }
        for (side, edge, pair, along) in [(Side::A, e, [p, q], v), (Side::B, g, [q, p], u)] {
            budget.charge(1)?;
            let [_, fold] = pair;
            let Some(wall) = pierced(ops.of(side), edge, fold, along, rounding) else {
                continue;
            };
            scanned.pass(found.contacts.len(), budget)?;
            if let Some(face) = found
                .contacts
                .iter()
                .find_map(|other| strip(ops, side, pair, other, c.reach, rounding))
            {
                found.apart.push(Apart {
                    side,
                    edge: edge.id(),
                    face,
                    reach: c.reach,
                });
                changes.push((i, Contact::of(side, wall, fold, c.reach, false)));
                break;
            }
        }
    }
    for (i, hit) in changes {
        if let Some(c) = found.contacts.get_mut(i) {
            *c = hit;
        }
    }
    Ok(())
}
