// Written for solidcorex. Apache-2.0.
//! Whether two boundaries run through each other at one place of the way ([`crosses`]).
//!
//! Two bodies that overlap already have crossing boundaries, and the nearest two points found are
//! then rounding apart, which proves nothing. Where they share a point it is a root: the points of
//! two faces have four parameters, of an edge and a face three, and three equations say that they
//! are one. One of the four is kept, the one that leaves the other three the best determined, and
//! Krawczyk's test proves the root in a box about it. Boundaries that only touch have all their
//! partials in one plane, for which the test fails, as it must.

use scx_algo::krawczyk::{inverse3, krawczyk};
use scx_brep::{Brep, EdgeShape, Entity};
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::super::{Foot, ROUND, Witness};
use super::near::{At, Near, On, on_edge, on_face};
use super::strike::{STEPS, Ways, inside, partials, reach, row};
use super::travel::Pose;
use crate::error::{BodyqError, BodyqUnsupported};
use crate::geom::{curve_foot, surface_foot};

/// How far apart two points are taken for one, as a multiple of the rounding of a moved point.
const ONE: f64 = 64.0;

/// How far along the crossing another point of it is tried, where the one found is at the end of a
/// face or an edge or on a seam, as a part of the size of the bodies.
const ON: f64 = 1e-5;

/// Whether the two boundaries are proved to share a point near those of `near`, with the second
/// body where it is at the place `s`.
pub(super) fn crosses(
    near: &Near<'_>,
    s: f64,
    ways: Ways<'_>,
    budget: &mut Budget,
) -> Result<bool, BodyqError> {
    let pose = Pose::new(ways.there, s, 0.0, ways.size);
    if near.gap > ONE * pose.rounding() {
        return Ok(false);
    }
    let columns = columns(near, &pose);
    let Some((free, kept)) = freed(&columns) else {
        return Ok(false);
    };
    let step = columns
        .get(kept)
        .copied()
        .flatten()
        .map(|d| ON * ways.size / d.length());
    for by in [Some(0.0), step, step.map(|x| -x)].into_iter().flatten() {
        if let Some(near) = stepped(near, |k| if k == kept { by } else { 0.0 }, &pose)
            && meet(near, free, &pose, budget)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether a root near the two points of `near`, by Newton's steps in the parameters `free`, is
/// proved.
fn meet(
    mut near: Near<'_>,
    free: [usize; 3],
    pose: &Pose,
    budget: &mut Budget,
) -> Result<bool, BodyqError> {
    let pad = pose.rounding();
    for _ in 0..STEPS {
        budget.charge(1)?;
        let Some((d, inverse)) = solved(&near, free, pose) else {
            return Ok(false);
        };
        let f = near.a.point - near.moved;
        let step = inverse.map(|[x, y, z]| -Vec3::new(x, y, z).dot(f));
        let by = |k: usize| {
            let of = free.iter().zip(step).find(|(f, _)| **f == k);
            of.map_or(0.0, |(_, s)| s)
        };
        let Some(next) = stepped(&near, by, pose) else {
            return Ok(false);
        };
        near = next;
        let moved = d.iter().zip(step).map(|(d, s)| d.length() * s.abs());
        if moved.fold(0.0, f64::max) <= pad {
            break;
        }
    }
    proved(&near, free, pose, budget)
}

/// The two points with each of their four parameters moved on.
fn stepped<'a>(near: &Near<'a>, by: impl Fn(usize) -> f64, pose: &Pose) -> Option<Near<'a>> {
    let ([a0, a1], [b0, b1]) = (near.a.x, near.b.x);
    let a = put(&near.a, [a0 + by(0), a1 + by(1)])?;
    let b = put(&near.b, [b0 + by(2), b1 + by(3)])?;
    Near::of(a, b, pose)
}

/// The two points of `w`, where the bodies lie at the start. `None` for one that is a vertex.
pub(super) fn witnessed<'a>(
    w: &Witness,
    [a, b]: [&'a Brep; 2],
    ways: Ways<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Near<'a>>, BodyqError> {
    let mut read = |body: &'a Brep, foot: &Foot| -> Result<Option<On<'a>>, BodyqError> {
        if let Entity::Face(id) = foot.entity {
            let Some(face) = body.face(id) else {
                return Ok(None);
            };
            let (uv, ..) = surface_foot(face, foot.point, budget, stop)?;
            return Ok(Some(on_face(face, uv, false)));
        }
        let Entity::Edge(id) = foot.entity else {
            return Ok(None);
        };
        let Some(edge) = body.edge(id) else {
            return Ok(None);
        };
        let EdgeShape::Curve {
            curve, interval, ..
        } = edge.shape()
        else {
            return Ok(None);
        };
        let unread = BodyqError::Unsupported(BodyqUnsupported::Nurbs { at: foot.entity });
        let foot = curve_foot(curve, interval, foot.point, unread, budget, stop)?;
        Ok(foot.map(|(t, ..)| on_edge(edge, curve, t)))
    };
    let (Some(a), Some(b)) = (read(a, &w.a)?, read(b, &w.b)?) else {
        return Ok(None);
    };
    Ok(Near::of(a, b, &Pose::new(ways.there, 0.0, 0.0, ways.size)))
}

/// How the difference of the two points changes by their four parameters.
fn columns(near: &Near<'_>, pose: &Pose) -> [Option<Vec3>; 4] {
    let of = |p: &On<'_>| match p.at {
        At::Face(f) => {
            let [x, y] = p.x;
            partials(f.surface(), Point2::new(x, y)).map(Some)
        }
        At::Edge(_, c, t) => {
            let [d] = c.jet::<1>(t, Approach::Above).d;
            [Some(d), None]
        }
        At::Still(_) => [None; 2],
    };
    let ([au, av], [bu, bv]) = (of(&near.a), of(&near.b));
    let moved = |d: Option<Vec3>| d.map(|d| -pose.direction(d));
    [au, av, moved(bu), moved(bv)]
}

/// The three parameters whose columns are the furthest from one plane, and the one that is kept.
fn freed(columns: &[Option<Vec3>; 4]) -> Option<([usize; 3], usize)> {
    let mut best = None;
    for (free, kept) in [
        ([0, 1, 2], 3),
        ([0, 1, 3], 2),
        ([0, 2, 3], 1),
        ([1, 2, 3], 0),
    ] {
        let Some([a, b, c]) = picked(columns, free) else {
            continue;
        };
        let det = a.dot(b.cross(c)).abs() / (a.length() * b.length() * c.length());
        if det.is_finite() && best.is_none_or(|(d, _)| det > d) {
            best = Some((det, (free, kept)));
        }
    }
    best.map(|(_, free)| free)
}

fn picked<T: Copy>(of: &[Option<T>; 4], [i, j, k]: [usize; 3]) -> Option<[T; 3]> {
    let at = |i: usize| of.get(i).copied().flatten();
    Some([at(i)?, at(j)?, at(k)?])
}

/// The free columns and the rows of their inverse.
fn solved(near: &Near<'_>, free: [usize; 3], pose: &Pose) -> Option<([Vec3; 3], [[f64; 3]; 3])> {
    let d = picked(&columns(near, pose), free)?;
    Some((d, inverse3(d)?))
}

/// The point of the same face or edge at the parameters `x`.
fn put<'a>(p: &On<'a>, x: [f64; 2]) -> Option<On<'a>> {
    let [u, v] = x;
    if !(u.is_finite() && v.is_finite()) {
        return None;
    }
    match p.at {
        At::Face(f) => Some(on_face(f, Point2::new(u, v), false)),
        At::Edge(e, c, _) => Some(on_edge(e, c, u)),
        At::Still(_) => None,
    }
}

/// Whether a box about the two points is proved to hold a root in the parameters `free`.
fn proved(
    near: &Near<'_>,
    free: [usize; 3],
    pose: &Pose,
    budget: &mut Budget,
) -> Result<bool, BodyqError> {
    let ([a0, a1], [b0, b1]) = (near.a.x, near.b.x);
    let of = [a0, a1, b0, b1].map(Some);
    let (Some((_, inverse)), Some(x)) = (solved(near, free, pose), picked(&of, free)) else {
        return Ok(false);
    };
    let off = near.a.off + near.b.off + pose.rounding();
    let f = (near.a.point - near.moved).map(|x| Ivl::new(x - off, x + off));
    let root = krawczyk(
        x,
        inverse,
        |_| Ok::<_, BodyqError>(Some(row(f))),
        |over| {
            budget.charge(1)?;
            let j = slopes(near, free, reach(x, over), pose);
            Ok(j.map(|j| j.map(row)))
        },
    )?;
    Ok(root.is_some())
}

/// The free columns over the box of radii `radii` about the two points, enclosed. `None` where the
/// box leaves a face or an edge.
fn slopes(
    near: &Near<'_>,
    free: [usize; 3],
    radii: [f64; 3],
    pose: &Pose,
) -> Option<[Vec3<Ivl>; 3]> {
    let r = |k: usize| {
        let of = free.iter().zip(radii).find(|(f, _)| **f == k);
        of.map_or(0.0, |(_, r)| r)
    };
    let (ra, rb) = ([r(0), r(1)], [r(2), r(3)]);
    let axes = [Vec3::X, Vec3::Y, Vec3::Z];
    let [au, av] = over(&near.a, ra, axes)?;
    let [bu, bv] = over(&near.b, rb, axes.map(|n| pose.back(n)))?;
    let turned = |d: Option<Vec3<Ivl>>| {
        d.map(|d| {
            let by = 4.0 * ROUND * (d.x.mag() + d.y.mag() + d.z.mag());
            d.map(|x| Ivl::new(-x.hi - by, -x.lo + by))
        })
    };
    picked(&[au, av, turned(bu), turned(bv)], free)
}

/// The partials of a face or the derivative of an edge along three directions, enclosed over the
/// box of radius `r` about the point. `None` where the box is not all inside it.
fn over(p: &On<'_>, r: [f64; 2], axes: [Vec3; 3]) -> Option<[Option<Vec3<Ivl>>; 2]> {
    let ([x, y], [rx, ry]) = (p.x, r);
    match p.at {
        At::Face(f) => {
            let over = inside([x, y], [rx, ry], f)?;
            let [dx, dy, dz] = axes.map(|n| f.surface().along(n, over));
            let (dx, dy, dz) = (dx?, dy?, dz?);
            let du = Vec3::new(dx.du, dy.du, dz.du);
            Some([Some(du), Some(Vec3::new(dx.dv, dy.dv, dz.dv))])
        }
        At::Edge(e, c, t) => {
            let EdgeShape::Curve { interval, .. } = e.shape() else {
                return None;
            };
            if !(interval.min() <= t - rx && t + rx <= interval.max()) {
                return None;
            }
            let [d] = c
                .jet_over::<Ivl, 1>(Ivl::new(t - rx, t + rx), Approach::Above)
                .d;
            let along =
                |n: Vec3| d.x * Ivl::from(n.x) + d.y * Ivl::from(n.y) + d.z * Ivl::from(n.z);
            let [x, y, z] = axes.map(along);
            Some([Some(Vec3::new(x, y, z)), None])
        }
        At::Still(_) => None,
    }
}
