// Written for solidcorex. Apache-2.0.
//! A planar NURBS face that folds over itself (row `PF3003`): [`run`] lists each face whose
//! surface's normal points both ways inside its region as [`Finding::FaceFolds`].
//!
//! The pin has no counterpart: it accepts a planar spline face that folds (its plane edit
//! builds one, the dart of row `PF2987`'s review), and no test of `AssertValid` sees it. A
//! face's region must be one sheet; a fold covers part of it twice.
//!
//! **The faces asked.** A face on a [`Surface::Nurbs`] with clamped knots and positive
//! weights, whose one loop runs on its domain's box (every pcurve a line or a NURBS curve on
//! one side of the box, every point use on the box): the face is the whole box, so each
//! corner of the box is a corner of the face with the region beside it. The net lies within
//! a slab no thicker than the body's zone: the face is planar to the resolution. Any other
//! face is not asked (a net may fold past its trim, outside the face: `PF2850`).
//!
//! **The test.** Each corner of the box is a corner of the net (clamped knots), where the
//! partials run along the net's first steps, `S_u = c (P_u - P_c)` and `S_v = c' (P_v - P_c)`
//! with `c, c' > 0` (positive weights), reversed at a high end. The sign of the projection's
//! Jacobian from a point `Q` far off the slab is the sign of `det[S_u, S_v, Q - S]`, which
//! `orient3d(P_c, P_u, P_v, Q)` gives exactly on the net as stored. Two corners of strictly
//! opposite signs prove the fold: the Jacobian is continuous on the region, so it is positive
//! near one corner and negative near the other, and a map of a connected open region that is
//! one to one keeps one orientation (invariance of domain). So two points of the face lie on
//! one ray from `Q`, inside the slab, within its thickness over the ray's cosine; `Q` is
//! placed `2^20` box diagonals off, so that cosine is `1 - 2^-39` or more and the two points
//! are within the zone, one place. A corner whose step is zero (a pole) is not signed; a net
//! whose corners agree is not decided either way, and nothing is listed.
//!
//! The work charged is each asked net's size.

use core::cmp::Ordering;

use scx_brep::{Brep, Face, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::predicates::orient3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::error::CheckError;
use crate::findings::Finding;

/// How far off the slab the projection's centre stands, in box diagonals: `2^20`, so the
/// rays through the box lean by `2^-19` at most (module docs).
const FAR: f64 = 1_048_576.0;

/// The margin on the slab's thickness for the rays' lean: `1 / cos` of it is below
/// `1 + 2^-38`, taken as `2^-30` with room for the rounding of the centre.
const LEAN: f64 = 1.0 / 1_073_741_824.0;

/// The faces of `body` proved to fold over themselves.
pub(crate) fn run(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Finding>, CheckError> {
    let zone = body.resolution().zone().mm();
    let mut out = Vec::new();
    for face in body.faces() {
        let Surface::Nurbs(net) = face.surface() else {
            continue;
        };
        stop.check().map_err(|_| CheckError::Cancelled)?;
        budget
            .charge(net.points().points().len() as u64)
            .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
        if !whole_box(&face, net.domain()) {
            continue;
        }
        if let Some(at) = folds(net, zone) {
            out.push(Finding::FaceFolds {
                face: face.id(),
                at,
            });
        }
    }
    Ok(out)
}

/// Whether the face's one loop runs on the box `bx` alone (module docs).
fn whole_box(face: &Face<'_>, bx: Extent2d) -> bool {
    let mut loops = face.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return false;
    };
    let (u0, u1, v0, v1) = (bx.x_min(), bx.x_max(), bx.y_min(), bx.y_max());
    let on_u = |u: f64| u == u0 || u == u1;
    let on_v = |v: f64| v == v0 || v == v1;
    // all the points on one side of the box
    let on_side = |pts: &mut dyn Iterator<Item = Point2>| {
        let pts: Vec<Point2> = pts.collect();
        pts.first().is_some_and(|p| {
            (on_u(p.x) && pts.iter().all(|q| q.x == p.x))
                || (on_v(p.y) && pts.iter().all(|q| q.y == p.y))
        })
    };
    lp.uses().all(|u| match u.geom() {
        UseGeom::Point(p) => on_u(p.x) || on_v(p.y),
        UseGeom::Pcurve {
            curve: Curve2::Line(l),
            ..
        } => {
            let (o, d) = (l.origin(), l.direction());
            (d.x == 0.0 && on_u(o.x)) || (d.y == 0.0 && on_v(o.y))
        }
        UseGeom::Pcurve {
            curve: Curve2::Nurbs(c),
            ..
        } => on_side(&mut c.points().iter().map(|p| Point2::new(p[0], p[1]))),
        UseGeom::Pcurve { .. } => false,
    })
}

/// Two corners of the box (uv) where the net's projection turns opposite ways, when the
/// net is planar to `zone` and they are found (module docs).
fn folds(net: &NurbsSurface<3>, zone: f64) -> Option<[Point2; 2]> {
    let (ku, kv) = (net.knot_vector(ParamAxis::U), net.knot_vector(ParamAxis::V));
    if !ku.is_clamped() || !kv.is_clamped() {
        return None;
    }
    if let Some(w) = net.weights()
        && !w.points().iter().all(|&w| w > 0.0)
    {
        return None;
    }
    let points = net.points();
    let (rows, cols) = (points.nrows(), points.ncols());
    if rows < 2 || cols < 2 {
        return None;
    }
    let at = |i: usize, j: usize| points.get(i, j).map(|p| Point3::from_array(*p));
    let (r, c) = (rows - 1, cols - 1);
    // the slab: a normal across the diagonals, the net's offsets along it
    let n = (at(r, c)? - at(0, 0)?).cross(at(r, 0)? - at(0, c)?);
    let len = n.length();
    if len.partial_cmp(&0.0) != Some(Ordering::Greater) {
        return None;
    }
    let n = n / len;
    let base = at(0, 0)?;
    let (mut lo, mut hi, mut err) = (0.0_f64, 0.0_f64, 0.0_f64);
    let (mut bmin, mut bmax) = (base, base);
    for p in points.points() {
        let p = Point3::from_array(*p);
        let d = p - base;
        let s = d.dot(n);
        lo = lo.min(s);
        hi = hi.max(s);
        // the rounding of `p - base` and of the dot product
        let mag = (p.x.abs() + base.x.abs()) * n.x.abs()
            + (p.y.abs() + base.y.abs()) * n.y.abs()
            + (p.z.abs() + base.z.abs()) * n.z.abs();
        err = err.max(gamma(5) * mag);
        bmin = Point3::new(bmin.x.min(p.x), bmin.y.min(p.y), bmin.z.min(p.z));
        bmax = Point3::new(bmax.x.max(p.x), bmax.y.max(p.y), bmax.z.max(p.z));
    }
    // `n`'s length is 1 within gamma(4); the offsets are over it
    let thick = (hi - lo + 2.0 * err) * (1.0 + gamma(5));
    if (thick * (1.0 + LEAN)).partial_cmp(&zone) != Some(Ordering::Less) {
        return None;
    }
    let diag = (bmax - bmin).length();
    if diag.partial_cmp(&0.0) != Some(Ordering::Greater) {
        return None;
    }
    let mid = bmin + (bmax - bmin) * 0.5;
    let q = mid + n * (FAR * diag);
    let (u0, u1, v0, v1) = {
        let b = net.domain();
        (b.x_min(), b.x_max(), b.y_min(), b.y_max())
    };
    let (mut front, mut back) = (None, None);
    for (i, ni, u) in [(0, 1, u0), (r, r - 1, u1)] {
        for (j, nj, v) in [(0, 1, v0), (c, c - 1, v1)] {
            let sign = orient3d(at(i, j)?, at(ni, j)?, at(i, nj)?, q);
            // a high end reverses its step: once for each
            let sign = if (i == r) == (j == c) {
                sign
            } else {
                sign.reverse()
            };
            let corner = Point2::new(u, v);
            match sign {
                Ordering::Greater => front = front.or(Some(corner)),
                Ordering::Less => back = back.or(Some(corner)),
                Ordering::Equal => {}
            }
        }
    }
    Some([front?, back?])
}
