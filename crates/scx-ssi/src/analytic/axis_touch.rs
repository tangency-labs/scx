// Written for solidcorex. Apache-2.0.
//! Two revolutions on one axis whose turns cover apart angles (row PF2641): they meet only
//! on the axis, at a pole both generators reach.
//!
//! A sweep whose profile reaches past a bend's axis revolves each side of the cut about that
//! axis on its own (`scx_make`'s bent sweep, the pin's `swept_run` with `halves_across`): the
//! side on the path's side turns one way from the cut, the side past the axis the other way,
//! so their walls stand in apart half-planes about the axis and touch only where a profile
//! curve crosses the cut, at the axis. There both walls collapse to one point (each
//! generator's pole), and the general intersector, which reads the pair near the touch as a
//! tangent band, cannot decide it.
//!
//! # The proof
//!
//! - **One half-plane each.** Every control point of a generator lies within the rounding of
//!   the plane through the axis along a unit `e` square to it, on `e`'s side, and the weights
//!   are positive, so the curve lies in the half-plane (in its points' hull). There a point's
//!   distance from the axis is `rho = e . (G - o)` to within the rounding: linear in the
//!   point, so a piece's control points bound it.
//! - **Apart angles.** The face over `u0..u1` covers the azimuths `phi + s [u0, u1]` (`phi`
//!   the half-plane's, `s` the axis's sense against the first's). Where the two arcs are at
//!   least `g > 0` apart round the axis, two points at `rho1` and `rho2` from it are at least
//!   `max(rho1, rho2) sin(min(g, pi / 2))` apart (`overlap::apart_angle`'s bound), so a
//!   point within the tolerance of both surfaces lies within
//!   `r0 = (tol + slack) / sin(min(g, pi / 2))` of the axis on both.
//! - **Near the axis.** Each generator over the face's `v` is halved until each piece either
//!   stays beyond `r0` (its least `rho` over its control points) or has its control points in
//!   a box no wider than the tolerance. A piece wholly within `r0` and wider than that runs
//!   along the axis: no answer here.
//! - **The touch.** Points of both lie in near pieces of both whose heights are within the
//!   tolerance. Such pieces, gathered by height, make one touch each, answered as the pole of
//!   the first surface there when both generators have a pole in the face within the
//!   tolerance of each other; no near pieces matched is [`Intersection::Empty`]. Anything
//!   else (a cluster with no shared pole) is the general intersector's.
//!
//! Taken up front when both surfaces are procedural revolutions on one axis (the second's
//! axis within the rounding of the first's over the pair's reach) with planar generators in
//! apart half-planes: `None` for any other pair, decided before any solve.

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_surface::{Definition, Procedural, Revolution};

use super::{Contact, Intersection, IntersectionPoint};

/// The rounding of a coordinate of size `size`: the slack within which a point is on a
/// plane or a line through the stored axis.
fn rounding(size: f64) -> f64 {
    8.0 * f64::EPSILON * size
}

/// A revolution read about the first one's axis: its generator over the face's `v` (`v`),
/// the unit `e` of its half-plane, and its axis's sense against the first's (`1` or `-1`).
struct Side {
    generator: NurbsCurve<3>,
    e: Vec3,
    v: Extent1d,
    revolution: Revolution,
    sense: f64,
}

/// The pair when both are procedural revolutions on one axis whose faces turn through apart
/// angles (module docs): `None` for any other pair, decided before any solve.
pub(super) fn apart(
    x: &Procedural,
    xe: &Extent2d,
    y: &Procedural,
    ye: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let (Definition::Revolution(ra), Definition::Revolution(rb)) = (x.definition(), y.definition())
    else {
        return None;
    };
    let (axis, o) = (ra.axis().as_vec(), ra.origin());
    let size = reach(ra, o).max(reach(rb, o)) + o.to_vec().length();
    let slack = rounding(size);
    let b_axis = rb.axis().as_vec();
    let sense = if axis.dot(b_axis) < 0.0 { -1.0 } else { 1.0 };
    let w = rb.origin() - o;
    // On one axis: the second's axis direction and point within the rounding over the reach.
    if axis.cross(b_axis).length() * size > slack || (w - axis * w.dot(axis)).length() > slack {
        return None;
    }
    let a = side(ra.clone(), xe, axis, o, slack, 1.0)?;
    let b = side(rb.clone(), ye, axis, o, slack, sense)?;
    let gap = gap(&a, xe, &b, ye, axis)?;
    let r0 = (tol + slack) / fmath::sin(gap.min(FRAC_PI_2));
    if !r0.is_finite() {
        return None;
    }
    let near_a = near(&a, axis, o, r0, tol)?;
    let near_b = near(&b, axis, o, r0, tol)?;
    // Heights of the pieces of each that have a partner within the tolerance.
    let mut matched: Vec<[f64; 2]> = Vec::new();
    for pa in &near_a {
        for pb in &near_b {
            if pa[0] <= pb[1] + tol && pb[0] <= pa[1] + tol {
                matched.push(*pa);
                matched.push(*pb);
            }
        }
    }
    if matched.is_empty() {
        return Some(Intersection::Empty);
    }
    matched.sort_by(|p, q| p[0].total_cmp(&q[0]));
    let mut clusters: Vec<[f64; 2]> = Vec::new();
    for h in matched {
        match clusters.last_mut() {
            Some(c) if h[0] <= c[1] + tol => c[1] = c[1].max(h[1]),
            _ => clusters.push(h),
        }
    }
    let height = |p: Point3| (p - o).dot(axis);
    let mut points = Vec::with_capacity(clusters.len());
    for c in clusters {
        if c[1] - c[0] > tol {
            return None;
        }
        let in_cluster = |s: &Side| {
            s.revolution.poles().into_iter().find(|q| {
                s.v.contains_value(q.v, 0.0) && (c[0] - tol..=c[1] + tol).contains(&height(q.point))
            })
        };
        let (pa, pb) = (in_cluster(&a)?, in_cluster(&b)?);
        if pa.point.distance(pb.point) > tol {
            return None;
        }
        points.push(IntersectionPoint {
            point: pa.point,
            contact: Contact::Tangent,
        });
    }
    Some(Intersection::Pieces {
        curves: Vec::new(),
        points,
    })
}

/// The farthest a control point of `r`'s generator stands from `o`.
fn reach(r: &Revolution, o: Point3) -> f64 {
    r.generator_nurbs().map_or(f64::INFINITY, |g| {
        g.points()
            .iter()
            .map(|&[px, py, pz]| (Point3::new(px, py, pz) - o).length())
            .fold(0.0, f64::max)
    })
}

/// `r` read about the first axis: its generator over the face's `v`, in one half-plane.
fn side(
    revolution: Revolution,
    e2: &Extent2d,
    axis: Vec3,
    o: Point3,
    slack: f64,
    sense: f64,
) -> Option<Side> {
    let v = e2.y_interval().intersect(revolution.range())?;
    let whole = revolution.generator_nurbs()?;
    if whole
        .weights()
        .is_some_and(|w| w.iter().any(|&x| x.is_nan() || x <= 0.0))
    {
        return None;
    }
    let generator = clipped(whole, v)?;
    let radial: Vec<Vec3> = generator
        .points()
        .iter()
        .map(|&[px, py, pz]| {
            let w = Point3::new(px, py, pz) - o;
            w - axis * w.dot(axis)
        })
        .collect();
    let far = radial
        .iter()
        .copied()
        .max_by(|p, q| p.length().total_cmp(&q.length()))?;
    let e = far.normalized()?.as_vec();
    let across = axis.cross(e);
    let planar = radial
        .iter()
        .all(|r| r.dot(across).abs() <= slack && r.dot(e) >= -slack);
    planar.then_some(Side {
        generator,
        e,
        v,
        revolution,
        sense,
    })
}

/// `g` over `v` (inside its domain), split at `v`'s ends where they are inside.
pub(super) fn clipped(g: NurbsCurve<3>, v: Extent1d) -> Option<NurbsCurve<3>> {
    let d = g.domain();
    let g = if v.min() > d.min() && v.min() < d.max() {
        g.split(v.min()).ok()?.1
    } else {
        g
    };
    let d = g.domain();
    if v.max() > d.min() && v.max() < d.max() {
        Some(g.split(v.max()).ok()?.0)
    } else {
        Some(g)
    }
}

/// The least angle between the arcs of azimuth the two faces cover about `axis`, if they
/// are apart (more than zero); `None` where they overlap or either covers a whole turn.
fn gap(a: &Side, ae: &Extent2d, b: &Side, be: &Extent2d, axis: Vec3) -> Option<f64> {
    let (ua, ub) = (ae.x_interval(), be.x_interval());
    let (la, lb) = (ua.length(), ub.length());
    if la + lb >= TAU {
        return None;
    }
    // b's half-plane's azimuth from a's, right-handed about the first axis.
    let phi = fmath::atan2(b.e.dot(axis.cross(a.e)), b.e.dot(a.e));
    // Each arc as its start and length, right-handed about the first axis.
    let a0 = ua.min();
    let b0 = if b.sense > 0.0 {
        phi + ub.min()
    } else {
        phi - ub.max()
    };
    let start = (b0 - a0).rem_euclid(TAU);
    let (before, after) = (start - la, TAU - (start + lb));
    (before > 0.0 && after > 0.0).then_some(before.min(after))
}

/// The heights along `axis` (from `o`) of the pieces of `s`'s generator within `r0` of the
/// axis, each no wider than `tol` (module docs); `None` where the generator runs along the
/// axis or halving does not reach that width within a double's precision.
fn near(s: &Side, axis: Vec3, o: Point3, r0: f64, tol: f64) -> Option<Vec<[f64; 2]>> {
    let mut out = Vec::new();
    let mut stack = vec![(s.generator.clone(), 0_u32)];
    while let Some((g, depth)) = stack.pop() {
        let (mut rho, mut h) = (
            [f64::INFINITY, f64::NEG_INFINITY],
            [f64::INFINITY, f64::NEG_INFINITY],
        );
        for &[px, py, pz] in g.points() {
            let w = Point3::new(px, py, pz) - o;
            let (r, z) = (w.dot(s.e), w.dot(axis));
            rho = [rho[0].min(r), rho[1].max(r)];
            h = [h[0].min(z), h[1].max(z)];
        }
        if rho[0] > r0 {
            continue;
        }
        let wide = fmath::hypot(rho[1] - rho[0], h[1] - h[0]);
        if wide <= tol {
            out.push(h);
            continue;
        }
        if rho[1] <= r0 || depth >= f64::MANTISSA_DIGITS {
            return None;
        }
        let d = g.domain();
        let (left, right) = g.split(0.5 * (d.min() + d.max())).ok()?;
        stack.push((left, depth + 1));
        stack.push((right, depth + 1));
    }
    Some(out)
}

#[cfg(test)]
mod tests;
