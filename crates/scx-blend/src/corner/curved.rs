// Written for solidcorex. Apache-2.0.
//! The setbacks at a corner beside curved faces (#2343; the pin's `blend_corner/setback.rs`
//! `corner_quadrics`, `curved_least`, `along_edge` and the curved branch of `set_backs`):
//! three or more circular rounds of one convexity, each of one radius, along every edge of
//! a vertex whose faces are planes, cylinders, cones and spheres, at least one of them
//! curved.
//!
//! **The faces.** Each face is its surface about the vertex with its normal out of the
//! material (its shell's solid side), and the signed distance from it along that normal: a
//! plane's `(x - o) . n`; a cylinder's or a cone's `sign (rho - (r + k h)) / sqrt(1 + k^2)`
//! (`rho` the distance from the axis, `h` the height along it); a sphere's
//! `sign (|x - o| - r)`. The distance's gradient is the unit normal of the surface of its
//! level through the point, so the ball of radius `r` rolling on two faces has its centre
//! where both distances are `-s r` (`s` 1 at a convex corner, -1 at a concave one: the ball
//! in the material, or out of it), and touches each face at `X + s r n(X)`.
//!
//! **The least.** On each face `i`, the rounds `a` and `b` beside it cross where their rails
//! meet: the point `P` of the face whose ball centres `P - s r_a n_i(P)` and
//! `P - s r_b n_i(P)` lie at their radii inside the rounds' other faces (Newton from the
//! vertex on the closed-form distances, the Jacobian by central differences, at most 60
//! steps, to `1e-13` of the corner's size). Each ball centre lies as far along its round's
//! edge as the plane square to the edge through it ([`Round::station`], an arc length), and an
//! edge's least is the farther of its two faces' ([`Cut`]). A centre past the edge's far end
//! cuts the whole edge, where no setback fits ([`SetbackError::NoSetback`]), and one whose
//! station is not found refuses ([`SetbackError::NoCrossing`]) and grants no room, at this
//! corner or at the far one.
//!
//! **The setback.** The default is the pin's `max(1.5 r, least + r / 4)`, shrunk to the
//! edge's room less a quarter radius where longer (the pin's unasked fit); an asked one is
//! held at or above the least and within the room. The room is the edge's certified length
//! (the lower side of its bracket) less the far end's claim (the setback asked there, else
//! the far corner's least along the edge) and [`ROOM_MARGIN`] of the edge's tolerances, as
//! between planes ([`super::room`]).
//!
//! **The section.** At the setback `d` the plane square to the edge through its point there
//! holds the ball: its centre where both distances are `-s r` in that plane (Newton, the
//! Jacobian the normals'), its feet `X + s r n_k(X)`. The round ends on the ball's circle of
//! contact, in the plane through the centre square to the ball's path `n_0(X) x n_1(X)`. That
//! is the plane square to the edge where the path runs along the edge (a line between a plane
//! and a cylinder's ruling, a circle about a cylinder's, cone's or sphere's axis), and leans
//! off it elsewhere, as on the ellipse a slanted plane cuts from a cylinder (row `PF6529`): the
//! setback is where the ball stands, and its circle the round's end (the pin's
//! `calc_set_back_vert` places the ball so, and `gather_ends` ends the round on its own ball's
//! section there). The rails' tangents at the feet follow from the path: `(I + s r H_k) g`, `g`
//! the path's direction and `H_k` the Hessian of face `k`'s distance at the centre.
//!
//! **What is refused.** Anything outside these terms keeps the answer it had before, the
//! planar setbacks' (a face that is not a plane, [`SetbackError::NotPlanar`], or an edge that
//! is not a line), as where a ball's centre at its setback is not found.

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

#[cfg(test)]
mod tests;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::arc_length::AtLength;
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::quadric_ball::Quadric;

pub(crate) mod certify;
pub(crate) mod general;
use super::{
    BlendOptions, CrossingMiss, EdgeSetback, ROOM_MARGIN, SetbackError, ask_of, clearing,
    default_within,
};
use crate::{Bend, BlendAsk, Corner, CornerKind, Plan, Size};

/// The rounding of one operation, over its result.
const UNIT: f64 = 0.5 * f64::EPSILON;

/// The pin's `EFF_ZERO`: the least determinant a Newton step is taken through.
const EFF_ZERO: f64 = 1e-12;

/// The most Newton steps (the pin's 60).
const STEPS: usize = 60;

/// A curved corner's face's surface in world coordinates, its normal out of the material.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum FaceShape {
    /// A plane.
    Plane,
    /// The cylinder (`slope` zero) or cone of the unit `axis` through `origin`, of radius
    /// `radius + slope h` at `h` along the axis.
    Round {
        /// A point of the axis.
        origin: Point3,
        /// The unit axis.
        axis: Vec3,
        /// The radius at `origin`.
        radius: f64,
        /// The change of radius per unit along the axis.
        slope: f64,
    },
    /// The sphere of `radius` about `centre`.
    Sphere {
        /// The centre.
        centre: Point3,
        /// The radius.
        radius: f64,
    },
}

/// One round's end at a curved corner, at its setback.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct CurvedEnd {
    /// The setback, its rail ends the ball's feet.
    pub set: EdgeSetback,
    /// The round's radius.
    pub radius: f64,
    /// The ball's centre at the setback.
    pub centre: Point3,
    /// The edge's unit tangent at the setback, away from the vertex: the plane square to it
    /// holds the ball's centre.
    pub along: Vec3,
    /// The unit direction of the ball's path at the setback, away from the vertex: the round's
    /// end section lies in the plane square to it.
    pub path: Vec3,
    /// The unit tangents of the rails at the feet, away from the vertex, in the order of
    /// `set.faces`.
    pub rails: [Vec3; 2],
    /// The edge's room (module docs): its certified length less the far end's claim and the
    /// fit margin.
    pub room: f64,
    /// How far along the edge from its far end the far corner's rounds' rails cut the round,
    /// part of the far end's claim on `room` (zero where the claim is an asked setback, or
    /// none): `room` is then the round's rail reach (the pin's `gather_ends`, #13647).
    pub cut: f64,
    /// The edge curve's parameters at the vertex and at the setback.
    pub run: [f64; 2],
    /// The edge's point at the setback.
    pub point: Point3,
}

/// A corner beside curved faces at its setbacks ([`curved_setbacks`]).
#[derive(Debug, Clone)]
pub(crate) struct CurvedCorner {
    /// Each round's end, in the corner's order of its rounds.
    pub ends: Vec<CurvedEnd>,
    /// Each face at the corner and its shape.
    pub faces: Vec<(FaceId, FaceShape)>,
    /// The vertex.
    at: Point3,
    /// Each face's surface about the vertex, its normal out of the material.
    forms: Vec<(FaceId, Quadric)>,
}

impl CurvedCorner {
    /// The surface of `face` in world coordinates, its normal out of the material, and that
    /// normal at the vertex; `None` where it is not one of the corner's faces.
    pub(crate) fn world_form(&self, face: FaceId) -> Option<(Quadric, Vec3)> {
        let q = self
            .forms
            .iter()
            .find_map(|&(f, q)| (f == face).then_some(q))?;
        let normal = q.normal(Vec3::new(0.0, 0.0, 0.0))?;
        let at = self.at - Point3::ORIGIN;
        Some((q.moved(at), normal))
    }

    /// The shape of `face`, where it is one of the corner's.
    pub(crate) fn shape(&self, face: FaceId) -> Option<FaceShape> {
        self.faces
            .iter()
            .find_map(|&(f, s)| (f == face).then_some(s))
    }
}

/// A face at the corner, about its vertex.
#[derive(Debug, Clone, Copy)]
struct Side {
    id: FaceId,
    form: Quadric,
}

/// The signed distance of `x` (about the vertex) from `q` along its normal (module docs).
pub(crate) fn distance(q: &Quadric, x: Vec3) -> f64 {
    match *q {
        Quadric::Plane { o, n } => (x - o).dot(n),
        Quadric::Round { o, z, r, k, sign } => {
            let w = x - o;
            let h = w.dot(z);
            let rho = (w - z * h).length();
            sign * (rho - (r + k * h)) / fmath::hypot(1.0, k)
        }
        Quadric::Sphere { o, r, sign } => sign * ((x - o).length() - r),
    }
}

/// The gradient of `q`'s distance at `x` (module docs), a unit vector: a plane's normal; on
/// a cylinder or a cone `sign (u - k z) / sqrt(1 + k^2)`, `u` the unit radial direction; on a
/// sphere `sign u`, `u` the unit direction from its centre. Off the surface this is not the
/// normal of the implicit form's level there (on a cone they part: the pin's `Face::distance`
/// normal field, which runs along the normal lines). `None` on an axis or a centre.
pub(crate) fn gradient(q: &Quadric, x: Vec3) -> Option<Vec3> {
    match *q {
        Quadric::Plane { n, .. } => Some(n),
        Quadric::Round { o, z, k, sign, .. } => {
            let w = x - o;
            let radial = w - z * w.dot(z);
            let rho = radial.length();
            if !(rho > 0.0) {
                return None;
            }
            let u = radial * (1.0 / rho);
            Some((u - z * k) * (sign / fmath::hypot(1.0, k)))
        }
        Quadric::Sphere { o, sign, .. } => {
            let w = x - o;
            let l = w.length();
            if !(l > 0.0) {
                return None;
            }
            Some(w * (sign / l))
        }
    }
}

/// `H v`, `H` the Hessian of `q`'s distance at `x` (module docs): zero on a plane; on a
/// cylinder or a cone `sign cos (v - (v . z) z - (v . u) u) / rho`, `u` the unit radial
/// direction and `cos` the cone's half angle's; on a sphere `sign (v - (v . u) u) / |x - o|`.
/// `None` on an axis or a centre.
pub(crate) fn hessian_times(q: &Quadric, x: Vec3, v: Vec3) -> Option<Vec3> {
    match *q {
        Quadric::Plane { .. } => Some(Vec3::new(0.0, 0.0, 0.0)),
        Quadric::Round { o, z, k, sign, .. } => {
            let w = x - o;
            let radial = w - z * w.dot(z);
            let rho = radial.length();
            if !(rho > 0.0) {
                return None;
            }
            let u = radial * (1.0 / rho);
            let c = 1.0 / fmath::hypot(1.0, k);
            Some((v - z * v.dot(z) - u * v.dot(u)) * (sign * c / rho))
        }
        Quadric::Sphere { o, sign, .. } => {
            let w = x - o;
            let l = w.length();
            if !(l > 0.0) {
                return None;
            }
            let u = w * (1.0 / l);
            Some((v - u * v.dot(u)) * (sign / l))
        }
    }
}

/// The derivative along `b` of `H a` ([`hessian_times`]) at `x`, the third derivative of
/// `q`'s distance applied to `a` and `b`: zero on a plane; with `P` the projection off `u`
/// (and off the axis `z` on a cylinder or a cone) and `rho` the distance from the axis or
/// centre, `H a = c P a / rho` (`c` the sign times the cone's half angle's cosine, the sign
/// on a sphere), `u` turns by `P b / rho` and `rho` grows by `u . b`, so its derivative is
/// `-c ((du) (u . a) + u (du . a)) / rho - c P a (u . b) / rho^2`. `None` on an axis or a
/// centre.
pub(crate) fn hessian_turn(q: &Quadric, x: Vec3, a: Vec3, b: Vec3) -> Option<Vec3> {
    let (w, axis, c) = match *q {
        Quadric::Plane { .. } => return Some(Vec3::new(0.0, 0.0, 0.0)),
        Quadric::Round { o, z, k, sign, .. } => (x - o, Some(z), sign / fmath::hypot(1.0, k)),
        Quadric::Sphere { o, sign, .. } => (x - o, None, sign),
    };
    let off = |v: Vec3| match axis {
        Some(z) => v - z * v.dot(z),
        None => v,
    };
    let radial = off(w);
    let rho = radial.length();
    if !(rho > 0.0) {
        return None;
    }
    let u = radial * (1.0 / rho);
    let project = |v: Vec3| {
        let v = off(v);
        v - u * v.dot(u)
    };
    let du = project(b) * (1.0 / rho);
    let turn = (du * u.dot(a) + u * du.dot(a)) * (-c / rho);
    Some(turn - project(a) * (c * u.dot(b) / (rho * rho)))
}

/// The face's surface in world coordinates, the vertex at `at`.
fn shape_of(q: &Quadric, at: Point3) -> FaceShape {
    match *q {
        Quadric::Plane { .. } => FaceShape::Plane,
        Quadric::Round { o, z, r, k, .. } => FaceShape::Round {
            origin: at + o,
            axis: z,
            radius: r,
            slope: k,
        },
        Quadric::Sphere { o, r, .. } => FaceShape::Sphere {
            centre: at + o,
            radius: r,
        },
    }
}

/// A unit vector square to the unit `a`: `a` crossed with the axis it is least along.
fn square_to(a: Vec3) -> Option<Vec3> {
    let (x, y, z) = (a.x.abs(), a.y.abs(), a.z.abs());
    let axis = if x <= y && x <= z {
        Vec3::new(1.0, 0.0, 0.0)
    } else if y <= z {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    Some(a.cross(axis).normalized()?.as_vec())
}

/// The determinant of a 3 by 3 matrix, by its first row.
fn det3(m: &[[f64; 3]; 3]) -> f64 {
    let [[a, b, c], [d, e, f], [g, h, i]] = *m;
    a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
}

/// `m x = f` by Cramer's rule, `None` where `|det m|` is within [`EFF_ZERO`].
fn cramer(m: &[[f64; 3]; 3], f: [f64; 3]) -> Option<Vec3> {
    let det = det3(m);
    if !(det.abs() > EFF_ZERO) {
        return None;
    }
    let col = |k: usize| {
        let mut mk = *m;
        for (row, &fr) in mk.iter_mut().zip(&f) {
            if let Some(slot) = row.get_mut(k) {
                *slot = fr;
            }
        }
        det3(&mk) / det
    };
    Some(Vec3::new(col(0), col(1), col(2)))
}

/// One round at the corner: its edge, its faces (fin order) as indices into the sides, its
/// radius, and its curve from the vertex.
struct Round {
    edge: EdgeId,
    faces: [usize; 2],
    radius: f64,
    curve: Curve,
    interval: Extent1d,
    /// Whether the curve runs away from the vertex as its parameter grows.
    forward: bool,
}

impl Round {
    /// The unit direction in which its edge leaves the vertex.
    fn leaves(&self) -> Option<Vec3> {
        let t = self.start();
        let [d] = self.curve.jet::<1>(t, self.walked(t)).d;
        let d = if self.forward { d } else { -d };
        d.normalized().map(scx_num::math::UnitVec3::as_vec)
    }

    /// The parameter at the vertex.
    const fn start(&self) -> f64 {
        if self.forward {
            self.interval.min()
        } else {
            self.interval.max()
        }
    }

    /// The side of `t` the stretch walked from the vertex lies on: at an end or a knot the
    /// curve is read on the edge's own side, not past it.
    fn walked(&self, t: f64) -> Approach {
        match (self.forward, t == self.start()) {
            (true, true) | (false, false) => Approach::Above,
            (true, false) | (false, true) => Approach::Below,
        }
    }

    /// How far a point read off the edge may lie from the edge's own, to first order: what is
    /// charged for every point, and per unit of the point's distance from the point it is read
    /// about. A line's `o + t d` and a conic's `c + X + Y` (`X` and `Y` along its axes, each
    /// three roundings, `|X| + |Y|` at most `sqrt(2)` of the point's distance from `c`) lie
    /// within `2 u |c| + 8 u |p - c|`, `u` [`UNIT`]: the centre's size counts however near the
    /// coordinates' origin the point itself is. A spline's is [`general::ROUNDING`] of its
    /// largest control coordinate, an estimate.
    fn strays(&self) -> (f64, Point3, f64) {
        let about = match &self.curve {
            Curve::Line(k) => k.origin(),
            Curve::Circle(k) => k.frame().origin(),
            Curve::Ellipse(k) => k.frame().origin(),
            Curve::Parabola(k) => k.frame().origin(),
            Curve::Hyperbola(k) => k.frame().origin(),
            Curve::Nurbs(n) => {
                let coordinates = n.points().iter().flatten();
                let reach = coordinates.fold(0.0_f64, |m, x| m.max(x.abs()));
                return (general::ROUNDING * reach, Point3::ORIGIN, 0.0);
            }
            _ => return (f64::INFINITY, Point3::ORIGIN, 0.0),
        };
        (2.0 * UNIT * about.to_vec().length(), about, 8.0 * UNIT)
    }

    /// Its edge's start at the vertex and the direction it leaves in, as the curve's parameter
    /// runs.
    fn first(&self) -> (Vec3, Vec3) {
        let side = if self.forward {
            Approach::Above
        } else {
            Approach::Below
        };
        let j = self.curve.jet::<1>(self.start(), side);
        let [d] = j.d;
        (j.point.to_vec(), if self.forward { d } else { -d })
    }

    /// Where along the edge from the vertex the plane square to it holds `target`: Newton from
    /// the vertex (the pin's `along_edge`), at most [`STEPS`] steps, each held between the last
    /// point found short of `target` and the first found past it (their middle where Newton
    /// leaves that stretch, as it does past about 67 degrees along an arc). The pin clamps the
    /// step to the edge and drops whether it settled, so its answer past the edge's end is the
    /// whole edge, and past 90 degrees along an arc zero.
    ///
    /// The station is where the offset falls from ahead to behind, walking from the vertex: one
    /// it rises through is where the edge is farthest from `target`, not nearest. What is held to
    /// `tol` is the distance along the edge, not how far off the plane `target` lies. A station
    /// is taken in one of three ways:
    /// - **Two signs.** The offset is resolved ahead at one point and behind at another, each
    ///   proved within `tol` of the station along the edge ([`Curve::length_bracket`]), and the
    ///   tangent is continuous between them ([`Self::smooth`]): so the edge's plane holds
    ///   `target` somewhere between them, on any curve. At a knot where the tangent may jump the
    ///   stretch is cut in two, each read on its own side: signs opposite only across the jump
    ///   are no station.
    /// - **Nothing at an end.** The offset at the edge's end, or on one side of such a knot, is
    ///   within its rounding, and the point the other way is resolved the way a falling offset
    ///   has it: the station is that end's, to its rounding.
    /// - **Just off an end.** The offset at the edge's end is resolved on the side off the edge,
    ///   it grows going in, and both it and what it is by its rate are within `1e-3 tol`: the end
    ///   is taken, to first order, there being no edge beyond to read.
    ///
    /// A target ahead at the vertex, or behind at the far end, has its station further in: it is
    /// looked for there, whatever the rate at the end.
    fn station(&self, target: Point3, tol: f64) -> Along {
        let far = if self.forward {
            self.interval.max()
        } else {
            self.interval.min()
        };
        let sign = if self.forward { 1.0 } else { -1.0 };
        let (fixed, about, share) = self.strays();
        let fixed = fixed
            + match self.curve {
                Curve::Nurbs(_) => general::ROUNDING,
                _ => UNIT,
            } * target.to_vec().length();
        let read_on =
            |t: f64, side| self.offset(target, (t, side), sign, (fixed, about, share), tol);
        let read = |t: f64| read_on(t, self.walked(t));
        // the reading `tol` or a little less along the edge from `at`, towards `to`: the step
        // by the speed and the second derivative there, then proved by the length
        let beside = |at: &Offset, to: f64| -> Option<Offset> {
            let step = (0.8 * tol / at.speed).min((0.2 * tol / at.second).sqrt());
            let t = if to > at.t {
                (at.t + step).min(to)
            } else {
                (at.t - step).max(to)
            };
            let range = Extent1d::new(t.min(at.t), t.max(at.t))?;
            let run = self.curve.length_bracket(range, 1e-3 * tol).ok()?;
            (run.upper <= tol).then(|| read(t)).flatten()
        };
        let walk = |t: f64| self.walk(t, tol).map_or(Along::Unresolved, Along::At);
        // whether the offset falls through nothing between two points, `to` the farther from the
        // vertex, cut where the tangent may jump
        let falls = |from: &Offset, to: &Offset| -> bool {
            let mut from = *from;
            for k in self.jumps(from.t, to.t) {
                let beyond = match self.walked(k) {
                    Approach::Above => Approach::Below,
                    Approach::Below => Approach::Above,
                };
                let (Some(short), Some(next)) = (read(k), read_on(k, beyond)) else {
                    return false;
                };
                if self.holds(&from, &short) {
                    return true;
                }
                from = next;
            }
            self.holds(&from, to)
        };
        let Some(first) = read(self.start()) else {
            return Along::Unresolved;
        };
        if first.here {
            let Some(inside) = beside(&first, far) else {
                return Along::Unresolved;
            };
            match (first.lies(), inside.lies()) {
                (Lies::Ahead | Lies::Level, Lies::Behind) => {
                    return if falls(&first, &inside) {
                        Along::At(0.0)
                    } else {
                        Along::Unresolved
                    };
                }
                (Lies::Behind, Lies::Behind) if first.just_off && inside.ahead < first.ahead => {
                    return Along::At(0.0);
                }
                // the station is further on, or the target behind the vertex
                (Lies::Ahead, Lies::Ahead) | (Lies::Behind, Lies::Behind) => {}
                _ => return Along::Unresolved,
            }
        }
        if first.ahead < 0.0 {
            // behind the vertex, and further behind along the edge: no cut
            return if first.falling {
                Along::Behind
            } else {
                Along::Unresolved
            };
        }
        let Some(last) = read(far) else {
            return Along::Unresolved;
        };
        // `target` lies ahead of every point read: at the edge's end, past it, or not known
        let past_all = || {
            if last.here {
                let Some(inside) = beside(&last, self.start()) else {
                    return Along::Unresolved;
                };
                match (inside.lies(), last.lies()) {
                    (Lies::Ahead, Lies::Level | Lies::Behind) if falls(&inside, &last) => {
                        return walk(far);
                    }
                    (Lies::Ahead, Lies::Ahead) if last.just_off && inside.ahead > last.ahead => {
                        return walk(far);
                    }
                    (Lies::Ahead, Lies::Ahead) => {}
                    _ => return Along::Unresolved,
                }
            }
            if last.ahead > 0.0 && last.falling {
                Along::PastEnd
            } else {
                Along::Unresolved
            }
        };
        // the last point short of `target`, and the first past it (or the edge's end)
        let (mut short, mut past) = (self.start(), far);
        let mut t = short;
        for _ in 0..STEPS {
            let Some(at) = read(t) else {
                return Along::Unresolved;
            };
            let inside = |x: f64| sign * (x - short) > 0.0 && sign * (past - x) > 0.0;
            if at.here && t != self.start() {
                // the last step too, where it stays between the points found, checked as `t` is
                let at = match at.newton {
                    Some(x) if inside(x) => match read(x) {
                        Some(next) => next,
                        None => return Along::Unresolved,
                    },
                    _ => at,
                };
                let sides = (beside(&at, self.start()), beside(&at, far));
                let (Some(before), Some(after)) = sides else {
                    return Along::Unresolved;
                };
                match (before.lies(), after.lies()) {
                    (Lies::Ahead, Lies::Ahead) => {
                        if after.t == far {
                            return past_all();
                        }
                        short = after.t;
                    }
                    // behind on both sides, or rising: the fall is nearer the vertex
                    (Lies::Behind, Lies::Behind | Lies::Ahead) => past = before.t,
                    // nothing is read as a station only at an end, the edge's other side off it
                    (Lies::Ahead, Lies::Level) if after.t != far => return Along::Unresolved,
                    (Lies::Level, Lies::Behind) if before.t != self.start() => {
                        return Along::Unresolved;
                    }
                    _ if falls(&before, &after) => return walk(at.t),
                    _ => return Along::Unresolved,
                }
                t = 0.5 * (short + past);
                continue;
            }
            if at.ahead > 0.0 {
                short = t;
            } else {
                past = t;
            }
            t = match at.newton {
                Some(x) if past == far && at.ahead > 0.0 && sign * (x - far) >= 0.0 => {
                    match past_all() {
                        Along::Unresolved => 0.5 * (short + past),
                        found => return found,
                    }
                }
                Some(x) if sign * (x - short) > 0.0 && sign * (past - x) > 0.0 => x,
                _ => 0.5 * (short + past),
            };
        }
        Along::Unresolved
    }

    /// The knots from `from` on and short of `to`, in the order walked, where the edge's tangent
    /// may jump: a spline's of its degree's multiplicity or more.
    fn jumps(&self, from: f64, to: f64) -> Vec<f64> {
        let Curve::Nurbs(n) = &self.curve else {
            return Vec::new();
        };
        let (lo, hi) = (from.min(to), from.max(to));
        let knots = n.knots();
        let inside = knots
            .get(knots.partition_point(|&k| k < lo)..knots.partition_point(|&k| k <= hi))
            .unwrap_or_default();
        let mut out: Vec<f64> = inside
            .chunk_by(|a, b| a == b)
            .filter(|run| run.len() >= n.degree())
            .filter_map(|run| run.first().copied())
            .filter(|&k| k != to && k != self.start())
            .collect();
        if !self.forward {
            out.reverse();
        }
        out
    }

    /// Whether the offset falls through nothing from `from` to `to`, no knot of [`Self::jumps`]
    /// between them: from ahead to behind on a continuous tangent, or nothing at one of them.
    fn holds(&self, from: &Offset, to: &Offset) -> bool {
        match (from.lies(), to.lies()) {
            (Lies::Level, Lies::Behind) | (Lies::Ahead, Lies::Level) => true,
            (Lies::Ahead, Lies::Behind) => self.smooth(from.t, to.t),
            _ => false,
        }
    }

    /// Whether the tangent is proved continuous between two parameters with no knot of
    /// [`Self::jumps`] between them. A line's and a conic's is; a spline's is where its
    /// derivative is nowhere nothing, as where a cone narrower than a half space holds it.
    fn smooth(&self, a: f64, b: f64) -> bool {
        match &self.curve {
            Curve::Nurbs(_) => self.curve.tangent_cone(a.min(b), a.max(b)).is_some(),
            _ => true,
        }
    }

    /// How far ahead of the plane square to the edge at `t` (read on `side` of it) `target`
    /// lies, walking by `sign` ([`Offset`]), the edge's points and `target` out by `strays`
    /// ([`Self::strays`], the target's added). `None` where the edge has no tangent there or the
    /// rounding passes `tol`.
    fn offset(
        &self,
        target: Point3,
        (t, side): (f64, Approach),
        sign: f64,
        (fixed, about, share): (f64, Point3, f64),
        tol: f64,
    ) -> Option<Offset> {
        let j = self.curve.jet::<2>(t, side);
        let [d1, d2] = j.d;
        let square = d1.dot(d1);
        let w = target - j.point;
        // the points' own rounding, and the difference's, the tangent's and the product's
        let slack = fixed + share * (j.point - about).length() + 8.0 * UNIT * w.length();
        if !(square > 0.0 && slack <= tol) {
            return None;
        }
        let f = w.dot(d1);
        let speed = square.sqrt();
        let ahead = sign * f / speed;
        // the offset's fall for each unit walked: the curvature's part alone, `C''` less what
        // of it runs along the edge, which is the parameter's speeding up and moves no plane
        let rate = 1.0 - w.dot(d2 - d1 * (d2.dot(d1) / square)) / square;
        // Newton on `w . C'`, whose slope has both parts
        let slope = w.dot(d2) - square;
        Some(Offset {
            t,
            ahead,
            slack,
            here: ahead.abs() <= 1e-3 * tol * rate.abs() + slack,
            just_off: ahead.abs() <= 1e-3 * tol * rate.min(1.0),
            falling: rate > 0.0 && slack <= tol * rate,
            newton: (slope < 0.0).then(|| t - f / slope),
            speed,
            second: d2.length(),
        })
    }

    /// The arc length from the vertex to `t` (its bracket's middle, `1e-3` of `tol` wide).
    fn walk(&self, t: f64, tol: f64) -> Option<f64> {
        let t0 = self.start();
        if t == t0 {
            return Some(0.0);
        }
        let range = Extent1d::new(t.min(t0), t.max(t0))?;
        let b = self.curve.length_bracket(range, 1e-3 * tol).ok()?;
        Some(0.5 * (b.lower + b.upper))
    }
}

/// A point's offset from the plane square to a round's edge at `t` ([`Round::offset`]).
#[derive(Debug, Clone, Copy)]
struct Offset {
    /// Where on the edge.
    t: f64,
    /// How far ahead of the plane the point lies, walking from the vertex.
    ahead: f64,
    /// The rounding of `ahead`.
    slack: f64,
    /// Whether the station may be here: the offset is `1e-3` of the tolerance by its rate, or
    /// rounding. To be checked from either side.
    here: bool,
    /// Whether the offset, and what it is along the edge by its rate, falling, are within `1e-3`
    /// of the tolerance.
    just_off: bool,
    /// Whether the offset falls along the edge, resolved.
    falling: bool,
    /// Where Newton steps to, where the offset times the speed falls.
    newton: Option<f64>,
    /// The curve's speed in its parameter.
    speed: f64,
    /// The length of its second derivative.
    second: f64,
}

impl Offset {
    /// Which side of the plane the point lies, past the offset's rounding.
    fn lies(&self) -> Lies {
        if self.ahead > self.slack {
            Lies::Ahead
        } else if self.ahead < -self.slack {
            Lies::Behind
        } else {
            Lies::Level
        }
    }
}

/// Which side of the plane square to an edge a point lies, walking from the vertex
/// ([`Offset::lies`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Lies {
    /// Further along the edge.
    Ahead,
    /// On the plane, to the offset's rounding.
    Level,
    /// Back along it.
    Behind,
}

/// Where along a round's edge the plane square to it holds a point ([`Round::station`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Along {
    /// Behind the vertex: nothing of the edge is cut.
    Behind,
    /// This far along the edge from the vertex.
    At(f64),
    /// Past the edge's far end: the whole edge is cut, and no setback along it fits.
    PastEnd,
    /// Not found.
    Unresolved,
}

/// How much of a round's edge the rails beside it cut from the vertex: the farther of its two
/// faces' crossings ([`Ring::cuts`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Cut {
    /// The rails cross this far along the edge (zero where neither crossing is ahead).
    To(f64),
    /// The rails cross past the edge's far end.
    Whole,
    /// The crossing on this face, or its station on the edge, was not found.
    Unresolved(FaceId, CrossingMiss),
}

impl Cut {
    /// The farther of two cuts: one not found leaves the edge's not found.
    const fn farther(self, other: Self) -> Self {
        match (self, other) {
            (Self::Unresolved(..), _) => self,
            (_, Self::Unresolved(..)) => other,
            (Self::Whole, _) | (_, Self::Whole) => Self::Whole,
            (Self::To(a), Self::To(b)) => Self::To(a.max(b)),
        }
    }

    /// The least setback along `edge`.
    ///
    /// # Errors
    ///
    /// [`SetbackError::NoSetback`] where the whole edge is cut;
    /// [`SetbackError::NoCrossing`] where the cut is not found.
    const fn least(self, edge: EdgeId) -> Result<f64, SetbackError> {
        match self {
            Self::To(d) => Ok(d),
            Self::Whole => Err(SetbackError::NoSetback { edge }),
            Self::Unresolved(face, why) => Err(SetbackError::NoCrossing { face, why }),
        }
    }
}

/// The corner's faces and rounds, about the vertex at `at`.
struct Ring {
    at: Point3,
    sides: Vec<Side>,
    rounds: Vec<Round>,
    /// `1` at a convex corner, `-1` at a concave one.
    s: f64,
}

/// The corner beside curved faces, about its vertex: `None` where every face at it is a
/// plane, or the corner is not in this module's terms (module docs).
fn ring(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    allow_smooth: bool,
) -> Option<Ring> {
    let CornerKind::Meet { bend: Some(bend) } = corner.kind() else {
        return None;
    };
    if !corner.others().is_empty() {
        return None;
    }
    ring_of(body, plan, asks, corner, bend, allow_smooth)
}

/// A far corner beside curved faces whose rounds' rails cut a round ending there ([`claim`];
/// the pin's rail reach, `gather_ends`, #13647): its blended edges as rounds and its other
/// edges as rounds of radius zero, whose rails are the edges themselves, as [`clearing`]
/// takes a sharp edge between planes. `None` as [`ring`], or where the rounds there are not
/// of one convexity.
fn far_ring(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> Option<Ring> {
    ring_of(body, plan, asks, corner, ring_bend(plan, corner)?, false)
}

/// The one bend of a corner that may be a ring of rounds ([`far_ring`], [`general`]'s net):
/// a meeting's, or a turn's whose blended edges all bend one way; `None` elsewhere.
fn ring_bend(plan: &Plan, corner: &Corner) -> Option<Bend> {
    match corner.kind() {
        CornerKind::Meet { bend: Some(bend) } => Some(bend),
        CornerKind::Turn => {
            let mut bends = corner.blended().iter().map(|&e| super::bend_of(plan, e));
            let first = bends.next()??;
            bends.all(|b| b == Some(first)).then_some(first)
        }
        _ => None,
    }
}

/// Which way a round of `bend` puts its ball from a face, along the face's normal out of the
/// material: `1` into it (a convex edge's), `-1` out of it (a concave edge's).
const fn sign_of(bend: Bend) -> f64 {
    match bend {
        Bend::Convex => 1.0,
        Bend::Concave => -1.0,
    }
}

/// [`ring`] and [`far_ring`]: the corner's blended edges as rounds of their asks' radii, its
/// other edges (none at a [`ring`]) as rounds of radius zero ([`ring_parts`]), its faces
/// as quadrics where one at least is curved.
fn ring_of(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    bend: Bend,
    allow_smooth: bool,
) -> Option<Ring> {
    let parts = ring_parts(body, plan, asks, corner, allow_smooth)?;
    let surface = |f: FaceId| body.face(f).map(|x| plan.surface_of(f, x.surface()));
    parts
        .faces
        .iter()
        .find(|&&f| !surface(f).is_some_and(|s| matches!(s, Surface::Plane(_))))?;
    let mut sides = Vec::with_capacity(parts.faces.len());
    for &id in &parts.faces {
        let face = body.face(id)?;
        let q = Quadric::of(plan.surface_of(id, face.surface()), parts.at)?;
        let form = if face_out(body, id)? > 0.0 {
            q
        } else {
            q.turned()
        };
        sides.push(Side { id, form });
    }
    Some(Ring {
        at: parts.at,
        sides,
        rounds: parts.rounds,
        s: sign_of(bend),
    })
}

/// A corner's faces and rounds before their surfaces are read ([`ring_parts`]).
struct Parts {
    /// The vertex.
    at: Point3,
    /// The faces, each beside two of the rounds.
    faces: Vec<FaceId>,
    /// The rounds, their faces indices into `faces`.
    rounds: Vec<Round>,
}

/// `1` where `id`'s normal points out of the material (its front a void, its back a solid),
/// `-1` where into it; `None` where its sides do not part solid and void.
fn face_out(body: &Brep, id: FaceId) -> Option<f64> {
    let face = body.face(id)?;
    let solid = |side: FaceSide| face.shell(side).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => Some(1.0),
        (true, false) => Some(-1.0),
        _ => None,
    }
}

/// The corner's blended edges as rounds of their asks' radii, its other edges as rounds of
/// radius zero, whose rails are the edges themselves, and its faces: `None` where an edge
/// is not between two faces or is closed, a face is not beside exactly two of the edges, a
/// round's ask is not a circle of a radius, or there are fewer than three edges.
fn ring_parts(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    allow_smooth: bool,
) -> Option<Parts> {
    let v = corner.vertex();
    let at = body.vertex(v).map(scx_brep::Vertex::point)?;
    let mut ids: Vec<FaceId> = Vec::new();
    let mut fins: Vec<(EdgeId, [FaceId; 2])> = Vec::new();
    for &e in corner.blended().iter().chain(corner.others()) {
        let edge = body.edge(e)?;
        let f: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let &[f0, f1] = f.as_slice() else {
            return None;
        };
        for x in [f0, f1] {
            if !ids.contains(&x) {
                ids.push(x);
            }
        }
        fins.push((e, [f0, f1]));
    }
    let n = fins.len();
    if n < 3 || ids.len() != n {
        return None;
    }
    // each face beside two of the rounds
    for &id in &ids {
        if fins.iter().filter(|(_, f)| f.contains(&id)).count() != 2 {
            return None;
        }
    }
    let mut rounds = Vec::with_capacity(n);
    for (e, [f0, f1]) in fins {
        let radius = if corner.others().contains(&e) {
            0.0
        } else {
            let ask = ask_of(plan, asks, e)?;
            let ok_sec = ask.section == Section::Circle
                || (allow_smooth && matches!(ask.section, Section::Smooth { .. }));
            let Size::Radius(r) = &ask.size else {
                return None;
            };
            if !ok_sec {
                return None;
            }
            r.mm()
        };
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let [a, b] = edge.ends();
        if a == b {
            return None;
        }
        let index = |f: FaceId| ids.iter().position(|&x| x == f);
        rounds.push(Round {
            edge: e,
            faces: [index(f0)?, index(f1)?],
            radius,
            curve: curve.clone(),
            interval: *interval,
            forward: a == v,
        });
    }
    Some(Parts {
        at,
        faces: ids,
        rounds,
    })
}

impl Ring {
    /// Side `i`'s form.
    fn form(&self, i: usize) -> Option<&Quadric> {
        self.sides.get(i).map(|s| &s.form)
    }

    /// The corner's size for Newton's tolerance: its radii, and its faces' distances from
    /// the vertex, which the distances' rounding grows with.
    fn size(forms: &[&Quadric], radii: &[f64]) -> (f64, f64) {
        let scale = radii.iter().fold(1.0_f64, |m, &r| m.max(r));
        let size = forms.iter().fold(scale, |m, q| {
            let o = match **q {
                Quadric::Plane { o, .. } | Quadric::Round { o, .. } | Quadric::Sphere { o, .. } => {
                    o
                }
            };
            m.max(o.length())
        });
        (scale, size)
    }

    /// How much of each round's edge the rails beside it cut (module docs, **The least**; the
    /// pin's `curved_least`), in the order of the rounds. A crossing or a station not found is
    /// the cut's own ([`Cut::Unresolved`]), on the edges beside that face only.
    fn cuts(&self, tol: f64) -> Vec<Cut> {
        let mut cuts = vec![Cut::To(0.0); self.rounds.len()];
        for (i, side) in self.sides.iter().enumerate() {
            let found = self.crossing(i, side);
            for (k, round) in self
                .rounds
                .iter()
                .enumerate()
                .filter(|(_, r)| r.faces.contains(&i))
            {
                let missed = |why| Cut::Unresolved(side.id, why);
                let centre = found.and_then(|c| {
                    c.iter()
                        .find_map(|&(at, c)| (at == k).then_some(self.at + c))
                });
                let cut = match centre.map(|c| round.station(c, tol)) {
                    None => missed(CrossingMiss::NotFound),
                    Some(Along::Behind) => Cut::To(0.0),
                    Some(Along::At(d)) => Cut::To(d),
                    Some(Along::PastEnd) => Cut::Whole,
                    Some(Along::Unresolved) => missed(CrossingMiss::NoStation),
                };
                if let Some(slot) = cuts.get_mut(k) {
                    *slot = slot.farther(cut);
                }
            }
        }
        cuts
    }

    /// The least setback of each round ([`Self::cuts`]).
    ///
    /// # Errors
    ///
    /// [`Cut::least`]'s.
    fn leasts(&self, tol: f64) -> Result<Vec<f64>, SetbackError> {
        self.rounds
            .iter()
            .zip(self.cuts(tol))
            .map(|(r, c)| c.least(r.edge))
            .collect()
    }

    /// Where the rails of the two rounds beside face `i` cross on it: each round's index and
    /// its ball's centre there, about the vertex. `None` where Newton does not find it.
    fn crossing(&self, i: usize, side: &Side) -> Option<[(usize, Vec3); 2]> {
        let s = self.s;
        // the two rounds beside face i, and each one's other face
        let mut beside = self
            .rounds
            .iter()
            .enumerate()
            .filter(|(_, r)| r.faces.contains(&i));
        let (ka, ra) = beside.next()?;
        let (kb, rb) = beside.next()?;
        let other = |r: &Round| {
            let [f0, f1] = r.faces;
            self.form(if f0 == i { f1 } else { f0 })
        };
        let (fi, fa, fb) = (&side.form, other(ra)?, other(rb)?);
        let (sa, sb) = (s * ra.radius, s * rb.radius);
        let residual = |p: Vec3| -> Option<([f64; 3], Vec3, Vec3)> {
            let normal = fi.normal(p)?;
            let ca = p - normal * sa;
            let cb = p - normal * sb;
            Some((
                [
                    distance(fi, p),
                    distance(fa, ca) + sa,
                    distance(fb, cb) + sb,
                ],
                ca,
                cb,
            ))
        };
        let (scale, size) = Self::size(&[fi, fa, fb], &[ra.radius, rb.radius]);
        let h = 1e-6 * scale;
        let mut p = Vec3::new(0.0, 0.0, 0.0);
        let mut done = None;
        for _ in 0..STEPS {
            let (f, ca, cb) = residual(p)?;
            if f.iter().map(|x| x.abs()).sum::<f64>() <= 1e-13 * size {
                done = Some((ca, cb));
                break;
            }
            let mut jac = [[0.0; 3]; 3];
            for (col, dv) in [
                Vec3::new(h, 0.0, 0.0),
                Vec3::new(0.0, h, 0.0),
                Vec3::new(0.0, 0.0, h),
            ]
            .into_iter()
            .enumerate()
            {
                let (fp, _, _) = residual(p + dv)?;
                let (fm, _, _) = residual(p - dv)?;
                for (row, (&a, &b)) in jac.iter_mut().zip(fp.iter().zip(&fm)) {
                    if let Some(slot) = row.get_mut(col) {
                        *slot = (a - b) / (2.0 * h);
                    }
                }
            }
            p -= cramer(&jac, f)?;
        }
        let (ca, cb) = done?;
        Some([(ka, ca), (kb, cb)])
    }

    /// Round `k`'s end at the setback `d` (module docs): the ball's centre in the plane square
    /// to the edge there, the edge's unit tangent and the ball path's, the ball's feet and the
    /// rails' tangents, and the edge's parameter and point there. `None` where the point, the
    /// centre or the rails are not found, or the ball's path runs square to the edge there (it
    /// then points to neither end).
    #[allow(clippy::type_complexity)]
    fn end_at(
        &self,
        k: usize,
        d: f64,
        tol: f64,
    ) -> Option<(Vec3, [Vec3; 2], [Vec3; 2], [Vec3; 2], (f64, Point3))> {
        let round = self.rounds.get(k)?;
        let length = if round.forward { d } else { -d };
        let t = match round
            .curve
            .parameter_at_length(round.interval, round.start(), length, 1e-3 * tol)
            .ok()?
        {
            AtLength::Reached { param, .. } => param,
            AtLength::PastEnd { .. } => return None,
        };
        let j = round.curve.jet::<1>(t, Approach::Above);
        let [d1] = j.d;
        let along = (if round.forward { d1 } else { -d1 })
            .normalized()?
            .as_vec();
        let foot = j.point - self.at;
        let [f0, f1] = round.faces;
        let (q0, q1) = (self.form(f0)?, self.form(f1)?);
        let sr = self.s * round.radius;
        // a basis of the section plane
        let u = square_to(along)?;
        let w = along.cross(u);
        // the start: the centre were both faces their tangent planes at the foot
        let (n0, n1) = (q0.normal(foot)?, q1.normal(foot)?);
        let bis = n0 + n1;
        let mut x = foot - bis * (sr / (1.0 + n0.dot(n1)));
        let (_, size) = Self::size(&[q0, q1], &[round.radius]);
        let size = size.max(foot.length());
        let mut found = false;
        for _ in 0..STEPS {
            let f = [distance(q0, x) + sr, distance(q1, x) + sr];
            if f[0].abs() + f[1].abs() <= 1e-13 * size {
                found = true;
                break;
            }
            let (g0, g1) = (gradient(q0, x)?, gradient(q1, x)?);
            let (a, b, c, e) = (g0.dot(u), g0.dot(w), g1.dot(u), g1.dot(w));
            let det = a * e - b * c;
            if !(det.abs() > EFF_ZERO) {
                return None;
            }
            let su = (f[0] * e - b * f[1]) / det;
            let sw = (a * f[1] - c * f[0]) / det;
            x = x - u * su - w * sw;
        }
        if !found {
            return None;
        }
        // the distances' gradients, the normals at the feet (not the implicit forms' there)
        let (g0, g1) = (gradient(q0, x)?, gradient(q1, x)?);
        let path = g0.cross(g1).normalized()?.as_vec();
        let path = if path.dot(along) < 0.0 { -path } else { path };
        if !(path.dot(along) > 0.0) {
            return None;
        }
        let feet = [x + g0 * sr, x + g1 * sr];
        let rail = |q: &Quadric| -> Option<Vec3> {
            let turn = hessian_times(q, x, path)?;
            Some((path + turn * sr).normalized()?.as_vec())
        };
        Some((x, [along, path], feet, [rail(q0)?, rail(q1)?], (t, j.point)))
    }
}

/// The far end's claim on round `e`'s edge from the vertex `v` (module docs): the setback
/// asked at the far vertex, else the far corner's least along the edge, where its rounds'
/// rails cut `e`'s round (zero where it has none).
///
/// # Errors
///
/// [`SetbackError::NoSetback`] where the far corner's rails cut the whole edge;
/// [`SetbackError::NoCrossing`] where they are a ring's beside curved faces and the cut is
/// not found (the room is then not known, and none is granted).
fn claim(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    e: EdgeId,
    far: VertexId,
) -> Result<Claim, SetbackError> {
    if let Some(d) = opts.asked(e, far) {
        return Ok(Claim::Asked(d.mm()));
    }
    let Some(c) = plan.corners().iter().find(|c| c.vertex() == far) else {
        return Ok(Claim::Cut(0.0));
    };
    let tol = body.resolution().approx().mm();
    let least_of = |r: Ring| {
        let k = r.rounds.iter().position(|x| x.edge == e);
        k.and_then(|k| r.cuts(tol).get(k).copied())
            .map_or(Ok(0.0), |c| c.least(e))
    };
    let cut = match ring(body, plan, asks, c, false) {
        Some(r) => least_of(r)?,
        None => match clearing(body, plan, asks, c.blended(), e, far) {
            Ok(c) => c.least,
            // a far corner beside a curved face with an edge left sharp (a mitre's): where
            // its rounds' rails cut this round, as the pin's rail reach (#13647)
            Err(_) => far_ring(body, plan, asks, c).map_or(Ok(0.0), least_of)?,
        },
    };
    Ok(Claim::Cut(cut))
}

/// The far end's claim on a round's edge ([`claim`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Claim {
    /// The setback asked at the far vertex.
    Asked(f64),
    /// How far along the edge from the far vertex the far corner's rounds' rails cut the
    /// round (zero where they do not).
    Cut(f64),
}

impl Claim {
    const fn mm(self) -> f64 {
        match self {
            Self::Asked(d) | Self::Cut(d) => d,
        }
    }

    /// The far cut, zero for an asked setback.
    const fn cut(self) -> f64 {
        match self {
            Self::Asked(_) => 0.0,
            Self::Cut(d) => d,
        }
    }
}

/// The least setbacks of the rounds at `corner` beside curved faces ([`Ring::cuts`], the
/// pin's `curved_least`), in the order of the corner's rounds: `None` where every face is a
/// plane or the corner is not in this module's terms, the planar closed form answering then.
///
/// # Errors
///
/// [`Cut::least`]'s.
pub(crate) fn curved_least(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Result<Option<Vec<f64>>, SetbackError> {
    ring(body, plan, asks, corner, false)
        .map(|r| r.leasts(body.resolution().approx().mm()))
        .transpose()
}

/// The setbacks of the rounds at `corner` beside curved faces (module docs), each with its
/// ball and rails at the setback: `Ok(None)` where every face at the corner is a plane, or
/// the corner is not in this module's terms, or a ball's centre at its setback is not found
/// (the caller's planar setbacks answer then, as before: a face that is not a plane).
///
/// # Errors
///
/// [`SetbackError::TooShort`] for an asked setback under the least;
/// [`SetbackError::TooLong`] for an asked one past its room, or where the default shrunk to
/// the room is under the least (the pin's unasked `fits` false);
/// [`SetbackError::NoSetback`] where rails beside an edge cross past its far end, here or from
/// the far corner; [`SetbackError::NoCrossing`] where a crossing, or its station on its edge,
/// is not found at either end.
pub(crate) fn curved_setbacks(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<Option<CurvedCorner>, SetbackError> {
    curved_setbacks_with_smooth(body, plan, asks, corner, opts, false)
}

pub(crate) fn curved_setbacks_with_smooth(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    allow_smooth: bool,
) -> Result<Option<CurvedCorner>, SetbackError> {
    let Some(ring) = ring(body, plan, asks, corner, allow_smooth) else {
        return Ok(None);
    };
    let tol = body.resolution().approx().mm();
    let least = ring.leasts(tol)?;
    let v = corner.vertex();
    let mut ends = Vec::with_capacity(ring.rounds.len());
    for (round, &least) in ring.rounds.iter().zip(&least) {
        let e = round.edge;
        let r = round.radius;
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let [a, b] = edge.ends();
        let far = if a == v { b } else { a };
        let Ok(length) = round.curve.length_bracket(round.interval, tol) else {
            return Ok(None);
        };
        let length = length.lower;
        let claim = claim(body, plan, asks, opts, e, far)?;
        let room = length - claim.mm() - ROOM_MARGIN * crate::chain::accuracy(body, edge);
        let default = (1.5 * r).max(least + 0.25 * r);
        let chosen = match opts.asked(e, v) {
            Some(d) if !(d.mm() >= least * (1.0 - 1e-12)) => {
                return Err(SetbackError::TooShort {
                    edge: e,
                    least: Length::from_mm(least),
                });
            }
            Some(d) if !(d.mm() <= room) => {
                return Err(SetbackError::TooLong {
                    edge: e,
                    largest: Length::from_mm(room),
                });
            }
            Some(d) => d.mm(),
            None => default_within(
                e,
                default,
                room,
                r,
                least,
                opts.asked(e, far).filter(|_| far != v),
            )?,
        };
        let k = ends.len();
        let Some((centre, [along, path], feet, rails, (t, point))) = ring.end_at(k, chosen, tol)
        else {
            return Ok(None);
        };
        let [f0, f1] = round.faces;
        let (Some(s0), Some(s1)) = (ring.sides.get(f0), ring.sides.get(f1)) else {
            return Ok(None);
        };
        ends.push(CurvedEnd {
            set: EdgeSetback {
                edge: e,
                least: Length::from_mm(least),
                default: Length::from_mm(default),
                chosen: Length::from_mm(chosen),
                faces: [s0.id, s1.id],
                section: feet.map(|p| ring.at + p),
                owed: None,
            },
            radius: r,
            centre: ring.at + centre,
            along,
            path,
            rails,
            room,
            cut: claim.cut(),
            run: [round.start(), t],
            point,
        });
    }
    let faces = ring
        .sides
        .iter()
        .map(|s| (s.id, shape_of(&s.form, ring.at)))
        .collect();
    let forms = ring.sides.iter().map(|s| (s.id, s.form)).collect();
    Ok(Some(CurvedCorner {
        ends,
        faces,
        at: ring.at,
        forms,
    }))
}
