// Written for solidcorex. Apache-2.0.
//! Clipping a section curve to both extents (module docs of [`super`]): the extents as
//! regions of space with a tolerant membership test and linear sides, the crossings of a
//! curve with the sides, and the spans kept.

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_curve::{Circle, Curve, Ellipse, Hyperbola, Line, Parabola};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::oblique::Oblique;
use super::section::hyperboloid::Hyperboloid;
use super::{Contact, IntersectionCurve, IntersectionPoint};

pub(super) mod holds;

/// A frame's origin and axes, z times the kind's sense (research 63 D14), as the kinds
/// place themselves.
#[derive(Clone, Copy, Debug)]
pub(super) struct Axes {
    pub(super) o: Point3,
    pub(super) x: Vec3,
    pub(super) y: Vec3,
    pub(super) z: Vec3,
}

impl Axes {
    pub(super) fn new(frame: &Frame, sense: Sense) -> Self {
        Self {
            o: frame.origin(),
            x: *frame.x(),
            y: *frame.y(),
            z: *frame.z() * sense.sign(),
        }
    }

    /// The coordinates of `p` in the axes.
    pub(super) fn local(&self, p: Point3) -> [f64; 3] {
        let d = p - self.o;
        [d.dot(self.x), d.dot(self.y), d.dot(self.z)]
    }

    /// The coordinates of the vector `v` in the axes.
    pub(super) fn local_vec(&self, v: Vec3) -> [f64; 3] {
        [v.dot(self.x), v.dot(self.y), v.dot(self.z)]
    }

    /// The vector of coordinates `l`.
    pub(super) fn vec(&self, [a, b, c]: [f64; 3]) -> Vec3 {
        self.x * a + self.y * b + self.z * c
    }

    /// The point of coordinates `l`.
    pub(super) fn point(&self, l: [f64; 3]) -> Point3 {
        self.o + self.vec(l)
    }
}

/// A side of an extent: the linear function `w . p + c` of the point, zero on the side.
#[derive(Clone, Copy, Debug)]
pub(super) struct Side {
    w: Vec3,
    c: f64,
}

impl Side {
    /// The side through `at` square to `w`.
    pub(super) fn through(w: Vec3, at: Point3) -> Self {
        Self {
            w,
            c: -w.dot(at.to_vec()),
        }
    }

    /// The side square to `w` at the height `h` along it over `o`.
    fn of(w: Vec3, o: Point3, h: f64) -> Self {
        Self::through(w, o + w * h)
    }
}

/// A section curve before clipping, in its construction parameter.
#[derive(Clone, Copy, Debug)]
pub(super) enum Shape {
    /// `o + t d`, `d` unit.
    Line { o: Point3, d: Vec3 },
    /// `c + cos t a + sin t b`, `a` and `b` square; a circle when they are the same length.
    Conic {
        c: Point3,
        a: Vec3,
        b: Vec3,
        circle: bool,
    },
    /// `v + t^2 x + t y`, `x` square to `y` and `|y| = 2 |x|`: [`Parabola`]'s parameter.
    Parabola { v: Point3, x: Vec3, y: Vec3 },
    /// The branch `c + cosh t a + sinh t b`, `a` square to `b`.
    Hyperbola { c: Point3, a: Vec3, b: Vec3 },
}

impl Shape {
    pub(super) fn at(&self, t: f64) -> Point3 {
        match *self {
            Self::Line { o, d } => o + d * t,
            Self::Conic { c, a, b, .. } => {
                let (s, co) = fmath::sin_cos(t);
                c + a * co + b * s
            }
            Self::Parabola { v, x, y } => v + x * (t * t) + y * t,
            Self::Hyperbola { c, a, b } => {
                let (sh, ch) = fmath::sinh_cosh(t);
                c + a * ch + b * sh
            }
        }
    }

    /// The curve's cuts by the side `w . p + c`.
    #[cfg(test)]
    pub(super) fn cuts(&self, (w, c): (Vec3, f64)) -> Vec<f64> {
        let mut out = Vec::new();
        self.crossings(&Side { w, c }, &mut out);
        out
    }

    fn tangent(&self, t: f64) -> Vec3 {
        match *self {
            Self::Line { d, .. } => d,
            Self::Conic { a, b, .. } => {
                let (s, co) = fmath::sin_cos(t);
                b * co - a * s
            }
            Self::Parabola { x, y, .. } => x * (2.0 * t) + y,
            Self::Hyperbola { a, b, .. } => {
                let (sh, ch) = fmath::sinh_cosh(t);
                a * sh + b * ch
            }
        }
    }

    /// The crossings of the side with the curve, pushed onto `out`: on a conic in
    /// `[0, 2 pi)`. A side touching an open conic may be missed: the spans either side of
    /// a touch are both in or both out, and merge.
    fn crossings(&self, side: &Side, out: &mut Vec<f64>) {
        match *self {
            Self::Line { o, d } => {
                let slope = side.w.dot(d);
                if slope != 0.0 {
                    let t = -(side.w.dot(o.to_vec()) + side.c) / slope;
                    if t.is_finite() {
                        out.push(t);
                    }
                }
            }
            Self::Conic { c, a, b, .. } => {
                // alpha cos t + beta sin t + gamma = 0, i.e. cos(t - phi) = -gamma / r.
                let (alpha, beta) = (side.w.dot(a), side.w.dot(b));
                let gamma = side.w.dot(c.to_vec()) + side.c;
                let r = fmath::hypot(alpha, beta);
                if r == 0.0 {
                    return;
                }
                let q = -gamma / r;
                if q.is_nan() || q.abs() > 1.0 {
                    return;
                }
                let phi = fmath::atan2(beta, alpha);
                let off = fmath::acos(q);
                for t in [phi - off, phi + off] {
                    out.push(t.rem_euclid(TAU));
                }
            }
            Self::Parabola { v, x, y } => {
                let gamma = side.w.dot(v.to_vec()) + side.c;
                quadratic(side.w.dot(x), side.w.dot(y), gamma, out);
            }
            Self::Hyperbola { c, a, b } => {
                // alpha cosh t + beta sinh t + gamma = 0 is, times 2 e^t, a quadratic in
                // e^t; only its positive roots are crossings.
                let (alpha, beta) = (side.w.dot(a), side.w.dot(b));
                let gamma = side.w.dot(c.to_vec()) + side.c;
                let mut roots = Vec::with_capacity(2);
                quadratic(alpha + beta, 2.0 * gamma, alpha - beta, &mut roots);
                for x in roots {
                    if x > 0.0 {
                        let t = fmath::ln(x);
                        if t.is_finite() {
                            out.push(t);
                        }
                    }
                }
            }
        }
    }

    /// The parameter of `p`, a point on the curve: on a conic in `[0, 2 pi)`.
    fn param(&self, p: Point3) -> f64 {
        match *self {
            Self::Line { o, d } => (p - o).dot(d),
            Self::Conic { c, a, b, .. } => {
                let v = p - c;
                fmath::atan2(v.dot(b) / b.dot(b), v.dot(a) / a.dot(a)).rem_euclid(TAU)
            }
            Self::Parabola { v, y, .. } => (p - v).dot(y) / y.dot(y),
            Self::Hyperbola { c, b, .. } => {
                let sh = (p - c).dot(b) / b.dot(b);
                fmath::asinh(sh)
            }
        }
    }

    /// The same curve run the other way, `t -> -t`.
    fn reversed(self) -> Self {
        match self {
            Self::Line { o, d } => Self::Line { o, d: -d },
            Self::Conic { c, a, b, circle } => Self::Conic {
                c,
                a,
                b: -b,
                circle,
            },
            Self::Parabola { v, x, y } => Self::Parabola { v, x, y: -y },
            Self::Hyperbola { c, a, b } => Self::Hyperbola { c, a, b: -b },
        }
    }

    /// The curve kind, in the same parameter. `None` for degenerate data (not reached for
    /// the shapes the sections build).
    fn curve(&self) -> Option<Curve> {
        match *self {
            Self::Line { o, d } => Line::new(o, d).ok().map(Curve::Line),
            Self::Conic { c, a, b, circle } => {
                let frame = Frame::new(c, a.cross(b), a)?;
                let (la, lb) = (Length::from_mm(a.length()), Length::from_mm(b.length()));
                if circle {
                    Circle::new(frame, la, Sense::Forward)
                        .ok()
                        .map(Curve::Circle)
                } else {
                    Ellipse::new(frame, la, lb, Sense::Forward)
                        .ok()
                        .map(Curve::Ellipse)
                }
            }
            Self::Parabola { v, x, y } => {
                // The axes taken as directions: a mouth's parabola (PF5797) has a focal
                // length about the zone, and the product of its axes' lengths about its
                // square, too small to give a normal by.
                let frame = Frame::new(
                    v,
                    x.normalized()?.as_vec().cross(y.normalized()?.as_vec()),
                    x,
                )?;
                Parabola::new(frame, Length::from_mm(x.length()), Sense::Forward)
                    .ok()
                    .map(Curve::Parabola)
            }
            Self::Hyperbola { c, a, b } => {
                let frame = Frame::new(c, a.cross(b), a)?;
                let (la, lb) = (Length::from_mm(a.length()), Length::from_mm(b.length()));
                Hyperbola::new(frame, la, lb, Sense::Forward)
                    .ok()
                    .map(Curve::Hyperbola)
            }
        }
    }
}

/// The finite real roots of `a t^2 + b t + c = 0` onto `out`, without cancellation
/// (Numerical Recipes 5.6); a double root once, none when the discriminant is negative.
fn quadratic(a: f64, b: f64, c: f64, out: &mut Vec<f64>) {
    let mut push = |t: f64| {
        if t.is_finite() {
            out.push(t);
        }
    };
    if a == 0.0 {
        if b != 0.0 {
            push(-c / b);
        }
        return;
    }
    let disc = b * b - 4.0 * a * c;
    if disc.is_nan() || disc < 0.0 {
        return;
    }
    let q = -0.5 * (b + disc.sqrt().copysign(b));
    if q == 0.0 {
        push(0.0);
    } else {
        push(q / a);
        push(c / q);
    }
}

/// A section curve with how the surfaces meet along it, any sides of its own (a torus
/// meridian's tube angle) and the parameters of the branch points on it, where its pieces
/// are cut although they stay inside both extents.
#[derive(Clone, Debug)]
pub(super) struct Raw {
    pub(super) shape: Shape,
    pub(super) contact: Contact,
    pub(super) sides: Vec<Side>,
    branches: Vec<f64>,
    /// What the section does to a cone's tip.
    pub(super) tip: Tip,
}

/// What a plane's section does to the tip of a cone's face that runs to its apex.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) enum Tip {
    /// Nothing known: no such face, the plane within the tolerance of the apex, or a section
    /// that is not all on the face.
    #[default]
    None,
    /// It cuts the tip off, farther than the tolerance from the apex.
    Past,
    /// As `Past`, and no edge can carry it ([`super::IntersectionPoint::narrow`]): its pieces
    /// are points.
    Narrow,
}

impl Raw {
    pub(super) fn new(shape: Shape, contact: Contact) -> Self {
        Self {
            shape,
            contact,
            sides: Vec::new(),
            branches: Vec::new(),
            tip: Tip::None,
        }
    }

    /// Cuts the curve's pieces at `p`, where another curve crosses it, when `p` lies within
    /// `tol` of it.
    pub(super) fn branch_at(&mut self, p: Point3, tol: f64) {
        let t = self.shape.param(p);
        if self.shape.at(t).distance(p) <= tol {
            self.branches.push(t);
        }
    }
}

/// A plane's extent: `[u0, u1] x [v0, v1]` in its frame's x and y (a plane's uv is STEP's).
#[derive(Clone, Copy, Debug)]
struct Rect {
    o: Point3,
    x: Vec3,
    y: Vec3,
    u: [f64; 2],
    v: [f64; 2],
}

impl Rect {
    fn new(frame: &Frame, e: &Extent2d) -> Self {
        Self {
            o: frame.origin(),
            x: *frame.x(),
            y: *frame.y(),
            u: [e.x_min(), e.x_max()],
            v: [e.y_min(), e.y_max()],
        }
    }

    fn uv(&self, p: Point3) -> (f64, f64) {
        let d = p - self.o;
        (d.dot(self.x), d.dot(self.y))
    }

    fn contains(&self, p: Point3, tol: f64) -> bool {
        let (u, v) = self.uv(p);
        within(u, self.u, tol) && within(v, self.v, tol)
    }

    fn sides(&self, out: &mut Vec<Side>) {
        let [u0, u1] = self.u;
        let [v0, v1] = self.v;
        out.extend([
            Side::through(self.x, self.o + self.x * u0),
            Side::through(self.x, self.o + self.x * u1),
            Side::through(self.y, self.o + self.y * v0),
            Side::through(self.y, self.o + self.y * v1),
        ]);
    }
}

/// An angle range at least this wide is a whole turn.
pub(super) const FULL_TURN: f64 = TAU - 1e-12;

pub(super) fn within(x: f64, [lo, hi]: [f64; 2], tol: f64) -> bool {
    x >= lo - tol && x <= hi + tol
}

/// Whether the angle `theta` is in `[a0, a1]` within `atol`, periodically.
pub(super) fn angle_within(theta: f64, [a0, a1]: [f64; 2], atol: f64) -> bool {
    if a1 - a0 >= FULL_TURN {
        return true;
    }
    let t = a0 + (theta - a0).rem_euclid(TAU);
    t <= a1 + atol || t >= a0 + TAU - atol
}

/// A revolution kind's sizes, for the membership test.
#[derive(Clone, Copy, Debug)]
enum Revolved {
    Cylinder,
    Cone { r: f64, k: f64 },
    Sphere { r: f64 },
    Torus { big: f64, small: f64 },
}

/// The surface's extent as a region of space.
#[derive(Clone, Copy, Debug)]
enum Region {
    Plane(Rect),
    /// A revolution kind over STEP's `u` (the angle) in `u` and STEP's `v` in `v`.
    Revolved {
        axes: Axes,
        kind: Revolved,
        u: [f64; 2],
        v: [f64; 2],
    },
    /// A line revolved about a skew axis.
    Hyperboloid(Hyperboloid),
    /// One part of a spindle torus ([`Spindle`]).
    Spindle(Spindle),
    /// A circle's extrusion along a direction off its plane ([`Oblique`]).
    Oblique(Oblique),
    /// The angles `u` about the axes' `z`, every height (a revolution net's turn, row
    /// PF2241).
    Turn {
        axes: Axes,
        u: [f64; 2],
    },
}

/// One part of a spindle torus (`small > big`, [`scx_surface::SpindlePart`]) over an
/// extent: the angle about the axis in `u`, and in `t` the tube angle about the part's tube
/// centre (on the point's side of the axis for the apple, across it for the lemon), `0`
/// furthest from the axis, running up `z`; `t` runs from apex to apex without wrapping.
#[derive(Clone, Copy, Debug)]
pub(super) struct Spindle {
    pub(super) axes: Axes,
    pub(super) big: f64,
    pub(super) small: f64,
    pub(super) lemon: bool,
    pub(super) u: [f64; 2],
    pub(super) t: [f64; 2],
    /// `1` where the surface's normal is the torus formula's ([`scx_surface::SpindleView::formula_normal`]), `-1` where it is turned.
    pub(super) sign: f64,
}

impl Spindle {
    /// The tube centre's offset from the axis along the point's radial direction: `big` on
    /// the apple, `-big` on the lemon.
    fn centre(&self) -> f64 {
        if self.lemon { -self.big } else { self.big }
    }

    /// The point's distance from the axis, and its radial and axial offsets from the part's
    /// tube centre in its meridian half-plane.
    fn meridian(&self, p: Point3) -> (f64, f64, f64) {
        let [x, y, z] = self.axes.local(p);
        let rho = fmath::hypot(x, y);
        (rho, rho - self.centre(), z)
    }

    /// The tube angle of a point of the part.
    pub(super) fn tube_angle(&self, p: Point3) -> f64 {
        let (_, k, z) = self.meridian(p);
        fmath::atan2(z, k)
    }

    fn contains(&self, p: Point3, tol: f64) -> bool {
        let [x, y, _] = self.axes.local(p);
        let (rho, k, z) = self.meridian(p);
        let around = rho <= tol || angle_within(fmath::atan2(y, x), self.u, tol / rho);
        around
            && (fmath::hypot(k, z) - self.small).abs() <= tol
            && within(fmath::atan2(z, k), self.t, tol / self.small)
    }

    /// The normal at a point of the part, `None` on the axis.
    pub(super) fn normal(&self, p: Point3) -> Option<Vec3> {
        let [x, y, z] = self.axes.local(p);
        let rho = fmath::hypot(x, y);
        if rho == 0.0 {
            return None;
        }
        let k = rho - self.centre();
        // Away from the tube centre on the apple; towards it on the lemon (the formula's).
        let out = self.axes.vec([x / rho * k, y / rho * k, z]);
        let turn = if self.lemon { -self.sign } else { self.sign };
        Some(out * turn)
    }
}

/// The STEP extent of a revolution kind over `e`, from its uv map (monotone in each
/// direction).
pub(super) fn step_bounds(
    to_step: impl Fn(Point2) -> Point2,
    e: &Extent2d,
) -> ([f64; 2], [f64; 2]) {
    let lo = to_step(e.min());
    let hi = to_step(e.max());
    ([lo.x, hi.x], [lo.y, hi.y])
}

impl Region {
    /// `None` for a NURBS surface or a kind this crate does not know.
    fn new(s: &Surface, e: &Extent2d) -> Option<Self> {
        Some(match s {
            Surface::Plane(p) => Self::Plane(Rect::new(p.frame(), e)),
            Surface::Cylinder(c) => {
                let (u, v) = step_bounds(|p| c.to_step(p), e);
                Self::Revolved {
                    axes: Axes::new(c.frame(), c.sense()),
                    kind: Revolved::Cylinder,
                    u,
                    v,
                }
            }
            Surface::Cone(c) => {
                let (u, v) = step_bounds(|p| c.to_step(p), e);
                Self::Revolved {
                    axes: Axes::new(c.frame(), c.sense()),
                    kind: Revolved::Cone {
                        r: c.radius().mm(),
                        k: fmath::tan(c.half_angle()),
                    },
                    u,
                    v,
                }
            }
            Surface::Sphere(c) => {
                let (u, v) = step_bounds(|p| c.to_step(p), e);
                Self::Revolved {
                    axes: Axes::new(c.frame(), c.sense()),
                    kind: Revolved::Sphere { r: c.radius().mm() },
                    u,
                    v,
                }
            }
            Surface::Torus(c) => {
                let (u, v) = step_bounds(|p| c.to_step(p), e);
                Self::Revolved {
                    axes: Axes::new(c.frame(), c.sense()),
                    kind: Revolved::Torus {
                        big: c.major().mm(),
                        small: c.minor().mm(),
                    },
                    u,
                    v,
                }
            }
            _ => return None,
        })
    }

    /// STEP's `(u, v)` of a point on the surface (the angles in `[0, 2 pi)`; 0 on the axis).
    fn step_of(&self, p: Point3) -> Point2 {
        match self {
            Self::Plane(r) => {
                let (u, v) = r.uv(p);
                Point2::new(u, v)
            }
            Self::Hyperboloid(h) => h.step_of(p),
            Self::Oblique(k) => k.step_of(p),
            Self::Turn { axes, .. } => {
                let [x, y, z] = axes.local(p);
                Point2::new(fmath::atan2(y, x).rem_euclid(TAU), z)
            }
            Self::Spindle(k) => {
                let [x, y, _] = k.axes.local(p);
                Point2::new(fmath::atan2(y, x).rem_euclid(TAU), k.tube_angle(p))
            }
            Self::Revolved { axes, kind, .. } => {
                let [x, y, z] = axes.local(p);
                let rho = fmath::hypot(x, y);
                let theta = fmath::atan2(y, x).rem_euclid(TAU);
                let v = match *kind {
                    Revolved::Cylinder | Revolved::Cone { .. } => z,
                    Revolved::Sphere { .. } => fmath::atan2(z, rho),
                    Revolved::Torus { big, .. } => fmath::atan2(z, rho - big).rem_euclid(TAU),
                };
                Point2::new(theta, v)
            }
        }
    }

    fn contains(&self, p: Point3, tol: f64) -> bool {
        match self {
            Self::Plane(r) => r.contains(p, tol),
            Self::Hyperboloid(h) => h.contains(p, tol),
            Self::Oblique(k) => k.contains(p, tol),
            Self::Spindle(k) => k.contains(p, tol),
            Self::Turn { axes, u } => {
                let [x, y, _] = axes.local(p);
                let rho = fmath::hypot(x, y);
                rho <= tol || angle_within(fmath::atan2(y, x), *u, tol / rho)
            }
            Self::Revolved { axes, kind, u, v } => {
                let [x, y, z] = axes.local(p);
                let rho = fmath::hypot(x, y);
                let around = rho <= tol || angle_within(fmath::atan2(y, x), *u, tol / rho);
                around
                    && match *kind {
                        Revolved::Cylinder => within(z, *v, tol),
                        Revolved::Cone { r, k } => within(z, *v, tol) && r + k * z >= -tol,
                        Revolved::Sphere { r } => within(fmath::atan2(z, rho), *v, tol / r),
                        Revolved::Torus { big, small } => {
                            angle_within(fmath::atan2(z, rho - big), *v, tol / small)
                        }
                    }
            }
        }
    }

    /// The sides of the extent every curve is cut by (a torus's tube-angle sides are the
    /// meridian's own, [`Raw::sides`]).
    fn sides(&self, out: &mut Vec<Side>) {
        match self {
            Self::Plane(r) => r.sides(out),
            Self::Hyperboloid(h) => h.sides(out),
            Self::Oblique(k) => k.sides(out),
            // The tube-angle sides are the meridian's own, [`Raw::sides`].
            Self::Spindle(k) => around_sides(&k.axes, k.u, out),
            Self::Turn { axes, u } => around_sides(axes, *u, out),
            Self::Revolved { axes, kind, u, v } => {
                limits_of(axes, *kind, *u, *v, |w, h| out.push(Side::of(w, axes.o, h)));
            }
        }
    }

    /// Whether the extent covers the whole tube angle (a torus) or has no tube angle.
    pub(super) fn tube(&self) -> Option<[f64; 2]> {
        match self {
            Self::Revolved {
                kind: Revolved::Torus { .. },
                v,
                ..
            } if v[1] - v[0] < FULL_TURN => Some(*v),
            _ => None,
        }
    }
}

/// The sides of an angle range `u` about the axes' `z`: none for a whole turn, else the
/// planes through the axis at its two ends.
fn around_sides(axes: &Axes, u: [f64; 2], out: &mut Vec<Side>) {
    out.extend(seams(axes, u).map(|w| Side::through(w, axes.o)));
}

/// The normals of [`around_sides`].
fn seams(axes: &Axes, u: [f64; 2]) -> impl Iterator<Item = Vec3> {
    let (x, y) = (axes.x, axes.y);
    let ends = (u[1] - u[0] < FULL_TURN).then_some(u);
    ends.into_iter().flatten().map(move |a| {
        let (s, c) = fmath::sin_cos(a);
        y * c - x * s
    })
}

/// Each side of a revolution kind's extent as its normal and its height along that over the axes'
/// origin: the seams, then the heights, a cone's apex the last.
fn limits_of(
    axes: &Axes,
    kind: Revolved,
    u: [f64; 2],
    v: [f64; 2],
    mut each: impl FnMut(Vec3, f64),
) {
    seams(axes, u).for_each(|w| each(w, 0.0));
    let mut height = |h: f64| each(axes.z, h);
    match kind {
        Revolved::Cylinder => v.into_iter().for_each(height),
        Revolved::Cone { r, k } => v.into_iter().chain([-r / k]).for_each(height),
        Revolved::Sphere { r } => {
            for lat in v {
                if lat.abs() < FRAC_PI_2 {
                    height(r * fmath::sin(lat));
                }
            }
        }
        Revolved::Torus { .. } => {}
    }
}

/// Where a surface's normal comes from.
#[derive(Clone, Copy, Debug)]
enum Normal<'a> {
    /// A plane's, everywhere.
    Fixed(Vec3),
    /// The kind's, at the point's uv.
    Kind(&'a Surface),
    /// A hyperboloid's, from the equation its region holds.
    Hyperboloid,
    /// A spindle torus part's, from the tube centre its region holds.
    Spindle,
    /// A circle's extrusion's, from the circle its region holds.
    Oblique,
    /// None: the caller orients the curve ([`Part::turn`]).
    None,
}

/// One surface of a pair: its extent as a region and its normal.
#[derive(Clone, Copy, Debug)]
pub(super) struct Part<'a> {
    normal: Normal<'a>,
    region: Region,
}

impl<'a> Part<'a> {
    /// A plane over `e`.
    pub(super) fn plane(plane: &Plane, e: &Extent2d) -> Self {
        Self {
            normal: Normal::Fixed(*plane.frame().z()),
            region: Region::Plane(Rect::new(plane.frame(), e)),
        }
    }

    /// A line revolved about a skew axis, over its extent.
    pub(super) fn hyperboloid(h: Hyperboloid) -> Self {
        Self {
            normal: Normal::Hyperboloid,
            region: Region::Hyperboloid(h),
        }
    }

    /// A circle's extrusion along a direction off its plane, over its extent.
    pub(super) fn oblique(k: Oblique) -> Self {
        Self {
            normal: Normal::Oblique,
            region: Region::Oblique(k),
        }
    }

    /// One part of a spindle torus over its extent.
    pub(super) fn spindle(k: Spindle) -> Self {
        Self {
            normal: Normal::Spindle,
            region: Region::Spindle(k),
        }
    }

    /// The angles `u` about `axes`' `z` (from its `x`, right-handed), at every height: the
    /// turn of a NURBS revolution's extent (row PF2241). It has no normal here, so a clip
    /// with it never turns a curve over: the caller orients the curve.
    pub(super) fn turn(axes: Axes, u: [f64; 2]) -> Self {
        Self {
            normal: Normal::None,
            region: Region::Turn { axes, u },
        }
    }

    /// `s` over `e`; `None` for a NURBS surface.
    pub(super) fn of(s: &'a Surface, e: &Extent2d) -> Option<Self> {
        Some(match s {
            Surface::Plane(p) => Self::plane(p, e),
            _ => Self {
                normal: Normal::Kind(s),
                region: Region::new(s, e)?,
            },
        })
    }

    /// The part with a ring torus's extent `by` wider in space all round, narrower where `by` is
    /// below zero; any other as it is.
    pub(super) fn widened(mut self, by: f64) -> Self {
        if let Region::Revolved {
            kind: Revolved::Torus { big, small },
            u,
            v,
            ..
        } = &mut self.region
        {
            for ([lo, hi], r) in [(u, *big), (v, *small)] {
                if *hi - *lo < FULL_TURN {
                    (*lo, *hi) = (*lo - by / r, *hi + by / r);
                }
            }
        }
        self
    }

    /// The surface's normal at its point `p`, `None` where it has none (a cone's apex).
    pub(super) fn normal(&self, p: Point3) -> Option<Vec3> {
        let surface = match self.normal {
            Normal::Fixed(n) => return Some(n),
            Normal::Hyperboloid => {
                return match &self.region {
                    Region::Hyperboloid(h) => Some(h.normal(p)),
                    _ => None,
                };
            }
            Normal::Spindle => {
                return match &self.region {
                    Region::Spindle(k) => k.normal(p),
                    _ => None,
                };
            }
            Normal::Oblique => {
                return match &self.region {
                    Region::Oblique(k) => Some(k.normal(p)),
                    _ => None,
                };
            }
            Normal::None => return None,
            Normal::Kind(s) => s,
        };
        let step = self.region.step_of(p);
        Some(Vec3::from(match surface {
            Surface::Plane(k) => k.normal(k.from_step(step)),
            Surface::Cylinder(k) => k.normal(k.from_step(step)),
            Surface::Cone(k) => k.normal(k.from_step(step))?,
            Surface::Sphere(k) => k.normal(k.from_step(step)),
            Surface::Torus(k) => k.normal(k.from_step(step)),
            _ => return None,
        }))
    }
}

/// Where a surface of a pair goes on over the seams of its face ([`super::Pieces`]): its pieces
/// that are regions of space, each with its place among them all.
#[derive(Clone, Debug)]
pub(super) struct Over<'a> {
    on: &'a dyn super::Pieces,
    parts: Vec<(usize, Part<'a>)>,
}

impl<'a> Over<'a> {
    pub(super) fn of(on: &'a dyn super::Pieces) -> Self {
        let parts = on.pieces().into_iter().enumerate();
        Self {
            on,
            parts: parts
                .filter_map(|(i, (s, e))| Some((i, Part::of(s, &e)?)))
                .collect(),
        }
    }

    /// The pieces, each with its place.
    pub(super) fn parts(&self) -> impl Iterator<Item = (usize, Part<'a>)> + '_ {
        self.parts.iter().copied()
    }

    /// The surface's own part, then the others.
    fn with(&self, own: Part<'a>) -> impl Iterator<Item = (Option<usize>, Part<'a>)> + '_ {
        core::iter::once((None, own)).chain(self.parts.iter().map(|&(i, part)| (Some(i), part)))
    }
}

/// Both extents and the tolerance; the curves are oriented along `n_a x n_b`.
pub(super) struct Clip<'a> {
    a: Part<'a>,
    b: Part<'a>,
    tol: f64,
    /// Where each surface goes on over a seam of its face ([`super::Beyond`]).
    beyond: [Over<'a>; 2],
    /// How walls a rounding off their touch are read.
    places: super::Places,
    /// The document's own tolerance, without what the faces' recorded accuracy adds to `tol`.
    zone: f64,
}

impl<'a> Clip<'a> {
    pub(super) fn new(a: Part<'a>, b: Part<'a>, tol: f64) -> Self {
        Self {
            a,
            b,
            tol,
            beyond: [Over::of(&()), Over::of(&())],
            places: super::Places::AsStored,
            zone: 0.0,
        }
    }

    /// The same pair, its places read as `places` says in a document of the tolerance `zone`.
    pub(super) fn placed(self, places: super::Places, zone: f64) -> Self {
        Self {
            places,
            zone,
            ..self
        }
    }

    /// Whether walls no more than their coordinates' rounding off a touch are read as touching.
    pub(super) fn rounded(&self) -> bool {
        self.capture().is_some()
    }

    /// The caller's capture distance, in mm, where it asks for that.
    pub(super) fn capture(&self) -> Option<f64> {
        match self.places {
            super::Places::Rounded { capture } | super::Places::Read { capture, .. } => {
                Some(capture.mm())
            }
            _ => None,
        }
    }

    /// How far the two surfaces together may stand off nets they stand for, where the caller says that they
    /// do.
    pub(super) fn off_nets(&self) -> Option<f64> {
        match self.places {
            super::Places::Read { off, .. } => Some(off.mm()),
            _ => None,
        }
    }

    /// Whether a section proved near the touch's curves is given as those, past the rounding of the
    /// ball's radius too.
    pub(super) fn stated(&self) -> bool {
        self.places == super::Places::Stated
    }

    /// The most a caller that does not ask for walls read as touching may be told a section stands
    /// from the touch's curves: half the document's own tolerance, however coarse the faces' accuracy is.
    pub(super) fn ceiling(&self) -> f64 {
        0.5 * self.zone
    }

    /// The same pair, each surface going on over `beyond` past the seams of its own extent: read
    /// by [`Self::loses`] and [`Self::runs_over`] alone, never by what is clipped.
    pub(super) fn over_seams(self, beyond: [Over<'a>; 2]) -> Self {
        Self { beyond, ..self }
    }

    /// The runs of the line `o + s d`, `d` a unit, on both surfaces' faces, over their seams too
    /// ([`Self::held_over`]), and those where one of the pair's own faces holds nothing within `by`
    /// of the line, by which a crossing it stands for may stray from it ([`Self::clear_of`]), and what
    /// one rim across that strip parts the two by ([`Self::rims_past`]).
    pub(super) fn runs_over(&self, o: Point3, d: Vec3, by: f64) -> Vec<[f64; 2]> {
        let held = self.held_over(o, d);
        let mut runs = self.clear_of(o, d, by);
        // Over a seam the line may leave the pair's own extents.
        let whole = (held.iter().copied())
            .reduce(|x, y| [x[0].min(y[0]), x[1].max(y[1])])
            .filter(|_| self.beyond.iter().any(|over| !over.parts.is_empty()));
        if let Some(run) = whole {
            runs.extend(self.clear_along(o, d, run, by));
        }
        for run in self.runs(o, d).into_iter().chain(whole) {
            runs.extend(self.rims_past((o, d), run, &held, by));
        }
        runs.extend(held);
        runs
    }

    /// The runs of the line inside the pair's own extents where one of its own faces is proved to
    /// hold nothing within `by` of it: there no crossing is lost.
    pub(super) fn clear_of(&self, o: Point3, d: Vec3, by: f64) -> Vec<[f64; 2]> {
        let mut runs = Vec::new();
        for run in self.runs(o, d) {
            for over in &self.beyond {
                runs.extend(over.on.clear((o, d), run, by));
            }
        }
        runs
    }

    /// The parts of `run` of the line, which may leave the pair's own extents, where one of its own
    /// faces is proved to hold nothing within `by` of it: past its extent a face holds nothing, but
    /// near the line's end there it may beside the line.
    pub(super) fn clear_along(&self, o: Point3, d: Vec3, run: [f64; 2], by: f64) -> Vec<[f64; 2]> {
        let own = self.beyond.iter();
        own.flat_map(|over| over.on.clear((o, d), run, by))
            .collect()
    }

    /// How far past the ends of each run of `held`, what the faces hold of the line, the crossing may run on
    /// beside it: from each end to the end of the stretch about it where one rim of one of the
    /// pair's own faces crosses the strip `by` to either side of the line, alone
    /// ([`super::Pieces::rims`]). Both faces only end there, going away from what is held
    /// ([`super::Pieces::only_ends`]), so what both hold of the crossing there runs on from beside
    /// the line's own end. A rim apart from that end says nothing of what is beside it.
    pub(super) fn rims_past(
        &self,
        (o, d): (Point3, Vec3),
        run: [f64; 2],
        held: &[[f64; 2]],
        by: f64,
    ) -> Vec<[f64; 2]> {
        let own = &self.beyond;
        let rims = own.iter().flat_map(|over| over.on.rims((o, d), run, by));
        let past = rims.flat_map(|[from, to]| {
            let about = move |end: f64| from <= end && end <= to;
            held.iter().flat_map(move |&[lo, hi]| {
                [
                    about(lo).then_some([lo, from]),
                    about(hi).then_some([hi, to]),
                ]
            })
        });
        past.flatten()
            .filter(|&part| own.iter().all(|x| x.on.only_ends((o, d), part, by)))
            .map(|[a, b]| [a.min(b), a.max(b)])
            .collect()
    }

    /// The runs of the line that the faces hold, inside the pair's own extents and inside every other
    /// pairing of the surfaces' pieces. An extent alone holds none: a face may have a hole there.
    pub(super) fn held_over(&self, o: Point3, d: Vec3) -> Vec<[f64; 2]> {
        let mut runs = Vec::new();
        let [over_a, over_b] = &self.beyond;
        for (i, a) in over_a.with(self.a) {
            for (j, b) in over_b.with(self.b) {
                for run in Self::new(a, b, self.tol).runs(o, d) {
                    for on_a in over_a.on.held(i, (o, d), run) {
                        runs.extend(over_b.on.held(j, (o, d), on_a));
                    }
                }
            }
        }
        runs
    }

    /// The runs of the line `o + s d`, `d` a unit, on the pair's own two faces, as their trims hold
    /// them.
    pub(super) fn runs_held(&self, o: Point3, d: Vec3) -> Vec<[f64; 2]> {
        let [a, b] = &self.beyond;
        self.runs(o, d)
            .into_iter()
            .flat_map(|run| a.on.held(None, (o, d), run))
            .flat_map(|run| b.on.held(None, (o, d), run))
            .collect()
    }

    /// A torus extent's tube angle, when it is not a whole turn (the section's one torus).
    pub(super) fn tube(&self) -> Option<[f64; 2]> {
        self.a.region.tube().or_else(|| self.b.region.tube())
    }

    /// Whether the pair's faces are not told of ([`super::Beyond::untold`]).
    pub(super) fn untold(&self) -> bool {
        self.beyond.iter().any(|over| over.on.untold())
    }

    pub(super) const fn tolerance(&self) -> f64 {
        self.tol
    }

    pub(super) fn contains(&self, p: Point3) -> bool {
        self.a.region.contains(p, self.tol) && self.b.region.contains(p, self.tol)
    }

    /// The same pair with every surface of revolution whole round its axis, over the same
    /// heights (row PF6944).
    pub(super) fn round(&self) -> Self {
        let round = |mut part: Part<'a>| {
            if let Region::Revolved { u, .. } = &mut part.region {
                *u = [0.0, TAU];
            }
            part
        };
        Self::new(round(self.a), round(self.b), self.tol)
    }

    /// The sides of both extents, as linear functions `(w, c)` of the point, zero on the
    /// side (for a curve this module's shapes do not hold, as [`super::nodal`]'s).
    pub(super) fn sides(&self) -> Vec<(Vec3, f64)> {
        let mut out = Vec::new();
        self.a.region.sides(&mut out);
        self.b.region.sides(&mut out);
        out.into_iter().map(|s| (s.w, s.c)).collect()
    }

    /// Whether a curve through `at` with tangent `tangent` runs against `n_a x n_b` there
    /// (false where a normal is missing).
    pub(super) fn backwards(&self, at: Point3, tangent: Vec3) -> bool {
        match (self.a.normal(at), self.b.normal(at)) {
            (Some(na), Some(nb)) => tangent.dot(na.cross(nb)) < 0.0,
            _ => false,
        }
    }

    /// The runs of the line `o + s d`, `d` a unit, inside both extents, as [`Self::clip`] keeps
    /// them: one that has no length is a point.
    pub(super) fn runs(&self, o: Point3, d: Vec3) -> Vec<[f64; 2]> {
        self.runs_of(&Shape::Line { o, d })
    }

    /// The runs of `shape`'s parameter inside both extents, as [`Self::clip`] keeps them.
    fn runs_of(&self, shape: &Shape) -> Vec<[f64; 2]> {
        let mut sides = Vec::new();
        self.a.region.sides(&mut sides);
        self.b.region.sides(&mut sides);
        let mut cuts = Vec::new();
        for side in &sides {
            shape.crossings(side, &mut cuts);
        }
        self.spans(shape, cuts)
    }

    /// Whether the lines `kept` in place of the crossing `exact` lose some of it (row PF8112): a
    /// place of a run of `exact` inside both extents, farther than the tolerance along the plane of
    /// normal `n` from the line nearest it, where no face holds that line within the tolerance of
    /// the place's foot on it ([`Self::runs_over`]). Beside a run of its line a crossing is what
    /// the line stands for, on whichever side of a seam the line runs: there the pair on that side
    /// reads the touch. `kept` is one line, or lines through one point; any others stand for nothing.
    ///
    /// Read over the whole run, not at its ends: it is cut where the place's foot passes an end of
    /// a run of a line, where the place passes the tolerance from one, and where another line gets
    /// nearest, all by planes; between two cuts nothing changes. `reach` bounds how far the crossing
    /// lies from any of the lines.
    pub(super) fn loses(&self, n: Vec3, kept: &[Raw], exact: &[Raw], reach: f64) -> bool {
        let by = reach + self.tol;
        let lines: Vec<(Point3, Vec3, Vec<[f64; 2]>)> = kept
            .iter()
            .filter_map(|raw| match raw.shape {
                Shape::Line { o, d } => Some((o, d, self.runs_over(o, d, by))),
                _ => None,
            })
            .collect();
        let across = |d: Vec3| d.cross(n).normalized().map(|e| *e);
        let mut sides = Vec::new();
        for (i, &(o, d, ref runs)) in lines.iter().enumerate() {
            for &[t0, t1] in runs {
                sides.extend([t0 - self.tol, t1 + self.tol].map(|t| Side::of(d, o, t)));
            }
            if let Some(e) = across(d) {
                sides.extend([-self.tol, self.tol].map(|t| Side::of(e, o, t)));
            }
            // Lines through one point are equally far where the feet are equally far from it.
            for &(_, other, _) in lines.iter().skip(i + 1) {
                sides.extend([d - other, d + other].map(|w| Side::of(w, o, 0.0)));
            }
        }
        let one_point = lines.windows(2).all(|w| match w {
            [a, b] => a.0.distance(b.0) == 0.0,
            _ => true,
        });
        let lost = |q: Point3| {
            let foot = |&(o, d, _): &(Point3, Vec3, _)| (q - o).dot(d);
            let off = |line: &(Point3, Vec3, _)| q.distance(line.0 + line.1 * foot(line));
            let near = lines.iter().min_by(|a, b| off(a).total_cmp(&off(b)));
            near.is_none_or(|line| {
                across(line.1).is_none_or(|e| (q - line.0).dot(e).abs() > self.tol)
                    && !line.2.iter().any(|&run| within(foot(line), run, self.tol))
            })
        };
        exact.iter().any(|raw| {
            let mut at = Vec::new();
            for side in &sides {
                raw.shape.crossings(side, &mut at);
            }
            self.runs_of(&raw.shape).iter().any(|&[t0, t1]| {
                // A conic's cuts are given in one turn; its runs may pass the turn's end.
                let turns: &[f64] = match raw.shape {
                    Shape::Conic { .. } => &[-TAU, 0.0, TAU],
                    _ => &[0.0],
                };
                let mut cuts: Vec<f64> = turns
                    .iter()
                    .flat_map(|turn| at.iter().map(move |t| t + turn))
                    .filter(|&t| t0 < t && t < t1)
                    .chain([t0, t1])
                    .collect();
                cuts.sort_by(f64::total_cmp);
                !one_point
                    || cuts.windows(2).any(|w| match *w {
                        [a, b] => lost(raw.shape.at(0.5 * (a + b))),
                        _ => false,
                    })
            })
        })
    }

    /// The pieces of `raws` inside both extents, onto `curves` and `points`. `None` when a
    /// curve kind refuses its data (not reached for the shapes the sections build).
    pub(super) fn clip(
        &self,
        raws: Vec<Raw>,
        curves: &mut Vec<IntersectionCurve>,
        points: &mut Vec<IntersectionPoint>,
    ) -> Option<()> {
        let mut shared = Vec::new();
        self.a.region.sides(&mut shared);
        self.b.region.sides(&mut shared);
        for raw in raws {
            let mut cuts = Vec::new();
            for side in shared.iter().chain(&raw.sides) {
                raw.shape.crossings(side, &mut cuts);
            }
            let spans = self.branched(&raw, self.spans(&raw.shape, cuts));
            let Some(first) = spans.first() else {
                continue;
            };
            // Each piece runs along `n_a x n_b`: one turn of the curve decides all its pieces,
            // except across a branch point, where the surfaces touch and the product turns
            // over, so each piece decides its own.
            let backwards = |[t0, t1]: [f64; 2]| {
                let t = 0.5 * (t0 + t1);
                self.backwards(raw.shape.at(t), raw.shape.tangent(t))
            };
            let turned = raw.contact == Contact::Transversal && backwards(*first);
            let (forward, reversed) = (raw.shape, raw.shape.reversed());
            let mut curve: [Option<Curve>; 2] = [None, None];
            if raw.tip == Tip::Narrow {
                // Along each piece, no two within the tolerance: a face that holds one end of a
                // long piece need not hold the other.
                let first = points.len();
                for [t0, t1] in spans {
                    for f in [0.5, 0.0, 0.25, 0.75, 1.0] {
                        let p = raw.shape.at(t0 + (t1 - t0) * f);
                        if points
                            .iter()
                            .skip(first)
                            .all(|q| q.point.distance(p) > self.tol)
                        {
                            points.push(IntersectionPoint {
                                point: p,
                                contact: raw.contact,
                                narrow: true,
                            });
                        }
                    }
                }
                continue;
            }
            for span in spans {
                let back = if raw.contact == Contact::Transversal && !raw.branches.is_empty() {
                    backwards(span)
                } else {
                    turned
                };
                let (shape, [t0, t1]) = if back {
                    (&reversed, flipped(&reversed, span))
                } else {
                    (&forward, span)
                };
                let mid = shape.at(0.5 * (t0 + t1));
                let (p0, p1) = (shape.at(t0), shape.at(t1));
                let tol = self.tol;
                if p0.distance(mid) <= tol && p1.distance(mid) <= tol && p0.distance(p1) <= tol {
                    // A whole turn round a tip that stands past the plane is no point, whatever
                    // the rounding here makes of its width: with no edge the tip would stay on.
                    points.push(IntersectionPoint {
                        point: mid,
                        contact: raw.contact,
                        narrow: raw.tip == Tip::Past && t1 - t0 >= FULL_TURN,
                    });
                } else {
                    let slot = curve.get_mut(usize::from(back))?;
                    if slot.is_none() {
                        *slot = Some(shape.curve()?);
                    }
                    curves.push(IntersectionCurve::new(
                        slot.clone()?,
                        Extent1d::new(t0, t1)?,
                        raw.contact,
                    ));
                }
            }
        }
        Some(())
    }

    /// Keeps `p` when it lies in both extents.
    pub(super) fn point(&self, p: Point3, contact: Contact, points: &mut Vec<IntersectionPoint>) {
        if self.contains(p) {
            points.push(IntersectionPoint {
                point: p,
                contact,
                narrow: false,
            });
        }
    }

    /// `spans` cut at the raw's branch points: a whole turn of a conic runs from one branch
    /// point round to the next; a cut within the tolerance of a span's end is no cut.
    fn branched(&self, raw: &Raw, spans: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
        if raw.branches.is_empty() {
            return spans;
        }
        let shape = &raw.shape;
        let conic = matches!(shape, Shape::Conic { .. });
        let mut bs = raw.branches.clone();
        bs.sort_by(f64::total_cmp);
        let mut out = Vec::with_capacity(spans.len() + bs.len());
        let mut lone = Vec::new();
        for [t0, t1] in spans {
            if t1 == t0 {
                lone.push([t0, t1]);
                continue;
            }
            let mut cuts: Vec<f64> = if conic && t1 - t0 >= FULL_TURN {
                // The whole turn, started at the first branch point.
                let s = bs.first().copied().unwrap_or(0.0);
                let mut c: Vec<f64> = bs.iter().map(|&b| b - s).collect();
                c.push(TAU);
                let mut prev = 0.0;
                for t in c {
                    out.push([s + prev, s + t]);
                    prev = t;
                }
                continue;
            } else if conic {
                bs.iter()
                    .flat_map(|&b| [b, b + TAU])
                    .filter(|&b| b > t0 && b < t1)
                    .collect()
            } else {
                bs.iter().copied().filter(|&b| b > t0 && b < t1).collect()
            };
            cuts.sort_by(f64::total_cmp);
            let (p0, p1) = (shape.at(t0), shape.at(t1));
            cuts.retain(|&b| {
                let q = shape.at(b);
                q.distance(p0) > self.tol && q.distance(p1) > self.tol
            });
            let mut prev = t0;
            for b in cuts {
                out.push([prev, b]);
                prev = b;
            }
            out.push([prev, t1]);
        }
        // A whole turn's pieces through a repeated branch point have no length; a lone
        // crossing's point is kept.
        out.retain(|[t0, t1]| t1 > t0);
        out.extend(lone);
        out
    }

    /// The spans of the curve's parameter inside both extents, between the crossings
    /// `cuts`, neighbours merged.
    fn spans(&self, shape: &Shape, mut cuts: Vec<f64>) -> Vec<[f64; 2]> {
        // A generator drawn from a cone's apex is a ray. An angular side
        // nearly parallel to it can cut the line just past the apex by
        // rounding. The middle of that extra span can pass the tolerance
        // test below even when its end is well off the cone (issue 4164).
        // Require the very origin used to construct the generator, not
        // a point near it. The apex plane then cuts at exactly zero.
        // On this nappe the radius k * t * (d . z) is non-negative.
        if let Shape::Line { o, d } = *shape {
            for part in [&self.a, &self.b] {
                if let Region::Revolved {
                    axes,
                    kind: Revolved::Cone { r, k },
                    ..
                } = part.region
                    && o == axes.point([0.0, 0.0, -r / k])
                {
                    let rise = k.signum() * d.dot(axes.z);
                    cuts.retain(|&t| t * rise >= 0.0);
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        // A crossing of two sides at once (as where two extents abut across the curve).
        let mut doubled: Vec<f64> = cuts
            .windows(2)
            .filter_map(|w| match *w {
                [t0, t1] if t0 == t1 => Some(t0),
                _ => None,
            })
            .collect();
        doubled.dedup();
        cuts.dedup();
        let inside = |t0: f64, t1: f64| self.contains(shape.at(0.5 * (t0 + t1)));
        let mut out: Vec<[f64; 2]> = Vec::new();
        let mut lone: Vec<f64> = Vec::new();
        match shape {
            // An open curve is bounded by the plane's rectangle, so its pieces lie between
            // crossings.
            Shape::Line { .. } | Shape::Parabola { .. } | Shape::Hyperbola { .. } => {
                let flags: Vec<bool> = cuts
                    .windows(2)
                    .map(|w| matches!(*w, [t0, t1] if inside(t0, t1)))
                    .collect();
                for (w, &f) in cuts.windows(2).zip(&flags) {
                    if let [t0, t1] = *w
                        && f
                    {
                        match out.last_mut() {
                            Some(last) if last[1] == t0 => last[1] = t1,
                            _ => out.push([t0, t1]),
                        }
                    }
                }
                // The crossings with no window inside on either side (the first and last
                // have one side only).
                for (i, &t) in cuts.iter().enumerate() {
                    let before = i.checked_sub(1).and_then(|j| flags.get(j)).copied();
                    if before != Some(true) && flags.get(i) != Some(&true) {
                        lone.push(t);
                    }
                }
            }
            Shape::Conic { .. } => {
                let m = cuts.len();
                if m == 0 {
                    if inside(0.0, TAU) {
                        out.push([0.0, TAU]);
                    }
                    return out;
                }
                // T(q): the q-th crossing, unwrapped across turns.
                let at = |q: usize| cuts.get(q % m).copied().unwrap_or(0.0) + TAU * (q / m) as f64;
                let flags: Vec<bool> = (0..m).map(|i| inside(at(i), at(i + 1))).collect();
                let Some(start) = flags.iter().position(|&f| !f) else {
                    out.push([0.0, TAU]);
                    return out;
                };
                let mut run: Option<usize> = None;
                for q in start + 1..=start + m {
                    let f = flags.get(q % m).copied().unwrap_or(false);
                    match (f, run) {
                        (true, None) => run = Some(q),
                        (false, Some(r)) => {
                            out.push(normalised(at(r), at(q)));
                            run = None;
                        }
                        _ => {}
                    }
                }
                if let Some(r) = run {
                    out.push(normalised(at(r), at(start + m + 1)));
                }
                for i in 0..m {
                    let before = flags.get((i + m - 1) % m).copied().unwrap_or(false);
                    if !before && !flags.get(i).copied().unwrap_or(false) {
                        lone.extend(cuts.get(i));
                    }
                }
            }
        }
        // Where the extents only meet at a crossing of two sides (no window inside on either
        // side of it, as two faces abutting across the curve), the piece inside both has no
        // length: a point, if it lies in both.
        lone.retain(|&t| doubled.binary_search_by(|d| d.total_cmp(&t)).is_ok());
        lone.retain(|&t| self.contains(shape.at(t)));
        out.extend(lone.into_iter().map(|t| [t, t]));
        out
    }
}

/// The span `[t0, t1]` of a conic moved by whole turns to start in `[0, 2 pi)`.
fn normalised(t0: f64, t1: f64) -> [f64; 2] {
    let k = (t0 / TAU).floor();
    [t0 - TAU * k, t1 - TAU * k]
}

/// The span `[t0, t1]` in the reversed curve's parameter `-t` (on a conic moved to start in
/// `[0, 2 pi)`).
fn flipped(shape: &Shape, [t0, t1]: [f64; 2]) -> [f64; 2] {
    match shape {
        Shape::Line { .. } | Shape::Parabola { .. } | Shape::Hyperbola { .. } => [-t1, -t0],
        Shape::Conic { .. } => normalised(-t1, -t0),
    }
}
