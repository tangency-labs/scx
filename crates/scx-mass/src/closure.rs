// Written for solidcorex. Apache-2.0.
//! Gap closure for a use with a recorded accuracy (research 72 §14.17; the pin's #16735).
//!
//! A pcurve recorded with an accuracy runs within that bound of its edge's curve, not on
//! it, so two faces of an edge leave a gap between them and the divergence theorem's fields
//! leak through it, to first order in the bound and differently for each origin. The face is
//! closed onto the edges instead, so the faces share the edges' curves and the vertices
//! exactly and bound one closed surface:
//!
//! - along each such use, a **strip**: the ruled surface from the pcurve's image `P(t)` to
//!   the edge's curve `E(t)` at the same `t`. A use's pcurve runs over the edge's own
//!   interval, so `t` is the correspondence the record states and no nearest-point search
//!   is made (the pin marches a grid of nearest points because its trims have no such
//!   promise);
//! - at each corner of the loop next to such a use, a **fan** over the polygon `P_end`,
//!   `E_end`, the vertex, `E_start`, `P_start`, from its centroid.
//!
//! Both are the flux of the volume integrands through a surface the face's boundary does not
//! reach, so only the volume terms ([`Set::volume_start`]) take them; the area is the face's
//! own. An edge with a recorded accuracy on any of its uses, or on itself, is closed on all of them
//! ([`crate::face::closing`]), an exact one by a strip of no width; an edge with none gets
//! nothing.
//!
//! The strip is integrated along `t` by the face's own step control (a tenth of the
//! accuracy, its estimate in the face's error); both are polynomial of degree 4 across the
//! ruling and so taken there by the 3-point Gauss rule, exactly. What the closure cannot
//! count is the tube between the recorded surface and the closed one, `pi tol^2 L` for a
//! use of length `L` and bound `tol`, and a ball `4/3 pi tol^3` at a corner: each is added
//! to the error by the divergence of each integrand over that volume ([`model_error`]).
//! Where the strip or the corner is found wider than the records say (a use off by more than
//! any of its edge's bounds), that width is taken for `tol`, so the gap shows in the error.

use std::borrow::Cow;

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

use crate::face::{
    EVAL_ROUNDINGS, NetRead, POINT_ROUNDINGS, Terms, abs3, derivative_error_at, two_sum_error,
};
use crate::integrand::{FIRST_MONOMIAL, MONOMIALS, Set};
use crate::kronrod::{Fail, MAX_COMPONENTS};
use crate::rounding::gamma;

/// A use's edge, for the strip along it.
#[derive(Clone, Copy)]
pub(crate) struct Strip<'a> {
    /// The edge's curve.
    pub(crate) edge: &'a Curve,
    /// The largest bound recorded on the edge and its uses, in millimetres.
    pub(crate) tol: f64,
    /// The vertex the use starts at, and the one it ends at, in the loop's direction.
    pub(crate) start: Point3,
    pub(crate) end: Point3,
    /// What the edge's point is summed from, per axis ([`EdgeTerms`]).
    pub(crate) terms: EdgeTerms,
}

/// What a 3-D edge curve's point is summed from: per axis the terms' size and `gamma` of
/// their roundings. Its point rounds at that size however close it runs to the face's
/// image, so the strip between them, a few roundings wide where the two are close, is
/// noise at that size and halving cannot resolve it (88 `PF99`).
#[derive(Clone, Copy)]
pub(crate) struct EdgeTerms {
    size: Vec3,
    rounds: f64,
    /// A conic's largest semi-axis, which its derivative is summed from; a NURBS curve's
    /// derivative is bounded from its polygon instead ([`EdgeRail::slope`]).
    turn: f64,
}

impl EdgeTerms {
    /// A NURBS curve: a convex combination of its control points, the largest per axis,
    /// with its de Boor steps' roundings (two products and a sum each) and a rational
    /// one's division, as a net's ([`Terms`]). A conic: its centre plus its largest
    /// semi-axis, with a curved analytic surface's point roundings. A line or an open
    /// conic: the larger of its origin and the point, whose difference the rest is.
    pub(crate) fn of(curve: &Curve) -> Self {
        let curved = |o: Point3, r: f64| Self {
            size: Vec3::new(o.x.abs() + r, o.y.abs() + r, o.z.abs() + r),
            rounds: gamma(POINT_ROUNDINGS),
            turn: r,
        };
        match curve {
            Curve::Nurbs(c) => {
                let size = c
                    .points()
                    .iter()
                    .fold(Vec3::new(0.0, 0.0, 0.0), |m: Vec3, p| {
                        let [x, y, z]: [f64; 3] = *p;
                        Vec3::new(m.x.max(x.abs()), m.y.max(y.abs()), m.z.max(z.abs()))
                    });
                let rounds = u32::try_from(3 * c.degree() + 4).unwrap_or(u32::MAX);
                Self {
                    size,
                    rounds: gamma(rounds),
                    turn: 0.0,
                }
            }
            Curve::Circle(c) => curved(c.frame().origin(), c.radius().mm()),
            Curve::Ellipse(e) => curved(e.frame().origin(), e.semi_x().mm().max(e.semi_y().mm())),
            Curve::Line(l) => curved(l.origin(), 0.0),
            Curve::Parabola(c) => curved(c.frame().origin(), 0.0),
            Curve::Hyperbola(c) => curved(c.frame().origin(), 0.0),
            _ => curved(ORIGIN, 0.0),
        }
    }

    /// Per axis, the rounding of the point `e`.
    fn rounding(self, e: Point3) -> Vec3 {
        let s = self.size;
        Vec3::new(s.x.max(e.x.abs()), s.y.max(e.y.abs()), s.z.max(e.z.abs())) * self.rounds
    }
}

/// `x` less `reference`, and per axis the exact rounding of the subtraction.
fn less(x: Vec3, reference: Vec3) -> (Vec3, Vec3) {
    let y = x - reference;
    let off = Vec3::new(
        two_sum_error(x.x, -reference.x, y.x),
        two_sum_error(x.y, -reference.y, y.y),
        two_sum_error(x.z, -reference.z, y.z),
    );
    (y, abs3(off))
}

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// `frame` with its origin less `reference`, its axes to the bit, and what the origin rounded
/// by.
fn frame_about(frame: &Frame, reference: Vec3) -> Option<(Frame, Vec3)> {
    let (o, off) = less(frame.origin() - ORIGIN, reference);
    let moved = Frame::from_axes(ORIGIN + o, frame.x().as_vec(), frame.z().as_vec());
    Some((moved.ok()?, off))
}

/// `surface` moved by `-reference`, for the closure of a face far from the origin, and how far
/// the move rounded its points per axis; `None` for a kind that is not moved here (a net is by
/// [`crate::face`]'s own local frame).
///
/// A strip is as wide as the pcurve stands off its edge, often a few roundings. In the world
/// both rails round at the body's distance from the origin, 2e-9 at 1e7, so the strip is that
/// rounding and not the gap: along a rod's rims, 63 mm at a lever of 10, 5e-7 mm3 (PF7347).
/// The two frames' origins are less the reference first, once each and with no rounding for
/// frames near the body, and the rails then round at the body's size, as at the origin. Only
/// the origin changes: the axes and the sizes are the surface's own, to the bit.
pub(crate) fn surface_about(surface: &Surface, reference: Vec3) -> Option<(Surface, Vec3)> {
    let at = |frame: &Frame| frame_about(frame, reference);
    Some(match surface {
        Surface::Plane(k) => {
            let (frame, off) = at(k.frame())?;
            (Plane::new(frame).into(), off)
        }
        Surface::Cylinder(k) => {
            let (frame, off) = at(k.frame())?;
            let moved = Cylinder::new(frame, k.radius(), k.sense()).ok()?;
            (moved.into(), off)
        }
        Surface::Cone(k) => {
            let (frame, off) = at(k.frame())?;
            let moved = Cone::new(frame, k.radius(), k.half_angle(), k.sense()).ok()?;
            (moved.into(), off)
        }
        Surface::Sphere(k) => {
            let (frame, off) = at(k.frame())?;
            let moved = Sphere::new(frame, k.radius(), k.sense()).ok()?;
            (moved.into(), off)
        }
        Surface::Torus(k) => {
            let (frame, off) = at(k.frame())?;
            let moved = if k.pole().is_some() {
                Torus::horn(frame, k.major(), k.sense())
            } else {
                Torus::new(frame, k.major(), k.minor(), k.sense())
            };
            (moved.ok()?.into(), off)
        }
        _ => return None,
    })
}

/// An edge's curve moved by `-reference` on the same parameter, as [`surface_about`]; `None`
/// for an open conic.
fn edge_about(edge: &Curve, reference: Vec3) -> Option<(Curve, Vec3)> {
    Some(match edge {
        Curve::Line(l) => {
            let (o, off) = less(l.origin() - ORIGIN, reference);
            (Line::new(ORIGIN + o, l.direction()).ok()?.into(), off)
        }
        Curve::Circle(c) => {
            let (frame, off) = frame_about(c.frame(), reference)?;
            (Circle::new(frame, c.radius(), c.sense()).ok()?.into(), off)
        }
        Curve::Ellipse(e) => {
            let (frame, off) = frame_about(e.frame(), reference)?;
            let moved = Ellipse::new(frame, e.semi_x(), e.semi_y(), e.sense()).ok()?;
            (moved.into(), off)
        }
        Curve::Nurbs(c) => {
            // its stored numerators moved, not its points ([`NurbsCurve::less`])
            let (moved, off) = c.less(reference.to_array()).ok()?;
            if !off.is_finite() {
                return None;
            }
            (moved.into(), Vec3::new(off, off, off))
        }
        _ => return None,
    })
}

/// A face's surface as the closure reads it: in the world, or moved to the face's reference.
pub(crate) struct FaceRail<'a> {
    /// The surface read, and the reference still to be subtracted from its points.
    surface: &'a Surface,
    reference: Vec3,
    /// How far the move rounded its points per axis.
    off: Vec3,
    /// What the face's own surface rounds at, in the world, where the reference is `whole`.
    world: Terms,
    whole: Vec3,
    /// The net read, for its derivatives' errors on the span each place is read on.
    net: Option<NetRead<'a>>,
}

impl<'a> FaceRail<'a> {
    /// The face's `own` surface with the reference `whole`, read as `read`: a moved surface,
    /// what it still has to be moved by, and how far its move rounded.
    pub(crate) fn of(
        own: &'a Surface,
        whole: Vec3,
        read: Option<(&'a Surface, Vec3, Vec3)>,
    ) -> Self {
        let world = Terms::of(own);
        let (surface, reference, off) = read.unwrap_or((own, whole, Vec3::new(0.0, 0.0, 0.0)));
        Self {
            surface,
            reference,
            off,
            world,
            whole,
            // (a net's move rounds alike on every axis)
            net: NetRead::on(surface, off.x),
        }
    }

    /// The point at `uv` about the face's reference, and per axis how far it is from the exact
    /// one, `uv` itself off by up to `duv`.
    ///
    /// The exact point lies in the box of the surface over every place `uv` may be
    /// ([`Surface::box_over_whole_arcs`]), so it is no farther off than that box's far side. The partials
    /// at `uv` would not say it: over a knot, a hair's breadth away, they are another span's.
    pub(crate) fn point(&self, uv: Point2, duv: f64) -> Result<(Vec3, Vec3), Fail> {
        let s = self.surface.point(uv);
        let (lo, hi) = (|x: f64| (x - duv).next_down(), |x: f64| (x + duv).next_up());
        let held = Extent2d::from_bounds(lo(uv.x), lo(uv.y), hi(uv.x), hi(uv.y))
            .and_then(|uv| self.surface.box_over_whole_arcs(uv))
            .ok_or(Fail::NotFinite)?;
        let (min, max) = (held.min(), held.max());
        let far = |x: f64, lo: f64, hi: f64| (x - lo).max(hi - x).max(0.0).next_up();
        let at = Vec3::new(
            far(s.x, min.x, max.x),
            far(s.y, min.y, max.y),
            far(s.z, min.z, max.z),
        );
        let (p, sub) = less(s - ORIGIN, self.reference);
        Ok((p, at + self.off + sub))
    }
}

/// A use's edge as the closure reads it, as [`FaceRail`].
pub(crate) struct EdgeRail<'a> {
    edge: Cow<'a, Curve>,
    reference: Vec3,
    terms: EdgeTerms,
    off: Vec3,
    world: EdgeTerms,
    whole: Vec3,
}

impl<'a> EdgeRail<'a> {
    /// `strip`'s edge about `reference`: moved to it where `near` asks and its kind can be,
    /// otherwise read in the world.
    pub(crate) fn of(strip: &Strip<'a>, reference: Vec3, near: bool) -> Self {
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let (world, whole) = (strip.terms, reference);
        match near.then(|| edge_about(strip.edge, reference)).flatten() {
            Some((moved, off)) => Self {
                terms: EdgeTerms::of(&moved),
                edge: Cow::Owned(moved),
                reference: zero,
                off,
                world,
                whole,
            },
            None => Self {
                terms: world,
                edge: Cow::Borrowed(strip.edge),
                reference,
                off: zero,
                world,
                whole,
            },
        }
    }

    /// The point at `t` about the face's reference, and per axis how far it is from the exact
    /// one.
    pub(crate) fn point(&self, t: f64) -> (Vec3, Vec3) {
        let e = self.edge.point(t);
        let (p, sub) = less(e - ORIGIN, self.reference);
        (p, self.terms.rounding(e) + self.off + sub)
    }

    /// How far the derivative `d` read at `t` is from the exact one, on every axis: a conic's
    /// rounding at its size, its axes and radii moved to the bit; a NURBS curve's over the span
    /// it is read on, its move in it.
    fn slope(&self, t: f64, d: Vec3) -> f64 {
        match &*self.edge {
            Curve::Nurbs(c) => derivative_error_at(c, t, self.off.x),
            _ => self.terms.rounds * self.terms.turn.max(d.length()),
        }
    }
}

/// A vertex about the face's reference, as [`EdgeRail::point`].
pub(crate) fn vertex_about(vertex: Point3, reference: Vec3) -> (Vec3, Vec3) {
    less(vertex - ORIGIN, reference)
}

/// The 3-point Gauss rule's nodes and weights on `[-1, 1]`.
const GAUSS3: [(f64, f64); 3] = [
    (-0.774_596_669_241_483_377_035_853_079_956_480, 5.0 / 9.0),
    (0.0, 8.0 / 9.0),
    (0.774_596_669_241_483_377_035_853_079_956_480, 5.0 / 9.0),
];

/// `weight` times the volume terms of `set` at `x` (about the reference) with area vector
/// `n`, added to `out`.
fn add(set: Set, x: Vec3, n: Vec3, weight: f64, out: &mut [f64]) {
    let len = set.len();
    let mut at = [0.0; MAX_COMPONENTS];
    set.eval(x, n, at.get_mut(..len).unwrap_or_default());
    for (o, a) in out.iter_mut().zip(&at).take(len).skip(set.volume_start()) {
        *o += weight * a;
    }
}

/// The ruled patch `X = (1 - w) a + w c` of rails `a(t)`, `c(t)` with derivatives `da`, `dc`,
/// at one `t`, its area vector `X_t x X_w`, over `w` in `[0, 1]`, times `weight`.
pub(crate) fn ruled(set: Set, a: Vec3, da: Vec3, c: Vec3, dc: Vec3, weight: f64, out: &mut [f64]) {
    let xw = c - a;
    for (node, wg) in GAUSS3 {
        let w = 0.5 + 0.5 * node;
        let x = a * (1.0 - w) + c * w;
        let xt = da * (1.0 - w) + dc * w;
        add(set, x, xt.cross(xw), 0.5 * wg * weight, out);
    }
}

/// The rounding of [`ruled`]'s value, into `out`, its rails' points each off by up to `d` per
/// axis and their derivatives by up to `slope` (both rails together): each node's point by up to
/// `d`, and the area vector `X_t x X_w` of vectors off by `slope` and `d` by
/// `|X_t| d + slope |X_w| + slope d` with the cross product's own, moved through each component
/// at the far end of the move ([`Set::rounding`]). Where the rails run a few roundings apart the
/// ruling is mostly rounding, and so is the value; and over a short span of a rail its derivative
/// may be, which the strip's width then multiplies.
pub(crate) fn ruled_rounding(
    set: Set,
    (a, da): (Vec3, Vec3),
    (c, dc): (Vec3, Vec3),
    (d, slope): (Vec3, Vec3),
    out: &mut [f64],
) {
    let len = set.len();
    let xw = c - a;
    let slope = slope + (abs3(da) + abs3(dc)) * gamma(3);
    for (node, wg) in GAUSS3 {
        let w = 0.5 + 0.5 * node;
        let x = a * (1.0 - w) + c * w;
        let xt = da * (1.0 - w) + dc * w;
        let dn = cross_sizes(xt, d)
            + cross_sizes(slope, xw)
            + cross_sizes(slope, d)
            + cross_sizes(xt, xw) * gamma(2);
        let mut at = [0.0; MAX_COMPONENTS];
        let mut along = [0.0; MAX_COMPONENTS];
        set.rounding(
            (abs3(x) + d, abs3(xt.cross(xw)) + dn),
            (d, dn),
            Vec3::new(0.0, 0.0, 0.0),
            gamma(EVAL_ROUNDINGS),
            at.get_mut(..len).unwrap_or_default(),
            along.get_mut(..len).unwrap_or_default(),
        );
        for (o, r) in out.iter_mut().zip(&at).take(len).skip(set.volume_start()) {
            *o += 0.5 * wg * r;
        }
    }
}

/// The strip's integrand at `t`, into `out`: minus the flux through the ruled patch from the
/// face's image at `uv` to the edge at `t`, taken along the loop (`duv` the pcurve's
/// derivative and `sign` the use's, in the loop's direction). Minus, because the patch lies
/// beyond the face's boundary, on the side its normal does not point to.
///
/// With `rounding`, also the value's rounding from the two points' and the two derivatives'
/// ([`ruled_rounding`]) and the reference's subtraction. The points' is stated for the rails in
/// the world whichever way they are read, their moves' roundings added: the world's rounding is
/// the floor of what a far face's closure claims. Where a net's rail is read past the net's end,
/// its point's rounding and its move's are the grown ones, if larger. The derivatives' is that of the rails as read,
/// each over the span it is read on and its move with it; the pcurve's own rounding is not in it.
///
/// Returns the strip's width there, which the records promise is within its `tol`.
pub(crate) fn strip_at(
    set: Set,
    (face, edge): (&FaceRail<'_>, &EdgeRail<'_>),
    sign: f64,
    (uv, duv): (Point2, Vec2),
    t: f64,
    out: &mut [f64],
    rounding: Option<&mut [f64]>,
) -> Result<f64, Fail> {
    let j = face.surface.jet::<1>(uv, [Approach::Above; 2]);
    let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
        return Err(Fail::NotFinite);
    };
    let e = edge.edge.jet::<1>(t, Approach::Above);
    let [de] = e.d;
    let (p, dp) = (j.point() - face.reference, su * duv.x + sv * duv.y);
    let c = (e.point - ORIGIN) - edge.reference;
    ruled(set, p, dp, c, de * sign, -1.0, out);
    if let Some(r) = rounding {
        let s = j.point() + (face.whole - face.reference);
        let (world, own) = face.world.rounding(s, su, sv);
        let world = world + face.off;
        // perf: the span's gap is found per sample, on a net's rail and on a NURBS edge
        let (at, slopes) = match &face.net {
            Some(n) => {
                // past the net's end its roundings and its move grow, the world's do not
                let (read, slopes) = n.at(uv).rounding(j.point(), su, sv);
                let most = |a: f64, b: f64| if a >= b { a } else { b };
                let at = Vec3::new(
                    most(world.x, read.x),
                    most(world.y, read.y),
                    most(world.z, read.z),
                );
                (at, slopes)
            }
            None => (world, own),
        };
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let (eu, ev) = slopes.unwrap_or((zero, zero));
        let slope = |e: Vec3, s: Vec3, d: f64| (e + abs3(s) * gamma(2)) * d.abs();
        let turn = edge.slope(t, de);
        let slope = slope(eu, su, duv.x) + slope(ev, sv, duv.y) + Vec3::new(turn, turn, turn);
        let on = edge.world.rounding(e.point + (edge.whole - edge.reference));
        let d = at + on + edge.off + (abs3(p) + abs3(c)) * gamma(1);
        ruled_rounding(set, (p, dp), (c, de * sign), (d, slope), r);
    }
    Ok((c - p).length())
}

/// The corner fan over `points` (about the reference): the polygon's triangles from its
/// centroid, each a ruled patch, closing the surface between two uses' strips. Added into
/// `out`. [`fan_rounding`] states its error.
pub(crate) fn fan(set: Set, points: &[Vec3], out: &mut [f64]) {
    if points.is_empty() {
        return;
    }
    let sum = points.iter().fold(Vec3::new(0.0, 0.0, 0.0), |a, &p| a + p);
    let centre = sum * (1.0 / points.len() as f64);
    let zero = Vec3::new(0.0, 0.0, 0.0);
    for (i, &p) in points.iter().enumerate() {
        let q = points
            .get(i + 1)
            .or_else(|| points.first())
            .copied()
            .unwrap_or(p);
        let side = q - p;
        for (node, wg) in GAUSS3 {
            let t = 0.5 + 0.5 * node;
            // The ruled patch's area vector is minus the polygon's right-hand one.
            ruled(set, centre, zero, p + side * t, side, -0.5 * wg, out);
        }
    }
}

/// `a x b` with every product taken absolutely.
pub(crate) fn cross_sizes(a: Vec3, b: Vec3) -> Vec3 {
    let (a, b) = (abs3(a), abs3(b));
    Vec3::new(
        a.y * b.z + a.z * b.y,
        a.z * b.x + a.x * b.z,
        a.x * b.y + a.y * b.x,
    )
}

/// How far [`fan`]'s value may be from the fan of the exact points, into `out`: each of
/// `points` off by up to its `off` per axis.
///
/// The fan is polynomial in its points and taken exactly by its nodes, so the two differ by no
/// more than the nodes' integrands do. At a node the point `x` moves by its corners' errors
/// (the lever's), and the area vector `a x b` of vectors off by `A` and `B` by
/// `|a| B + |b| A + A B`: the last term is kept, for a corner's sides can be shorter than its
/// points' roundings. A component's change over such a move is at most its derivative at the
/// far end of it, every term taken absolutely, so it is read there. A side of the polygon with
/// no length still states its two ends' errors, which cost no more than a rounding squared.
pub(crate) fn fan_rounding(set: Set, points: &[Vec3], off: &[Vec3], out: &mut [f64]) {
    let count = u32::try_from(points.len()).unwrap_or(u32::MAX);
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let mean = |of: &[Vec3]| of.iter().fold(zero, |a, &p| a + abs3(p)) * (1.0 / f64::from(count));
    let centre = points.iter().fold(zero, |a, &p| a + p) * (1.0 / f64::from(count));
    let centre_off = mean(off) + mean(points) * gamma(count.saturating_add(1));
    // the values' own evaluation, and the sum over every node of every side
    let rounds = gamma(
        EVAL_ROUNDINGS
            .saturating_add(count.saturating_mul(9))
            .saturating_add(4),
    );
    let len = set.len();
    let next = |i: usize| (i + 1) % points.len();
    for (i, (&p, &dp)) in points.iter().zip(off).enumerate() {
        let (Some(&q), Some(&dq)) = (points.get(next(i)), off.get(next(i))) else {
            continue;
        };
        let side = q - p;
        let side_off = dp + dq + abs3(side) * gamma(1);
        for (node, along) in GAUSS3 {
            let t = 0.5 + 0.5 * node;
            let c = p + side * t;
            let c_off = dp * (1.0 - t) + dq * t + (abs3(p) + abs3(side)) * gamma(3);
            let xw = c - centre;
            let xw_off = centre_off + c_off + abs3(xw) * gamma(1);
            for (node, across) in GAUSS3 {
                let w = 0.5 + 0.5 * node;
                let x = centre * (1.0 - w) + c * w;
                let sizes = abs3(centre) * (1.0 - w) + abs3(c) * w;
                let x_off = centre_off * (1.0 - w) + c_off * w + sizes * gamma(3);
                let (xt, xt_off) = (side * w, side_off * w + abs3(side) * (w * gamma(2)));
                let n = xt.cross(xw);
                let n_off = cross_sizes(xt, xw_off)
                    + cross_sizes(xw, xt_off)
                    + cross_sizes(xt_off, xw_off)
                    + cross_sizes(xt, xw) * gamma(2);
                let mut at = [0.0; MAX_COMPONENTS];
                let mut slide = [0.0; MAX_COMPONENTS];
                set.rounding(
                    (abs3(x) + x_off, abs3(n) + n_off),
                    (x_off, n_off),
                    zero,
                    rounds,
                    at.get_mut(..len).unwrap_or_default(),
                    slide.get_mut(..len).unwrap_or_default(),
                );
                for (o, r) in out.iter_mut().zip(&at).take(len).skip(set.volume_start()) {
                    *o += 0.25 * along * across * r;
                }
            }
        }
    }
}

/// The error the closure adds for a volume `volume` at distance at most `reach` from the
/// reference: the divergence theorem over that volume, per component, of `x^a y^b z^c n_z`'s
/// field `(0, 0, x^a y^b z^c)`, whose divergence is `c x^a y^b z^(c-1)`.
pub(crate) fn model_error(set: Set, volume: f64, reach: f64, error: &mut [f64]) {
    let len = set.len();
    for (i, e) in error
        .iter_mut()
        .enumerate()
        .take(len)
        .skip(set.volume_start())
    {
        let m = match set {
            Set::Volume => [0, 0, i as u8],
            _ => MONOMIALS
                .get(i.saturating_sub(FIRST_MONOMIAL))
                .copied()
                .unwrap_or([0, 0, 0]),
        };
        let c = f64::from(m[2]);
        if c > 0.0 {
            let degree = i32::from(m[0] + m[1] + m[2]) - 1;
            *e += c * fmath::powi(reach, degree) * volume;
        }
    }
}
