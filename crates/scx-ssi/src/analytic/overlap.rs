// Written for solidcorex. Apache-2.0.
//! The overlap of two coincident patches (research 63 SS4): the pieces of
//! [`Intersection::Coincident`](super::Intersection::Coincident).
//!
//! Wherever the closed forms find two surfaces coincident, the map from one surface's uv to
//! the other's is affine, so the overlap of two rectangles of uv is exact as polygons:
//!
//! - two planes: the second's rectangle, carried into the first's uv (a rotation and a
//!   shift), clipped by the first's rectangle: a convex polygon of up to eight vertices;
//! - two surfaces of revolution on one axis: each coordinate maps alone (an angle about the
//!   axis turns and may reverse, a height shifts and may reverse, a latitude or a tube angle
//!   may reverse), so the overlap is a product of intervals: a rectangle, or up to two per
//!   angle where an arc wraps past the other's start (four at most).
//!
//! - two patches of one NURBS net: the same uv but for whole turns of a period, so the overlap
//!   is the rectangles the two extents share, one per turn that meets ([`one_net`]).
//!
//! The exact overlap comes first; where there is none, the clip is taken again with the
//! tolerance as slack: patches that touch within it give a piece of no width, and patches
//! apart by more than it are empty. Every vertex is clamped into both extents, so it lies
//! inside both, and the two of a pair are one point to rounding (a touch: within the
//! tolerance).

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{NurbsSurface, coincide};
use scx_surface::{Plane, Surface};

use super::Overlap;

/// The overlap of two coincident planes' rectangles, `None` when they are apart by more
/// than `tol` (module docs).
pub(super) fn planes(
    a: &Plane,
    ae: &Extent2d,
    b: &Plane,
    be: &Extent2d,
    tol: f64,
) -> Option<Overlap> {
    let start = carried(a, b, be);
    // The exact overlap first; failing it, a touch within the tolerance.
    let poly = [0.0, tol]
        .into_iter()
        .map(|slack| clip(&start, ae, slack))
        .find(|p| !p.is_empty())?;
    Some(on_both(a, ae, b, be, &poly))
}

/// The exact overlap of two planes' rectangles as a polygon in `a`'s uv, `b`'s rectangle
/// carried in and cut to `ae` with no slack: empty where they share no region. The shallow
/// crossing's band reads the gap over it ([`super::band::planes`]).
pub(super) fn plane_polygon(a: &Plane, ae: &Extent2d, b: &Plane, be: &Extent2d) -> Vec<Point2> {
    clip(&carried(a, b, be), ae, 0.0)
}

/// Whether `b`'s rectangle `be`, carried into `a`'s uv, lies wholly inside `ae`: a face held
/// inside the other's extent (a cap on a face), where a shallow crossing's band is bounded by
/// the one face's rim alone.
pub(super) fn plane_within(a: &Plane, ae: &Extent2d, b: &Plane, be: &Extent2d) -> bool {
    carried(a, b, be).iter().all(|&p| ae.contains_point(p, 0.0))
}

/// `poly`, a polygon of [`plane_polygon`]'s, as the overlap piece: each vertex clamped into
/// `ae`, and its point carried onto `b`'s uv and clamped into `be`.
pub(super) fn on_both(
    a: &Plane,
    ae: &Extent2d,
    b: &Plane,
    be: &Extent2d,
    poly: &[Point2],
) -> Overlap {
    let on_a: Vec<Point2> = dedup(poly.iter().map(|&p| clamp(p, ae)).collect());
    let on_b = on_a
        .iter()
        .map(|&p| clamp(uv_on(b, a.point(p)), be))
        .collect();
    Overlap { on_a, on_b }
}

/// The convex polygon `poly` cut to `g u + h v + c <= 0`, an affine function of uv (a
/// half-plane): the shallow crossing's band is the polygon between two of them.
pub(super) fn half_plane(poly: &[Point2], [g, h, c]: [f64; 3]) -> Vec<Point2> {
    half(poly, |p| g * p.x + h * p.y + c)
}

/// `q`'s coordinates in `k`'s uv (the foot of `q` on `k`).
fn uv_on(k: &Plane, q: Point3) -> Point2 {
    let f = k.frame();
    let d = q - f.origin();
    Point2::new(d.dot(*f.x()), d.dot(*f.y()))
}

/// `b`'s rectangle `be` carried into `a`'s uv, its corners in turn.
fn carried(a: &Plane, b: &Plane, be: &Extent2d) -> Vec<Point2> {
    corners(be).iter().map(|&p| uv_on(a, b.point(p))).collect()
}

/// The most turns two patches of one net are met at, both ends counted: more is no face's box.
const MOST_SHIFTS: i32 = 20;

/// The most turns one patch may lie off the other: a shift by so many is exact to about 1e-13 of
/// the period, so any two of them are told apart.
const FARTHEST: f64 = 1024.0;

/// The whole turns of `p` that may take the range `b` onto a part of the range `a`, one more than
/// needed where a quotient is rounded; `None` where they are more than [`MOST_SHIFTS`] or any is
/// farther than [`FARTHEST`].
fn shifts(p: Option<f64>, a: [f64; 2], b: [f64; 2]) -> Option<Vec<f64>> {
    let Some(p) = p else {
        return Some(vec![0.0]);
    };
    let (first, last) = (((a[0] - b[1]) / p).floor(), ((a[1] - b[0]) / p).ceil());
    // (written to accept: a NaN fails)
    if !(p > 0.0 && first >= -FARTHEST && last <= FARTHEST && first <= last) {
        return None;
    }
    // whole numbers within `FARTHEST`
    let (first, last) = (first as i32, last as i32);
    (last - first < MOST_SHIFTS).then(|| (first..=last).map(|k| f64::from(k) * p).collect())
}

/// The overlap of two patches of one NURBS net, over `ae` and `be` (row PF935): the rectangles
/// both extents share, the same uv on both surfaces but for whole turns of a `period`. An extent
/// wider than its turn, as the box of a face that runs round past the net's seam is, meets the
/// other at every turn they share (row `PF5973`), told by [`shifts`] or `None`. `None` too where no
/// rectangle has width either way:
/// patches that only touch, along a line of uv or at a corner, are left to the general method.
pub(super) fn one_net(
    ae: &Extent2d,
    be: &Extent2d,
    period: [Option<f64>; 2],
) -> Option<Vec<Overlap>> {
    let ([a0, a1], [b0, b1]) = ([ae.min(), ae.max()], [be.min(), be.max()]);
    let [pu, pv] = period;
    let us = shifts(pu, [a0.x, a1.x], [b0.x, b1.x])?;
    let vs = shifts(pv, [a0.y, a1.y], [b0.y, b1.y])?;
    let mut out = Vec::new();
    for &du in &us {
        for &dv in &vs {
            let shift = Vec2::new(du, dv);
            let moved = Extent2d::from_bounds(
                be.min().x + du,
                be.min().y + dv,
                be.max().x + du,
                be.max().y + dv,
            )?;
            let Some(shared) = ae.intersect(moved) else {
                continue;
            };
            let size = shared.size();
            if size.x <= 0.0 || size.y <= 0.0 {
                continue;
            }
            let on_a = corners(&shared).to_vec();
            let on_b = on_a.iter().map(|&p| clamp(p - shift, be)).collect();
            out.push(Overlap { on_a, on_b });
        }
    }
    (!out.is_empty()).then_some(out)
}

/// The overlap of two NURBS nets certified one surface (the pin's `base_coincidence_check`
/// in overlap mode: `certify_nurbs_full_coincidence(.., false)`, [`coincide::full`]), over
/// `ae` and `be`: the rectangle of `a`'s uv that the certificate's overlap, `ae` and the
/// pull-back of `be` share, and its image on `b` by the certified map. `None` where the nets
/// are not certified, where an extent leaves its net's domain (a period's further turns are
/// not read here), or where the rectangle has no width (the general method takes a touch).
pub(super) fn certified(
    a: &NurbsSurface<3>,
    ae: &Extent2d,
    b: &NurbsSurface<3>,
    be: &Extent2d,
) -> Option<Vec<Overlap>> {
    if !reads(a, ae, b, be) {
        return None;
    }
    region(&coincide::full(a, b, false)?, ae, be)
}

/// Whether [`certified`] reads `a` over `ae` and `b` over `be`: each extent within its net's
/// domain.
pub(super) fn reads(
    a: &NurbsSurface<3>,
    ae: &Extent2d,
    b: &NurbsSurface<3>,
    be: &Extent2d,
) -> bool {
    ae.is_contained_by(&a.domain(), 0.0) && be.is_contained_by(&b.domain(), 0.0)
}

/// [`certified`]'s overlap from the certificate `cert`.
pub(super) fn region(
    cert: &coincide::Coincidence,
    ae: &Extent2d,
    be: &Extent2d,
) -> Option<Vec<Overlap>> {
    let map = cert.map;
    let [u0, u1, v0, v1] = cert.overlap;
    let (p, q) = (
        map.invert(be.min().x, be.min().y),
        map.invert(be.max().x, be.max().y),
    );
    let pulled = Extent2d::spanning(Point2::new(p.0, p.1), Point2::new(q.0, q.1))?;
    let shared = Extent2d::from_bounds(u0, v0, u1, v1)?
        .intersect(*ae)?
        .intersect(pulled)?;
    let size = shared.size();
    if !(size.x > 0.0 && size.y > 0.0) {
        return None;
    }
    let on_a = corners(&shared).to_vec();
    let on_b = on_a
        .iter()
        .map(|p| {
            let (s, t) = map.apply(p.x, p.y);
            clamp(Point2::new(s, t), be)
        })
        .collect();
    Some(vec![Overlap { on_a, on_b }])
}

/// The convex polygon `poly` cut to the rectangle `e` grown by `slack`.
fn clip(poly: &[Point2], e: &Extent2d, slack: f64) -> Vec<Point2> {
    let (lo, hi) = (e.min(), e.max());
    let mut poly = poly.to_vec();
    for (on_y, bound, sign) in [
        (false, lo.x - slack, -1.0),
        (false, hi.x + slack, 1.0),
        (true, lo.y - slack, -1.0),
        (true, hi.y + slack, 1.0),
    ] {
        let side = |p: Point2| sign * (if on_y { p.y } else { p.x } - bound);
        poly = half(&poly, side);
        if poly.is_empty() {
            break;
        }
    }
    poly
}

/// A rectangle's corners in turn (counter-clockwise).
fn corners(e: &Extent2d) -> [Point2; 4] {
    let (lo, hi) = (e.min(), e.max());
    [lo, Point2::new(hi.x, lo.y), hi, Point2::new(lo.x, hi.y)]
}

/// The convex polygon `poly` cut to `side(p) <= 0` (Sutherland and Hodgman's step).
fn half(poly: &[Point2], side: impl Fn(Point2) -> f64) -> Vec<Point2> {
    let mut out = Vec::with_capacity(poly.len() + 1);
    for (&p, &q) in poly.iter().zip(poly.iter().cycle().skip(1)) {
        let (fp, fq) = (side(p), side(q));
        if fp <= 0.0 {
            out.push(p);
        }
        if (fp < 0.0 && fq > 0.0) || (fp > 0.0 && fq < 0.0) {
            let t = fp / (fp - fq);
            out.push(p + (q - p) * t);
        }
    }
    out
}

fn clamp(p: Point2, e: &Extent2d) -> Point2 {
    let (lo, hi) = (e.min(), e.max());
    Point2::new(p.x.clamp(lo.x, hi.x), p.y.clamp(lo.y, hi.y))
}

/// `poly` without a vertex equal to the one before it (round the turn).
fn dedup(mut poly: Vec<Point2>) -> Vec<Point2> {
    poly.dedup();
    while poly.len() > 1 && poly.first() == poly.last() {
        poly.pop();
    }
    poly
}

/// One coordinate of a coincidence of two surfaces of revolution: the second's value at
/// the first's `x` is `s (x - shift)`, give or take turns when `turns`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Map1 {
    pub(super) s: f64,
    pub(super) shift: f64,
    pub(super) turns: bool,
}

/// A piece of one coordinate: the first's interval, and the second's values at its ends.
#[derive(Clone, Copy, Debug)]
pub(super) struct Span1 {
    pub(super) a: [f64; 2],
    pub(super) b: [f64; 2],
}

/// The rounding of an angle's arithmetic (radians): two angles this near are one.
const ROUND_OFF_TURN: f64 = 64.0 * f64::EPSILON;

impl Span1 {
    /// The piece's width on the first.
    pub(super) fn width(&self) -> f64 {
        self.a[1] - self.a[0]
    }

    /// Whether `other` tells nothing this piece does not: its whole interval on the first is
    /// in this one's, and its whole interval on the second in this one's there, to rounding and
    /// whole turns on where the coordinate `turns`. The same with the surfaces swapped.
    pub(super) fn covers(&self, other: &Span1, turns: bool) -> bool {
        let within = |[p, q]: [f64; 2], [x, y]: [f64; 2]| {
            let (lo, hi) = (p.min(q) - ROUND_OFF_TURN, p.max(q) + ROUND_OFF_TURN);
            let on = |off: f64| lo <= x.min(y) + off && x.max(y) + off <= hi;
            on(0.0) || (turns && (on(TAU) || on(-TAU)))
        };
        within(self.a, other.a) && within(self.b, other.b)
    }
}

/// Every place the intervals `a` (the first's) and `b` (the second's) come together under `m`,
/// one a turn, with the gap between them there: an overlap (a gap of 0), or the two ends that
/// face each other, a piece of no width.
pub(super) fn lifts(a: [f64; 2], b: [f64; 2], m: Map1) -> Vec<(f64, Span1)> {
    let (c0, c1) = {
        let (x, y) = (m.shift + m.s * b[0], m.shift + m.s * b[1]);
        (x.min(y), x.max(y))
    };
    let (k0, k1) = if m.turns {
        (
            ((a[0] - c1) / TAU).floor() - 1.0,
            ((a[1] - c0) / TAU).ceil() + 1.0,
        )
    } else {
        (0.0, 0.0)
    };
    let at = |x: f64, off: f64| (m.s * (x - off - m.shift)).clamp(b[0], b[1]);
    let mut out = Vec::new();
    let mut k = k0;
    while k <= k1 {
        let off = k * TAU;
        let (lo, hi) = (a[0].max(c0 + off), a[1].min(c1 + off));
        out.push(if lo < hi {
            let (a, b) = ([lo, hi], [at(lo, off), at(hi, off)]);
            (0.0, Span1 { a, b })
        } else {
            let mid = 0.5 * (lo + hi);
            let (x, y) = (mid.clamp(a[0], a[1]), at(mid, off));
            (
                lo - hi,
                Span1 {
                    a: [x; 2],
                    b: [y; 2],
                },
            )
        });
        k += 1.0;
    }
    out
}

/// The pieces where the intervals `a` (the first's) and `b` (the second's) overlap under
/// `m`: an exact overlap's pieces, and a piece of no width at every other place they are
/// within `touch` of each other (two arcs that make up a turn meet at both ends), but for one
/// another piece [covers](Span1::covers). Where there is neither, none when they are more than
/// `apart` apart, and `None` (undecided) between.
pub(super) fn spans(
    a: [f64; 2],
    b: [f64; 2],
    m: Map1,
    touch: f64,
    apart: f64,
) -> Option<Vec<Span1>> {
    let (wide, mut gaps): (Vec<_>, Vec<_>) = lifts(a, b, m)
        .into_iter()
        .partition(|(_, s)| s.width() > 0.0);
    let mut out: Vec<Span1> = wide.into_iter().map(|(_, s)| s).collect();
    gaps.sort_by(|p, q| p.0.total_cmp(&q.0));
    for &(gap, s) in &gaps {
        if gap <= touch && !out.iter().any(|f| f.covers(&s, m.turns)) {
            out.push(s);
        }
    }
    if !out.is_empty() {
        return Some(out);
    }
    let &(gap, _) = gaps.first()?;
    (gap > apart).then(Vec::new)
}

/// The angle past which two arcs at distance at least `rho_min` from the axis are apart by
/// more than `slack`: `asin(slack / rho_min)` (every gap `g` keeps them `rho_min sin g`
/// apart, `rho_min` past a right angle), unbounded when `rho_min <= slack`.
pub(super) fn apart_angle(rho_min: f64, slack: f64) -> f64 {
    if rho_min > slack {
        fmath::asin(slack / rho_min).min(FRAC_PI_2)
    } else {
        f64::INFINITY
    }
}

/// The rectangles of `u` pieces times `v` pieces, in STEP's coordinates, as overlaps in each
/// surface's D13 uv.
pub(super) fn rectangles(
    a: &Surface,
    b: &Surface,
    us: &[Span1],
    vs: &[Span1],
) -> Option<Vec<Overlap>> {
    let mut out = Vec::with_capacity(us.len() * vs.len());
    for u in us {
        for v in vs {
            let corners = |s: &Surface, [u0, u1]: [f64; 2], [v0, v1]: [f64; 2]| {
                [(u0, v0), (u1, v0), (u1, v1), (u0, v1)]
                    .into_iter()
                    .map(|(x, y)| from_step(s, Point2::new(x, y)))
                    .collect::<Option<Vec<_>>>()
            };
            let on_a = corners(a, u.a, v.a)?;
            let on_b = corners(b, u.b, v.b)?;
            out.push(Overlap { on_a, on_b });
        }
    }
    Some(out)
}

/// D13's uv at STEP's `(u, v)` on a surface of revolution.
fn from_step(s: &Surface, p: Point2) -> Option<Point2> {
    Some(match s {
        Surface::Cylinder(k) => k.from_step(p),
        Surface::Cone(k) => k.from_step(p),
        Surface::Sphere(k) => k.from_step(p),
        Surface::Torus(k) => k.from_step(p),
        _ => return None,
    })
}
