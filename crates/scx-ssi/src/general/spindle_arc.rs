// Written for solidcorex. Apache-2.0.
//! The branches of two spindle parts' crossing, written on the difference of their forms
//! ([`super::difference`], rows PF7135, PF7136).
//!
//! The field path's trace gives each arc's topology: which seams, rims and nodes it runs
//! between, and a dense polyline within a known distance of it. The march's own proof of a
//! branch solves its vertices on the two surfaces at once, which a crossing at `1e-5` rad
//! and less leaves without a decided place along the common normal. Here a vertex is solved on
//! one surface alone, as a zero of the difference `D` over it: `D` is of its own size there
//! however near the two surfaces are, and so is its gradient, away from the few points where
//! the two run parallel.
//!
//! # A branch
//!
//! - **Vertices**: the arc's ends, its crossings of both nets' interior knot lines, and, by
//!   halving, as many between them as the bar needs. Each is a point of the polyline put on
//!   `D = 0` by Newton over the net side, least in space, held on a knot line, seam or rim
//!   where it lies on one.
//! - **Tangents**: along the zero set, across `grad D` in the net side's tangent plane. At a
//!   node ([`Saddle`]) the two null directions of `D`'s second form there.
//! - **Spans**: cubic Hermite in space and in both uv on one parameter, the arc length.
//! - **Bounds, proved** ([`Writer::proved`]): each pcurve's distance from the curve by the march's
//!   residual enclosure; the curve's from the intersection of the two recorded tori by `D` along
//!   it, a polynomial of degree 9 bounded by its coefficients, over a lower bound of `D`'s slope
//!   across it. The slope's sign proves the intersection point on the plane across the curve
//!   single. Beside a node the surfaces run so shallow that the tori's distances from the faces,
//!   small as they are, leave that point open ([`Writer::open`]): such a span is proved to lie
//!   within its pcurves' distances of both faces, and recorded as the march's spans in a
//!   crossing strip are ([`Certificate::walls`]).
//! - **Bounds, sampled** (the march's sampled rule): each pcurve's distance from the curve on its own surface, and the curve's from
//!   the intersection: its pcurve's `|D|` over `D`'s slope there, with its distance from that
//!   pcurve's point; beside a node, where the slope vanishes, its distance from the node.
//!   They are read at [`STATIONS`] inside each span.

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::difference::Difference;
use super::net::up;
use crate::error::SsiError;

use super::traced::{Branch, Certificate, CurveBound, Ends, OnSurface};

/// Where each span is read: the pin reads its own marched spans at their thirds; these take in
/// the middle and the places beside the ends too, where a cubic's error in its slopes shows.
const STATIONS: [f64; 5] = [0.1, 0.3, 0.5, 0.7, 0.9];

/// The most times a span between two of the polyline's vertices is halved.
const DEPTH: u32 = 48;

/// The Newton steps that put a point on the zero set.
const STEPS: usize = 24;

/// The widest neck, as half its width over the coincidence, read as one node: the branch's
/// ends there then lie within half the zone of both true branches with room for the span's own
/// distance. A wider neck keeps its two branches.
pub(super) const NECK: f64 = 0.25;

/// The least part of a node's ball a way out of it stands off an extent's edge by to be told
/// inside or outside it: about 1e-9 mm, past the rounding of the saddle's place.
const EDGE: f64 = 1e-3;

/// The part of the bar past which a crossing's place is left open by the tori's own distances
/// ([`Writer::open`]).
const OPEN: f64 = 0.05;

/// The growths of a piece's box tried, each a quarter of the one before.
const GROWTHS: [f64; 6] = [1.0, 0.25, 0.0625, 0.015_625, 0.003_906_25, 0.000_976_562_5];

/// The most pieces a span's proof reads, and the times it may be halved toward a node.
const PIECES: usize = 400;

/// The share of the bar each span's bounds are brought within, so that a branch joined from
/// several, or cut again, still meets it.
const SHARE: f64 = 0.25;

/// One side read by the writer: its surface and the part of its uv traced.
#[derive(Clone, Copy)]
pub(super) struct Side<'a> {
    pub(super) s: &'a Surface,
    pub(super) e: &'a Extent2d,
}

impl Side<'_> {
    /// The point and first partials at `uv`.
    fn first(&self, uv: Point2) -> Option<(Point3, Vec3, Vec3)> {
        let j = self.s.jet::<1>(uv, [Approach::Above; 2]);
        Some((self.s.point(uv), j.get(1, 0)?, j.get(0, 1)?))
    }

    /// The foot of `p` on the surface, by Newton from `q`, held in the extent.
    pub(super) fn foot(&self, p: Point3, q: Point2) -> Option<Point2> {
        let e = self.e;
        let mut q = q;
        for _ in 0..STEPS {
            let (r, u, v) = self.first(q)?;
            let d = onto(u, v, p - r);
            let next = Point2::new(
                (q.x + d.x).clamp(e.x_min(), e.x_max()),
                (q.y + d.y).clamp(e.y_min(), e.y_max()),
            );
            let moved = (u * (next.x - q.x) + v * (next.y - q.y)).length();
            q = next;
            if moved <= 4.0 * f64::EPSILON * p.max_dimension().max(1.0) {
                break;
            }
        }
        Some(q)
    }

    /// The knot lines strictly inside the extent on `axis`, lowest first, on whichever copies of a
    /// closed net it lies ([`scx_nurbs_surface::NurbsSurface::knot_line_steps`]). `Err` of `at`, a
    /// place of the arc, where they cannot be told. Each knot read is charged, one that is no line of
    /// the extent too.
    fn lines(&self, axis: usize, at: Point3, ask: &mut Ask<'_>) -> Result<Vec<f64>, Lost> {
        let Surface::Nurbs(n) = self.s else {
            return Ok(Vec::new());
        };
        let (way, lo, hi) = if axis == 0 {
            (ParamAxis::U, self.e.x_min(), self.e.x_max())
        } else {
            (ParamAxis::V, self.e.y_min(), self.e.y_max())
        };
        let mut lines = Vec::new();
        for step in n.knot_line_steps(way, lo, hi).ok_or(at)? {
            pay(ask)?;
            lines.extend(step.map(|l| l.at));
        }
        Ok(lines)
    }
}

/// A point of a chain: its uv on the net side and on the field side, and its place.
#[derive(Clone, Copy, Debug)]
pub(super) struct Seat {
    pub(super) uv: Point2,
    pub(super) q: Point2,
    pub(super) p: Point3,
}

/// A line of constant parameter a vertex is held on: the field side's (`true`) or the net
/// side's, the axis, and the value.
type Hold = (bool, usize, f64);

/// A vertex of the branch: its seat, and the derivatives by arc length.
#[derive(Clone, Copy, Debug)]
struct Vertex {
    at: Seat,
    t: Vec3,
    vn: Vec2,
    vf: Vec2,
}

/// A point of the net side where `D` over it has a saddle: the two branches' directions there
/// in uv, and how far from it the zero set may pass.
#[derive(Clone, Copy, Debug)]
pub(super) struct Saddle {
    pub(super) at: Seat,
    /// The two directions, in the net side's uv.
    ways: [Vec2; 2],
    /// Half the width of the neck, where `D` at the saddle is not 0.
    pub(super) neck: f64,
}

/// A saddle of `D` over the net side, found by Newton on its gradient (evaluated, not enclosed).
#[derive(Clone, Copy, Debug)]
pub(super) struct Fold {
    pub(super) uv: Point2,
    pub(super) p: Point3,
    /// The two branches' directions there, in uv.
    ways: [Vec2; 2],
    /// Half the width of the neck between the two branches: 0 where they meet.
    pub(super) neck: f64,
    /// `D` there.
    pub(super) g: f64,
}

impl Fold {
    /// The saddle by `from`; `None` where Newton finds none in the extent.
    pub(super) fn by(
        d: &Difference,
        [ox, oy, oz]: [f64; 3],
        net: Side<'_>,
        from: Point2,
    ) -> Option<Self> {
        let e = net.e;
        let jet = |uv: Point2| {
            let j = net.s.jet::<2>(uv, [Approach::Above; 2]);
            let first = [j.get(1, 0)?, j.get(0, 1)?];
            let second = [j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?];
            Some((net.s.point(uv), first, second))
        };
        let hold = |uv: Point2| {
            Point2::new(
                uv.x.clamp(e.x_min(), e.x_max()),
                uv.y.clamp(e.y_min(), e.y_max()),
            )
        };
        Self::on(d, [ox, oy, oz], jet, hold, from)
    }

    /// [`Self::by`] on any surface: `jet` its point, first and second partials (`uu`, `uv`,
    /// `vv`), and `hold` a place put back in its extent.
    pub(super) fn on(
        d: &Difference,
        [ox, oy, oz]: [f64; 3],
        jet: impl Fn(Point2) -> Option<(Point3, [Vec3; 2], [Vec3; 3])>,
        hold: impl Fn(Point2) -> Point2,
        from: Point2,
    ) -> Option<Self> {
        let mut uv = from;
        let mut form = None;
        for _ in 0..STEPS {
            let (p, [u, v], [uu, vw, vv]) = jet(uv)?;
            let y = [p.x - ox, p.y - oy, p.z - oz];
            let (g, dg) = d.at(y);
            let h = |a: Vec3, b: Vec3| d.second(y, a, b);
            let (a, b, c) = (
                h(u, u) + dg.dot(uu),
                h(u, v) + dg.dot(vw),
                h(v, v) + dg.dot(vv),
            );
            form = Some((g, p, [a, b, c], [u, v]));
            let step = solve([a, b, -dg.dot(u)], [b, c, -dg.dot(v)])?;
            let next = hold(uv + step);
            let moved = (u * (next.x - uv.x) + v * (next.y - uv.y)).length();
            uv = next;
            if moved <= 4.0 * f64::EPSILON * p.max_dimension().max(1.0) {
                break;
            }
        }
        let (g, p, [a, b, c], [u, v]) = form?;
        let disc = b * b - a * c;
        if !(disc > 0.0 && disc.is_finite()) {
            return None;
        }
        // The null directions of `a x^2 + 2 b x y + c y^2`.
        let r = b + disc.sqrt().copysign(b);
        let ways = [Vec2::new(-r, a), Vec2::new(c, -r)];
        let size = |w: Vec2| (u * w.x + v * w.y).length();
        let ways = ways.map(|w| w * (1.0 / size(w)));
        // The two branches are a hyperbola's about the saddle, its vertices on the bisector of
        // the ways along which `D` runs from `g` to 0: at `sqrt(2 |g| / k)` from it, `k` the
        // curvature of `D` along that bisector.
        let bend =
            |w: Vec2| (a * w.x * w.x + 2.0 * b * w.x * w.y + c * w.y * w.y) / (size(w) * size(w));
        let [w0, w1] = ways;
        let k = (-g.signum() * bend(w0 + w1)).max(-g.signum() * bend(w0 - w1));
        let neck = if g == 0.0 {
            0.0
        } else {
            (2.0 * g.abs() / k).sqrt()
        };
        neck.is_finite().then_some(Self {
            uv,
            p,
            ways,
            neck,
            g,
        })
    }

    /// How far `uv` lies from the saddle along `net`, in space, by its partials at the saddle; a
    /// place across a seam is far. Infinite where it has none.
    pub(super) fn off(&self, net: &Surface, uv: Point2) -> f64 {
        let j = net.jet::<1>(self.uv, [Approach::Above; 2]);
        let (Some(u), Some(v)) = (j.get(1, 0), j.get(0, 1)) else {
            return f64::INFINITY;
        };
        let d = uv - self.uv;
        (u * d.x + v * d.y).length()
    }

    /// The four ways the two branches leave the saddle along `net`, in space, each with whether
    /// it is still in the extent at the distance `out`; `None` where one is by the extent's edge
    /// there, nearer than the branches are known.
    pub(super) fn leaving(
        &self,
        net: &Surface,
        e: &Extent2d,
        out: f64,
    ) -> Option<[(Vec3, bool); 4]> {
        let j = net.jet::<1>(self.uv, [Approach::Above; 2]);
        let (u, v) = (j.get(1, 0)?, j.get(0, 1)?);
        // Where a branch crosses the ball: within its neck's own offset there of the way.
        let open = (self.neck * self.neck / out).max(EDGE * out);
        let one = |w: Vec2| -> Option<(Vec3, bool)> {
            let at = self.uv + w * out;
            // How far inside each edge the way ends, in space.
            let room = [
                (at.x - e.x_min()) * u.length(),
                (e.x_max() - at.x) * u.length(),
                (at.y - e.y_min()) * v.length(),
                (e.y_max() - at.y) * v.length(),
            ]
            .into_iter()
            .fold(f64::INFINITY, f64::min);
            (room.abs() > open).then_some((u * w.x + v * w.y, room > 0.0))
        };
        let [a, b] = self.ways;
        Some([one(a)?, one(a * -1.0)?, one(b)?, one(b * -1.0)?])
    }
}

/// How one end of an arc is written.
#[derive(Clone, Copy, Debug)]
pub(super) enum Tip {
    /// On an edge of either extent, or a point of a loop.
    Free,
    /// At a seam's node, solved once for the arcs on its two sides ([`Writer::seam`]).
    Seam(Seat),
    /// At a node.
    Saddle(Saddle),
}

fn comp(p: Point2, axis: usize) -> f64 {
    if axis == 0 { p.x } else { p.y }
}

fn set(p: &mut Point2, axis: usize, x: f64) {
    if axis == 0 {
        p.x = x;
    } else {
        p.y = x;
    }
}

/// `x a + y b = c` for the two rows `[a, b, c]`.
fn solve([a, b, c]: [f64; 3], [d, e, f]: [f64; 3]) -> Option<Vec2> {
    let det = a * e - b * d;
    let v = Vec2::new((c * e - b * f) / det, (a * f - c * d) / det);
    (v.x.is_finite() && v.y.is_finite()).then_some(v)
}

/// The combination of `u` and `v` nearest `t`: along the longer alone where the other is
/// lost beside it (a pole's row).
fn onto(u: Vec3, v: Vec3, t: Vec3) -> Vec2 {
    let (uu, uv, vv) = (u.dot(u), u.dot(v), v.dot(v));
    if uu * vv - uv * uv > 1e-24 * uu.max(vv) * uu.max(vv) {
        solve([uu, uv, u.dot(t)], [uv, vv, v.dot(t)]).unwrap_or(Vec2::new(0.0, 0.0))
    } else if uu > vv {
        Vec2::new(u.dot(t) / uu, 0.0)
    } else {
        Vec2::new(0.0, v.dot(t) / vv)
    }
}

fn cubic2(b: &[Point2; 4], s: f64) -> Point2 {
    let r = 1.0 - s;
    let w = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
    let mut p = Point2::new(0.0, 0.0);
    for (b, w) in b.iter().zip(w) {
        p += Vec2::new(b.x * w, b.y * w);
    }
    p
}

fn cubic3(b: &[Point3; 4], s: f64) -> Point3 {
    let r = 1.0 - s;
    let w = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
    let mut p = Vec3::ZERO;
    for (b, w) in b.iter().zip(w) {
        p += Vec3::new(b.x * w, b.y * w, b.z * w);
    }
    Point3::new(p.x, p.y, p.z)
}

/// The two halves of a cubic.
fn halves(c: &[Point3; 4]) -> ([Point3; 4], [Point3; 4]) {
    let mid = |a: Point3, b: Point3| a + (b - a) * 0.5;
    let [a, b, c, d] = *c;
    let (ab, bc, cd) = (mid(a, b), mid(b, c), mid(c, d));
    let (abc, bcd) = (mid(ab, bc), mid(bc, cd));
    let m = mid(abc, bcd);
    ([a, ab, abc, m], [m, bcd, cd, d])
}

/// Why a branch was not written.
pub(super) enum Lost {
    /// The place that will not solve, or whose span will not meet the bar.
    At(Point3),
    /// The caller's limits.
    Limit(SsiError),
}

impl From<Point3> for Lost {
    fn from(p: Point3) -> Self {
        Self::At(p)
    }
}

/// The caller's limits.
pub(super) type Ask<'b> = (&'b mut Budget, &'b Stop);

/// Charges one unit of work and polls the stop.
fn pay((budget, stop): &mut Ask<'_>) -> Result<(), Lost> {
    budget.charge(1).map_err(|e| Lost::Limit(e.into()))?;
    stop.check().map_err(|e| Lost::Limit(e.into()))
}

/// One written span: its control points and its bounds.
struct Span {
    len: f64,
    c: [Point3; 4],
    n: [Point2; 4],
    f: [Point2; 4],
    /// The curve's distance from the intersection, and each pcurve's from the curve.
    err: [f64; 3],
}

/// The writer of one pair's branches: the net side (the first torus), the field side, and `D`
/// about `origin`.
pub(super) struct Writer<'a> {
    pub(super) d: &'a Difference,
    pub(super) origin: [f64; 3],
    pub(super) net: Side<'a>,
    pub(super) field: Side<'a>,
    /// The bar each branch's bounds must meet, and the coincidence.
    pub(super) bar: f64,
    pub(super) tol: f64,
    /// Whether the net side is the second operand.
    pub(super) second: bool,
    /// How far `D`'s own place may lie from `origin`, and the net side from its torus.
    pub(super) slack: f64,
    /// Whether the spans' bounds are read by samples.
    pub(super) sampled: bool,
}

impl Writer<'_> {
    fn local(&self, p: Point3) -> [f64; 3] {
        let [x, y, z] = self.origin;
        [p.x - x, p.y - y, p.z - z]
    }

    /// `D` and its partials over the net side at `uv`, with the point and its partials.
    fn slope(&self, uv: Point2) -> Option<(f64, Vec2, Point3, [Vec3; 2])> {
        let (p, u, v) = self.net.first(uv)?;
        let (g, dg) = self.d.at(self.local(p));
        Some((g, Vec2::new(dg.dot(u), dg.dot(v)), p, [u, v]))
    }

    /// The length of `D`'s gradient along the net side, in space.
    fn steep(g: Vec2, [u, v]: [Vec3; 2]) -> f64 {
        // The gradient is the combination of the partials whose dot products with them are `g`.
        let (uu, uv, vv) = (u.dot(u), u.dot(v), v.dot(v));
        solve([uu, uv, g.x], [uv, vv, g.y]).map_or(0.0, |w| (u * w.x + v * w.y).length())
    }

    /// The point of the zero set by `from`: Newton on `D` over the net side, along its gradient
    /// in space, or along the line it is held on.
    fn seat(&self, from: Seat, hold: Option<Hold>) -> Option<Seat> {
        let e = self.net.e;
        let (mut uv, mut q) = (from.uv, from.q);
        if let Some((false, axis, at)) = hold {
            set(&mut uv, axis, at);
        }
        let mut last = f64::INFINITY;
        for _ in 0..STEPS {
            let (g, dg, p, [u, v]) = self.slope(uv)?;
            let step = match hold {
                None => {
                    let (uu, w, vv) = (u.dot(u), u.dot(v), v.dot(v));
                    let n = solve([uu, w, dg.x], [w, vv, dg.y])?;
                    let s = n.x * dg.x + n.y * dg.y;
                    n * (-g / s)
                }
                Some((false, 0, _)) => Vec2::new(0.0, -g / dg.y),
                Some((false, _, _)) => Vec2::new(-g / dg.x, 0.0),
                Some((true, axis, at)) => {
                    q = self.field.foot(p, q)?;
                    let (r, a, b) = self.field.first(q)?;
                    let along = if axis == 0 { a } else { b };
                    let along = along * (1.0 / along.dot(along));
                    // A point past the extent's edge has its foot held on the edge: what is left
                    // of it along the surface is how far past it stands. 0 at a foot inside.
                    let here = comp(q, axis) + along.dot(p - r);
                    solve([dg.x, dg.y, -g], [along.dot(u), along.dot(v), at - here])?
                }
            };
            let next = Point2::new(
                (uv.x + step.x).clamp(e.x_min(), e.x_max()),
                (uv.y + step.y).clamp(e.y_min(), e.y_max()),
            );
            let moved = (u * (next.x - uv.x) + v * (next.y - uv.y)).length();
            if !moved.is_finite() {
                return None;
            }
            // The steps shrink until they are the rounding of `D` over its slope.
            if moved >= last && moved <= SHARE * SHARE * self.bar {
                break;
            }
            last = moved;
            uv = next;
            if moved <= 4.0 * f64::EPSILON * p.max_dimension().max(1.0) {
                break;
            }
        }
        if last > SHARE * SHARE * self.bar {
            return None;
        }
        let p = self.net.s.point(uv);
        let mut q = self.field.foot(p, q)?;
        if let Some((true, axis, at)) = hold {
            set(&mut q, axis, at);
        }
        Some(Seat { uv, q, p })
    }

    /// The vertex at `at`, its tangent on the side of `along`.
    fn vertex(&self, at: Seat, along: Vec3) -> Option<Vertex> {
        let (_, g, _, [u, v]) = self.slope(at.uv)?;
        self.facing(at, Vec2::new(-g.y, g.x), [u, v], along)
    }

    /// The vertex at `at` running along `way` in the net side's uv, on the side of `along`.
    fn facing(&self, at: Seat, way: Vec2, [u, v]: [Vec3; 2], along: Vec3) -> Option<Vertex> {
        let t = u * way.x + v * way.y;
        let n = t.length();
        let n = if t.dot(along) < 0.0 { -n } else { n };
        let r = 1.0 / n;
        if !r.is_finite() {
            return None;
        }
        let t = t * r;
        let (_, a, b) = self.field.first(at.q)?;
        Some(Vertex {
            at,
            t,
            vn: way * r,
            vf: onto(a, b, t),
        })
    }

    /// The saddle of `D` over the net side by `from` ([`Fold::by`]), within `reach` of it, with
    /// its foot on the field side.
    pub(super) fn saddle(&self, from: &Seat, reach: f64) -> Option<Saddle> {
        let f = Fold::by(self.d, self.origin, self.net, from.uv)?;
        if (f.p - from.p).length() > reach {
            return None;
        }
        Some(Saddle {
            at: Seat {
                uv: f.uv,
                q: self.field.foot(f.p, from.q)?,
                p: f.p,
            },
            ways: f.ways,
            neck: f.neck,
        })
    }

    /// The span between `a` and `b`, read against both surfaces and the zero set; `nodes` the
    /// nodes the arc ends at. `None` where a control point leaves an extent.
    fn span(
        &self,
        a: &Vertex,
        b: &Vertex,
        nodes: &[Option<Saddle>; 2],
        ask: &mut Ask<'_>,
    ) -> Result<Option<Span>, SsiError> {
        let len = super::march::span_length(a.at.p, a.t, b.at.p, b.t);
        let h = len / 3.0;
        let c = [a.at.p, a.at.p + a.t * h, b.at.p - b.t * h, b.at.p];
        let n = [a.at.uv, a.at.uv + a.vn * h, b.at.uv - b.vn * h, b.at.uv];
        let f = [a.at.q, a.at.q + a.vf * h, b.at.q - b.vf * h, b.at.q];
        // A tangent along an extent's edge leaves it by its rounding.
        let held = |b: [Point2; 4], e: &Extent2d| {
            let mut out = b;
            for q in &mut out {
                let r = Point2::new(
                    q.x.clamp(e.x_min(), e.x_max()),
                    q.y.clamp(e.y_min(), e.y_max()),
                );
                if (r - *q).length() > 1e-9 {
                    return None;
                }
                *q = r;
            }
            Some(out)
        };
        let (Some(n), Some(f)) = (held(n, self.net.e), held(f, self.field.e)) else {
            return Ok(None);
        };
        if !self.sampled {
            let err = self.proved(a, b, len, &c, [&n, &f], ask)?;
            return Ok(err.map(|err| Span { len, c, n, f, err }));
        }
        let mut err = [0.0_f64; 3];
        for s in [0.0].into_iter().chain(STATIONS).chain([1.0]) {
            let x = cubic3(&c, s);
            let Some((g, dg, p, uv)) = self.slope(cubic2(&n, s)) else {
                return Ok(None);
            };
            let on = (p - x).length();
            let other = (self.field.s.point(cubic2(&f, s)) - x).length();
            let mut off = on + g.abs() / Self::steep(dg, uv);
            if off.is_nan() {
                off = f64::INFINITY;
            }
            for k in nodes.iter().flatten() {
                off = off.min((x - k.at.p).length() + k.neck);
            }
            err = [err[0].max(off), err[1].max(on), err[2].max(other)];
        }
        Ok(Some(Span { len, c, n, f, err }))
    }

    /// The span's three bounds, proved (module docs); the first infinite for a strip span, `None`
    /// where a halving may prove one.
    fn proved(
        &self,
        a: &Vertex,
        b: &Vertex,
        len: f64,
        c: &[Point3; 4],
        [n, f]: [&[Point2; 4]; 2],
        (budget, stop): &mut Ask<'_>,
    ) -> Result<Option<[f64; 3]>, SsiError> {
        // The velocities of the controls as written.
        let r = 3.0 / len;
        let [n0, n1, n2, n3] = *n;
        let [f0, f1, f2, f3] = *f;
        let ends = [
            ([n0, f0], a.at.p, a.t, [(n1 - n0) * r, (f1 - f0) * r]),
            ([n3, f3], b.at.p, b.t, [(n3 - n2) * r, (f3 - f2) * r]),
        ];
        let mut m = super::march::reader(
            [self.net.s, self.field.s],
            [self.net.e, self.field.e],
            self.tol,
            budget,
            stop,
        )?;
        let Some([on, other]) = super::march::span_residuals(&mut m, ends, &[*n, *f]) else {
            return Ok(None);
        };
        let to = self
            .to_zero(c, on)
            .or_else(|| self.open(a, b).then_some(f64::INFINITY));
        Ok(to.map(|to| [to, on, other]))
    }

    /// A proved bound of the distance from every point of the cubic `c`, which lies within `on`
    /// of the net side, to the one point of the two tori's intersection on the plane across it
    /// there; `None` where it is not proved.
    fn to_zero(&self, c: &[Point3; 4], on: f64) -> Option<f64> {
        // The evaluated controls of a piece are within a few roundings of their places.
        let size = c.iter().fold(1.0_f64, |m, p| m.max(p.max_dimension()));
        let off = up(16.0 * f64::EPSILON * size + self.slack);
        let near = up(on + off);
        let mut worst = 0.0_f64;
        let mut todo = vec![*c];
        let mut left = PIECES;
        while let Some(piece) = todo.pop() {
            left = left.checked_sub(1)?;
            if let Some(d) = self.piece_to_zero(&piece, near, off) {
                worst = worst.max(d);
                continue;
            }
            let (x, y) = halves(&piece);
            todo.push(y);
            todo.push(x);
        }
        Some(worst)
    }

    /// Whether the two tori's own distances from the faces leave the crossing by `a` and `b`
    /// open to more than a small part of the bar ([`OPEN`]): the surfaces run too shallow there
    /// for a place of the crossing to be proved, however short the span. It only chooses
    /// between halving and a strip span ([`Certificate::walls`]); it proves nothing.
    fn open(&self, a: &Vertex, b: &Vertex) -> bool {
        let reads = |v: &Vertex| {
            let (_, dg, p, uv) = self.slope(v.at.uv)?;
            let y = self.local(p).map(Ivl::from);
            let own = self.d.margins(y, 0.0, 0.0).0 + dg.length() * self.slack;
            Some(own / Self::steep(dg, uv))
        };
        [a, b]
            .iter()
            .all(|v| reads(v).is_none_or(|d| d.is_nan() || d > OPEN * self.bar))
    }

    /// [`Self::to_zero`] of one piece, by `D` over its slope; `None` where the slope is not
    /// proved over the piece's box grown by the distance it gives, or the distance passes the
    /// growth or the bar.
    fn piece_to_zero(&self, c: &[Point3; 4], near: f64, off: f64) -> Option<f64> {
        // The widest growth first: beside a node the slope falls with the distance to it, and
        // only a narrower box keeps its sign.
        GROWTHS
            .iter()
            .find_map(|g| self.piece_within(c, near, off, 2.0 * self.bar * g))
    }

    /// [`Self::piece_to_zero`] with the box grown by `wide`.
    fn piece_within(&self, c: &[Point3; 4], near: f64, off: f64, wide: f64) -> Option<f64> {
        let y = c.map(|p| self.local(p));
        let over = |i: usize| {
            y.iter().filter_map(|p| p.get(i)).fold(
                Ivl::new(f64::INFINITY, f64::NEG_INFINITY),
                |h, &x| {
                    Ivl::new(
                        h.lo.min((x - wide).next_down()),
                        h.hi.max((x + wide).next_up()),
                    )
                },
            )
        };
        let bx = [over(0), over(1), over(2)];
        let [c0, c1, c2, c3] = *c;
        // The curve's directions are the hull's of its controls' steps.
        let steps = [c1 - c0, c2 - c1, c3 - c2];
        let whole = (c3 - c0).length();
        let dir = |g: fn(&Vec3) -> f64| {
            steps
                .iter()
                .map(g)
                .fold(Ivl::new(f64::INFINITY, f64::NEG_INFINITY), |h, x| {
                    let x = x * 3.0 / whole;
                    let r = 3.0 * off / whole + 4.0 * f64::EPSILON * x.abs();
                    Ivl::new(h.lo.min(x - r), h.hi.max(x + r))
                })
        };
        let t = Vec3::new(dir(|v| v.x), dir(|v| v.y), dir(|v| v.z));
        let [rate, steep, sine] = self.d.across(bx, t)?;
        let near = up(near / sine);
        let along = self.d.along(&y, off)?;
        // `D` at the net side's point by the curve, and what the two sides' own distances from
        // their tori can add to it.
        let own = self.d.margins(bx, 0.0, 0.0).0;
        let left = up(up(along + up(steep * near)) + own);
        let d = up(near + up(left / rate));
        (d <= self.bar.min(wide)).then_some(d)
    }

    /// The hold of an arc's end at `v`: the extent edge it lies on, the net side's first.
    fn edge(&self, v: &Seat) -> Option<Hold> {
        for (field, e, at) in [(false, self.net.e, v.uv), (true, self.field.e, v.q)] {
            for axis in 0..2 {
                let (lo, hi) = if axis == 0 {
                    (e.x_min(), e.x_max())
                } else {
                    (e.y_min(), e.y_max())
                };
                let x = comp(at, axis);
                if x == lo || x == hi {
                    return Some((field, axis, x));
                }
            }
        }
        None
    }

    /// The point of the zero set on the seam the arc's end `v` lies on, where `known` is the
    /// same point as the arc on the seam's other side ends at it: then those bits, with this
    /// side's own edge.
    pub(super) fn seam(&self, v: &Seat, known: Option<Seat>) -> Option<Seat> {
        let hold = self.edge(v)?;
        let Some(k) = known else {
            let s = self.seat(*v, Some(hold))?;
            return ((s.p - v.p).length() <= 64.0 * self.tol).then_some(s);
        };
        let mut s = k;
        for (own, at, e) in [(v.uv, &mut s.uv, self.net.e), (v.q, &mut s.q, self.field.e)] {
            for (axis, wide) in [(0, e.x_max() - e.x_min()), (1, e.y_max() - e.y_min())] {
                if (comp(own, axis) - comp(*at, axis)).abs() > 0.5 * wide {
                    set(at, axis, comp(own, axis));
                }
            }
        }
        Some(s)
    }

    /// The branch through the polyline `pts` of one arc, whose vertices lie within `near` of it,
    /// with its two ends; `closed` where the last is the first. `Err` of the place that will not
    /// solve or meet the bar.
    pub(super) fn branch(
        &self,
        pts: &[Seat],
        near: f64,
        tips: [Tip; 2],
        ends: Ends,
        closed: bool,
        ask: &mut Ask<'_>,
    ) -> Result<Branch, Lost> {
        let first = pts.first().map_or(Point3::ORIGIN, |v| v.p);
        let count = pts.len();
        if count < 2 {
            return Err(first.into());
        }
        let nodes = tips.map(|t| match t {
            Tip::Saddle(s) => Some(s),
            Tip::Free | Tip::Seam(_) => None,
        });
        // The chain's points beside a node tell nothing the node does not.
        let clear = |v: &Seat| {
            nodes
                .iter()
                .flatten()
                .all(|k| (v.p - k.at.p).length() > 8.0 * self.tol)
        };
        // They are left out: a span whose middle vertex is one of them is halved at its own middle
        // instead, and the vertices counted as before or after that place would not be, so the
        // branch would run back to them.
        let pts: Vec<Seat> = (pts.iter().enumerate())
            .filter(|(i, v)| *i == 0 || i + 1 == count || clear(v))
            .map(|(_, v)| *v)
            .collect();
        let last = pts.len() - 1;
        let inner = |i: usize| i > 0 && i < last;
        // The way the chain runs at `i`.
        let along = |i: usize| -> Vec3 {
            let (lo, hi) = if closed && (i == 0 || i == last) {
                (last - 1, 1)
            } else {
                (i.saturating_sub(1), (i + 1).min(last))
            };
            match (pts.get(lo), pts.get(hi)) {
                (Some(a), Some(b)) => b.p - a.p,
                _ => Vec3::ZERO,
            }
        };
        let end = |i: usize, tip: Tip| -> Result<Vertex, Point3> {
            let v = pts.get(i).ok_or(first)?;
            match tip {
                Tip::Free => {
                    let hold = if closed { None } else { self.edge(v) };
                    let s = self.seat(*v, hold).ok_or(v.p)?;
                    if (s.p - v.p).length() > near + 8.0 * self.tol {
                        return Err(v.p);
                    }
                    self.vertex(s, along(i)).ok_or(v.p)
                }
                Tip::Seam(s) => self.vertex(s, along(i)).ok_or(v.p),
                Tip::Saddle(k) => {
                    // The way of the two nearest the chain's own, read clear of the node.
                    let far = if i == 0 {
                        pts.iter().find(|v| clear(v))
                    } else {
                        pts.iter().rev().find(|v| clear(v))
                    };
                    let far = far.or_else(|| pts.get(last - i)).ok_or(v.p)?;
                    let to = if i == 0 {
                        far.p - k.at.p
                    } else {
                        k.at.p - far.p
                    };
                    let (_, a, b) = self.net.first(k.at.uv).ok_or(v.p)?;
                    let lean = |w: Vec2| {
                        let t = a * w.x + b * w.y;
                        t.dot(to).abs() / t.length()
                    };
                    let [w0, w1] = k.ways;
                    let w = if lean(w0) >= lean(w1) { w0 } else { w1 };
                    self.facing(k.at, w, [a, b], to).ok_or(v.p)
                }
            }
        };
        let [t0, t1] = tips;
        let a = end(0, t0)?;
        let z = if closed { a } else { end(last, t1)? };
        // The crossings of the interior knot lines, in order.
        let mut stops = vec![(0, a)];
        let mut lines: Vec<(bool, usize, Vec<f64>)> = Vec::new();
        for (f, s) in [(false, self.net), (true, self.field)] {
            for axis in 0..2 {
                lines.push((f, axis, s.lines(axis, first, ask)?));
            }
        }
        for (i, w) in pts.windows(2).enumerate() {
            let [p, r] = w else { continue };
            if !(clear(p) || i == 0 || clear(r) || i + 1 == last) {
                continue;
            }
            let mut here: Vec<(f64, Vertex)> = Vec::new();
            for (f, axis, at) in &lines {
                let of = |v: &Seat| comp(if *f { v.q } else { v.uv }, *axis);
                let (x, y) = (of(p), of(r));
                // The lines the chord runs over, the end it comes to counted with it.
                let upto = |t: f64| at.partition_point(|l| *l <= t);
                for &at in at.get(upto(x.min(y))..upto(x.max(y))).unwrap_or_default() {
                    pay(ask)?;
                    let s = (at - x) / (y - x);
                    let from = Seat {
                        uv: p.uv + (r.uv - p.uv) * s,
                        q: p.q + (r.q - p.q) * s,
                        p: p.p + (r.p - p.p) * s,
                    };
                    let Some(v) = self.seat(from, Some((*f, *axis, at))) else {
                        continue;
                    };
                    // Beside a node a line meets both branches; the spans there are cut as
                    // finely as they need anyway.
                    if (v.p - from.p).length() > near + 8.0 * self.tol || !clear(&v) {
                        continue;
                    }
                    if let Some(v) = self.vertex(v, r.p - p.p) {
                        here.push((s, v));
                    }
                }
            }
            here.sort_by(|a, b| a.0.total_cmp(&b.0));
            for (_, v) in here {
                // Two lines met at one point are one vertex.
                let beside = |o: &Vertex| (o.at.p - v.at.p).length() <= self.bar * SHARE;
                if stops.last().is_some_and(|(_, o)| beside(o)) || beside(&z) {
                    continue;
                }
                stops.push((i + 1, v));
            }
        }
        stops.push((last, z));
        let aim = SHARE * self.bar;
        let mut spans: Vec<Span> = Vec::new();
        for w in stops.windows(2) {
            let &[(i, a), (j, b)] = w else { continue };
            let mut todo = vec![(i, a, j, b, 0_u32)];
            while let Some((i, a, j, b, depth)) = todo.pop() {
                pay(ask)?;
                let made = self.span(&a, &b, &nodes, ask).map_err(Lost::Limit)?;
                // The chain between runs beside the span: its middle vertex is by it.
                let mid = (i + j) / 2;
                let own = mid > i && mid < j && inner(mid);
                let tracks = !own
                    || pts.get(mid).is_none_or(|v| {
                        made.as_ref().is_some_and(|s| {
                            let d = |x: f64| (cubic3(&s.c, x) - v.p).length();
                            let (mut lo, mut hi) = (0.0, 1.0);
                            for _ in 0..40 {
                                let (x, y) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                                if d(x) < d(y) { hi = y } else { lo = x }
                            }
                            d(0.5 * (lo + hi)) <= near + 2.0 * self.tol
                        })
                    });
                let good = |s: &Span| {
                    let [c, n, f] = s.err;
                    let strip = !self.sampled && c == f64::INFINITY;
                    n <= aim && f <= aim && (strip || c <= aim.max(self.least(&nodes, s)))
                };
                if let Some(s) = made.filter(|s| tracks && good(s)) {
                    spans.push(s);
                    continue;
                }
                if depth >= DEPTH {
                    return Err(a.at.p.into());
                }
                // Halved: at the chain's middle vertex, else at the span's own middle.
                let from = if own { pts.get(mid).copied() } else { None };
                let from = from.filter(clear).unwrap_or_else(|| {
                    let h = super::march::span_length(a.at.p, a.t, b.at.p, b.t) / 3.0;
                    let c = [a.at.p, a.at.p + a.t * h, b.at.p - b.t * h, b.at.p];
                    let n = [a.at.uv, a.at.uv + a.vn * h, b.at.uv - b.vn * h, b.at.uv];
                    let f = [a.at.q, a.at.q + a.vf * h, b.at.q - b.vf * h, b.at.q];
                    Seat {
                        uv: cubic2(&n, 0.5),
                        q: cubic2(&f, 0.5),
                        p: cubic3(&c, 0.5),
                    }
                });
                let m = self.seat(from, None).ok_or(from.p)?;
                let m = self.vertex(m, b.at.p - a.at.p).ok_or(from.p)?;
                if (m.at.p - a.at.p).length() == 0.0 || (m.at.p - b.at.p).length() == 0.0 {
                    return Err(m.at.p.into());
                }
                todo.push((mid.max(i), m, j, b, depth + 1));
                todo.push((i, a, mid.max(i), m, depth + 1));
            }
        }
        self.written(&spans, ends).ok_or(Lost::At(first))
    }

    /// The least bound a span can be held to: the bar for one that ends at a node, where the
    /// node's own neck and ball count.
    fn least(&self, nodes: &[Option<Saddle>; 2], s: &Span) -> f64 {
        let [first, .., last] = s.c;
        let met = nodes.iter().flatten().any(|k| {
            [first, last]
                .iter()
                .any(|p| (*p - k.at.p).length() <= self.bar)
        });
        if met { 0.98 * self.bar } else { 0.0 }
    }

    /// The branch of `spans`: one knot vector for the curve and both pcurves, a double knot
    /// between two spans, whose derivatives there are one.
    fn written(&self, spans: &[Span], ends: Ends) -> Option<Branch> {
        let mut knots = vec![0.0; 4];
        let (mut c, mut n, mut f) = (Vec::new(), Vec::new(), Vec::new());
        let (mut at, mut err) = (0.0_f64, [0.0_f64; 3]);
        let mut walls = Vec::new();
        let count = spans.len();
        for (k, s) in spans.iter().enumerate() {
            let ([c0, c1, c2, c3], [n0, n1, n2, n3], [f0, f1, f2, f3]) = (s.c, s.n, s.f);
            if k == 0 {
                c.push(c0.to_array());
                n.push(n0.to_array());
                f.push(f0.to_array());
            }
            c.extend([c1.to_array(), c2.to_array()]);
            n.extend([n1.to_array(), n2.to_array()]);
            f.extend([f1.to_array(), f2.to_array()]);
            let next = at + s.len;
            if next <= at {
                return None;
            }
            at = next;
            if k + 1 == count {
                c.push(c3.to_array());
                n.push(n3.to_array());
                f.push(f3.to_array());
                knots.extend([at; 4]);
            } else {
                knots.extend([at; 2]);
            }
            let [to, on, other] = s.err;
            let to = if to == f64::INFINITY {
                let within = on.max(other);
                walls.push(([c0, c3], within));
                within
            } else {
                to
            };
            for (e, x) in err.iter_mut().zip([to, on, other]) {
                *e = e.max(x);
            }
        }
        let kv = KnotVector::new(3, knots).ok()?;
        let curve = NurbsCurve::new(kv.clone(), c, None).ok()?;
        let n = NurbsCurve::new(kv.clone(), n, None).ok()?;
        let f = NurbsCurve::new(kv, f, None).ok()?;
        let [to, on, other] = err.map(Length::from_mm);
        let (pcurves, on_surface) = if self.second {
            ([f, n], [other, on])
        } else {
            ([n, f], [on, other])
        };
        Some(Branch {
            curve: Arc::new(curve),
            pcurves: pcurves.map(|c| Curve2::Nurbs(Arc::new(c))),
            ends,
            certificate: Certificate {
                curve: if walls.is_empty() {
                    CurveBound::ToIntersection(to)
                } else {
                    CurveBound::ToSurfaces(to.max(on).max(other))
                },
                on_surface: on_surface.map(OnSurface::Within),
                away: None,
                definitions: None,
                walls: (!walls.is_empty()).then(|| walls.into()),
                read: None,
                displaced: false,
                at_cut: false,
                stretch: None,
            },
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_num::frame::Frame;
    use scx_surface::{SpindlePart, TorusPart};

    use super::*;

    /// The knots of every copy a box meets are paid for as they are read, one that is no line of the
    /// box too, and the caller's limit or stop is the answer where it is met among them.
    #[test]
    fn the_knots_of_many_copies_are_paid_for() {
        let mm = Length::from_mm;
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let p = SpindlePart::new(&f, mm(91.0 / 6.0), mm(109.0 / 6.0), TorusPart::Lemon).unwrap();
        let s = Surface::Nurbs(Arc::new(p.to_nurbs().unwrap()));
        let d = p.over();
        let turns = |n: f64| {
            let (u, v) = (d.x_min(), d.x_length());
            Extent2d::from_bounds(u, d.y_min(), u + n * v, d.y_max()).unwrap()
        };
        let read = |n: f64, most: u64, stop: &Stop| {
            let mut budget = Budget::new(most);
            let e = turns(n);
            let side = Side { s: &s, e: &e };
            let lines = side.lines(0, Point3::ORIGIN, &mut (&mut budget, stop));
            (lines, budget.used())
        };
        let go = Stop::new();
        let (own, _) = read(1.0, 1 << 20, &go);
        let own = own.ok().unwrap().len();
        let (all, used) = read(1000.0, 1 << 20, &go);
        let all = all.ok().unwrap();
        // Each copy's own lines, and the 999 places one copy meets the next.
        assert_eq!(all.len(), 1000 * own + 999);
        assert!(all.is_sorted() && used > all.len() as u64, "{used}");
        let (cut, _) = read(1000.0, 100, &go);
        assert!(matches!(cut, Err(Lost::Limit(SsiError::Budget(_)))));
        go.set();
        let (stopped, _) = read(1000.0, 1 << 20, &go);
        assert!(matches!(stopped, Err(Lost::Limit(SsiError::Stopped))));
    }
}
