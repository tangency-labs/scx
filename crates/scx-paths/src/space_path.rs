// Written for solidcorex. Apache-2.0.
//! Free-form path segments: [`SpaceBezier`] (a rational Bezier span in space), [`PathSeg`] (a
//! line, an arc or a span) and the drawn 3D spline ([`catmull_rom`]) (research 88 PT41; the
//! pin's `app/point_path.rs::SpaceBezier` and `PathSeg`, and `solidcraft_geom::catmull_rom`).
//!
//! - **Catmull-Rom.** Between fit points `P1` and `P2` the curve is the cubic of the
//!   Barry-Goldman pyramid over `P0..P3` around them, at the centripetal knots
//!   `t(i+1) = t(i) + |P(i+1) - P(i)|^(1/2)` (Barry and Goldman, SIGGRAPH 1988; Yuksel, Schaefer
//!   and Keyser, CAD 43(7), 2011). Its derivative at `P1` depends on `P1`, its two neighbours and
//!   the two knot intervals, so the spans either side of a fit point leave it with one
//!   derivative: C1, one cubic Bezier per span ([`catmull_rom::beziers`]). An open spline mirrors
//!   its end points; one of more than three points whose last point is its first (within 1e-9)
//!   is closed and wraps its neighbours.
//! - **Lengths** are the pin's: 16 pieces of the span, an 8-point Gauss-Legendre rule on each.
//!   That is a quadrature, not a bound; the numbers are queries (a length, a point at a length),
//!   recorded on no entity, so nothing is owed.
//!
//! | pin | here |
//! |---|---|
//! | `SpaceBezier` and its methods | [`SpaceBezier`] (whole) |
//! | `PathSeg::{Line, Arc, Bezier}` and `start, end, tangents, length, along, reversed, mapped` | [`PathSeg`] (whole) |
//! | `PathSeg::Curve { plane, seg }`, `of_sketch`, `space_bezier` | [`PathSeg::of_segment`]: a sketch line, arc, cubic, hyperbola arc or Bezier carried onto its plane; an ellipse arc takes its edge's curve. [`PathSeg::of_sketch`] the same of a loose [`Seg2`], whose conic is a span whatever its weight |
//! | `PathSpan::flat` | [`SpaceBezier::flat`] |
//! | `runs_square_to` | [`runs_square_to`] |
//! | `catmull_rom::{is_closed, spans, samples, beziers}` | [`catmull_rom`] (whole) |

use core::f64::consts::TAU;

use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3, sqrt};
use scx_planar::Segment;
use scx_profile::{Bezier, Seg2};
use scx_surface::frames::radial_from_axis;

/// The highest degree of a [`SpaceBezier`] (the record's).
pub const MAX_BEZIER_DEGREE: usize = 9;
/// Most control points of a [`SpaceBezier`].
pub const MAX_BEZIER_CTRL: usize = MAX_BEZIER_DEGREE + 1;
/// Pieces a span's length is integrated over (8-point Gauss-Legendre on each).
const LENGTH_PIECES: usize = 16;

use scx_num::consts::GAUSS_LEGENDRE_8 as GAUSS_8;

/// A span's arc-length table ([`SpaceBezier::arc_table`]): the length before each of its
/// [`LENGTH_PIECES`] equal pieces of parameter, and the whole length last.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ArcTable([f64; LENGTH_PIECES + 1]);

impl ArcTable {
    /// The span's whole length.
    #[must_use]
    pub fn whole(&self) -> f64 {
        let [.., last] = self.0;
        last
    }
}

/// A homogeneous point `(x w, y w, z w, w)`.
pub(crate) type H = [f64; 4];

fn h_zip(a: H, b: H, f: impl Fn(f64, f64) -> f64) -> H {
    let mut out = [0.0; 4];
    for ((o, x), y) in out.iter_mut().zip(a).zip(b) {
        *o = f(x, y);
    }
    out
}

fn h_lerp(a: H, b: H, t: f64) -> H {
    h_zip(a, b, |x, y| x * (1.0 - t) + y * t)
}

/// The point at `x` of the Bezier over homogeneous `c` (de Casteljau, in place: no
/// allocation, the same sums as level by level). At most [`MAX_BEZIER_CTRL`] points are read.
// perf: a path's length reads this some fifty times a point found on it: the degrees paths
// mostly have are read in arrays of their own size (PF6801), with the same sums.
fn h_point(c: &[H], x: f64) -> H {
    match *c {
        [] => [0.0; 4],
        [a] => a,
        [a, b] => casteljau([a, b], x),
        [a, b, c] => casteljau([a, b, c], x),
        [a, b, c, d] => casteljau([a, b, c, d], x),
        _ => {
            let mut work = [[0.0; 4]; MAX_BEZIER_CTRL];
            let n = c.len().min(MAX_BEZIER_CTRL);
            if let (Some(dst), Some(src)) = (work.get_mut(..n), c.get(..n)) {
                dst.copy_from_slice(src);
            }
            levels(&mut work, n, x);
            let [first, ..] = work;
            first
        }
    }
}

/// [`h_point`] over `N` points.
fn casteljau<const N: usize>(mut work: [H; N], x: f64) -> H {
    levels(&mut work, N, x);
    work.first().copied().unwrap_or([0.0; 4])
}

/// De Casteljau's levels at `x` on the first `n` points of `work`, the last level's point
/// left first.
#[inline]
fn levels(work: &mut [H], n: usize, x: f64) {
    for len in (1..n).rev() {
        for i in 0..len {
            if let (Some(&a), Some(&b)) = (work.get(i), work.get(i + 1))
                && let Some(o) = work.get_mut(i)
            {
                *o = h_lerp(a, b, x);
            }
        }
    }
}

/// The hodograph of the Bezier over homogeneous `c` (its derivative's control points,
/// `(c[i + 1] - c[i]) * degree`) and their count, without allocation.
fn h_hodograph(c: &[H]) -> ([H; MAX_BEZIER_CTRL], usize) {
    let mut out = [[0.0; 4]; MAX_BEZIER_CTRL];
    let n = c.len().saturating_sub(1) as f64;
    let mut k = 0;
    for (o, w) in out.iter_mut().zip(c.windows(2)) {
        if let [a, b] = w {
            *o = h_zip(*b, *a, |y, x| (y - x) * n);
            k += 1;
        }
    }
    (out, k)
}

fn xyz(h: H) -> Vec3 {
    Vec3::new(h[0], h[1], h[2])
}

/// A rational Bezier span in space: degree 1 to [`MAX_BEZIER_DEGREE`], homogeneous control
/// points `(x w, y w, z w, w)` with positive weights, on 0 to 1. A drawn 3D spline's spans are
/// cubics of weight one; an edge's NURBS curve and an ellipse are spans of their degree, exactly.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpaceBezier {
    n: u8,
    p: [H; MAX_BEZIER_CTRL],
}

/// The derivative of a [`SpaceBezier`], its hodograph made once.
struct Velocity<'a> {
    /// The span's control points.
    c: &'a [H],
    hodograph: [H; MAX_BEZIER_CTRL],
    /// How many points the hodograph has.
    k: usize,
}

impl Velocity<'_> {
    /// The derivative at `x`: the quotient rule on the homogeneous curve and its hodograph.
    fn at(&self, x: f64) -> Option<Vec3> {
        let hodograph = self.hodograph.get(..self.k).unwrap_or(&[]);
        let (h, d) = (h_point(self.c, x), h_point(hodograph, x));
        (h[3].abs() > f64::MIN_POSITIVE)
            .then(|| (xyz(d) * h[3] - xyz(h) * d[3]) * (1.0 / (h[3] * h[3])))
            .filter(|v| v.is_finite())
    }

    fn speed(&self, x: f64) -> Option<f64> {
        self.at(x).map(Vec3::length)
    }

    /// The length from `a` to `b` (8-point Gauss-Legendre).
    fn length_between(&self, a: f64, b: f64) -> Option<f64> {
        let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
        GAUSS_8.iter().try_fold(0.0, |sum, (x, w)| {
            Some(sum + w * half * self.speed(mid + half * x)?)
        })
    }
}

impl SpaceBezier {
    /// The span over `ctrl`: 2 to [`MAX_BEZIER_CTRL`] finite homogeneous points, positive weights.
    #[must_use]
    pub fn new(ctrl: &[H]) -> Option<Self> {
        let n = u8::try_from(ctrl.len().checked_sub(1)?).ok()?;
        if !(1..=MAX_BEZIER_DEGREE as u8).contains(&n)
            || ctrl
                .iter()
                .any(|q| !q.iter().all(|x| x.is_finite()) || !q.get(3).is_some_and(|w| *w > 0.0))
        {
            return None;
        }
        let mut p = [[0.0; 4]; MAX_BEZIER_CTRL];
        p.get_mut(..ctrl.len())?.copy_from_slice(ctrl);
        Some(Self { n, p })
    }

    /// The span over points with weights: `(point, weight)` pairs.
    #[must_use]
    pub fn weighted(ctrl: &[(Point3, f64)]) -> Option<Self> {
        let h: Vec<H> = ctrl
            .iter()
            .map(|(p, w)| [p.x * w, p.y * w, p.z * w, *w])
            .collect();
        Self::new(&h)
    }

    /// The cubic over `p` (weights one).
    #[must_use]
    pub fn cubic(p: [Point3; 4]) -> Option<Self> {
        Self::weighted(&p.map(|q| (q, 1.0)))
    }

    /// The degree.
    #[must_use]
    pub const fn degree(&self) -> usize {
        self.n as usize
    }

    /// The homogeneous control points.
    #[must_use]
    pub fn ctrl(&self) -> &[H] {
        self.p.get(..=self.degree()).unwrap_or(&[])
    }

    /// The point at `x` (0 to 1).
    #[must_use]
    pub fn point(&self, x: f64) -> Option<Point3> {
        let h = h_point(self.ctrl(), x);
        (h[3] > 0.0).then(|| (xyz(h) * (1.0 / h[3])).to_point())
    }

    /// Where it starts.
    #[must_use]
    pub fn start(&self) -> Point3 {
        self.point(0.0).unwrap_or(Point3::ORIGIN)
    }

    /// Where it ends.
    #[must_use]
    pub fn end(&self) -> Point3 {
        self.point(1.0).unwrap_or(Point3::ORIGIN)
    }

    /// The derivative at `x`: the quotient rule on the homogeneous curve and its hodograph.
    #[must_use]
    pub fn derivative(&self, x: f64) -> Option<Vec3> {
        self.velocity().at(x)
    }

    /// Its derivative, to be read at many places.
    fn velocity(&self) -> Velocity<'_> {
        let c = self.ctrl();
        let (hodograph, k) = h_hodograph(c);
        Velocity { c, hodograph, k }
    }

    /// The curvature vector at `x` (the unit tangent's rate of turn per unit of length,
    /// pointing to the centre of curvature): the quotient rule taken twice on the homogeneous
    /// curve and its first two hodographs. `None` where the span has no direction.
    #[must_use]
    pub fn curvature(&self, x: f64) -> Option<Vec3> {
        let c = self.ctrl();
        let (d1, k1) = h_hodograph(c);
        let d1 = d1.get(..k1).unwrap_or(&[]);
        let (d2, k2) = h_hodograph(d1);
        let d2 = d2.get(..k2).unwrap_or(&[]);
        let (h, h1) = (h_point(c, x), h_point(d1, x));
        let h2 = if d2.is_empty() {
            [0.0; 4]
        } else {
            h_point(d2, x)
        };
        let w = h[3];
        if w.abs() <= f64::MIN_POSITIVE {
            return None;
        }
        // P = A / w, P' = (A' - P w') / w, P'' = (A'' - 2 P' w' - P w'') / w
        let p = xyz(h) * (1.0 / w);
        let p1 = (xyz(h1) - p * h1[3]) * (1.0 / w);
        let p2 = (xyz(h2) - p1 * (2.0 * h1[3]) - p * h2[3]) * (1.0 / w);
        let speed2 = p1.dot(p1);
        let t = p1.normalized()?.as_vec();
        let k = (p2 - t * p2.dot(t)) * (1.0 / speed2);
        k.is_finite().then_some(k)
    }

    /// The curvature vector at `x` with its rounding.
    ///
    /// With `n` the degree and `u = gamma(3 n + 8)`: de Casteljau averages (three operations a
    /// level), so a homogeneous coordinate and its two derivatives, whose control points are at
    /// most `2 n` and `4 n^2` times the span's, are off by `u` times those; in length by under
    /// twice that. `m` is that size over the weight, the weight's own part taken at the point.
    /// Then `P`, `P' = (A' - P w') / w` and `P'' = (A'' - 2 P' w' - P w'') / w` are off by `e0`,
    /// `e1`, `e2` below (each product's change, doubled for the quotients' own rounding), the unit
    /// tangent by `2 e1 / |P'|`, and `k = (P'' - t (t . P'')) / |P'|^2` by the three changes;
    /// `e1 <= |P'| / 8` (past it nothing is told) keeps the second order within the last half.
    fn bend(&self, x: f64) -> Option<Bend> {
        let c = self.ctrl();
        let k = self.curvature(x)?;
        let (d1, k1) = h_hodograph(c);
        let d1 = d1.get(..k1).unwrap_or(&[]);
        let (d2, k2) = h_hodograph(d1);
        let d2 = d2.get(..k2).unwrap_or(&[]);
        let (h, h1) = (h_point(c, x), h_point(d1, x));
        let h2 = if d2.is_empty() {
            [0.0; 4]
        } else {
            h_point(d2, x)
        };
        let w = h[3];
        let (w1, w2) = (h1[3] / w, h2[3] / w);
        let p = xyz(h) * (1.0 / w);
        let p1 = xyz(h1) * (1.0 / w) - p * w1;
        let p2 = xyz(h2) * (1.0 / w) - p1 * (2.0 * w1) - p * w2;
        let n = c.len().saturating_sub(1);
        let u = 4.0 * gamma(3 * n + 8);
        let n = n as f64;
        let most = |f: fn(H) -> f64| c.iter().map(|&q| f(q)).fold(0.0, f64::max) / w.abs();
        let heavy = most(|q| q[3].abs());
        let m = most(|q| xyz(q).length()) + p.length() * heavy;
        let e0 = u * m;
        let e1 = u * 2.0 * n * m + w1.abs() * e0;
        let e2 = u * 4.0 * n * n * m
            + 2.0 * w1.abs() * e1
            + 2.0 * p1.length() * u * 2.0 * n * heavy
            + w2.abs() * e0;
        let speed = p1.length();
        let along_off = 2.0 * e1 / speed + gamma(4);
        let off = 1.5
            * ((e2 + 2.0 * p2.length() * along_off) / (speed * speed)
                + 2.0 * k.length() * e1 / speed);
        (e1 <= 0.125 * speed && off.is_finite()).then_some(Bend { k, off, along_off })
    }

    /// The span the other way round.
    #[must_use]
    pub fn reversed(&self) -> Self {
        let mut r = *self;
        if let Some(c) = r.p.get_mut(..=self.degree()) {
            c.reverse();
        }
        r
    }

    /// The span carried by the affine map `f` of points (weights kept: an affine image of a
    /// rational Bezier is the Bezier of the images of its control points).
    #[must_use]
    pub fn mapped(&self, f: impl Fn(Point3) -> Point3) -> Option<Self> {
        let ctrl: Vec<H> = self
            .ctrl()
            .iter()
            .map(|q| {
                let p = (xyz(*q) * (1.0 / q[3])).to_point();
                let m = f(p);
                [m.x * q[3], m.y * q[3], m.z * q[3], q[3]]
            })
            .collect();
        Self::new(&ctrl)
    }

    /// The length before each of the pieces, and the whole length last: the table
    /// [`SpaceBezier::length_to_in`] and [`SpaceBezier::param_along_in`] read, made once by a
    /// caller that reads many points of one span.
    #[must_use]
    pub fn arc_table(&self) -> Option<ArcTable> {
        let velocity = self.velocity();
        let mut out = [0.0; LENGTH_PIECES + 1];
        for i in 0..LENGTH_PIECES {
            let (a, b) = (
                i as f64 / LENGTH_PIECES as f64,
                (i + 1) as f64 / LENGTH_PIECES as f64,
            );
            let before = *out.get(i)?;
            *out.get_mut(i + 1)? = before + velocity.length_between(a, b)?;
        }
        out.last()
            .is_some_and(|t| t.is_finite())
            .then_some(ArcTable(out))
    }

    /// Its length (`None` for a span that does not evaluate).
    #[must_use]
    pub fn length(&self) -> Option<f64> {
        Some(self.arc_table()?.whole())
    }

    /// The point `f` (0 to 1) of the way along the span by length, and the unit direction there.
    #[must_use]
    pub fn along(&self, f: f64) -> Option<(Point3, Vec3)> {
        self.along_in(&self.arc_table()?, f)
    }

    /// [`SpaceBezier::along`] by the span's own `table` ([`SpaceBezier::arc_table`]).
    #[must_use]
    pub fn along_in(&self, table: &ArcTable, f: f64) -> Option<(Point3, Vec3)> {
        let x = self.param_along_in(table, f)?;
        Some((self.point(x)?, self.derivative(x)?.normalized()?.as_vec()))
    }

    /// The length from the start to the parameter `x` (0 to 1), by the same arc-length
    /// quadrature as [`SpaceBezier::length`] and [`SpaceBezier::param_along`] (its inverse).
    #[must_use]
    pub fn length_to(&self, x: f64) -> Option<f64> {
        self.length_to_in(&self.arc_table()?, x)
    }

    /// [`SpaceBezier::length_to`] by the span's own `table` ([`SpaceBezier::arc_table`]).
    #[must_use]
    pub fn length_to_in(&self, table: &ArcTable, x: f64) -> Option<f64> {
        let x = x.clamp(0.0, 1.0);
        let k = ((x * LENGTH_PIECES as f64).floor() as usize).min(LENGTH_PIECES - 1);
        let a = k as f64 / LENGTH_PIECES as f64;
        Some(table.0.get(k)? + self.velocity().length_between(a, x)?)
    }

    /// The parameter of the point `f` (0 to 1) of the way along the span by length (its
    /// arc-length quadrature, [`SpaceBezier::along`]'s).
    #[must_use]
    pub fn param_along(&self, f: f64) -> Option<f64> {
        self.param_along_in(&self.arc_table()?, f)
    }

    /// [`SpaceBezier::param_along`] by the span's own `table` ([`SpaceBezier::arc_table`]):
    /// the root of the length less the share wanted on the piece of the table holding it, by
    /// Newton's method (the length's derivative is the speed) kept inside the root's bracket,
    /// halving it where a step would leave it, to the last bit.
    #[must_use]
    pub fn param_along_in(&self, table: &ArcTable, f: f64) -> Option<f64> {
        let table = &table.0;
        let want = table.last()? * f.clamp(0.0, 1.0);
        let k = table
            .partition_point(|l| *l <= want)
            .saturating_sub(1)
            .min(LENGTH_PIECES - 1);
        let (a, before) = (k as f64 / LENGTH_PIECES as f64, *table.get(k)?);
        let (mut lo, mut hi) = (a, (k + 1) as f64 / LENGTH_PIECES as f64);
        let after = *table.get(k + 1)?;
        let share = if after > before {
            ((want - before) / (after - before)).clamp(0.0, 1.0)
        } else {
            0.5
        };
        let mut x = lo + (hi - lo) * share;
        let velocity = self.velocity();
        // perf: Newton converges in about five steps where halving took sixty (PF4917); the
        // cap keeps the halving's own count of steps
        for _ in 0..60 {
            let gap = before + velocity.length_between(a, x)? - want;
            if gap < 0.0 {
                lo = x;
            } else {
                hi = x;
            }
            let speed = velocity.speed(x)?;
            let step = x - gap / speed;
            let next = if speed > 0.0 && step > lo && step < hi {
                step
            } else {
                0.5 * (lo + hi)
            };
            if (next - x).abs() <= f64::EPSILON * x.abs() || hi - lo <= f64::EPSILON * hi {
                return Some(next);
            }
            x = next;
        }
        Some(x)
    }

    /// The span's piece between the parameters `a` and `b` (`0 <= a < b <= 1`), as a span of
    /// its own over `[0, 1]` (homogeneous de Casteljau, weights kept positive).
    #[must_use]
    pub fn between(&self, a: f64, b: f64) -> Option<Self> {
        if !(0.0 <= a && a < b && b <= 1.0) {
            return None;
        }
        let c = self.ctrl();
        // the part before `b`, then its part after `a / b`
        let (head, _) = split_at(c, b);
        let (_, tail) = split_at(&head, a / b);
        Self::new(&tail)
    }

    /// The span as the sketch curve that is the same curve, and the plane it is drawn on, where
    /// the span lies in one plane: its controls within 1e-9 mm (the pin's figure) of the plane,
    /// and its weights ones a sketch segment holds (all alike, or a conic's three). `None` for a
    /// span that leaves every plane, or a straight one, which lies in many (the widest triangle
    /// of its controls no wider than 1e-6 of the square of its size, the pin's figure).
    ///
    /// The other way from [`PathSeg::of_sketch`]. A conic's end weights are scaled to one, which
    /// keeps the curve and only moves its parameter.
    #[must_use]
    pub fn flat(&self) -> Option<(Frame, Seg2)> {
        let points: Vec<Point3> = self
            .ctrl()
            .iter()
            .map(|q| (xyz(*q) * (1.0 / q[3])).to_point())
            .collect();
        let a = *points.first()?;
        // The widest triangle the controls make with the first, its normal the plane's.
        let (along, normal) = points
            .iter()
            .flat_map(|p| points.iter().map(move |q| (*p - a, (*p - a).cross(*q - a))))
            .max_by(|(_, m), (_, n)| m.length_squared().total_cmp(&n.length_squared()))?;
        let size = points.iter().map(|p| p.distance(a)).fold(0.0, f64::max);
        if normal.length() <= 1e-6 * size * size {
            return None;
        }
        let plane = Frame::new(a, normal, along)?;
        let local: Vec<Point3> = points.iter().map(|p| plane.to_local(*p)).collect();
        if local.iter().any(|p| p.z.abs() > 1e-9) {
            return None;
        }
        let flat: Vec<Point2> = local.iter().map(|p| Point2::new(p.x, p.y)).collect();
        let weights: Vec<f64> = self.ctrl().iter().map(|q| q[3]).collect();
        let first = weights.first()?;
        let alike = weights.iter().all(|w| (w - first).abs() <= 1e-15 * first);
        let seg = match (flat.as_slice(), weights.as_slice()) {
            ([a, apex, b], [w0, w1, w2]) => Seg2::Conic {
                a: *a,
                apex: *apex,
                b: *b,
                w: w1 / sqrt(w0 * w2),
            },
            ([p0, p1, p2, p3], _) if alike => Seg2::Cubic {
                p0: *p0,
                p1: *p1,
                p2: *p2,
                p3: *p3,
            },
            (controls, _) if alike => Seg2::Bezier(Bezier::new(controls).ok()?),
            _ => return None,
        };
        Some((plane, seg))
    }

    /// Points along the span, without its start, evenly in its parameter: a count aimed at
    /// chords within `tol` of it (the homogeneous second differences over the smallest weight,
    /// floored at 1e-12), at most [`MAX_SPAN_CHORDS`] chords. A heuristic, not a bound: a chord
    /// may miss `tol` (a span with unequal weights, a common weight far from one, coordinates
    /// whose second differences round away, or one past the chord cap).
    #[must_use]
    pub fn polyline(&self, tol: f64) -> Vec<Point3> {
        let k = self.chords(tol);
        (1..=k)
            .filter_map(|i| self.point(i as f64 / k as f64))
            .collect()
    }

    /// The chords [`SpaceBezier::polyline`] takes at `tol` (its heuristic count).
    fn chords(&self, tol: f64) -> usize {
        let c = self.ctrl();
        let n = self.degree() as f64;
        let wmin = c
            .iter()
            .map(|q| q[3])
            .fold(f64::INFINITY, f64::min)
            .max(1e-12);
        let bend = c
            .windows(3)
            .filter_map(|w| match w {
                [a, b, c] => {
                    Some(xyz(h_zip(h_zip(*a, *c, |x, z| x + z), *b, |s, y| s - 2.0 * y)).length())
                }
                _ => None,
            })
            .fold(0.0, f64::max)
            * n
            * (n - 1.0).max(1.0)
            / wmin;
        ((bend / (8.0 * tol.max(1e-9))).sqrt().ceil() as usize).clamp(1, MAX_SPAN_CHORDS)
    }
}

/// The most chords [`SpaceBezier::polyline`] gives a span.
pub const MAX_SPAN_CHORDS: usize = 512;

/// The homogeneous control points `c` split at `x`: the part before and the part after
/// (de Casteljau).
pub(crate) fn split_at(c: &[H], x: f64) -> (Vec<H>, Vec<H>) {
    let mut w = c.to_vec();
    let n = w.len();
    let (mut before, mut after) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for k in 0..n {
        if let Some(&q) = w.first() {
            before.push(q);
        }
        if let Some(&q) = w.last() {
            after.push(q);
        }
        let next: Vec<H> = w
            .windows(2)
            .filter_map(|p| match p {
                [a, b] => Some(h_lerp(*a, *b, x)),
                _ => None,
            })
            .collect();
        if k + 1 < n {
            w = next;
        }
    }
    after.reverse();
    (before, after)
}

/// A 3D path segment: a line, an arc about an axis, a helix, or a free-form span.
#[allow(clippy::large_enum_variant)] // a plain `Copy` value, as the pin's; boxing would cost a copy a span
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PathSeg {
    /// A straight line.
    Line {
        /// Start.
        a: Point3,
        /// End.
        b: Point3,
    },
    /// An arc around `centre`, turning `angle` about `axis` (right hand) from `a`.
    Arc {
        /// Start.
        a: Point3,
        /// The circle's centre.
        centre: Point3,
        /// The axis (not necessarily unit).
        axis: Vec3,
        /// The turn, signed. An arc that turns by 0 runs no way: it has no direction
        /// ([`PathSeg::tangents`], [`PathSeg::along`]).
        angle: f64,
    },
    /// A helix: as an arc, turning `angle` about `axis` (right hand) from `a`, rising `rise`
    /// along the unit axis per radian turned (the sign of `angle` with it: the rise is
    /// `rise * angle` in all). Its frames are closed forms (`scx_make::Piece::Helix`).
    Helix {
        /// Start.
        a: Point3,
        /// A point of the axis.
        centre: Point3,
        /// The axis (not necessarily unit).
        axis: Vec3,
        /// The turn, signed; 0 as for an arc.
        angle: f64,
        /// The rise along the unit axis per radian turned.
        rise: f64,
    },
    /// A rational Bezier span of a drawn spline or of an edge's curve.
    Bezier(SpaceBezier),
}

/// `v` turned `angle` about the unit `k` through `centre`.
fn rotate_about(v: Point3, centre: Point3, k: Vec3, angle: f64) -> Point3 {
    let x = v - centre;
    let (s, c) = fmath::sin_cos(angle);
    centre + (x * c + k.cross(x) * s + k * (k.dot(x) * (1.0 - c)))
}

/// The most chords [`PathSeg::points_after_start`] gives an arc or a helix.
pub const MAX_TURN_CHORDS: usize = 4096;
/// The least turn (radians) of a chord of [`PathSeg::points_after_start`] along an arc or a
/// helix.
pub const MIN_CHORD_TURN: f64 = 1e-3;

/// The chord turn whose sag on the radius `r` is `tol`, `2 acos(1 - tol / r)` (a helix's chord
/// leaves it by the sag of its turn on the radius, its rise linear in the turn), at least
/// [`MIN_CHORD_TURN`].
fn chord_turn(r: f64, tol: f64) -> f64 {
    (2.0 * fmath::acos((1.0 - tol / r.max(1e-12)).clamp(-1.0, 1.0))).max(MIN_CHORD_TURN)
}

/// The chords of an arc or a helix of radius `r` turning `angle` within `tol`, 1 to
/// [`MAX_TURN_CHORDS`].
fn turn_chords(r: f64, angle: f64, tol: f64) -> usize {
    ((angle.abs() / chord_turn(r, tol)).ceil() as usize).clamp(1, MAX_TURN_CHORDS)
}

/// A helix as it is evaluated: its start's radial vector (from the axis, square to it) and foot on
/// the axis.
///
/// Both are read from the axis as it is given ([`radial_from_axis`]), so the point it is given by
/// may lie anywhere on it: a point 1e12 out costs no digits.
struct Winding {
    k: Vec3,
    foot: Point3,
    r0: Vec3,
    rise: f64,
}

impl Winding {
    /// The helix from `a` about `axis` through `centre`, rising `rise` a radian; `None` where the
    /// axis has no direction.
    fn of(a: Point3, centre: Point3, axis: Vec3, rise: f64) -> Option<Self> {
        let k = axis.normalized()?.as_vec();
        let r0 = radial_from_axis(centre, axis, a);
        Some(Self {
            k,
            foot: a - r0,
            r0,
            rise,
        })
    }

    /// The radial vector turned `phi` from the start.
    fn radial(&self, phi: f64) -> Vec3 {
        let (s, c) = fmath::sin_cos(phi);
        // r0 is square to k: Rodrigues' turn without its axial term
        self.r0 * c + self.k.cross(self.r0) * s
    }

    /// The point turned `phi` from the start and risen `rise * phi`.
    fn point(&self, phi: f64) -> Point3 {
        self.foot + self.radial(phi) + self.k * (self.rise * phi)
    }
}

/// The way a turn of `angle` runs round its axis, 1 or -1; `None` for a turn of 0, which runs
/// neither way (`signum` alone gives a zero the sign it is written with).
fn way_round(angle: f64) -> Option<f64> {
    (angle != 0.0).then(|| angle.signum())
}

/// A helix's unit direction of travel where its radial vector is `radial`: the turn's
/// derivative `k x radial + k rise`, against it where the turn is negative.
fn helix_tangent(k: Vec3, radial: Vec3, rise: f64, angle: f64) -> Option<Vec3> {
    Some(
        ((k.cross(radial) + k * rise) * way_round(angle)?)
            .normalized()?
            .as_vec(),
    )
}

/// How a path bends at a point: its curvature vector, and how far rounding may put that and the
/// unit tangent there off (PF6801).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Bend {
    pub(crate) k: Vec3,
    pub(crate) off: f64,
    pub(crate) along_off: f64,
}

impl Bend {
    /// A curvature `k` read from a radius `r` between two points `world` from the origin: the
    /// radius is off by a few roundings of `world + r`, so by `share = gamma(64) (1 + world / r)` of
    /// itself, and both `v / v^2` and `r / (r^2 + c^2)` by no more than that share of themselves,
    /// as is the unit tangent, square to it or rising off it.
    fn of_radius(k: Vec3, r: f64, world: f64) -> Option<Self> {
        let share = gamma(64) * (1.0 + world / r);
        let off = share * k.length();
        (k.is_finite() && off.is_finite()).then_some(Self {
            k,
            off,
            along_off: share,
        })
    }
}

impl PathSeg {
    /// Where the segment starts.
    #[must_use]
    pub fn start(&self) -> Point3 {
        match *self {
            Self::Line { a, .. } | Self::Arc { a, .. } | Self::Helix { a, .. } => a,
            Self::Bezier(b) => b.start(),
        }
    }

    /// Where the segment ends.
    #[must_use]
    pub fn end(&self) -> Point3 {
        match *self {
            Self::Line { b, .. } => b,
            Self::Arc {
                a,
                centre,
                axis,
                angle,
            } => axis
                .normalized()
                .map_or(a, |k| rotate_about(a, centre, k.as_vec(), angle)),
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => Winding::of(a, centre, axis, rise).map_or(a, |w| w.point(angle)),
            Self::Bezier(b) => b.end(),
        }
    }

    /// Unit directions of the path where the segment starts and ends. `None` for a segment that
    /// has none: a line between equal points, an arc or a helix that turns by 0.
    #[must_use]
    pub fn tangents(&self) -> Option<(Vec3, Vec3)> {
        match *self {
            Self::Line { a, b } => {
                let t = (b - a).normalized()?.as_vec();
                Some((t, t))
            }
            Self::Arc {
                a,
                centre,
                axis,
                angle,
            } => {
                let k = axis.normalized()?.as_vec();
                let end = rotate_about(a, centre, k, angle);
                // a negative angle runs the other way round the axis
                let way = way_round(angle)?;
                Some((
                    (k.cross(a - centre) * way).normalized()?.as_vec(),
                    (k.cross(end - centre) * way).normalized()?.as_vec(),
                ))
            }
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => {
                let w = Winding::of(a, centre, axis, rise)?;
                Some((
                    helix_tangent(w.k, w.r0, rise, angle)?,
                    helix_tangent(w.k, w.radial(angle), rise, angle)?,
                ))
            }
            Self::Bezier(b) => Some((
                b.derivative(0.0)?.normalized()?.as_vec(),
                b.derivative(1.0)?.normalized()?.as_vec(),
            )),
        }
    }

    /// The path's curvature vectors where the segment starts and ends (the tangent's rate of
    /// turn per unit of length, toward the centre of curvature): none along a line, the
    /// arc's in closed form, a span's [`SpaceBezier::curvature`].
    #[must_use]
    pub fn curvatures(&self) -> Option<(Vec3, Vec3)> {
        match *self {
            Self::Line { .. } => Some((Vec3::ZERO, Vec3::ZERO)),
            Self::Arc { a, centre, .. } => {
                let to = |p: Point3| {
                    let v = centre - p;
                    v * (1.0 / v.dot(v))
                };
                let k = (to(a), to(self.end()));
                (k.0.is_finite() && k.1.is_finite()).then_some(k)
            }
            // A helix of radius r rising c per radian bends by r / (r^2 + c^2), toward its
            // axis, square to it.
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => {
                let w = Winding::of(a, centre, axis, rise)?;
                let to = |phi: f64| {
                    let r = w.radial(phi);
                    r * (-1.0 / (r.dot(r) + rise * rise))
                };
                let k = (to(0.0), to(angle));
                (k.0.is_finite() && k.1.is_finite()).then_some(k)
            }
            Self::Bezier(b) => Some((b.curvature(0.0)?, b.curvature(1.0)?)),
        }
    }

    /// How the segment bends at a fraction `f` of the way along by arc length, as
    /// [`along_in`](Self::along_in) reads the point (`table` a span's own).
    pub(crate) fn bend_in(&self, table: Option<&ArcTable>, f: f64) -> Option<Bend> {
        match *self {
            Self::Bezier(b) => match table {
                Some(table) => b.bend(b.param_along_in(table, f)?),
                None => b.bend(b.param_along(f)?),
            },
            Self::Line { .. } => Bend::of_radius(Vec3::ZERO, 1.0, 0.0),
            Self::Arc { centre, .. } => {
                let v = centre - self.along(f)?.0;
                let k = v * (1.0 / v.dot(v));
                Bend::of_radius(k, v.length(), centre.to_vec().length())
            }
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => {
                let w = Winding::of(a, centre, axis, rise)?;
                let r = w.radial(angle * f.clamp(0.0, 1.0));
                let k = r * (-1.0 / (r.dot(r) + rise * rise));
                // read from the foot: of the centre's own distance only the square of a rounding
                // is left ([`radial_from_axis`])
                let world = w.foot.to_vec().length() + f64::EPSILON * (a - centre).length();
                Bend::of_radius(k, r.length(), world)
            }
        }
    }

    /// [`bend_in`](Self::bend_in) at the segment's two ends, exactly there.
    pub(crate) fn bends(&self) -> Option<[Bend; 2]> {
        match *self {
            Self::Bezier(b) => Some([b.bend(0.0)?, b.bend(1.0)?]),
            Self::Line { .. } | Self::Arc { .. } | Self::Helix { .. } => {
                Some([self.bend_in(None, 0.0)?, self.bend_in(None, 1.0)?])
            }
        }
    }

    /// The segment's length: a line's and an arc's in closed form, a span's by its arc-length
    /// quadrature ([`SpaceBezier::length`]). `None` for a segment that does not evaluate.
    #[must_use]
    pub fn length(&self) -> Option<f64> {
        let l = match *self {
            Self::Line { a, b } => a.distance(b),
            Self::Arc {
                a, centre, angle, ..
            } => a.distance(centre) * angle.abs(),
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => {
                let w = Winding::of(a, centre, axis, rise)?;
                angle.abs() * fmath::hypot(w.r0.length(), rise)
            }
            Self::Bezier(b) => b.length()?,
        };
        l.is_finite().then_some(l)
    }

    /// The point a fraction `f` (0 to 1) of the way along the segment by length, and the unit
    /// direction of travel there. `None` for a segment that does not evaluate or has no direction.
    #[must_use]
    pub fn along(&self, f: f64) -> Option<(Point3, Vec3)> {
        let f = f.clamp(0.0, 1.0);
        match *self {
            Self::Line { a, b } => Some((a.lerp(b, f), (b - a).normalized()?.as_vec())),
            Self::Arc {
                a,
                centre,
                axis,
                angle,
            } => {
                let k = axis.normalized()?.as_vec();
                let p = rotate_about(a, centre, k, angle * f);
                Some((
                    p,
                    (k.cross(p - centre) * way_round(angle)?)
                        .normalized()?
                        .as_vec(),
                ))
            }
            // a helix runs at one speed: the fraction of its length is that of its turn
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => {
                let w = Winding::of(a, centre, axis, rise)?;
                let phi = angle * f;
                Some((
                    w.point(phi),
                    helix_tangent(w.k, w.radial(phi), rise, angle)?,
                ))
            }
            Self::Bezier(b) => b.along(f),
        }
    }

    /// The span's arc-length table ([`SpaceBezier::arc_table`]) for a span, `None` for a line
    /// or an arc (whose points by length are in closed form): what [`PathSeg::along_in`]
    /// reads.
    #[must_use]
    pub fn arc_table(&self) -> Option<ArcTable> {
        match self {
            Self::Bezier(b) => b.arc_table(),
            Self::Line { .. } | Self::Arc { .. } | Self::Helix { .. } => None,
        }
    }

    /// [`PathSeg::along`], a span read by its `table` where one is given
    /// ([`PathSeg::arc_table`]; the same point, its table made once for many).
    #[must_use]
    pub fn along_in(&self, table: Option<&ArcTable>, f: f64) -> Option<(Point3, Vec3)> {
        match (self, table) {
            (Self::Bezier(b), Some(t)) => b.along_in(t, f),
            _ => self.along(f),
        }
    }

    /// The segment the other way round.
    #[must_use]
    pub fn reversed(&self) -> Self {
        match *self {
            Self::Line { a, b } => Self::Line { a: b, b: a },
            Self::Arc {
                centre,
                axis,
                angle,
                ..
            } => Self::Arc {
                a: self.end(),
                centre,
                axis: axis * -1.0,
                angle,
            },
            // the same screw run back: about the reversed axis, its rise along it the same
            // (a helix keeps its hand either way round)
            Self::Helix {
                centre,
                axis,
                angle,
                rise,
                ..
            } => Self::Helix {
                a: self.end(),
                centre,
                axis: axis * -1.0,
                angle,
                rise,
            },
            Self::Bezier(b) => Self::Bezier(b.reversed()),
        }
    }

    /// The segment carried by the rigid motion `point` of points and `vector` of directions;
    /// `None` where a carried span no longer evaluates.
    #[must_use]
    pub fn mapped(
        &self,
        point: impl Fn(Point3) -> Point3,
        vector: impl Fn(Vec3) -> Vec3,
    ) -> Option<Self> {
        Some(match *self {
            Self::Line { a, b } => Self::Line {
                a: point(a),
                b: point(b),
            },
            Self::Arc {
                a,
                centre,
                axis,
                angle,
            } => Self::Arc {
                a: point(a),
                centre: point(centre),
                axis: vector(axis),
                angle,
            },
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => Self::Helix {
                a: point(a),
                centre: point(centre),
                axis: vector(axis),
                angle,
                rise,
            },
            Self::Bezier(b) => Self::Bezier(b.mapped(point)?),
        })
    }

    /// Points along the segment after its start, its chords aimed at `tol`: a line's end, an
    /// arc's or a helix's points by its turn, a span's [`SpaceBezier::polyline`] (a heuristic
    /// count, which may miss `tol`).
    ///
    /// The limit is explicit: an arc or a helix takes at most [`MAX_TURN_CHORDS`] chords, each
    /// turning at least [`MIN_CHORD_TURN`]; one asking for more (a long coil at a fine `tol`:
    /// 100 turns of radius 5 at 0.01 asks 4967) gets that many evenly, which sag past `tol`, as
    /// do chords of a radius so large that the least turn sags past it.
    /// [`PathSeg::chords_within`] says whether `tol` is known to hold.
    #[must_use]
    pub fn points_after_start(&self, tol: f64) -> Vec<Point3> {
        match *self {
            Self::Line { b, .. } => vec![b],
            Self::Arc {
                a,
                centre,
                axis,
                angle,
            } => {
                let Some(k) = axis.normalized().map(UnitVec3::as_vec) else {
                    return vec![self.end()];
                };
                let r = a.distance(centre).max(1e-12);
                // The turn per chord whose sag is `tol`: 2 acos(1 - tol / r).
                let n = turn_chords(r, angle, tol);
                (1..=n)
                    .map(|i| rotate_about(a, centre, k, angle * i as f64 / n as f64))
                    .collect()
            }
            // A chord of a helix leaves it by the sag of its turn on the radius (the rise is
            // linear in the turn): the arc's step.
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                rise,
            } => {
                let Some(w) = Winding::of(a, centre, axis, rise) else {
                    return vec![self.end()];
                };
                let r = w.r0.length().max(1e-12);
                let n = turn_chords(r, angle, tol);
                (1..=n)
                    .map(|i| w.point(angle * i as f64 / n as f64))
                    .collect()
            }
            Self::Bezier(b) => b.polyline(tol),
        }
    }

    /// Whether [`PathSeg::points_after_start`] at `tol` keeps every chord within `tol`, by the
    /// chords it gives: always for a line; never for a span (unresolved: its chord count is a
    /// heuristic, with no proved bound yet); for an arc or a helix, whether the sag of each
    /// chord's turn on its radius, `2 r sin^2(turn / 4)`, or `2 r` for a chord over a whole
    /// turn or more, is within `tol` (at most [`MAX_TURN_CHORDS`] chords, each turning at least
    /// [`MIN_CHORD_TURN`], may not reach it). Below a whole turn a helix's chord leaves it
    /// furthest at its middle, by that sag, where its rise meets the chord's; from a whole turn
    /// on the diameter is an upper bound.
    #[must_use]
    pub fn chords_within(&self, tol: f64) -> bool {
        let (a, centre, axis, angle, helix) = match *self {
            Self::Line { .. } => return true,
            Self::Bezier(_) => return false,
            Self::Arc {
                a,
                centre,
                axis,
                angle,
            } => (a, centre, axis, angle, false),
            Self::Helix {
                a,
                centre,
                axis,
                angle,
                ..
            } => (a, centre, axis, angle, true),
        };
        if axis.normalized().is_none() {
            return true;
        }
        let r = radial_from_axis(centre, axis, a).length();
        // the radius the chords are counted on, as `points_after_start` counts them
        let counted = if helix {
            r.max(1e-12)
        } else {
            a.distance(centre).max(1e-12)
        };
        let n = turn_chords(counted, angle, tol);
        let turn = angle.abs() / n as f64;
        // a chord over a whole turn or more: the curve reaches across, 2r from it
        let sag = if turn < TAU {
            let q = fmath::sin(0.25 * turn);
            2.0 * r * q * q
        } else {
            2.0 * r
        };
        sag <= tol * (1.0 + 1e-9)
    }

    /// A loose sketch segment of `frame`'s plane as the path segment that is the same curve: a
    /// line, an arc about the plane's normal, or the rational Bezier span of a cubic, conic or
    /// Bezier on the same parameter (an affine image keeps the weights). `None` for a span that
    /// does not evaluate (a control not finite, a conic's weight not above zero) and for an arc of
    /// sweep 0.
    ///
    /// [`PathSeg::of_segment`] is the same of a checked segment, which holds an ellipse's arc by
    /// its axes and so gives no span for it.
    #[must_use]
    pub fn of_sketch(frame: &Frame, s: &Seg2) -> Option<Self> {
        let w = |p: Point2| frame.to_world(Point3::new(p.x, p.y, 0.0));
        let span = |ctrl: &[(Point2, f64)]| {
            let ctrl: Vec<(Point3, f64)> = ctrl.iter().map(|&(p, k)| (w(p), k)).collect();
            SpaceBezier::weighted(&ctrl).map(Self::Bezier)
        };
        match *s {
            Seg2::Line { a, b } => Some(Self::Line { a: w(a), b: w(b) }),
            Seg2::Arc { centre, sweep, .. } => Some(Self::Arc {
                a: w(s.start()?),
                centre: w(centre),
                axis: frame.z().as_vec() * way_round(sweep)?,
                angle: sweep.abs(),
            }),
            Seg2::Cubic { p0, p1, p2, p3 } => span(&[p0, p1, p2, p3].map(|p| (p, 1.0))),
            Seg2::Conic { a, apex, b, w } => span(&[(a, 1.0), (apex, w), (b, 1.0)]),
            Seg2::Bezier(b) => {
                let ctrl: Vec<(Point2, f64)> = b.controls().iter().map(|&p| (p, 1.0)).collect();
                span(&ctrl)
            }
        }
    }

    /// A sketch segment of `frame`'s plane as the path segment that is the same curve: a line, an
    /// arc about the plane's normal, a whole circle as one turn, a cubic, a hyperbola arc or a
    /// Bezier as its Bezier span. `None` for an ellipse (use the edge's curve instead).
    #[must_use]
    pub fn of_segment(frame: &Frame, s: &Segment) -> Option<Self> {
        let w = |p: Point2| frame.origin() + frame.x().as_vec() * p.x + frame.y().as_vec() * p.y;
        let n = frame.z().as_vec();
        Some(match *s {
            Segment::Line { start, end } => Self::Line {
                a: w(start),
                b: w(end),
            },
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (u, v) = (start - centre, end - centre);
                let mut turn = (fmath::atan2(u.x * v.y - u.y * v.x, u.x * v.x + u.y * v.y)
                    * sense.sign())
                .rem_euclid(TAU);
                if turn == 0.0 {
                    turn = TAU;
                }
                Self::Arc {
                    a: w(start),
                    centre: w(centre),
                    axis: n * sense.sign(),
                    angle: turn,
                }
            }
            Segment::Circle { centre, sense, .. } => Self::Arc {
                a: w(s.start()),
                centre: w(centre),
                axis: n * sense.sign(),
                angle: TAU,
            },
            Segment::Cubic { start, c1, c2, end } => {
                Self::Bezier(SpaceBezier::cubic([w(start), w(c1), w(c2), w(end)])?)
            }
            Segment::Conic {
                start,
                apex,
                end,
                weight,
            } => Self::Bezier(SpaceBezier::weighted(&[
                (w(start), 1.0),
                (w(apex), weight),
                (w(end), 1.0),
            ])?),
            Segment::Bezier(b) => {
                let ctrl: Vec<(Point3, f64)> = b.controls().iter().map(|&q| (w(q), 1.0)).collect();
                Self::Bezier(SpaceBezier::weighted(&ctrl)?)
            }
            _ => return None,
        })
    }
}

/// Whether `path` runs square to `normal` all the way, read at `samples + 1` evenly spaced
/// places of every segment ([`PathSeg::along`]): its direction of travel there is within `tol`
/// (the sine of the angle) of square to the normal. `false` for an empty path, or a segment that
/// does not evaluate. A profile on a plane with that normal, carried along such a path with the
/// path's turns, stays in its plane.
///
/// A reading, not a proof: a path that leaves the plane only between two places passes.
#[must_use]
pub fn runs_square_to(path: &[PathSeg], normal: UnitVec3, samples: usize, tol: f64) -> bool {
    let samples = samples.max(1);
    !path.is_empty()
        && path.iter().all(|s| {
            let table = s.arc_table();
            (0..=samples).all(|i| {
                s.along_in(table.as_ref(), i as f64 / samples as f64)
                    .is_some_and(|(_, t)| normal.as_vec().dot(t).abs() < tol)
            })
        })
}

/// The centripetal Catmull-Rom spline through fit points (see the [module](self)).
pub mod catmull_rom {
    use scx_num::vector3d::Point3;
    use scx_num::vector3d::Vec3;

    /// Samples per span of [`samples`].
    pub const SPAN_SAMPLES: usize = 24;

    /// One span: the four points around it and their knots (`p[1]` to `p[2]` is the span).
    struct Span {
        p: [Vec3; 4],
        t: [f64; 4],
    }

    fn v(p: &Point3) -> Vec3 {
        p.to_vec()
    }

    /// Whether the spline through `fit` closes on itself: more than three points whose last is
    /// its first within 1e-9.
    #[must_use]
    pub fn is_closed(fit: &[Point3]) -> bool {
        fit.len() > 3
            && fit
                .first()
                .zip(fit.last())
                .is_some_and(|(a, b)| a.distance(*b) < 1e-9)
    }

    fn spans(fit: &[Point3]) -> Vec<Span> {
        let n = fit.len();
        let (Some(&first), Some(&second), Some(&last), Some(&before_last)) = (
            fit.first(),
            fit.get(1),
            fit.last(),
            fit.get(n.wrapping_sub(2)),
        ) else {
            return Vec::new();
        };
        let (first, second, last, before_last) = (v(&first), v(&second), v(&last), v(&before_last));
        let closed = is_closed(fit);
        let at = |i: isize| -> Vec3 {
            match usize::try_from(i) {
                Ok(i) if i < n => fit.get(i).map_or(last, v),
                Ok(_) if closed => second,
                Err(_) if closed => before_last,
                // Mirrored end tangents.
                Ok(_) => last * 2.0 - before_last,
                Err(_) => first * 2.0 - second,
            }
        };
        let tj = |a: Vec3, b: Vec3| (a - b).length().sqrt().max(1e-9);
        (0..n.saturating_sub(1))
            .map(|k| {
                let k = k as isize;
                let (p0, p1, p2, p3) = (at(k - 1), at(k), at(k + 1), at(k + 2));
                let t1 = tj(p0, p1);
                let t2 = t1 + tj(p1, p2);
                let t3 = t2 + tj(p2, p3);
                Span {
                    p: [p0, p1, p2, p3],
                    t: [0.0, t1, t2, t3],
                }
            })
            .collect()
    }

    /// The polyline of the spline through `fit`: the point itself (one point), the line (two), or
    /// [`SPAN_SAMPLES`] points per span after the first point, the last at the last fit point.
    #[must_use]
    pub fn samples(fit: &[Point3]) -> Vec<Point3> {
        if fit.len() <= 2 {
            return fit.to_vec();
        }
        let mut out: Vec<Point3> = fit.first().copied().into_iter().collect();
        for Span {
            p: [p0, p1, p2, p3],
            t: [t0, t1, t2, t3],
        } in spans(fit)
        {
            for s in 1..=SPAN_SAMPLES {
                let t = t1 + (t2 - t1) * s as f64 / SPAN_SAMPLES as f64;
                let a1 = p0 * ((t1 - t) / (t1 - t0)) + p1 * ((t - t0) / (t1 - t0));
                let a2 = p1 * ((t2 - t) / (t2 - t1)) + p2 * ((t - t1) / (t2 - t1));
                let a3 = p2 * ((t3 - t) / (t3 - t2)) + p3 * ((t - t2) / (t3 - t2));
                let b1 = a1 * ((t2 - t) / (t2 - t0)) + a2 * ((t - t0) / (t2 - t0));
                let b2 = a2 * ((t3 - t) / (t3 - t1)) + a3 * ((t - t1) / (t3 - t1));
                out.push((b1 * ((t2 - t) / (t2 - t1)) + b2 * ((t - t1) / (t2 - t1))).to_point());
            }
        }
        out
    }

    /// The spline through `fit` (three or more points) exactly, as one cubic Bezier per span from
    /// fit point to fit point: `P1`, `P1 + m1 h/3`, `P2 - m2 h/3`, `P2` (`h = t2 - t1`, `m` the
    /// derivatives of the module notes), its parameter `(t - t1) / h`. Empty for fewer than three
    /// points; `None` for a spline that does not come out finite.
    #[must_use]
    pub fn beziers(fit: &[Point3]) -> Option<Vec<[Point3; 4]>> {
        if fit.len() < 3 {
            return Some(Vec::new());
        }
        let out: Vec<[Point3; 4]> = spans(fit)
            .into_iter()
            .map(
                |Span {
                     p: [p0, p1, p2, p3],
                     t: [t0, t1, t2, t3],
                 }| {
                    let h = t2 - t1;
                    let m1 = (p1 - p0) * (1.0 / (t1 - t0)) - (p2 - p0) * (1.0 / (t2 - t0))
                        + (p2 - p1) * (1.0 / h);
                    let m2 = (p2 - p1) * (1.0 / h) - (p3 - p1) * (1.0 / (t3 - t1))
                        + (p3 - p2) * (1.0 / (t3 - t2));
                    [
                        p1.to_point(),
                        (p1 + m1 * (h / 3.0)).to_point(),
                        (p2 - m2 * (h / 3.0)).to_point(),
                        p2.to_point(),
                    ]
                },
            )
            .collect();
        out.iter().flatten().all(|p| p.is_finite()).then_some(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// How far a helix's bend may be off does not grow with the distance of its axis point.
    #[test]
    fn a_far_axis_point_leaves_the_bends_error() {
        let axis = Vec3::new(1.0, 2.0, 3.0);
        let bend = |along: f64| {
            let seg = PathSeg::Helix {
                a: Point3::new(5.0, 0.0, 0.1),
                centre: Point3::ORIGIN + axis * along,
                axis,
                angle: 1.0,
                rise: 1.0,
            };
            seg.bends().unwrap()[1]
        };
        let near = bend(0.0);
        for along in [1e6, -1e12] {
            let far = bend(along);
            assert!((far.k - near.k).length() <= near.off, "{far:?} {near:?}");
            assert!(far.off <= 1.1 * near.off, "{far:?} {near:?}");
            assert!(far.along_off <= 1.1 * near.along_off, "{far:?} {near:?}");
        }
    }

    /// The inversion as it was before PF4917: sixty halvings of the table's piece.
    fn by_halving(b: &SpaceBezier, f: f64) -> f64 {
        let table = b.arc_table().expect("evaluates").0;
        let want = table[LENGTH_PIECES] * f.clamp(0.0, 1.0);
        let k = table
            .partition_point(|l| *l <= want)
            .saturating_sub(1)
            .min(LENGTH_PIECES - 1);
        let (a, before) = (k as f64 / LENGTH_PIECES as f64, table[k]);
        let (mut lo, mut hi) = (a, (k + 1) as f64 / LENGTH_PIECES as f64);
        for _ in 0..60 {
            let x = 0.5 * (lo + hi);
            if before + b.velocity().length_between(a, x).expect("evaluates") < want {
                lo = x;
            } else {
                hi = x;
            }
        }
        0.5 * (lo + hi)
    }

    /// A cubic quarter (or shorter) arc of radius `rho` turning `phi`, as the skin probes
    /// draw a hairpin's U-turn and a ring (`h = 4/3 tan(phi / 4) rho`).
    fn arc_cubic(rho: f64, phi: f64) -> SpaceBezier {
        let h = 4.0 / 3.0 * fmath::tan(phi / 4.0) * rho;
        let p0 = Point3::new(0.0, 0.0, 0.0);
        let centre = Point3::new(0.0, rho, 0.0);
        let p3 = centre + Vec3::new(rho * fmath::sin(phi), -rho * fmath::cos(phi), 0.0);
        let t1 = Vec3::new(fmath::cos(phi), fmath::sin(phi), 0.0);
        SpaceBezier::cubic([p0, p0 + Vec3::X * h, p3 - t1 * h, p3]).expect("a span")
    }

    /// Newton's root (PF4917) is the halving's to within a few units of the last place, on
    /// the hairpins' and rings' cubic arcs, a straight cubic, an unevenly drawn one and a
    /// rational span; and the table made once reads as the one made per call.
    #[test]
    fn the_newton_inversion_lands_where_the_halving_did() {
        let quarter = core::f64::consts::FRAC_PI_2;
        let mut spans = vec![
            arc_cubic(4.0, quarter),
            arc_cubic(1.5, quarter),
            arc_cubic(10.0, quarter),
            arc_cubic(10.0, 350.0_f64.to_radians() / 4.0),
            SpaceBezier::cubic([
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(10.0 / 3.0, 0.0, 0.0),
                Point3::new(20.0 / 3.0, 0.0, 0.0),
                Point3::new(10.0, 0.0, 0.0),
            ])
            .expect("a span"),
            SpaceBezier::cubic([
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.1, 0.0, 0.0),
                Point3::new(5.0, 3.0, 1.0),
                Point3::new(6.0, 3.0, 4.0),
            ])
            .expect("a span"),
        ];
        let w = core::f64::consts::FRAC_1_SQRT_2;
        spans.push(
            SpaceBezier::new(&[[1.0, 0.0, 0.0, 1.0], [w, w, 0.0, w], [0.0, 1.0, 0.0, 1.0]])
                .expect("a rational span"),
        );
        let mut worst = 0.0_f64;
        for b in &spans {
            let table = b.arc_table().expect("evaluates");
            for i in 0..=2000 {
                let f = f64::from(i) / 2000.0;
                let newton = b.param_along_in(&table, f).expect("inverts");
                assert_eq!(b.param_along(f), Some(newton));
                let halved = by_halving(b, f);
                // Parameters run over [0, 1]: count in steps of the domain's ulp at 1 (the
                // halving stops 1e-20 short of 0 at f = 0, where Newton lands on 0), widened
                // where the span is slow: the length is summed to an ulp of the whole, so a
                // root is only pinned to that over the speed there.
                let slow = table.whole()
                    / b.velocity()
                        .speed(halved)
                        .expect("evaluates")
                        .max(f64::MIN_POSITIVE);
                let ulps = (newton - halved).abs() / (f64::EPSILON * slow.max(1.0));
                worst = worst.max(ulps);
                assert!(ulps <= 8.0, "{b:?} at {f}: {newton} vs {halved}");
            }
        }
        assert!(worst <= 8.0, "{worst}");
    }

    /// A point read in an array of its degree's own size is the one read in the largest
    /// degree's, bit for bit.
    #[test]
    fn a_span_of_low_degree_is_read_with_the_same_sums() {
        let ctrl: [H; 4] = [
            [0.1, -0.7, 3.3, 1.0],
            [1.0 / 3.0, 0.9, 1e-3, 0.7],
            [5.7, 2.2, -1.9, 1.3],
            [1e3, 0.3, 0.6, 0.9],
        ];
        for n in 1..=4 {
            let c = &ctrl[..n];
            for i in 0..=1000 {
                let x = f64::from(i) / 1000.0;
                let mut work = [[0.0; 4]; MAX_BEZIER_CTRL];
                work[..n].copy_from_slice(c);
                levels(&mut work, n, x);
                assert_eq!(h_point(c, x).map(f64::to_bits), work[0].map(f64::to_bits));
            }
        }
    }
}
