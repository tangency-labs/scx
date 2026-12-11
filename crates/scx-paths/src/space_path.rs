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
//! | `PathSeg::Curve { plane, seg }`, `of_sketch`, `space_bezier` | [`PathSeg::of_segment`]: a sketch line, arc, cubic, hyperbola arc or Bezier carried onto its plane; an ellipse arc takes its edge's curve |
//! | `catmull_rom::{is_closed, spans, samples, beziers}` | [`catmull_rom`] (whole) |

use core::f64::consts::TAU;

use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::Segment;

/// The highest degree of a [`SpaceBezier`] (the record's).
pub const MAX_BEZIER_DEGREE: usize = 9;
/// Most control points of a [`SpaceBezier`].
pub const MAX_BEZIER_CTRL: usize = MAX_BEZIER_DEGREE + 1;
/// Pieces a span's length is integrated over (8-point Gauss-Legendre on each).
const LENGTH_PIECES: usize = 16;

/// Nodes and weights of the 8-point Gauss-Legendre rule on [-1, 1].
const GAUSS_8: [(f64, f64); 8] = [
    (-0.960_289_856_497_536_2, 0.101_228_536_290_376_26),
    (-0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (-0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (-0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (0.960_289_856_497_536_2, 0.101_228_536_290_376_26),
];

/// A homogeneous point `(x w, y w, z w, w)`.
type H = [f64; 4];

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

/// The point at `x` of the Bezier over homogeneous `c` (de Casteljau).
fn h_point(c: &[H], x: f64) -> H {
    let mut work: Vec<H> = c.to_vec();
    while work.len() > 1 {
        work = work
            .windows(2)
            .filter_map(|w| match w {
                [a, b] => Some(h_lerp(*a, *b, x)),
                _ => None,
            })
            .collect();
    }
    work.first().copied().unwrap_or([0.0; 4])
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
        let c = self.ctrl();
        let n = self.degree() as f64;
        let hodograph: Vec<H> = c
            .windows(2)
            .filter_map(|w| match w {
                [a, b] => Some(h_zip(*b, *a, |y, x| (y - x) * n)),
                _ => None,
            })
            .collect();
        let (h, d) = (h_point(c, x), h_point(&hodograph, x));
        (h[3].abs() > f64::MIN_POSITIVE)
            .then(|| (xyz(d) * h[3] - xyz(h) * d[3]) * (1.0 / (h[3] * h[3])))
            .filter(|v| v.is_finite())
    }

    /// The curvature vector at `x` (the unit tangent's rate of turn per unit of length,
    /// pointing to the centre of curvature): the quotient rule taken twice on the homogeneous
    /// curve and its first two hodographs. `None` where the span has no direction.
    #[must_use]
    pub fn curvature(&self, x: f64) -> Option<Vec3> {
        let c = self.ctrl();
        let n = self.degree();
        let hodograph = |c: &[H], n: usize| -> Vec<H> {
            c.windows(2)
                .filter_map(|w| match w {
                    [a, b] => Some(h_zip(*b, *a, |y, x| (y - x) * n as f64)),
                    _ => None,
                })
                .collect()
        };
        let d1 = hodograph(c, n);
        let d2 = hodograph(&d1, n.saturating_sub(1));
        let (h, h1) = (h_point(c, x), h_point(&d1, x));
        let h2 = if d2.is_empty() {
            [0.0; 4]
        } else {
            h_point(&d2, x)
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

    fn speed(&self, x: f64) -> Option<f64> {
        self.derivative(x).map(Vec3::length)
    }

    /// The length from `a` to `b` (8-point Gauss-Legendre).
    fn length_between(&self, a: f64, b: f64) -> Option<f64> {
        let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
        GAUSS_8.iter().try_fold(0.0, |sum, (x, w)| {
            Some(sum + w * half * self.speed(mid + half * x)?)
        })
    }

    /// The length before each of the pieces, and the whole length last.
    fn lengths(&self) -> Option<Vec<f64>> {
        let mut out = vec![0.0];
        for i in 0..LENGTH_PIECES {
            let (a, b) = (
                i as f64 / LENGTH_PIECES as f64,
                (i + 1) as f64 / LENGTH_PIECES as f64,
            );
            out.push(out.last().copied().unwrap_or(0.0) + self.length_between(a, b)?);
        }
        out.last().is_some_and(|t| t.is_finite()).then_some(out)
    }

    /// Its length (`None` for a span that does not evaluate).
    #[must_use]
    pub fn length(&self) -> Option<f64> {
        self.lengths()?.last().copied()
    }

    /// The point `f` (0 to 1) of the way along the span by length, and the unit direction there.
    #[must_use]
    pub fn along(&self, f: f64) -> Option<(Point3, Vec3)> {
        let x = self.param_along(f)?;
        Some((self.point(x)?, self.derivative(x)?.normalized()?.as_vec()))
    }

    /// The parameter of the point `f` (0 to 1) of the way along the span by length (its
    /// arc-length quadrature, [`SpaceBezier::along`]'s).
    #[must_use]
    pub fn param_along(&self, f: f64) -> Option<f64> {
        let table = self.lengths()?;
        let want = table.last()? * f.clamp(0.0, 1.0);
        let k = table
            .partition_point(|l| *l <= want)
            .saturating_sub(1)
            .min(LENGTH_PIECES - 1);
        let (a, before) = (k as f64 / LENGTH_PIECES as f64, *table.get(k)?);
        let (mut lo, mut hi) = (a, (k + 1) as f64 / LENGTH_PIECES as f64);
        for _ in 0..60 {
            let x = 0.5 * (lo + hi);
            if before + self.length_between(a, x)? < want {
                lo = x;
            } else {
                hi = x;
            }
        }
        Some(0.5 * (lo + hi))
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

    /// Points along the span, without its start, every chord within `tol` of it (by the bound on
    /// the homogeneous second differences, as for a polynomial span of weight one; a rational
    /// span's homogeneous bound over its smallest weight).
    #[must_use]
    pub fn polyline(&self, tol: f64) -> Vec<Point3> {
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
        let k = ((bend / (8.0 * tol.max(1e-9))).sqrt().ceil() as usize).clamp(1, 512);
        (1..=k)
            .filter_map(|i| self.point(i as f64 / k as f64))
            .collect()
    }
}

/// The homogeneous control points `c` split at `x`: the part before and the part after
/// (de Casteljau).
fn split_at(c: &[H], x: f64) -> (Vec<H>, Vec<H>) {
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

/// A 3D path segment: a line, an arc about an axis, or a free-form span.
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
        /// The turn, signed.
        angle: f64,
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

impl PathSeg {
    /// Where the segment starts.
    #[must_use]
    pub fn start(&self) -> Point3 {
        match *self {
            Self::Line { a, .. } | Self::Arc { a, .. } => a,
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
            Self::Bezier(b) => b.end(),
        }
    }

    /// Unit directions of the path where the segment starts and ends.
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
                Some((
                    k.cross(a - centre).normalized()?.as_vec(),
                    k.cross(end - centre).normalized()?.as_vec(),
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
            Self::Bezier(b) => Some((b.curvature(0.0)?, b.curvature(1.0)?)),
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
                    (k.cross(p - centre) * angle.signum())
                        .normalized()?
                        .as_vec(),
                ))
            }
            Self::Bezier(b) => b.along(f),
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
            Self::Bezier(b) => Self::Bezier(b.mapped(point)?),
        })
    }

    /// Points along the segment after its start, every chord within `tol` of it: a line's end, an
    /// arc's points by its turn, a span's [`SpaceBezier::polyline`].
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
                let step = 2.0 * fmath::acos((1.0 - tol / r).clamp(-1.0, 1.0)).max(1e-3);
                let n = ((angle.abs() / step).ceil() as usize).clamp(1, 4096);
                (1..=n)
                    .map(|i| rotate_about(a, centre, k, angle * i as f64 / n as f64))
                    .collect()
            }
            Self::Bezier(b) => b.polyline(tol),
        }
    }

    /// A sketch segment of `frame`'s plane as the path segment that is the same curve: a line, an
    /// arc about the plane's normal, a whole circle as one turn, a cubic, a hyperbola arc or a
    /// Bezier as its Bezier span. `None` for an ellipse (use the edge's curve instead).
    #[must_use]
    pub fn of_segment(frame: &Frame, s: &Segment) -> Option<Self> {
        let w = |p: scx_num::vector2d::Point2| {
            frame.origin() + frame.x().as_vec() * p.x + frame.y().as_vec() * p.y
        };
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
