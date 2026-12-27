// Written for solidcorex. Apache-2.0.
//! Following a curve carried into the flat by cubic pieces, each proved within a distance of it
//! (ported from the pin's `develop/hermite.rs`).
//!
//! A piece runs from the carried curve's point and rate at one end of a step of its parameter to
//! its point and rate at the other (cubic Hermite interpolation), and over a step `h` it lies
//! within `h⁴/384 · max|f⁗|` of the carried curve `f` at the same parameter. The cubic's
//! remainder is `f[t₀, t₀, t₁, t₁, t] (t − t₀)² (t − t₁)²`, the divided difference an average of
//! `f⁗ / 4!` over the step (its weights a B-spline's, never below 0, adding to 1), so the bound
//! holds for the length of a vector as for each coordinate, and `(t − t₀)² (t − t₁)²` is at most
//! `h⁴/16`. `max|f⁗|` is bounded from bounds on the segment's own first four derivatives
//! ([`rates`]) and on the map's that carries it ([`fourth`]), never read off points of the
//! curve; a step whose bound passes the distance asked for is halved ([`nodes`]).
//!
//! Every bound is rounded outward by [`ROUNDING`] of the sizes it is made of.
//!
//! | pin | here |
//! |---|---|
//! | `smooth_pieces(&Curve, span) -> Option<Vec<Smooth>>` over the record's curves | [`smooth_pieces`] over an [`scx_curve::Curve`] and an [`Extent1d`], refused by [`SmoothError`]; parabolas and hyperbolas in closed form too (scx holds them as kinds); no traced curve kind to refuse |
//! | `Smooth::{span, rates, slack, at}` | [`Smooth`]: the same, its span an [`Extent1d`] |
//! | `bezier_rates` (3-D, a step `width`) and the 2-D one | one [`bezier_rates`] over plane and space vectors |
//! | (2-D) | [`rates`] over a 2-D [`Segment`] |
//! | `nodes` from one step, `None` past `MAX_PIECES` | [`nodes`] from `start` even steps; at [`MAX_PIECES`] it keeps the bound it reached ([`Nodes::bound`]) |
//! | `cubic(..) -> Seg2::Cubic` | [`cubic`] returns a [`Segment::Cubic`] |
//!
//! No recursion: [`nodes`] halves on an explicit stack.

use scx_algo::bernstein::binomial;
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs::bezier::bezier_spans;

use crate::seg::{arc_angles, homogeneous};
use scx_planar::Segment;

/// The rounding a bound allows for: 64 units in the last place of the sizes it is made of, more
/// than the rounding of computing them (a few operations each, or a level of de Casteljau's).
pub const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// Most cubic pieces one curve is followed by: far more than a curve of a sheet under 10⁹ mm
/// across needs at any distance it is followed within.
pub const MAX_PIECES: usize = 1 << 14;

/// Bounds on a segment's first four derivatives anywhere on it (its parameter 0 to 1), and how
/// far a point of it, as [`Segment::point_at`] reads it, may lie from the segment it is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rates {
    /// At least the length of each of its first four derivatives.
    pub bounds: [f64; 4],
    /// At most how far [`Segment::point_at`] lies from the exact point.
    pub slack: f64,
}

/// The [`Rates`] of `seg`:
///
/// - a line's rate is its length, and it has no more;
/// - an arc's `k`-th derivative is `r · sweepᵏ` long, an ellipse arc's at most its longer
///   semi-axis times `sweepᵏ`;
/// - a hyperbola or a Bézier is bounded from its homogeneous control points (`bezier_rates`), its
///   slack that of de Casteljau's levels.
///
/// `None` where a bound is not finite or a weight is not above 0.
#[must_use]
pub fn rates(seg: &Segment) -> Option<Rates> {
    let out = match *seg {
        Segment::Line { start, end } => {
            let d = (end - start).length();
            Rates {
                bounds: [d * (1.0 + ROUNDING), 0.0, 0.0, 0.0],
                slack: ROUNDING * (start.to_vec().length() + d),
            }
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let [_, _, sweep] = arc_angles(centre, start, end, sense);
            let r = (start - centre).length().max((end - centre).length()) * (1.0 + ROUNDING);
            let s = sweep.abs() * (1.0 + ROUNDING);
            Rates {
                bounds: [r * s, r * s * s, r * s * s * s, r * s * s * s * s],
                slack: ROUNDING * (centre.to_vec().length() + r * (1.0 + s)),
            }
        }
        Segment::Ellipse { .. } | Segment::Circle { .. } => {
            // `c + M cos φ + N sin φ` with `M` and `N` square: its `k`-th derivative is at most
            // `max(|M|, |N|) · sweepᵏ` long, a circle's `r · sweepᵏ`.
            let (centre, a, sweep) =
                if let Some((c, m, n, _, sweep)) = crate::seg::ellipse_frame(seg) {
                    (c, m.length().max(n.length()), sweep)
                } else {
                    let (c, r, _, sweep) = crate::seg::circle_frame(seg)?;
                    (c, r, sweep)
                };
            let r = a * (1.0 + ROUNDING);
            let s = sweep.abs() * (1.0 + ROUNDING);
            Rates {
                bounds: [r * s, r * s * s, r * s * s * s, r * s * s * s * s],
                slack: ROUNDING * (centre.to_vec().length() + r * (1.0 + s)),
            }
        }
        _ => {
            let ctrl = homogeneous(seg)?;
            let pairs: Vec<(Vec2, f64)> = ctrl.iter().map(|h| (h.xy, h.w)).collect();
            let (bounds, light, far) = bezier_rates(&pairs, 1.0)?;
            let degree = ctrl.len().saturating_sub(1) as f64;
            let long = ctrl.iter().map(|h| h.xy.length()).fold(0.0, f64::max);
            let heavy = ctrl.iter().map(|h| h.w.abs()).fold(0.0, f64::max);
            // De Casteljau's levels each round within a few units of the largest coordinate
            // they combine; the point read is xy / w.
            let slack = 2.0 * degree * ROUNDING * (long + far * heavy) / light * (1.0 + ROUNDING);
            Rates { bounds, slack }
        }
    };
    (out.bounds.iter().all(|b| b.is_finite()) && out.slack.is_finite()).then_some(out)
}

/// A vector [`bezier_rates`] reads: a plane one for a segment, a space one for a curve.
trait Coords:
    Copy
    + core::ops::Sub<Output = Self>
    + core::ops::Mul<f64, Output = Self>
    + core::ops::Div<f64, Output = Self>
{
    /// Its length, as the type itself measures it.
    fn len(self) -> f64;
}

impl Coords for Vec2 {
    fn len(self) -> f64 {
        self.length()
    }
}

impl Coords for Vec3 {
    fn len(self) -> f64 {
        self.length()
    }
}

/// Bounds on the lengths of the first four derivatives of the rational Bézier whose homogeneous
/// control points are `ctrl` (each weighted point and its weight), over a step `width` of the
/// parameter, with its least weight (rounded down) and the furthest of its points from the
/// origin. About its first point `c`, the curve is `D = A / w`, `A` and `w` polynomials of
/// degree `p`: the `k`-th derivative of each is `p!/(p − k)!/widthᵏ` times a Bézier of its
/// control points' `k`-th differences, so no longer than the longest of them. `A = w D`, so
/// `A⁽ᵏ⁾ = Σⱼ C(k, j) w⁽ʲ⁾ D⁽ᵏ⁻ʲ⁾` (Leibniz), and
/// `|D⁽ᵏ⁾| ≤ (|A⁽ᵏ⁾| + Σⱼ₌₁ᵏ C(k, j) |w⁽ʲ⁾| |D⁽ᵏ⁻ʲ⁾|) / min w`, with `|D|` at most the furthest
/// of its points from `c` (every weight above 0, the curve lies in their hull) and `w` at least
/// its least weight. `None` where a weight is not above 0 or the width is not. One
/// implementation for a plane segment (width 1) and a space curve's piece (the pin's
/// `bezier_rates`).
fn bezier_rates<V: Coords>(ctrl: &[(V, f64)], width: f64) -> Option<([f64; 4], f64, f64)> {
    let p = ctrl.len().checked_sub(1)?;
    let &(first, first_w) = ctrl.first()?;
    let c = first / first_w;
    let points: Vec<V> = ctrl.iter().map(|&(xy, w)| xy / w).collect();
    let weighted: Vec<V> = ctrl.iter().map(|&(xy, w)| xy - c * w).collect();
    let weights: Vec<f64> = ctrl.iter().map(|&(_, w)| w).collect();
    let cl = c.len();
    // The sizes the differences are made of, for their rounding.
    let size = ctrl
        .iter()
        .map(|&(xy, w)| xy.len() + cl * w.abs())
        .fold(0.0, f64::max);
    let heavy = weights.iter().map(|w| w.abs()).fold(0.0, f64::max);
    let light = weights.iter().copied().fold(f64::INFINITY, f64::min) - ROUNDING * heavy;
    let far = points.iter().map(|q| q.len()).fold(0.0, f64::max);
    let reach = points.iter().map(|&q| (q - c).len()).fold(0.0, f64::max) + ROUNDING * (cl + far);
    if !(light > 0.0 && width > 0.0 && reach.is_finite()) {
        return None;
    }
    // The bounds on the lengths of A's and w's first four derivatives.
    let (mut da, mut dw) = (weighted, weights);
    let (mut rate_a, mut rate_w) = ([0.0; 4], [0.0; 4]);
    let mut falling = 1.0;
    for (k, (ra, rw)) in (1..=4usize).zip(rate_a.iter_mut().zip(rate_w.iter_mut())) {
        // Past the degree, no derivative.
        if da.len() < 2 {
            break;
        }
        da = da
            .iter()
            .zip(da.iter().skip(1))
            .map(|(x, y)| *y - *x)
            .collect();
        dw = dw
            .iter()
            .zip(dw.iter().skip(1))
            .map(|(x, y)| y - x)
            .collect();
        falling *= (p + 1 - k) as f64;
        let scale = falling / fmath::powi(width, k as i32);
        let spread = f64::from(1u32 << k) * ROUNDING;
        *ra = scale * (da.iter().map(|v| v.len()).fold(0.0, f64::max) + spread * size);
        *rw = scale * (dw.iter().map(|v| v.abs()).fold(0.0, f64::max) + spread * heavy);
    }
    // |D⁽ᵏ⁾| from k = 0, each from those before it.
    let mut d = vec![reach];
    for (k, ra) in (1..=4usize).zip(rate_a) {
        let mut sum = ra;
        for ((j, rw), dj) in (1..=k).zip(rate_w).zip(d.iter().rev()) {
            sum += binomial(k, j) * rw * dj;
        }
        d.push(sum / light * (1.0 + ROUNDING));
    }
    let [_, d1, d2, d3, d4] = d.as_slice() else {
        return None;
    };
    let out = [*d1, *d2, *d3, *d4];
    out.iter()
        .all(|x| x.is_finite())
        .then_some((out, light, far))
}

/// A bound on the length of the fourth derivative of a map `g` of a curve `c`, `g(c(t))`, from
/// bounds `c` on the lengths of the curve's first four derivatives and `g` on the map's (as
/// multilinear maps): `f⁗ = g′[c⁗] + g″(4 [c′, c‴] + 3 [c″, c″]) + 6 g‴[c′, c′, c″] +
/// g⁗[c′, c′, c′, c′]` (Faà di Bruno).
#[must_use]
pub fn fourth(c: [f64; 4], g: [f64; 4]) -> f64 {
    let ([c1, c2, c3, c4], [g1, g2, g3, g4]) = (c, g);
    (g1 * c4
        + g2 * (4.0 * c1 * c3 + 3.0 * c2 * c2)
        + 6.0 * g3 * c1 * c1 * c2
        + g4 * fmath::powi(c1, 4))
        * (1.0 + ROUNDING)
}

/// How far a cubic piece over a step `h` lies at most from the carried curve it follows, where
/// the curve's fourth derivative is at most `fourth` long over the step (module docs).
#[must_use]
pub fn remainder(h: f64, fourth: f64) -> f64 {
    fmath::powi(h, 4) / 384.0 * fourth * (1.0 + ROUNDING)
}

/// The least number of even steps over the parameter 0 to 1 whose pieces [`remainder`] keeps
/// within `aim` of a curve whose fourth derivative is at most `fourth` long: from 1 to
/// [`MAX_PIECES`], 1 where the bound is not finite.
#[must_use]
pub fn even_steps(fourth: f64, aim: f64) -> usize {
    let n = fmath::powf(fourth * (1.0 + ROUNDING) / (384.0 * aim), 0.25).ceil();
    if n.is_finite() && n >= 1.0 {
        // The root's rounding: the next count if this one misses.
        let n = n.min(MAX_PIECES as f64) as usize;
        if n < MAX_PIECES && remainder(1.0 / n as f64, fourth) > aim {
            n + 1
        } else {
            n
        }
    } else {
        1
    }
}

/// The parameters from 0 to 1 between which cubic pieces follow a curve, and the largest proved
/// bound of any piece's distance from it.
#[derive(Debug, Clone, PartialEq)]
pub struct Nodes {
    /// The parameters, in order, from exactly 0 to exactly 1.
    pub params: Vec<f64>,
    /// No piece lies further than this from the curve.
    pub bound: f64,
}

/// The parameters from 0 to 1, in order, between which cubic pieces stand proved within `aim`
/// of the curve they follow, from `start` even steps: `off(t₀, t₁)` is a proven bound on how far
/// the piece from `t₀` to `t₁` lies from it (`None` where none is had over so long a step), and a
/// step whose bound passes `aim` is halved.
///
/// At [`MAX_PIECES`] pieces the steps left are kept with the bounds they have, and
/// [`Nodes::bound`] says how close they came: an operation that cannot meet the distance asked
/// for records the one it reached (04, 11-26). `None` only where a step has no bound and cannot
/// be halved, or is still without one at `MAX_PIECES`.
pub fn nodes(off: impl Fn(f64, f64) -> Option<f64>, start: usize, aim: f64) -> Option<Nodes> {
    let n = start.clamp(1, MAX_PIECES);
    let at = |k: usize| if k == n { 1.0 } else { k as f64 / n as f64 };
    let mut params = vec![0.0];
    let mut bound = 0.0_f64;
    // The last pushed is looked at first: pushing later steps first keeps the output in order.
    let mut todo: Vec<(f64, f64)> = (0..n).rev().map(|k| (at(k), at(k + 1))).collect();
    while let Some((t0, t1)) = todo.pop() {
        let d = off(t0, t1);
        let m = 0.5 * (t0 + t1);
        let full = params.len() + todo.len() >= MAX_PIECES;
        let halves = t0 < m && m < t1;
        match d {
            Some(d) if d <= aim || full || !halves => {
                bound = bound.max(d);
                params.push(t1);
            }
            None if full || !halves => return None,
            _ => {
                todo.push((m, t1));
                todo.push((t0, m));
            }
        }
    }
    Some(Nodes { params, bound })
}

/// The cubic from `p0`, leaving it at the rate `d0`, to `p3`, reaching it at the rate `d3`, over
/// a step `h` of the parameter: at `u` of the way along it stands for the curve at `t₀ + u h`.
#[must_use]
pub fn cubic(p0: Point2, d0: Vec2, p3: Point2, d3: Vec2, h: f64) -> Segment {
    let third = h / 3.0;
    Segment::cubic(p0, p0 + d0 * third, p3 - d3 * third, p3)
}

/// Why [`smooth_pieces`] gives no pieces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SmoothError {
    /// The span asked is not finite and increasing.
    Span,
    /// A NURBS curve whose Bézier pieces cannot be had (not clamped, of degree 0, or a knot
    /// insertion refused).
    Pieces,
    /// The span asked runs past the curve's own (a NURBS curve's knot domain).
    Uncovered,
    /// A bound that is not finite: a weight not above 0, or sizes past what a bound holds.
    Unbounded,
    /// A kind of curve with no smooth form here.
    Kind,
}

/// A piece of a curve's parameter over which the curve is smooth (no knot of its spline
/// inside it), the curve's own form there, bounds on the lengths of its first four
/// derivatives anywhere on it, and how far its form, as it is read, may lie from the curve
/// itself (the pin's `develop::hermite::Smooth`).
#[derive(Clone, Debug, PartialEq)]
pub struct Smooth {
    span: Extent1d,
    form: Form,
    rates: [f64; 4],
    slack: f64,
}

/// A smooth piece's curve in closed form.
#[derive(Clone, Debug, PartialEq)]
enum Form {
    /// `a + d (t − from)`.
    Line { a: Point3, d: Vec3, from: f64 },
    /// `o + x cos t + y sin t`.
    Conic { o: Point3, x: Vec3, y: Vec3 },
    /// `o + x1 t + x2 t²`.
    Parabola { o: Point3, x1: Vec3, x2: Vec3 },
    /// `o + x cosh t + y sinh t`.
    Hyperbola { o: Point3, x: Vec3, y: Vec3 },
    /// The rational Bézier piece over `over` of the parameter with these homogeneous control
    /// points (weighted point and weight, every weight above 0).
    Bezier {
        over: [f64; 2],
        ctrl: Vec<(Vec3, f64)>,
    },
}

impl Smooth {
    /// The piece of the parameter.
    #[must_use]
    pub fn span(&self) -> Extent1d {
        self.span
    }

    /// At least the length of each of the curve's first four derivatives anywhere on the
    /// piece.
    #[must_use]
    pub fn rates(&self) -> [f64; 4] {
        self.rates
    }

    /// At most how far a point of the piece, as [`Smooth::at`] reads it, lies from the curve
    /// at the same parameter: the rounding of reading it, within [`ROUNDING`] of the sizes it
    /// is made of for a line or a conic, and for a spline's Bézier piece the rounding of the
    /// knot insertion that made it and of de Casteljau's levels that read it (see
    /// [`smooth_pieces`]).
    #[must_use]
    pub fn slack(&self) -> f64 {
        self.slack
    }

    /// The curve's point and first derivative at `t`, from the piece's own form: at an end of
    /// the piece, the rate from its side (a spline's knot may turn there). `None` where it is
    /// not finite.
    #[must_use]
    pub fn at(&self, t: f64) -> Option<(Point3, Vec3)> {
        let (p, d) = match &self.form {
            Form::Line { a, d, from } => (*a + *d * (t - *from), *d),
            Form::Conic { o, x, y } => {
                let (s, c) = (fmath::sin(t), fmath::cos(t));
                (*o + *x * c + *y * s, *y * c - *x * s)
            }
            Form::Parabola { o, x1, x2 } => (*o + *x1 * t + *x2 * (t * t), *x1 + *x2 * (2.0 * t)),
            Form::Hyperbola { o, x, y } => {
                let (sh, ch) = (fmath::sinh(t), fmath::cosh(t));
                (*o + *x * ch + *y * sh, *x * sh + *y * ch)
            }
            Form::Bezier { over, ctrl } => {
                let [s0, s1] = *over;
                let width = s1 - s0;
                let u = (t - s0) / width;
                let degree = ctrl.len().saturating_sub(1) as f64;
                let lerp = |(a, aw): (Vec3, f64), (b, bw): (Vec3, f64)| {
                    (a * (1.0 - u) + b * u, aw * (1.0 - u) + bw * u)
                };
                // De Casteljau's levels: the last is the homogeneous point, and the two points
                // of the one before it give its rate.
                let (mut level, mut rate) = (ctrl.clone(), (Vec3::splat(0.0), 0.0));
                while level.len() > 1 {
                    if let [(a, aw), (b, bw)] = level.as_slice() {
                        let k = degree / width;
                        rate = ((*b - *a) * k, (bw - aw) * k);
                    }
                    level = level
                        .iter()
                        .zip(level.iter().skip(1))
                        .map(|(a, b)| lerp(*a, *b))
                        .collect();
                }
                let &(xyz, w) = level.first()?;
                if w.is_nan() || w <= 0.0 {
                    return None;
                }
                // The curve is the homogeneous point's `xyz / w`, its rate
                // `(xyz′ w − xyz w′) / w²`.
                let (rxyz, rw) = rate;
                let p = xyz * (1.0 / w);
                (
                    Point3::new(p.x, p.y, p.z),
                    (rxyz * w - xyz * rw) * (1.0 / (w * w)),
                )
            }
        };
        (p.is_finite() && d.is_finite()).then_some((p, d))
    }
}

/// The pieces of `curve` over `over` of its parameter on which it is smooth, in order, each
/// with bounds on its first four derivatives and its slack ([`Smooth::slack`]) (the pin's
/// `develop::hermite::smooth_pieces`):
///
/// - a line's rate is its velocity's length, and it has no more;
/// - a circle's or an ellipse's every derivative is `±(x′ cos t + y′ sin t)` or
///   `±(y′ cos t − x′ sin t)`, `x′` and `y′` its axes scaled by its radii, so at most
///   `√(max(|x′|², |y′|²) + |x′ · y′|)` long: its larger radius;
/// - a parabola `o + x₁ t + x₂ t²` has rate at most `|x₁| + 2 |x₂| max|t|` and second
///   derivative `2 x₂`, and no more;
/// - a hyperbola `o + x cosh t + y sinh t` has every derivative `x sinh t + y cosh t` or
///   `x cosh t + y sinh t`, at most `(|x| + |y|) cosh(max|t|)` long;
/// - a NURBS curve is cut into its Bézier pieces by knot insertion, each bounded from its
///   control points ([`bezier_rates`]). A piece of degree `p` is made by at most `4 p` levels
///   of insertion and read by `p` levels of de Casteljau's, each level a point a fraction of
///   the way between two points of the level before, rounded within a few units in the last
///   place of the largest coordinate it combines. So a point read has its weighted
///   coordinates within `5 p ·` [`ROUNDING`] of the curve's longest weighted point and its
///   weight within `5 p ·` [`ROUNDING`] of its heaviest weight, and lies within
///   `(|ΔA| + |A / w| |Δw|) / w` of the exact one, `|A / w|` at most the furthest of the
///   piece's control points from the origin, `w` at least its least weight.
///
/// The pieces run from the span's start to its end, each from where the one before ends.
///
/// # Errors
///
/// [`SmoothError`]: a span not finite and increasing, a NURBS curve whose pieces cannot be
/// had, a span past a NURBS curve's domain, a bound not finite, a kind with no smooth form.
pub fn smooth_pieces(curve: &Curve, over: Extent1d) -> Result<Vec<Smooth>, SmoothError> {
    let (a, b) = (over.min(), over.max());
    if !(a.is_finite() && b.is_finite() && a < b) {
        return Err(SmoothError::Span);
    }
    let far = a.abs().max(b.abs());
    let out = match curve {
        Curve::Line(l) => vec![line(l.origin(), l.direction(), 0.0, over)],
        Curve::Circle(c) => {
            let r = c.radius().mm();
            let f = c.frame();
            vec![conic(
                f.origin(),
                Vec3::from(f.x()) * r,
                Vec3::from(f.y()) * (r * c.sense().sign()),
                over,
            )]
        }
        Curve::Ellipse(e) => {
            let f = e.frame();
            vec![conic(
                f.origin(),
                Vec3::from(f.x()) * e.semi_x().mm(),
                Vec3::from(f.y()) * (e.semi_y().mm() * e.sense().sign()),
                over,
            )]
        }
        Curve::Parabola(p) => {
            // `vertex + F t² x + 2 F t y`, the `y` term negated when reversed.
            let (f, focal) = (p.frame(), p.focal().mm());
            let o = f.origin();
            let x1 = Vec3::from(f.y()) * (2.0 * focal * p.sense().sign());
            let x2 = Vec3::from(f.x()) * focal;
            let (l1, l2) = (x1.length(), x2.length());
            vec![Smooth {
                span: over,
                form: Form::Parabola { o, x1, x2 },
                rates: [
                    (l1 + 2.0 * l2 * far) * (1.0 + ROUNDING),
                    2.0 * l2 * (1.0 + ROUNDING),
                    0.0,
                    0.0,
                ],
                slack: ROUNDING * (o.to_vec().length() + l1 * far + l2 * far * far),
            }]
        }
        Curve::Hyperbola(h) => {
            // `centre + a cosh t x + b sinh t y`, the `y` term negated when reversed.
            let f = h.frame();
            let o = f.origin();
            let x = Vec3::from(f.x()) * h.semi_x().mm();
            let y = Vec3::from(f.y()) * (h.semi_y().mm() * h.sense().sign());
            let r = (x.length() + y.length()) * fmath::cosh(far) * (1.0 + ROUNDING);
            vec![Smooth {
                span: over,
                form: Form::Hyperbola { o, x, y },
                rates: [r; 4],
                slack: ROUNDING * (o.to_vec().length() + r),
            }]
        }
        Curve::Nurbs(n) => bezier(n, a, b)?,
        _ => return Err(SmoothError::Kind),
    };
    let covered = out.first().is_some_and(|s| s.span.min() == a)
        && out.last().is_some_and(|s| s.span.max() == b)
        && out
            .iter()
            .zip(out.iter().skip(1))
            .all(|(s, next)| s.span.max() == next.span.min());
    if !covered {
        return Err(SmoothError::Uncovered);
    }
    let finite = |s: &Smooth| s.rates.iter().all(|r| r.is_finite()) && s.slack.is_finite();
    if out.iter().all(finite) {
        Ok(out)
    } else {
        Err(SmoothError::Unbounded)
    }
}

/// The line `p + d (t − from)` over `span`: its rate is `d`, and it has no more.
fn line(p: Point3, d: Vec3, from: f64, span: Extent1d) -> Smooth {
    let far = (span.min() - from).abs().max((span.max() - from).abs());
    Smooth {
        span,
        form: Form::Line { a: p, d, from },
        rates: [d.length() * (1.0 + ROUNDING), 0.0, 0.0, 0.0],
        slack: ROUNDING * (p.to_vec().length() + d.length() * far),
    }
}

/// The conic `o + x cos t + y sin t` over `span`.
fn conic(o: Point3, x: Vec3, y: Vec3, span: Extent1d) -> Smooth {
    let r = (x.length_squared().max(y.length_squared()) + x.dot(y).abs()).sqrt() * (1.0 + ROUNDING);
    Smooth {
        span,
        form: Form::Conic { o, x, y },
        rates: [r; 4],
        slack: ROUNDING * (o.to_vec().length() + r),
    }
}

/// The NURBS curve `n` cut into its Bézier pieces within `a` to `b`, each with its rates and
/// its slack ([`smooth_pieces`]).
fn bezier(n: &NurbsCurve<3>, a: f64, b: f64) -> Result<Vec<Smooth>, SmoothError> {
    let spans = bezier_spans(n).ok_or(SmoothError::Pieces)?;
    let breaks: Vec<f64> = n.knot_vector().breakpoints().map(|(k, _)| k).collect();
    if breaks.len() != spans.len() + 1 {
        return Err(SmoothError::Pieces);
    }
    let v = |p: [f64; 3]| Vec3::new(p[0], p[1], p[2]);
    let ctrl: Vec<(Vec3, f64)> = match (n.weighted_points(), n.weights()) {
        (Some(weighted), Some(weights)) => weighted
            .iter()
            .zip(weights)
            .map(|(&p, &w)| (v(p), w))
            .collect(),
        _ => n.points().iter().map(|&p| (v(p), 1.0)).collect(),
    };
    // The sizes knot insertion rounds within: the curve's longest weighted point and
    // heaviest weight (a fraction of the way between two points never lies past the larger).
    let long = ctrl.iter().map(|(p, _)| p.length()).fold(0.0, f64::max);
    let heavy = ctrl.iter().map(|(_, w)| w.abs()).fold(0.0, f64::max);
    let levels = 5.0 * n.degree() as f64 * ROUNDING;
    let mut out = Vec::new();
    for (pair, piece) in breaks.windows(2).zip(spans) {
        let &[s0, s1] = pair else {
            continue;
        };
        let (lo, hi) = (s0.max(a), s1.min(b));
        if lo.is_nan() || hi.is_nan() || lo >= hi {
            continue;
        }
        let ctrl: Vec<(Vec3, f64)> = piece.into_iter().map(|(p, w)| (v(p), w)).collect();
        let (rates, light, far) = bezier_rates(&ctrl, s1 - s0).ok_or(SmoothError::Unbounded)?;
        let slack = levels * (long + far * heavy) / light * (1.0 + ROUNDING);
        out.push(Smooth {
            span: Extent1d::new(lo, hi).ok_or(SmoothError::Span)?,
            form: Form::Bezier {
                over: [s0, s1],
                ctrl,
            },
            rates,
            slack,
        });
    }
    Ok(out)
}
