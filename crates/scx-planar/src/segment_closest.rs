// Written for solidcorex. Apache-2.0.
//! The point of a segment nearest a given point (research 95 B18): SolidCraft's
//! `Seg2Geom::closest_param` and `distance_to`.
//!
//! Exact for a line, an arc and a circle, as SolidCraft. For the curves SolidCraft samples 64
//! places and refines the dips by Newton's method with a finite-difference second derivative,
//! so a nearest place between two samples that does not dip at a sample is missed. Here the places
//! where the distance is stationary are the zeros of `(P(s) - p) . P'(s)`, a polynomial in
//! Bernstein form for a Bézier and the hyperbola and a quartic in the half-angle tangent over
//! each quarter turn of an ellipse arc, isolated by [`bernstein_roots`]; the nearest of them
//! and the two ends is the answer. Nothing is sampled.

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_algo::bernstein::{RootLimits, bernstein_roots, binomial};
use scx_num::vector2d::{Point2, Vec2};

use crate::Segment;

impl Segment {
    /// The parameter in `[0, 1]` of the point of the segment nearest `p`; `None` when `p` is
    /// not finite or the sums overflow.
    ///
    /// A line gives the clamped projection (0 for a line whose ends coincide); an arc or a
    /// circle the angle of `p` about its centre, or the nearer end when that angle is off the
    /// arc (an arc's centre gives the start); an ellipse arc, a cubic, the hyperbola and a
    /// Bézier the nearest of the places where the distance is stationary and the two ends.
    /// Where two places are as near, the one with the lower parameter wins unless the other is
    /// nearer by more than `1e-12 (1 + d)` (SolidCraft's "clearly nearer" rule).
    #[must_use]
    pub fn closest_param(&self, p: Point2) -> Option<f64> {
        if !(p.x.is_finite() && p.y.is_finite()) {
            return None;
        }
        match *self {
            Self::Line { start, end } => {
                let d = end - start;
                let k = d.x.abs().max(d.y.abs());
                if k == 0.0 {
                    return Some(0.0);
                }
                // Scaled so the squared length cannot overflow.
                let (d, h) = (d * (1.0 / k), (p - start) * (1.0 / k));
                let t = h.dot(d) / d.dot(d);
                t.is_finite().then(|| t.clamp(0.0, 1.0))
            }
            Self::Arc { .. } | Self::Circle { .. } => {
                let (c, _, _, from, sweep) = self.conic_turn()?;
                let angle = scx_num::fmath::atan2(p.y - c.y, p.x - c.x);
                let along = if sweep > 0.0 {
                    (angle - from).rem_euclid(TAU)
                } else {
                    (from - angle).rem_euclid(TAU)
                };
                if along <= sweep.abs() {
                    return Some(along / sweep.abs());
                }
                Some(if self.start().distance(p) <= self.end().distance(p) {
                    0.0
                } else {
                    1.0
                })
            }
            Self::Ellipse { .. } => {
                let (c, major, ratio, from, sweep) = self.conic_turn()?;
                self.nearest_of(p, &ellipse_stationary(c - p, major, ratio, from, sweep)?)
            }
            Self::Cubic { start, c1, c2, end } => {
                self.nearest_of(p, &polynomial_stationary(&[start, c1, c2, end], p)?)
            }
            Self::Bezier(ref b) => self.nearest_of(p, &polynomial_stationary(b.controls(), p)?),
            Self::Conic {
                start,
                apex,
                end,
                weight,
            } => {
                let g = |f: fn(Point2) -> f64| {
                    vec![f(start) - f(p), weight * (f(apex) - f(p)), f(end) - f(p)]
                };
                let w = [1.0, weight, 1.0];
                let mut f = vec![0.0; 6];
                for gx in [g(|q| q.x), g(|q| q.y)] {
                    // (A - p W) . (A' W - A W'), the numerator of (P - p) . P' over W^3.
                    let k = sub(&mul(&deriv(&gx), &w), &mul(&gx, &deriv(&w)));
                    add_to(&mut f, &mul(&gx, &k));
                }
                self.nearest_of(p, &zeros(&f)?)
            }
        }
    }

    /// The nearest to `p` of the ends and the stationary places `inner` (increasing).
    fn nearest_of(&self, p: Point2, inner: &[f64]) -> Option<f64> {
        let mut best: Option<(f64, f64)> = None;
        for t in core::iter::once(0.0)
            .chain(inner.iter().copied())
            .chain([1.0])
        {
            let t = t.clamp(0.0, 1.0);
            let d = self.point_at(t).distance(p);
            if !d.is_finite() {
                return None;
            }
            // Clearly nearer only: two parts of a curve as far away keep the first answer.
            if best.is_none_or(|(_, near)| d + 1e-12 * (1.0 + d) < near) {
                best = Some((t, d));
            }
        }
        best.map(|(t, _)| t)
    }
}

/// The zeros in `[0, 1]` of the polynomial with Bernstein coefficients `f`: none for one that
/// is zero throughout (every place as near), `None` when a coefficient is not finite.
fn zeros(f: &[f64]) -> Option<Vec<f64>> {
    if !f.iter().all(|c| c.is_finite()) {
        return None;
    }
    if f.iter().all(|&c| c == 0.0) {
        return Some(Vec::new());
    }
    Some(bernstein_roots(f, 0.0, 1.0, RootLimits::DEFAULT).places)
}

/// The places where a polynomial Bézier of `controls` is stationary in distance from `p`:
/// `(P - p) . P'`, of degree `2n - 1`.
fn polynomial_stationary(controls: &[Point2], p: Point2) -> Option<Vec<f64>> {
    let mut f = Vec::new();
    for at in [|q: Point2| q.x, |q: Point2| q.y] {
        let h: Vec<f64> = controls.iter().map(|&q| at(q) - at(p)).collect();
        let term = mul(&h, &deriv(&h));
        if f.is_empty() {
            f = term;
        } else {
            add_to(&mut f, &term);
        }
    }
    zeros(&f)
}

/// The places where the ellipse arc `c + M cos phi + ratio M_perp sin phi`, `phi` from `from`
/// through `sweep`, is stationary in distance from the point `c - d`. Over each piece of at
/// most a quarter turn, `phi = phi_a + theta` and `u = tan(theta / 2)` make
/// `(1 + u^2)^2 (P - p) . dP/dtheta` the quartic
/// `(B + E) + 2 (C - A) u - 6 E u^2 - 2 (A + C) u^3 + (E - B) u^4`, with `M'`, `N'` the axes
/// turned to `phi_a`, `A = d . M'`, `B = d . N'`, `C = N'.N' - M'.M'` and `E = M'.N'`.
///
/// Every joint of two pieces belongs to one of them. A piece's end coefficients are its values at
/// its ends, and [`bernstein_roots`] reports an end whose value is 0 and an odd number of places
/// strictly inside a piece whose ends differ in sign. The two pieces that meet at a joint round the
/// one value there each its own way, so a zero within that rounding of the joint may lie outside
/// both. The two values then differ in sign, and the joint itself is the place.
/// Only that lost sign change is recovered: equal signs do not rule out a close pair of roots.
fn ellipse_stationary(d: Vec2, major: Vec2, ratio: f64, from: f64, sweep: f64) -> Option<Vec<f64>> {
    if sweep == 0.0 || !sweep.is_finite() {
        return None;
    }
    let minor = major.perp() * ratio;
    let pieces = (sweep.abs() / FRAC_PI_2).ceil().max(1.0);
    let delta = sweep / pieces;
    let (sh, ch) = scx_num::fmath::sin_cos(delta / 2.0);
    let reach = sh / ch;
    let mut out = Vec::new();
    let mut before = 0.0;
    let mut k = 0.0;
    while k < pieces {
        let (sa, ca) = scx_num::fmath::sin_cos(from + k * delta);
        let m = major * ca + minor * sa;
        let n = minor * ca - major * sa;
        let (a, b, cc, e) = (d.dot(m), d.dot(n), n.dot(n) - m.dot(m), m.dot(n));
        let power = [b + e, 2.0 * (cc - a), -6.0 * e, -2.0 * (a + cc), e - b];
        // u = reach v, v in [0, 1]; then from the power basis to Bernstein's.
        let mut scaled = power;
        let mut r = 1.0;
        for c in &mut scaled {
            *c *= r;
            r *= reach;
        }
        let bern: Vec<f64> = (0..5)
            .map(|i| {
                (0..=i)
                    .zip(scaled.iter())
                    .map(|(j, &c)| binomial(i, j) / binomial(4, j) * c)
                    .sum()
            })
            .collect();
        let places = zeros(&bern)?;
        // 0 before the first piece, and at a zero one of the two pieces reports itself.
        if before * bern.first().map_or(0.0, |f| f.signum()) < 0.0 {
            out.push(k / pieces);
        }
        before = bern
            .last()
            .map_or(0.0, |&l| if l == 0.0 { 0.0 } else { l.signum() });
        for v in places {
            let theta = 2.0 * scx_num::fmath::atan2(reach * v, 1.0);
            out.push((k * delta + theta) / sweep);
        }
        k += 1.0;
    }
    Some(out)
}

/// The product of two polynomials in Bernstein form (degree the sum of theirs).
fn mul(f: &[f64], g: &[f64]) -> Vec<f64> {
    let (n, m) = (f.len().saturating_sub(1), g.len().saturating_sub(1));
    let mut out = vec![0.0; n + m + 1];
    for (i, &a) in f.iter().enumerate() {
        for (j, &b) in g.iter().enumerate() {
            if let Some(o) = out.get_mut(i + j) {
                *o += binomial(n, i) * binomial(m, j) / binomial(n + m, i + j) * a * b;
            }
        }
    }
    out
}

/// The derivative of a polynomial in Bernstein form (one degree lower; a constant's is 0).
fn deriv(f: &[f64]) -> Vec<f64> {
    let n = f.len().saturating_sub(1) as f64;
    let out: Vec<f64> = f
        .windows(2)
        .map(|w| match w {
            [a, b] => n * (b - a),
            _ => 0.0,
        })
        .collect();
    if out.is_empty() { vec![0.0] } else { out }
}

/// `f - g`, both of one degree.
fn sub(f: &[f64], g: &[f64]) -> Vec<f64> {
    f.iter().zip(g).map(|(a, b)| a - b).collect()
}

/// `f += g`, both of one degree.
fn add_to(f: &mut [f64], g: &[f64]) {
    for (a, b) in f.iter_mut().zip(g) {
        *a += b;
    }
}
