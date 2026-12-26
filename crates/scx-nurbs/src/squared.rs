// Written for solidcorex. Apache-2.0.
//! A curve run by the square of its parameter from an end, as the curve it runs along (row
//! `PF9133`): `C(t) = Q(u^2)`, `u` the share of the way from that end, has no speed there, and
//! `Q`, of half the degree, is the same points in the same order at an even pace, with a speed
//! at the end and a continuation past it. `C` itself, continued past the end, comes back along
//! itself.

use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;

use crate::bezier::{HomogeneousSpan, bezier_spans, binomial};
use crate::proportion::CurveEnd;
use crate::{KnotVector, NurbsCurve};

/// Homogeneous points of a Bezier curve in intervals, about an origin near it.
type LocalSpan<const D: usize> = Vec<([Ivl; D], Ivl)>;

impl<const D: usize> NurbsCurve<D> {
    /// The curve `Q` on the domain `over` with `C(t) = Q(u^2)`, `u` the share of `over` from its
    /// `end` to `t`, and a bound on how far the two stand apart at any `t` of `over`: where that
    /// bound and the distance the curve would run in `over` at its speed at `end` are each at
    /// most `within`. Read for a clamped curve of one span and degree 4 or more (below that `Q`
    /// is a line); `None` for every other curve.
    ///
    /// `Q`'s points are read from the even powers of `u`. The bound is against this curve as it
    /// is stored: its part over `over` and the composition of `Q` as rounded are both written in
    /// intervals, about the curve's own first point, so the odd powers, the cut and every
    /// rounding count in it.
    #[must_use]
    pub fn run_by_square(&self, over: Extent1d, end: CurveEnd, within: f64) -> Option<(Self, f64)> {
        let p = self.degree();
        let q = p / 2;
        if q < 2 {
            return None;
        }
        let [stored] = one_span(self)?;
        let [mut span] = one_span(&self.trimmed(over).ok()?)?;
        let (x, w) = span.first()?;
        let origin = x.map(|x| x / w);
        let mut exact = part(&local(&stored, &origin), self.domain(), over);
        if end == CurveEnd::End {
            span.reverse();
            exact.reverse();
        }
        // a NaN refutes too
        let holds = |x: f64| x <= within;
        if !holds(run_at_start(&exact)?) {
            return None;
        }
        let mut points = halved(&span, q)?;
        let apart = apart(&exact, &local(&points, &origin))?;
        if !holds(apart) {
            return None;
        }
        if end == CurveEnd::End {
            points.reverse();
        }
        let knots = [vec![over.min(); q + 1], vec![over.max(); q + 1]].concat();
        let knots = KnotVector::new(q, knots).ok()?;
        let curve = if self.weights().is_some() {
            let (weighted, weights) = points.into_iter().unzip();
            Self::from_homogeneous(knots, weighted, weights)
        } else {
            Self::new(knots, points.into_iter().map(|x| x.0).collect(), None)
        };
        Some((curve.ok()?, apart))
    }
}

/// The Bezier points of a clamped curve of one span.
fn one_span<const D: usize>(c: &NurbsCurve<D>) -> Option<[HomogeneousSpan<D>; 1]> {
    bezier_spans(c)?.try_into().ok()
}

/// The points of `span` about `origin`: `A - w origin`.
fn local<const D: usize>(span: &HomogeneousSpan<D>, origin: &[f64; D]) -> LocalSpan<D> {
    span.iter()
        .map(|(x, w)| {
            let mut x = x.map(Ivl::from);
            for (x, &o) in x.iter_mut().zip(origin) {
                *x = *x - Ivl::from(*w) * Ivl::from(o);
            }
            (x, Ivl::from(*w))
        })
        .collect()
}

/// The Bezier points over `over` of the curve with the points `span` over `domain`, by de
/// Casteljau's cuts at its ends, none at an end they share.
fn part<const D: usize>(span: &LocalSpan<D>, domain: Extent1d, over: Extent1d) -> LocalSpan<D> {
    let (lo, hi) = (Ivl::from(domain.min()), Ivl::from(domain.max()));
    let mut out = span.clone();
    if over.min() > domain.min() {
        out = after(&out, (Ivl::from(over.min()) - lo) / (hi - lo));
    }
    if over.max() < domain.max() {
        // from the other end, what is left there is cut off
        let from = Ivl::from(over.min());
        out.reverse();
        out = after(&out, (hi - Ivl::from(over.max())) / (hi - from));
        out.reverse();
    }
    out
}

/// The Bezier points of what follows the share `f` of the curve with the points `span`.
fn after<const D: usize>(span: &LocalSpan<D>, f: Ivl) -> LocalSpan<D> {
    let g = Ivl::from(1.0) - f;
    let (mut row, mut out) = (span.clone(), Vec::with_capacity(span.len()));
    while let Some(&last) = row.last() {
        out.push(last);
        row = row
            .windows(2)
            .filter_map(|pair| {
                let [(a, v), (b, w)] = pair else { return None };
                let mut x = *a;
                for (x, &b) in x.iter_mut().zip(b) {
                    *x = g * *x + f * b;
                }
                Some((x, g * *v + f * *w))
            })
            .collect();
    }
    out.reverse();
    out
}

/// At most how far the Bezier curve `span` would run over its domain at its speed at its start.
fn run_at_start<const D: usize>(span: &LocalSpan<D>) -> Option<f64> {
    let [(a, v), (b, w), ..] = span.as_slice() else {
        return None;
    };
    if v.lo <= 0.0 {
        return None;
    }
    let degree = Ivl::from(binomial(span.len() - 1, 1)?);
    let mut sum = Ivl::from(0.0);
    for (&a, &b) in a.iter().zip(b) {
        // `C' = p (B - A - C (w - v)) / v`
        let d = degree * (b - a - a / *v * (*w - *v)) / *v;
        sum = sum + d * d;
    }
    Some(sum.sqrt().hi)
}

/// `(-1)^k`.
const fn sign(k: usize) -> f64 {
    if k.is_multiple_of(2) { 1.0 } else { -1.0 }
}

/// The Bernstein points of degree `q` in `s` whose powers `s^j` are the powers `u^(2j)` of the
/// Bezier points `h` in `u`; the end points are `h`'s own.
fn halved<const D: usize>(h: &HomogeneousSpan<D>, q: usize) -> Option<HomogeneousSpan<D>> {
    let p = h.len().checked_sub(1)?;
    let mut powers: HomogeneousSpan<D> = Vec::with_capacity(q + 1);
    for k in (0..=q).map(|j| 2 * j) {
        let mut sum = ([0.0; D], 0.0);
        for (i, (x, w)) in h.iter().enumerate().take(k + 1) {
            let f = binomial(p, k)? * sign(k - i) * binomial(k, i)?;
            sum.0.iter_mut().zip(x).for_each(|(s, x)| *s += f * x);
            sum.1 += f * w;
        }
        powers.push(sum);
    }
    let mut out: HomogeneousSpan<D> = Vec::with_capacity(q + 1);
    out.push(*h.first()?);
    for i in 1..q {
        let mut sum = ([0.0; D], 0.0);
        for (j, (x, w)) in powers.iter().enumerate().take(i + 1) {
            let f = binomial(i, j)? / binomial(q, j)?;
            sum.0.iter_mut().zip(x).for_each(|(s, x)| *s += f * x);
            sum.1 += f * w;
        }
        out.push(sum);
    }
    out.push(*h.last()?);
    Some(out)
}

/// At most how far `Q(u^2)` stands from the Bezier curve `h` in `u`, `Q` the Bezier curve
/// `points`: with `A / w` and `A' / w'` the two, `A / w - A' / w' = (A - A' - Q (w - w')) / w`,
/// each difference at most its largest Bernstein coefficient. `None` where a weight is not
/// positive.
fn apart<const D: usize>(h: &LocalSpan<D>, points: &LocalSpan<D>) -> Option<f64> {
    let (p, q) = (h.len().checked_sub(1)?, points.len().checked_sub(1)?);
    let least = h.iter().map(|x| x.1.lo).fold(f64::INFINITY, f64::min);
    if !(least > 0.0 && points.iter().all(|x| x.1.lo > 0.0)) {
        return None;
    }
    // the powers of `s`, each `u^(2j)`
    let mut powers = Vec::with_capacity(q + 1);
    for j in 0..=q {
        let mut sum = ([Ivl::from(0.0); D], Ivl::from(0.0));
        for (i, (x, w)) in points.iter().enumerate().take(j + 1) {
            let f = Ivl::from(binomial(q, j)? * sign(j - i) * binomial(j, i)?);
            for (s, &x) in sum.0.iter_mut().zip(x) {
                *s = *s + f * x;
            }
            sum.1 = sum.1 + f * *w;
        }
        powers.push(sum);
    }
    let (mut off, mut heavy) = ([0.0_f64; D], 0.0_f64);
    for (i, (x, w)) in h.iter().enumerate() {
        let mut left = (*x, *w);
        for (j, (y, v)) in powers.iter().enumerate().take(i / 2 + 1) {
            let f = Ivl::from(binomial(i, 2 * j)?) / Ivl::from(binomial(p, 2 * j)?);
            for (s, &y) in left.0.iter_mut().zip(y) {
                *s = *s - f * y;
            }
            left.1 = left.1 - f * *v;
        }
        for (o, s) in off.iter_mut().zip(left.0) {
            *o = o.max(s.mag());
        }
        heavy = heavy.max(left.1.mag());
    }
    // each coordinate of `Q` lies among its control points'
    let mut sum = Ivl::from(0.0);
    for (k, &o) in off.iter().enumerate() {
        let mut far = 0.0_f64;
        for (x, w) in points {
            far = far.max((*x.get(k)? / *w).mag());
        }
        let d = Ivl::from(o) + Ivl::from(far) * Ivl::from(heavy);
        sum = sum + d * d;
    }
    Some((sum.sqrt() / Ivl::from(least)).hi)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Approach;
    use scx_num::fmath;
    use scx_num::tol::scaled_zero;

    /// The Bezier points in `u` of `Q(u^2) + lift u^3`, `Q` the homogeneous points `h`, over
    /// `[2, 5]`, from its end where `end` is.
    fn squared(h: [[f64; 4]; 3], lift: [f64; 4], end: CurveEnd) -> NurbsCurve<3> {
        let [a, b, c] = h;
        let at = |f: [f64; 4]| -> [f64; 4] {
            core::array::from_fn(|i| {
                let (p1, p2) = (2.0 * (b[i] - a[i]), a[i] - 2.0 * b[i] + c[i]);
                f[0] * a[i] + f[1] * p1 + f[2] * lift[i] + f[3] * p2
            })
        };
        let mut b = [
            at([1.0, 0.0, 0.0, 0.0]),
            at([1.0, 0.0, 0.0, 0.0]),
            at([1.0, 1.0 / 6.0, 0.0, 0.0]),
            at([1.0, 0.5, 0.25, 0.0]),
            at([1.0, 1.0, 1.0, 1.0]),
        ];
        if end == CurveEnd::End {
            b.reverse();
        }
        let knots = KnotVector::new(4, [vec![2.0; 5], vec![5.0; 5]].concat()).unwrap();
        let weighted = b.iter().map(|x| [x[0], x[1], x[2]]).collect();
        NurbsCurve::from_homogeneous(knots, weighted, b.iter().map(|x| x[3]).collect()).unwrap()
    }

    /// A quarter circle of radius 10 about `(100, 0, 7)`, homogeneous.
    fn quarter() -> [[f64; 4]; 3] {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        [
            [110.0, 0.0, 7.0, 1.0],
            [110.0 * w, 10.0 * w, 7.0 * w, w],
            [100.0, 10.0, 7.0, 1.0],
        ]
    }

    #[test]
    fn a_curve_run_by_a_square_is_read_as_the_curve_it_runs_along() {
        for end in [CurveEnd::Start, CurveEnd::End] {
            let c = squared(quarter(), [0.0; 4], end);
            let (even, apart) = c
                .run_by_square(c.domain(), end, scaled_zero([10.0]))
                .unwrap();
            assert_eq!(even.degree(), 2);
            assert_eq!(even.domain(), c.domain());
            assert_eq!(even.points().first(), c.points().first());
            assert_eq!(even.points().last(), c.points().last());
            for i in 0..=16 {
                let u = f64::from(i) / 16.0;
                let (t, s) = match end {
                    CurveEnd::Start => (2.0 + 3.0 * u, 2.0 + 3.0 * u * u),
                    CurveEnd::End => (5.0 - 3.0 * u, 5.0 - 3.0 * u * u),
                };
                let (x, y) = (
                    c.point(t, Approach::Above).unwrap(),
                    even.point(s, Approach::Above).unwrap(),
                );
                let d: f64 = x.iter().zip(&y).map(|(a, b)| (a - b) * (a - b)).sum();
                // the two readings' own roundings beside the bound
                assert!(d.sqrt() <= apart + 1e-13, "{end:?} {i}: {}", d.sqrt());
                let r = fmath::hypot(x[0] - 100.0, x[1]);
                assert!((r - 10.0).abs() < 1e-12);
            }
            // from its other end it is no square
            let other = match end {
                CurveEnd::Start => CurveEnd::End,
                CurveEnd::End => CurveEnd::Start,
            };
            assert!(c.run_by_square(c.domain(), other, 1e-6).is_none());
        }
    }

    #[test]
    fn an_odd_power_counts_in_the_bound() {
        let c = squared(quarter(), [0.0, 0.0, 1e-9, 0.0], CurveEnd::Start);
        assert!(
            c.run_by_square(c.domain(), CurveEnd::Start, 1e-10)
                .is_none()
        );
        let (_, apart) = c.run_by_square(c.domain(), CurveEnd::Start, 1e-8).unwrap();
        assert!((1e-10..1e-8).contains(&apart), "{apart}");
    }

    #[test]
    fn a_part_of_a_curve_run_by_a_square_is_held_against_the_stored_curve() {
        let c = squared(quarter(), [0.0; 4], CurveEnd::Start);
        let over = Extent1d::new(2.0, 4.1).unwrap();
        let (even, apart) = c
            .run_by_square(over, CurveEnd::Start, scaled_zero([10.0]))
            .unwrap();
        assert_eq!(even.domain(), over);
        for i in 0..=16 {
            let u = f64::from(i) / 16.0;
            let x = c.point(2.0 + 2.1 * u, Approach::Above).unwrap();
            let y = even.point(2.0 + 2.1 * u * u, Approach::Above).unwrap();
            let d: f64 = x.iter().zip(&y).map(|(a, b)| (a - b) * (a - b)).sum();
            assert!(d.sqrt() <= apart + 1e-13, "{i}: {}", d.sqrt());
        }
        // cut off the end without speed it has one at both
        let inside = Extent1d::new(2.5, 5.0).unwrap();
        for end in [CurveEnd::Start, CurveEnd::End] {
            assert!(c.run_by_square(inside, end, 1e-6).is_none());
        }
    }
}
