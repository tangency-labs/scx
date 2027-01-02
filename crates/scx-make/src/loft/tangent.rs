// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-sweep/src/sweep/loft_sections/runs.rs`
// (`smooth_joints` and what it calls).
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). The third part of
// SolidCraft #17014; the composition is raykholo's (#16850).
// Changes: the arithmetic is scx-nurbs's; a section is one loop, whose runs are known to meet; a
// polynomial run stays polynomial (the pin leaves its weights a rounding from 1).

//! The joints between a loft's runs, made tangent across the sections (task `PF123`).
//!
//! The skin between two sections blends their control points. Where a run meets the next without
//! a corner in every section, the skin between is smooth over the joint only if each section's
//! speeds either side have the same ratio there, and the weights the same rates. So each run
//! either side of such a joint is given a new parameter, exactly: the same curve, whose speeds
//! meet in one ratio and whose weight stands still at the joint. A rational run's own joints (an
//! ellipse's quarters) are treated alike where its weight's rate jumps.
//!
//! A span `C` becomes `D^p C(N / D)` with `N` and `D` quadratics, so a treated run has twice its
//! degree. `N / D` rises wherever the Bernstein coefficients of `D` and of `N'D - ND'` are
//! positive, which is checked for each. Where that fails, or two control points would come within
//! [`MIN_CONTROL_GAP`], or the degree would pass [`HIGHEST`], the run's joints stay as they were,
//! creased between the sections: nothing is refused.

use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve, bezier};

use super::error::{End, LoftError};
use super::runs::{MIN_CONTROL_GAP, Run, SAME, derivative, inner, runs_on};

/// The highest degree a treated run may reach (the pin's `MATCHED_MAX_DEGREE`).
const HIGHEST: usize = 17;

/// A control point as `(w x, w y, w z, w)`.
type Weighted = [f64; 4];

/// What a joint between two runs is across the sections.
#[derive(Debug, Clone, PartialEq)]
enum Joint {
    /// Tangent in one section or none: there is nothing to keep.
    Free,
    /// The skin is tangent across it as it is.
    Kept,
    /// Per section the slopes its runs take at it, `(end of the one before, start of the one
    /// after)`; `None` where the section has a corner there.
    Matched(Vec<Option<(f64, f64)>>),
}

/// Makes the joints the skin would crease along tangent across the sections ([module](self)).
/// Every section has as many runs.
pub(super) fn smooth_joints(all: &mut [Vec<Run>], closed: bool) -> Result<(), LoftError> {
    let n = all.first().map_or(0, Vec::len);
    if all.len() < 2 || n == 0 {
        return Ok(());
    }
    // `joints[k]` lies between run `k` and the next.
    let mut joints: Vec<Joint> = (0..n)
        .map(|k| {
            if k + 1 < n || closed {
                joint(all, k, (k + 1) % n)
            } else {
                Joint::Free
            }
        })
        .collect();
    let mut kinks: Vec<Vec<Vec<usize>>> = (0..n).map(|k| weight_kinks(&column(all, k))).collect();
    // Each failure leaves out what was asked of the run it failed in: at most once a run.
    for _ in 0..=n {
        match treated(all, &joints, &kinks)? {
            Ok(new) => {
                for (runs, new) in all.iter_mut().zip(new) {
                    *runs = new;
                }
                return Ok(());
            }
            Err(Left { run }) => {
                for k in [run, (run + n - 1) % n] {
                    if let Some(j @ Joint::Matched(_)) = joints.get_mut(k) {
                        *j = Joint::Kept;
                    }
                }
                if let Some(k) = kinks.get_mut(run) {
                    k.iter_mut().for_each(Vec::clear);
                }
            }
        }
    }
    Ok(())
}

/// The curves of run `k` in the sections.
fn column(all: &[Vec<Run>], k: usize) -> Vec<&NurbsCurve<3>> {
    all.iter()
        .filter_map(|s| s.get(k))
        .map(|r| &r.curve)
        .collect()
}

/// A curve's spans as Bézier curves, and the parameters they lie between.
struct Spans {
    points: Vec<Vec<Weighted>>,
    breaks: Vec<f64>,
}

impl Spans {
    /// The spans of a curve whose inner knots have full multiplicity.
    fn of(c: &NurbsCurve<3>) -> Self {
        let p = c.degree();
        let all: Vec<Weighted> = match (c.weighted_points(), c.weights()) {
            (Some(h), Some(w)) => h
                .iter()
                .zip(w)
                .map(|(&[x, y, z], &w)| [x, y, z, w])
                .collect(),
            _ => c.points().iter().map(|&[x, y, z]| [x, y, z, 1.0]).collect(),
        };
        let (a, b) = c.knot_vector().ends();
        Self {
            points: all.windows(p + 1).step_by(p).map(<[_]>::to_vec).collect(),
            breaks: core::iter::once(a)
                .chain(inner(c))
                .chain(core::iter::once(b))
                .collect(),
        }
    }

    /// The spans between their parameters.
    fn each(&self) -> impl Iterator<Item = (&[Weighted], f64, f64)> {
        self.points
            .iter()
            .zip(self.breaks.windows(2))
            .filter_map(|(s, w)| match w {
                &[a, b] => Some((s.as_slice(), a, b)),
                _ => None,
            })
    }

    /// The curve again, on knots of full multiplicity.
    fn curve(&self, polynomial: bool) -> Result<NurbsCurve<3>, LoftError> {
        let p = self.points.first().map_or(1, |s| s.len() - 1);
        let ends = |u: Option<&f64>| core::iter::repeat_n(u.copied().unwrap_or(0.0), p + 1);
        let middle = self.breaks.len().saturating_sub(2);
        let knots = ends(self.breaks.first())
            .chain(
                self.breaks
                    .iter()
                    .skip(1)
                    .take(middle)
                    .flat_map(|&u| core::iter::repeat_n(u, p)),
            )
            .chain(ends(self.breaks.last()))
            .collect();
        let knots = KnotVector::new(p, knots)?;
        let all = self.points.iter().enumerate();
        let all = all.flat_map(|(i, s)| s.iter().skip(usize::from(i > 0)));
        let (points, weights): (Vec<[f64; 3]>, Vec<f64>) =
            all.map(|&[x, y, z, w]| ([x, y, z], w)).unzip();
        Ok(if polynomial {
            NurbsCurve::new(knots, points, None)?
        } else {
            NurbsCurve::from_homogeneous(knots, points, weights)?
        })
    }
}

/// `w' / w` at the ends of a span, over its own parameter from 0 to 1.
fn weight_rates(span: &[Weighted]) -> Option<(f64, f64)> {
    let p = span.len().checked_sub(1)? as f64;
    let (&[.., a], &[.., b]) = (span.first()?, span.get(1)?);
    let (&[.., y], &[.., z]) = (span.get(span.len().checked_sub(2)?)?, span.last()?);
    Some((p * (b - a) / a, p * (z - y) / z))
}

/// What the joint after run `left` and before run `right` is.
///
/// It is kept where the tangent sections agree already, in the ratio of their speeds and in how
/// their weights' rates jump. Else they are brought to one ratio: the largest where the run after
/// is straight in all of them (it then keeps its slope), the least where the one before is, else
/// their geometric mean. Each run only ever slows down to the joint.
fn joint(all: &[Vec<Run>], left: usize, right: usize) -> Joint {
    let mut tangent = Vec::with_capacity(all.len());
    for runs in all {
        let (Some(l), Some(r)) = (runs.get(left), runs.get(right)) else {
            return Joint::Free;
        };
        let (arrives, leaves) = (
            derivative(&l.curve, End::End),
            derivative(&r.curve, End::Start),
        );
        if !(arrives.length() > 0.0 && leaves.length() > 0.0) {
            return Joint::Free;
        }
        tangent.push(runs_on(arrives, leaves).then(|| {
            let ratio = leaves.length() / arrives.length();
            (
                ratio,
                rate(&r.curve, End::Start) - ratio * rate(&l.curve, End::End),
            )
        }));
    }
    let (ratios, jumps): (Vec<f64>, Vec<f64>) = tangent.iter().flatten().copied().unzip();
    let count = ratios.len() as f64;
    if ratios.len() < 2 || !ratios.iter().all(|&x| x.is_finite() && x > 0.0) {
        return Joint::Free;
    }
    let geometric = fmath::exp(ratios.iter().map(|&x| fmath::ln(x)).sum::<f64>() / count);
    let mean = jumps.iter().sum::<f64>() / count;
    if ratios.iter().all(|x| (geometric / x - 1.0).abs() <= SAME)
        && jumps.iter().all(|x| (x - mean).abs() <= SAME)
    {
        return Joint::Kept;
    }
    let straight = |run: usize| {
        all.iter()
            .zip(&tangent)
            .filter(|(_, t)| t.is_some())
            .all(|(s, _)| s.get(run).is_some_and(|r| r.curve.degree() == 1))
    };
    let target = if straight(right) {
        ratios.iter().copied().fold(0.0, f64::max)
    } else if straight(left) {
        ratios.iter().copied().fold(f64::INFINITY, f64::min)
    } else {
        geometric
    };
    let slopes = |(ratio, _): (f64, f64)| {
        let q = target / ratio;
        (q.recip().min(1.0), q.min(1.0))
    };
    Joint::Matched(tangent.into_iter().map(|t| t.map(slopes)).collect())
}

/// `w' / w` at the start ([`End::Start`]) or the end of a curve, over its whole parameter.
fn rate(c: &NurbsCurve<3>, which: End) -> f64 {
    let Spans { points, breaks } = Spans::of(c);
    let ends = |a: Option<&f64>, b: Option<&f64>| Some(b? - a?);
    let (span, width) = match which {
        End::Start => (points.first(), ends(breaks.first(), breaks.get(1))),
        End::End => {
            let before = breaks.len().checked_sub(2).and_then(|k| breaks.get(k));
            (points.last(), ends(before, breaks.last()))
        }
    };
    let rates = span.and_then(|s| weight_rates(s)).unwrap_or((0.0, 0.0));
    (if which == End::Start {
        rates.0
    } else {
        rates.1
    }) / width.unwrap_or(1.0)
}

/// Per section, the spans of a column's curve that start where its weight's rate jumps, unless
/// every section's does by as much at that parameter.
fn weight_kinks(column: &[&NurbsCurve<3>]) -> Vec<Vec<usize>> {
    let kinks: Vec<Vec<(usize, f64, f64)>> = column
        .iter()
        .map(|c| {
            if c.weights().is_none() {
                return Vec::new();
            }
            let spans = Spans::of(c);
            let rates: Vec<(f64, f64, f64)> = spans
                .each()
                .filter_map(|(s, a, b)| {
                    let (start, end) = weight_rates(s)?;
                    Some((a, start / (b - a), end / (b - a)))
                })
                .collect();
            rates
                .windows(2)
                .enumerate()
                .filter_map(|(j, w)| {
                    let &[(_, _, before), (at, after, _)] = w else {
                        return None;
                    };
                    let size = before.abs().max(after.abs()).max(1.0);
                    let jump = after - before;
                    (jump.abs() > SAME * size).then_some((j + 1, at, jump))
                })
                .collect()
        })
        .collect();
    let shared = |u: f64, jump: f64| {
        kinks.iter().all(|own| {
            own.iter().any(|&(_, v, k)| {
                (v - u).abs() <= SAME && (k - jump).abs() <= SAME * jump.abs().max(1.0)
            })
        })
    };
    // perf: every section is read once a kink that is not the one before's to the bit: a sweep's
    // sections are one curve moved, whose kinks are all the first one's, and asking at each of
    // them was sections squared (PF6801).
    let mut asked: Vec<(f64, f64, bool)> = Vec::new();
    let mut out = Vec::with_capacity(kinks.len());
    for own in &kinks {
        let mut alone = Vec::new();
        for (i, &(j, u, jump)) in own.iter().enumerate() {
            let by_all = match asked.get(i) {
                Some(&(v, k, by_all)) if v == u && k == jump => by_all,
                _ => shared(u, jump),
            };
            match asked.get_mut(i) {
                Some(last) => *last = (u, jump, by_all),
                None => asked.push((u, jump, by_all)),
            }
            if !by_all {
                alone.push(j);
            }
        }
        out.push(alone);
    }
    out
}

/// The run that could not be treated.
struct Left {
    run: usize,
}

/// The sections' runs with those that `joints` or `kinks` (per run and section) ask anything of
/// treated, or the run that could not be.
fn treated(
    all: &[Vec<Run>],
    joints: &[Joint],
    kinks: &[Vec<Vec<usize>>],
) -> Result<Result<Vec<Vec<Run>>, Left>, LoftError> {
    let n = joints.len();
    let mut out = all.to_vec();
    for run in 0..n {
        let column = column(all, run);
        let polynomial = column.iter().all(|c| c.weights().is_none());
        let (before, after) = (joints.get((run + n - 1) % n), joints.get(run));
        // Per section the slope asked at an end. A polynomial run asked for slope 1 everywhere is
        // as it should be: its weight stands still already.
        let asked = |joint: Option<&Joint>, of: fn(&(f64, f64)) -> f64| match joint {
            Some(Joint::Matched(s)) => {
                let s: Vec<Option<f64>> = s.iter().map(|x| x.as_ref().map(of)).collect();
                (!(polynomial && s.iter().flatten().all(|&x| x == 1.0))).then_some(s)
            }
            _ => None,
        };
        let start = asked(before, |s| s.1);
        let end = asked(after, |s| s.0);
        let flat = kinks.get(run).map_or(&[][..], Vec::as_slice);
        if start.is_none() && end.is_none() && flat.iter().all(Vec::is_empty) {
            continue;
        }
        let spans: Vec<Spans> = column.iter().map(|c| Spans::of(c)).collect();
        // The column's breaks in its first and last spans: half its shortest ones.
        let first = spans.iter().filter_map(|s| s.breaks.get(1).copied());
        let last = spans
            .iter()
            .filter_map(|s| s.breaks.get(s.breaks.len().checked_sub(2)?).copied());
        let plan = Treat {
            first: 0.5 * first.fold(1.0, f64::min),
            last: 1.0 - 0.5 * (1.0 - last.fold(0.0, f64::max)),
            free: (
                matches!(before, Some(Joint::Free)),
                matches!(after, Some(Joint::Free)),
            ),
        };
        for (k, (spans, runs)) in spans.iter().zip(&mut out).enumerate() {
            let at = |v: &Option<Vec<Option<f64>>>| v.as_ref()?.get(k).copied().flatten();
            let flat = flat.get(k).map_or(&[][..], Vec::as_slice);
            let Some(new) = plan.run(spans, at(&start), at(&end), flat) else {
                return Ok(Err(Left { run }));
            };
            if let Some(r) = runs.get_mut(run) {
                let polynomial = r.curve.weights().is_none();
                r.curve = new.curve(polynomial)?;
                r.given = None;
                r.joined = true;
            }
        }
    }
    Ok(Ok(out))
}

/// Where a column's runs are cut to be treated.
struct Treat {
    /// The break in every first span, and in every last one.
    first: f64,
    last: f64,
    /// Whether there is nothing to keep at the runs' start, and at their end.
    free: (bool, bool),
}

impl Treat {
    /// One section's run at twice its degree: leaving its start with the slope `start` and
    /// reaching its end with `end`, its weight still there and where the spans `flat` start.
    fn run(
        &self,
        spans: &Spans,
        start: Option<f64>,
        end: Option<f64>,
        flat: &[usize],
    ) -> Option<Spans> {
        let count = spans.points.len();
        let mut points = Vec::new();
        let mut breaks = vec![0.0];
        for (i, (span, from, to)) in spans.each().enumerate() {
            let p = span.len() - 1;
            if 2 * p > HIGHEST {
                return None;
            }
            let (mut a, mut b) = (
                flat.contains(&i).then_some(1.0),
                flat.contains(&(i + 1)).then_some(1.0),
            );
            let mut cuts = Vec::new();
            if let Some(s) = start.filter(|_| i == 0) {
                a = Some(s);
                cuts.push(self.first);
            }
            if let Some(s) = end.filter(|_| i + 1 == count) {
                b = Some(s);
                if !cuts.contains(&self.last) {
                    cuts.push(self.last);
                }
            }
            if a.is_none() && b.is_none() {
                points.push(bezier::elevate(span, p).ok()?);
                breaks.push(to);
                continue;
            }
            // One quadratic serves a single span whose other end is free.
            if count == 1 && ((b.is_none() && self.free.1) || (a.is_none() && self.free.0)) {
                cuts.clear();
            } else if cuts.is_empty() {
                cuts.push(0.5 * (from + to));
            }
            let mut x = vec![0.0];
            x.extend(cuts.iter().map(|u| (u - from) / (to - from)));
            x.push(1.0);
            if !x.windows(2).all(|w| matches!(w, [a, b] if a < b)) {
                return None;
            }
            let pieces = recomposed(span, &x, a, b)?;
            if least_gap(&pieces) < MIN_CONTROL_GAP {
                return None;
            }
            points.extend(pieces);
            breaks.extend(cuts);
            breaks.push(to);
        }
        Some(Spans { points, breaks })
    }
}

/// `span` cut at the fractions `x` (0, any inner breaks, 1) and recomposed ([`compose`]): its new
/// parameter leaves its start with the slope `start` and reaches its end with `end`, its weight
/// still there. An end that isn't asked keeps slope 1 and its weight's rate, or takes the slope
/// that comes out where there is no inner break. `None` where the new parameter might not rise.
fn recomposed(
    span: &[Weighted],
    x: &[f64],
    start: Option<f64>,
    end: Option<f64>,
) -> Option<Vec<Vec<Weighted>>> {
    let p = span.len().checked_sub(1)? as f64;
    let rates = weight_rates(span)?;
    // `D'` at the ends: what stops the weight.
    let d0 = start.map_or(0.0, |s| -s * rates.0 / p);
    let d1 = end.map_or(0.0, |s| -s * rates.1 / p);
    // `N / D` leaves 0 with the slope `N'` and reaches 1 with `N' - D'`.
    let pairs: Vec<([f64; 3], [f64; 3])> = match (start, end, x.len()) {
        (Some(s), None, 2) => vec![([0.0, 0.5 * s, 1.0], [1.0, 1.0 + 0.5 * d0, 1.0])],
        (None, Some(s), 2) => vec![([0.0, 1.0 - 0.5 * (s + d1), 1.0], [1.0, 1.0 - 0.5 * d1, 1.0])],
        (_, _, 2) => return None,
        _ => {
            let ns = quadratics(x, 0.0, start.unwrap_or(1.0), end.unwrap_or(1.0) + d1, 1.0)?;
            let ds = if d0 == 0.0 && d1 == 0.0 {
                vec![[1.0; 3]; ns.len()]
            } else {
                quadratics(x, 1.0, d0, d1, 0.0)?
            };
            ns.into_iter().zip(ds).collect()
        }
    };
    pairs
        .into_iter()
        .map(|(n, d)| {
            let ([n0, n1, n2], [d0, d1, d2]) = (n, d);
            let rises = [n1 * d0 - n0 * d1, n2 * d0 - n0 * d2, n2 * d1 - n1 * d2];
            let sound = d.iter().chain(&rises).all(|&c| c > 0.0 && c.is_finite());
            sound.then(|| compose(span, n, d)).flatten()
        })
        .collect()
}

/// The Bernstein coefficients of the C1 piecewise quadratic on the breaks `x` (0, one or two inner
/// ones, 1) that starts at `from` with slope `s0`, ends with slope `s1` and rises by `total`: its
/// slope is piecewise linear, and constant between two inner breaks.
fn quadratics(x: &[f64], from: f64, s0: f64, s1: f64, total: f64) -> Option<Vec<[f64; 3]>> {
    let widths: Vec<f64> = x
        .windows(2)
        .filter_map(|w| match w {
            &[a, b] => Some(b - a),
            _ => None,
        })
        .collect();
    let (first, last) = (*widths.first()?, *widths.last()?);
    let rest: f64 = widths
        .iter()
        .skip(1)
        .take(widths.len().checked_sub(2)?)
        .sum();
    let middle = (total - 0.5 * (s0 * first + s1 * last)) / (0.5 * (first + last) + rest);
    let mut at = from;
    let mut slope = s0;
    let mut out = Vec::with_capacity(widths.len());
    for (i, &w) in widths.iter().enumerate() {
        let (a, b) = (slope, if i + 1 == widths.len() { s1 } else { middle });
        let next = if i + 1 == widths.len() {
            from + total
        } else {
            at + 0.5 * (a + b) * w
        };
        out.push([at, at + 0.5 * a * w, next]);
        (at, slope) = (next, b);
    }
    Some(out)
}

/// The Bézier curve `D^p C(N / D)` at twice the degree `p` of `C`, the homogeneous points `span`,
/// for the quadratics `n` and `d`: the sum of `C_i binom(p, i) N^i (D - N)^(p - i)`. Where `N / D`
/// rises from 0 to 1 it is the same curve.
fn compose(span: &[Weighted], n: [f64; 3], d: [f64; 3]) -> Option<Vec<Weighted>> {
    let p = span.len().checked_sub(1)?;
    let ([n0, n1, n2], [d0, d1, d2]) = (n, d);
    let powers = |q: [f64; 3]| {
        let mut all = vec![vec![1.0]];
        for _ in 0..p {
            let next = product(all.last()?, &q)?;
            all.push(next);
        }
        Some(all)
    };
    let (ns, rests) = (powers(n)?, powers([d0 - n0, d1 - n1, d2 - n2])?);
    let mut out = vec![[0.0; 4]; 2 * p + 1];
    for (i, ((point, a), b)) in span.iter().zip(&ns).zip(rests.iter().rev()).enumerate() {
        let c = bezier::binomial(p, i)?;
        for (sum, t) in out.iter_mut().zip(product(a, b)?) {
            for (s, x) in sum.iter_mut().zip(point) {
                *s += c * t * x;
            }
        }
    }
    Some(out)
}

/// The product of two polynomials in Bernstein form. It divides the sum where
/// [`scx_num::binomial::bernstein_product`] divides each term, and stays apart for that: a span of
/// weight 1 gets its weights from here, [`super::folds`] and [`super::parted`] ask whether a weight
/// is exactly 1, and the last bit decides it.
fn product(a: &[f64], b: &[f64]) -> Option<Vec<f64>> {
    let (m, n) = (a.len().checked_sub(1)?, b.len().checked_sub(1)?);
    let mut out = vec![0.0; m + n + 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            let c = bezier::binomial(m, i)? * bezier::binomial(n, j)?;
            *out.get_mut(i + j)? += c * x * y;
        }
    }
    for (k, x) in out.iter_mut().enumerate() {
        *x /= bezier::binomial(m + n, k)?;
    }
    Some(out)
}

/// The least distance between neighbouring control points.
fn least_gap(spans: &[Vec<Weighted>]) -> f64 {
    let at = |&[x, y, z, w]: &Weighted| Point3::from_array([x / w, y / w, z / w]);
    spans
        .iter()
        .flat_map(|s| s.windows(2))
        .filter_map(|w| match w {
            [a, b] => Some(at(a).distance(at(b))),
            _ => None,
        })
        .fold(f64::INFINITY, f64::min)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// With `N` the identity and `D = 1` the composition is the span at twice its degree.
    #[test]
    fn composing_with_the_identity_elevates_the_degree() {
        let span = [
            [0.0, 0.0, 0.0, 1.0],
            [1.0, 2.0, 0.0, 1.0],
            [3.0, 2.0, 1.0, 1.0],
            [4.0, 0.0, 1.0, 1.0],
        ];
        let out = compose(&span, [0.0, 0.5, 1.0], [1.0; 3]).unwrap();
        let raised = bezier::elevate(&span, 3).unwrap();
        assert_eq!(out.len(), 7);
        for (a, b) in out.iter().flatten().zip(raised.iter().flatten()) {
            assert!((a - b).abs() < 1e-14, "{a} {b}");
        }
    }
}
