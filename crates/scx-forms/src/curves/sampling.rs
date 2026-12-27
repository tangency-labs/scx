// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/form_curves/sampling.rs`
// (pin 08ddd4cd09), which has no upstream.
// Changes: the spline is a `NurbsCurve` and the path `Point3`s; the pin's outward `Interval`
// is `Ivl` with its `*_ulp` operations (a product with an exact 1 and a quotient `x / x` are
// exact there, where the pin widened them by an ulp); the pin's `ray_tensor::halve_curve` is
// the local `halve`, its enclosed de Casteljau halving.
//! A bounded polygon of a positive-weight spline. Each subcurve lies in
//! its Euclidean Bézier control hull, and distance to a chord is convex.

use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::parameter_line::homogeneous_points;

/// The largest degree sampled (the pin's `MAX_DEGREE`).
const MAX_DEGREE: usize = 16;
/// The most controls and stations (the pin's `MAX_POINTS`).
const MAX_POINTS: usize = 32_768;
/// The work budget of one sampling (the pin's `MAX_WORK`).
const MAX_WORK: usize = 8_000_000;
/// The deepest halving (the pin's `MAX_DEPTH`).
const MAX_DEPTH: usize = 20;
/// The baseline stations per trimmed edge, including straight sections (the pin's eight).
const BASELINE: u8 = 8;

/// An enclosed homogeneous control.
type Control = [Ivl; 4];

/// Approximate the rational spline `curve` over `range` by a path with a complete-curve
/// chord-deviation bound. The output includes both ends and knot crossings, and runs from
/// `range[0]` to `range[1]` (reversed where `range[0]` is the larger).
///
/// `None` for a degree past 16, more than 32768 controls, a `limit` outside `2..=32768`, a
/// tolerance not positive and finite, a range outside the domain or holding a
/// discontinuity, or a path the limit, the depth or the work cannot hold.
#[must_use]
pub fn chord_samples(
    curve: &NurbsCurve<3>,
    range: [f64; 2],
    tolerance: f64,
    limit: usize,
) -> Option<Vec<Point3>> {
    let degree = curve.degree();
    let knots = curve.knots();
    let controls = homogeneous_points(curve);
    if !(1..=MAX_DEGREE).contains(&degree)
        || !(degree + 1..=MAX_POINTS).contains(&controls.len())
        || knots.len() != controls.len() + degree + 1
        || !(2..=MAX_POINTS).contains(&limit)
        || !tolerance.is_finite()
        || tolerance <= 0.0
        || knots.iter().any(|x| !x.is_finite())
        || knots
            .windows(2)
            .any(|window| matches!(window, [a, b] if a > b))
        || controls
            .iter()
            .any(|&[x, y, z, w]| w <= 0.0 || [x, y, z, w].iter().any(|v| !v.is_finite()))
    {
        return None;
    }
    let reversed = range[0] > range[1];
    let [start, end] = if reversed {
        [range[1], range[0]]
    } else {
        range
    };
    if !(*knots.get(degree)? <= start && start < end && end <= *knots.get(controls.len())?) {
        return None;
    }
    if knots.chunk_by(|a, b| a == b).any(|run| {
        run.len() > degree && run.first().is_some_and(|&knot| start < knot && knot < end)
    }) {
        return None;
    }
    let tolerance_squared = Ivl::from(tolerance).mul_ulp(Ivl::from(tolerance)).lo;
    let mut output = Vec::new();
    let mut work = MAX_WORK;
    for i in degree..controls.len() {
        let a = start.max(*knots.get(i)?);
        let b = end.min(*knots.get(i + 1)?);
        if a >= b {
            continue;
        }
        // Keep a baseline of eight stations on the trimmed edge, including
        // straight sections, so the path builder has the customary density.
        let stations =
            (1..BASELINE).map(|k| start + (end - start) * (f64::from(k) / f64::from(BASELINE)));
        let boundaries = stations
            .filter(|t| a < *t && *t < b)
            .chain(core::iter::once(b));
        let span = Span {
            controls: controls.get(i - degree..=i)?,
            knots,
            index: i,
            degree,
        };
        let mut lo = a;
        for hi in boundaries {
            if hi <= lo {
                continue;
            }
            let control = span.bezier(lo, hi, &mut work)?;
            let begin = euclidean(*control.first()?)?;
            if output.is_empty() {
                output.push(point(begin)?);
            }
            let mut stack = vec![(control, 0)];
            while let Some((control, depth)) = stack.pop() {
                let a = *output.last()?;
                let b = point(euclidean(*control.last()?)?)?;
                work = work.checked_sub(control.len())?;
                if control
                    .iter()
                    .all(|&h| euclidean(h).is_some_and(|p| near_chord(p, a, b, tolerance_squared)))
                {
                    if output.len() == limit {
                        return None;
                    }
                    output.push(b);
                } else {
                    if depth == MAX_DEPTH || output.len() + stack.len() + 2 > limit {
                        return None;
                    }
                    let [left, right] = halve(&control, &mut work)?;
                    stack.push((right, depth + 1));
                    stack.push((left, depth + 1));
                }
            }
            lo = hi;
        }
    }
    if reversed {
        output.reverse();
    }
    (output.len() >= 2).then_some(output)
}

struct Span<'a> {
    controls: &'a [[f64; 4]],
    knots: &'a [f64],
    index: usize,
    degree: usize,
}

impl Span<'_> {
    /// The enclosed Bézier controls of the span over `[a, b]`, by blossoming.
    fn bezier(&self, a: f64, b: f64, work: &mut usize) -> Option<Vec<Control>> {
        let p = self.degree;
        *work = work.checked_sub((p + 1).pow(3))?;
        let unit = Ivl::new(0.0, 1.0);
        (0..=p)
            .map(|split| {
                // Ordered blossom arguments: p-split copies of a, then split copies of b.
                let mut values: Vec<Control> =
                    self.controls.iter().map(|c| c.map(Ivl::from)).collect();
                for level in 1..=p {
                    let t = if level <= p - split { a } else { b };
                    for i in (level..=p).rev() {
                        let k = self.index - p + i;
                        let lo = *self.knots.get(k)?;
                        let hi = *self.knots.get(k + p - level + 1)?;
                        if !(lo <= t && t <= hi && lo < hi) {
                            return None;
                        }
                        let alpha = Ivl::from(t)
                            .sub_ulp(Ivl::from(lo))
                            .div_ulp(Ivl::from(hi).sub_ulp(Ivl::from(lo)))
                            .meet(unit)?;
                        let inverse = Ivl::from(1.0).sub_ulp(alpha).meet(unit)?;
                        let x = *values.get(i - 1)?;
                        let y = values.get_mut(i)?;
                        for (x, y) in x.into_iter().zip(y.iter_mut()) {
                            *y = x.mul_ulp(inverse).add_ulp(y.mul_ulp(alpha));
                        }
                    }
                }
                values.last().copied()
            })
            .collect()
    }
}

/// The enclosed de Casteljau halves of a Bézier piece at `1/2` (the pin's
/// `ray_tensor::halve_curve`, with its work charge `8 n^2`).
fn halve(controls: &[Control], work: &mut usize) -> Option<[Vec<Control>; 2]> {
    let count = controls.len();
    if !(2..=MAX_DEGREE + 1).contains(&count) {
        return None;
    }
    *work = work.checked_sub(8 * count * count)?;
    let half = Ivl::from(0.5);
    let complement = Ivl::from(1.0).sub_ulp(half);
    let mut row = controls.to_vec();
    let mut left = Vec::with_capacity(count);
    let mut right = Vec::with_capacity(count);
    left.push(*row.first()?);
    right.push(*row.last()?);
    for level in 1..count {
        let n = count - level;
        for i in 0..n {
            let b = *row.get(i + 1)?;
            let a = row.get_mut(i)?;
            for (a, b) in a.iter_mut().zip(b) {
                *a = a.mul_ulp(complement).add_ulp(b.mul_ulp(half));
            }
        }
        left.push(*row.first()?);
        right.push(*row.get(n - 1)?);
    }
    right.reverse();
    Some([left, right])
}

fn euclidean([x, y, z, w]: Control) -> Option<[Ivl; 3]> {
    if w.lo <= 0.0 {
        return None;
    }
    let p = [x, y, z].map(|coordinate| coordinate.div_ulp(w));
    p.iter().all(|value| value.is_finite()).then_some(p)
}

/// The midpoint of an enclosure, without overflow for finite ends (the pin's
/// `Interval::midpoint`).
fn midpoint(x: Ivl) -> f64 {
    x.lo * 0.5 + x.hi * 0.5
}

fn point(p: [Ivl; 3]) -> Option<Point3> {
    let p = p.map(midpoint);
    p.iter()
        .all(|x| x.is_finite())
        .then(|| Point3::from_array(p))
}

fn near_chord(p: [Ivl; 3], a: Point3, b: Point3, tolerance_squared: f64) -> bool {
    let Some(approximate) = point(p) else {
        return false;
    };
    let direction: Vec3 = b - a;
    let length_squared = direction.length_squared();
    let t = if length_squared > 0.0 {
        ((approximate - a).dot(direction) / length_squared).clamp(0.0, 1.0)
    } else {
        0.0
    };
    if !t.is_finite() {
        return false;
    }
    // The floating calculation only proposes a point on the chord. Qualify
    // distance to that point with outward arithmetic, including both endpoints.
    let a = a.to_array().map(Ivl::from);
    let b = b.to_array().map(Ivl::from);
    let squared =
        p.into_iter()
            .zip(a.into_iter().zip(b))
            .fold(Ivl::from(0.0), |sum, (x, (a, b))| {
                let delta = x.sub_ulp(a.add_ulp(b.sub_ulp(a).mul_ulp(Ivl::from(t))));
                let bound = Ivl::from(delta.lo.abs().max(delta.hi.abs()));
                sum.add_ulp(bound.mul_ulp(bound))
            });
    squared.is_finite() && squared.hi <= tolerance_squared
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;

    fn curve(degree: usize, knots: &[f64], controls: &[[f64; 4]]) -> NurbsCurve<3> {
        let k = KnotVector::new(degree, knots.to_vec()).unwrap();
        let weighted = controls.iter().map(|c| [c[0], c[1], c[2]]).collect();
        let weights = controls.iter().map(|c| c[3]).collect();
        NurbsCurve::from_homogeneous(k, weighted, weights).unwrap()
    }

    #[test]
    fn a_cubic_with_midpoint_on_the_chord_still_splits_to_resolve_both_lobes() {
        let knots = [0., 0., 0., 0., 1., 1., 1., 1.];
        let controls = [
            [0., 0., 0., 1.],
            [0., 10., 0., 1.],
            [1., -10., 0., 1.],
            [1., 0., 0., 1.],
        ];
        let c = curve(3, &knots, &controls);
        let path = chord_samples(&c, [0., 1.], 0.001, 2048).unwrap();
        assert!(path.len() > 9);
        assert!(path.iter().any(|p| p.y > 2.5) && path.iter().any(|p| p.y < -2.5));
        assert!(chord_samples(&c, [0., 1.], 0.001, 9).is_none());
    }

    #[test]
    fn rational_line_samples_respect_trim_and_direction() {
        let knots = [0., 0., 1., 1.];
        let controls = [[0., 0., 0., 1.], [2., 0., 0., 2.]];
        let c = curve(1, &knots, &controls);
        let path = chord_samples(&c, [0.75, 0.25], 0.001, 9).unwrap();
        assert_eq!(path.len(), 9);
        assert!((path.first().unwrap().x - 6.0 / 7.0).abs() < 1e-14);
        assert!((path.last().unwrap().x - 0.4).abs() < 1e-14);
        assert!(path.windows(2).all(|p| matches!(p, [a, b] if a.x > b.x)));
    }
}
