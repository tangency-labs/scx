// Written for solidcorex. Apache-2.0.
//! A NURBS curve that stops at an end along a straight line (rows `PF6392`, `PF6632`): its
//! end control point is held twice and the next two lie on one line through it, in the
//! stored numbers exactly.
//!
//! Such an end is a regular curve slowed to a stop: `C'` and `C'' x C'''` are zero there and
//! the radius of curvature has a limit. Off the line by any amount, one rounding included, the
//! end is a cusp, whose radius falls to zero at the stop. So a map that rounds each control
//! point on its own turns the first into the second. [`restore`] puts the image's points back
//! on one line and says how far that moves them; it changes no curve that is not such a stop.

use scx_num::expansion::Expansion;
use scx_num::interval::{Ivl, round_up};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;

use crate::shape_check::{add, cross_ivl, scale};

/// The first four control points inward from end `end` (0: start, 1: end), and where they are.
fn first_four(points: &[[f64; 3]], end: usize) -> Option<([usize; 4], [[f64; 3]; 4])> {
    let n = points.len();
    if n < 4 {
        return None;
    }
    let at = [0, 1, 2, 3].map(|k| if end == 0 { k } else { n - 1 - k });
    let [a, b, c, d] = at.map(|k| points.get(k).copied());
    Some((at, [a?, b?, c?, d?]))
}

/// Whether the stored numbers stop `c`, clamped there, at end `end` (0: start, 1: end) along a
/// straight line: the end's control point twice, then two more on one line through it, the first
/// of them not at it, all four of weight 1 with their homogeneous points the same numbers.
/// Decided exactly, with no tolerance.
///
/// The curve read is the homogeneous one, which is what is evaluated: a weight other than 1
/// rounds its products, and four points in line can then stand for a curve that does not stop.
/// With the four weights 1 the first three derivatives of the weight are zero there and those of
/// the curve are combinations of the third and the fourth point less the end's. So `C'` and
/// `C'' x C'''` are zero there exactly, whatever the knots. A quadratic has no third derivative:
/// its end's point twice and the third not at it, the three of weight 1, are such a stop. An end
/// whose first `p + 1` knots are not one is not at its control point, so it is none.
pub(crate) fn stops_straight(c: &NurbsCurve<3>, end: usize) -> bool {
    let (n, degree) = (c.points().len(), c.degree());
    // the derivatives at an end up to the third read this many points
    let read = (degree + 1).min(4);
    if degree < 2 || n < read || !clamped_at(c, end) {
        return false;
    }
    let as_stored = |k: usize| {
        let k = if end == 0 { k } else { n - 1 - k };
        match (c.weights(), c.weighted_points()) {
            (None, None) => true,
            (Some(w), Some(q)) => w.get(k) == Some(&1.0) && q.get(k) == c.points().get(k),
            _ => false,
        }
    };
    if !(0..read).all(as_stored) {
        return false;
    }
    if degree == 2 {
        let at = |k: usize| c.points().get(if end == 0 { k } else { n - 1 - k });
        return at(0) == at(1) && at(1) != at(2);
    }
    in_line(c.points(), end)
}

/// Whether end `end` (0: start, 1: end) of `c`, clamped there, stands for a stop along a straight
/// line as far as its control points were rounded (row `PF9038`): whether points no farther from
/// the stored ones than [`rounding`] can have `A` and `A' x A''` zero at the end (`A = w P' - w' P`,
/// `P` the weighted points about the end's). `false` is proved: no such points stop straight there,
/// so the speed or the turn left is the curve's own. `true` proves nothing: it may be real and that small, so
/// no caller may pass the end on it.
///
/// The derivatives at a clamped end are differences of the first control points inward over
/// the knots' spans. Read on the points widened to intervals, a difference is as wide as the
/// sum of what its points can move it, so the turn is held to the rounding by the curve's
/// degree, its size, its place and its weights together, and by no fixed number.
pub(crate) fn rounds_to_straight(c: &NurbsCurve<3>, end: usize) -> bool {
    let (p, n) = (c.degree(), c.points().len());
    if p < 2 || !clamped_at(c, end) {
        return false;
    }
    let knots = c.knots();
    let inward = |k: usize, len: usize| {
        if end == 0 {
            Some(k)
        } else {
            len.checked_sub(k + 1)
        }
    };
    let point = |k: usize| c.points().get(inward(k, n)?);
    let knot = |k: usize| knots.get(inward(k, knots.len())?).copied();
    let (Some(&o), Some(t)) = (point(0), knot(0)) else {
        return false;
    };
    // the homogeneous points about the end's, each as wide as its rounding
    let read = p.min(3) + 1;
    let mut rows = Vec::with_capacity(read);
    for k in 0..read {
        let Some(q) = point(k) else { return false };
        let w = match c.weights() {
            None => 1.0,
            Some(w) => match inward(k, n).and_then(|k| w.get(k)) {
                Some(&w) => w,
                None => return false,
            },
        };
        let r = rounding(c, q);
        let apart = |(&q, &o): (&f64, &f64)| Ivl::from(q) + Ivl::new(-r, r) - Ivl::from(o);
        let mut from_end = q.iter().zip(&o).map(apart);
        let (Some(x), Some(y), Some(z)) = (from_end.next(), from_end.next(), from_end.next())
        else {
            return false;
        };
        let w = Ivl::from(w);
        rows.push((scale(Vec3::new(x, y, z), w), w));
    }
    // the first of the k-th differences is the k-th derivative at the end, along the distance
    let zero = Ivl::from(0.0);
    let mut at = [(Vec3::new(zero, zero, zero), zero); 4];
    for (k, slot) in at.iter_mut().enumerate().take(read) {
        if let Some(&row) = rows.first() {
            *slot = row;
        }
        let mut next = Vec::with_capacity(read);
        for (i, pair) in rows.windows(2).enumerate() {
            let (&[(a, aw), (b, bw)], Some(u)) = (pair, knot(i + p + 1)) else {
                return false;
            };
            let rate = Ivl::from((p - k) as f64) / (Ivl::from(u) - Ivl::from(t));
            // the sign of the knots read from the far end, taken out
            let rate = if end == 0 { rate } else { zero - rate };
            next.push((
                scale(add(b, scale(a, Ivl::from(-1.0))), rate),
                (bw - aw) * rate,
            ));
        }
        rows = next;
    }
    // A = w P' - w' P, A' = w P'' - w'' P, A'' = w P''' + w' P'' - w'' P' - w''' P
    let [(h0, w0), (h1, w1), (h2, w2), (h3, w3)] = at;
    let less = |a: Vec3<Ivl>, b: Vec3<Ivl>| add(a, scale(b, Ivl::from(-1.0)));
    let a0 = less(scale(h1, w0), scale(h0, w1));
    let a1 = less(scale(h2, w0), scale(h0, w2));
    let a2 = less(
        add(scale(h3, w0), scale(h2, w1)),
        add(scale(h1, w2), scale(h0, w3)),
    );
    // a reading that is no number is not one proved off zero
    let may_vanish = |v: Vec3<Ivl>| [v.x, v.y, v.z].iter().all(|x| !(x.lo > 0.0 || x.hi < 0.0));
    may_vanish(a0) && may_vanish(cross_ivl(a1, a2))
}

/// How far each coordinate of the stored control point `q` of `c` may be from the number it was
/// rounded from: a unit roundoff of the point's size (its greatest coordinate: a small one is
/// often what is left of larger ones) for each rounding on its way there. A control point of a
/// curve of degree `p` comes of `p` blends of two points (de Casteljau's steps, the raises and
/// the products alike), the quotient by its weight where it has one, and a placement, whose
/// coordinate is a product and three sums: `p + 4`, and one more for a rational curve. Of
/// `PF2421`'s rib edges none is more than two such units off a straight stop.
pub(crate) fn rounding(c: &NurbsCurve<3>, q: &[f64; 3]) -> f64 {
    let size = q.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let steps = c.degree() + 4 + usize::from(c.weights().is_some());
    round_up(steps as f64 * (0.5 * f64::EPSILON) * size)
}

/// Whether the `p + 1` knots at end `end` are one, so the curve is at its control point there
/// and its derivatives are the control polygon's.
fn clamped_at(c: &NurbsCurve<3>, end: usize) -> bool {
    let (knots, p1) = (c.knots(), c.degree() + 1);
    let same = |k: &[f64]| k.first() == k.last();
    if end == 0 {
        knots.get(..p1).is_some_and(same)
    } else {
        let from = knots.len().checked_sub(p1);
        from.and_then(|f| knots.get(f..)).is_some_and(same)
    }
}

/// Whether of the first four of `points` inward from end `end` the first two are one point and
/// the next two are on one line through it, the first of them not at it, exactly.
fn in_line(points: &[[f64; 3]], end: usize) -> bool {
    let Some((_, [a, b, c, d])) = first_four(points, end) else {
        return false;
    };
    if a != b || a == c {
        return false;
    }
    let [ax, ay, az] = a;
    let from_end =
        |[x, y, z]: [f64; 3]| [(x, ax), (y, ay), (z, az)].map(|(p, o)| Expansion::difference(p, o));
    let ([cx, cy, cz], [dx, dy, dz]) = (from_end(c), from_end(d));
    let zero = |p: &Expansion, s: &Expansion, q: &Expansion, r: &Expansion| {
        p.mul(s).sub(&q.mul(r)).sign() == 0
    };
    zero(&cy, &dz, &cz, &dy) && zero(&cz, &dx, &cx, &dz) && zero(&cx, &dy, &cy, &dx)
}

/// The images `image` under `a` of `source`'s control points, each rounded on its own, put
/// back on one line at each end where `source` stops along one ([`stops_straight`]) and the
/// rounding took them off it. The bound of how far a control point moved, so of how far any
/// point of the curve did at its parameter (the weights are positive and kept); 0 where nothing
/// changed. Read once both ends are done, on the points as they are left against the map's own:
/// with fewer than eight points the ends share some, and one may move twice. An end whose image cannot be put on a line (its third point rounds to the end's)
/// is left as the map rounded it.
// perf: an exact test at each end of every NURBS edge of degree 3 up, and the points put back
// where it holds: a turned oloid 3.671M -> 3.751M instructions (+2.2%), its image turned again
// 3.667M -> 3.766M (+2.7%) (row PF6632).
pub(crate) fn restore(source: &NurbsCurve<3>, image: &mut [[f64; 3]], a: &Affine) -> f64 {
    // a quadratic's stop is two points that are one, and so are their images
    if source.degree() < 3 {
        return 0.0;
    }
    let mut mapped: Option<Vec<[f64; 3]>> = None;
    for end in [0, 1] {
        if !stops_straight(source, end) || in_line(image, end) {
            continue;
        }
        let (Some((_, from)), Some((at, rounded))) =
            (first_four(source.points(), end), first_four(image, end))
        else {
            continue;
        };
        let Some(line) = on_line(from, rounded, a) else {
            continue;
        };
        let other = in_line(image, 1 - end);
        mapped.get_or_insert_with(|| image.to_vec());
        put(image, at, line);
        // Fewer than eight points: the two ends share some. The second may move them only where
        // the first's stay on their line.
        if !in_line(image, end) || (other && !in_line(image, 1 - end)) {
            put(image, at, rounded);
        }
    }
    let off = |(p, q): (&[f64; 3], &[f64; 3])| (Point3::from(*p) - Point3::from(*q)).length();
    mapped.map_or(0.0, |own| {
        let most = image.iter().zip(&own).map(off).fold(0.0, f64::max);
        if most == 0.0 {
            0.0
        } else {
            round_up(most * (1.0 + 8.0 * f64::EPSILON))
        }
    })
}

/// Writes `points` at the places `at`.
fn put(image: &mut [[f64; 3]], at: [usize; 4], points: [[f64; 3]; 4]) {
    for (k, p) in at.into_iter().zip(points) {
        if let Some(slot) = image.get_mut(k) {
            *slot = p;
        }
    }
}

/// The stop `from` mapped by `a` onto one line exactly: the end twice, then `m` and `n` times
/// one step. Each coordinate is a whole multiple of a power of two of its own, wide enough to
/// hold it at each of the points, so the sums and the multiples are exact; the line needs only
/// `m` and `n` to be the same for the three. So a coordinate far from 0 does not coarsen the
/// others (row `PF6862`).
///
/// `n / m` is the ratio of the source's two distances along its line, by the convergent of its
/// continued fraction that moves the points least: a convergent is off by at most the fourth
/// point's distance over `m^2`, and the step's own rounding is carried `m` and `n` times.
fn on_line(from: [[f64; 3]; 4], rounded: [[f64; 3]; 4], a: &Affine) -> Option<[[f64; 3]; 4]> {
    let [o, _, c, d] = from.map(Point3::from);
    let (c, d) = (c - o, d - o);
    let largest = |v: Vec3| v.x.abs().max(v.y.abs()).max(v.z.abs());
    let along = |v: Vec3| {
        if c.x.abs() == largest(c) {
            v.x
        } else if c.y.abs() == largest(c) {
            v.y
        } else {
            v.z
        }
    };
    let ratio = along(d) / along(c);
    let third = a.apply_vec(c).to_array();
    let [end, ..] = rounded;
    let axes: [(f64, f64); 3] = [0, 1, 2].map(|k| {
        let [end, third]: [f64; 2] = [end, third].map(|v| v.get(k).copied().unwrap_or(f64::NAN));
        (end, third)
    });
    if !axes.iter().all(|(e, t)| e.is_finite() && t.is_finite()) {
        return None;
    }
    // Twice the spacing of the numbers of the coordinate's size; 0 where it is 0, or too small to
    // have one.
    let sizes = axes.map(|(end, third)| end.abs() + third.abs() * ratio.abs().max(1.0));
    // A size past the numbers has no grid, and is not a coordinate too small for one.
    if !sizes.iter().all(|s| s.is_finite()) {
        return None;
    }
    let grid = |size: f64| 2.0 * f64::EPSILON * power_of_two(size).unwrap_or(0.0);
    let [x, y, z] = axes;
    let [gx, gy, gz] = sizes.map(grid);
    let grids = [(x.1, gx), (y.1, gy), (z.1, gz)];
    let (m, n) = steps(ratio, &grids)?;
    let snap = |x: f64, grid: f64| {
        if grid > 0.0 {
            (x / grid).round() * grid
        } else {
            0.0
        }
    };
    let mut line = [[0.0; 3]; 4];
    for (k, ((end, third), (_, grid))) in axes.into_iter().zip(grids).enumerate() {
        let (end, step) = (snap(end, grid), snap(third / m, grid));
        for (p, times) in line.iter_mut().zip([0.0, 0.0, m, n]) {
            if let Some(slot) = p.get_mut(k) {
                *slot = end + step * times;
            }
        }
    }
    Some(line)
}

/// Whole numbers `m >= 1` and `n` with `n / m` near `ratio`, of its convergents the one that
/// moves the points least. Each of `axes` is the third point's distance `t` from the end along
/// one coordinate, and that coordinate's grid `g`: the fourth point is off there by at most
/// `|t| |ratio - n / m|`, and either by at most `max(m, |n|)` times the step's rounding, which is
/// at most half of `g` and at most the step `|t| / m` itself.
fn steps(ratio: f64, axes: &[(f64, f64); 3]) -> Option<(f64, f64)> {
    let length = |of: &dyn Fn(f64, f64) -> f64| {
        let sum: f64 = axes
            .iter()
            .map(|&(t, g)| {
                let v = of(t.abs(), g);
                v * v
            })
            .sum();
        sum.sqrt()
    };
    let reach = length(&|t, _| t);
    let (mut before, mut now) = ((0.0, 1.0), (1.0, ratio.floor()));
    let mut rest = ratio - ratio.floor();
    let mut best = None;
    // The denominators at least double every two steps. Every later one is at least `m`, and its
    // `times` at least itself, so along each axis it carries at least the lesser of `0.5 g m`
    // and `t`: once those cost more than the best found, no later one is better. Past
    // [`WHOLE`] a multiple is no longer held exactly.
    loop {
        let (m, n) = now;
        let times = n.abs().max(m);
        let carried = length(&|t, g| (0.5 * g).min(t / m) * times);
        let cost = reach * (ratio - n / m).abs() + carried;
        if !cost.is_finite() {
            break;
        }
        if best.is_none_or(|(least, _)| cost < least) {
            best = Some((cost, now));
        }
        let later = length(&|t, g| (0.5 * g * m).min(t));
        if rest == 0.0 || times > WHOLE || best.is_some_and(|(least, _)| later > least) {
            break;
        }
        let whole = (1.0 / rest).floor();
        rest = 1.0 / rest - whole;
        now = (whole * m + before.0, whole * n + before.1);
        before = (m, n);
    }
    best.map(|(_, s)| s)
}

/// `2^53`: every whole number up to it is an `f64`.
const WHOLE: f64 = 9_007_199_254_740_992.0;

/// The greatest power of two not above `x`; `None` where `x` is not a normal positive number.
fn power_of_two(x: f64) -> Option<f64> {
    const EXPONENT: u64 = 0x7ff0_0000_0000_0000;
    (x.is_normal() && x > 0.0).then(|| f64::from_bits(x.to_bits() & EXPONENT))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;
    use scx_nurbs::KnotVector;

    /// The cubic of eight points `p`, of weight 1 at both ends' four or `w` everywhere.
    fn cubic(p: &[[f64; 3]], w: Option<f64>) -> NurbsCurve<3> {
        let knots = vec![0., 0., 0., 0., 1., 2., 3., 4., 5., 5., 5., 5.];
        let weights = w.map(|w| vec![w; p.len()]);
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), p.to_vec(), weights).unwrap()
    }

    /// A stop of a net along `(3, -1, 2) k` at `(7, 5, -3)`, its third and fourth
    /// points `m` and `n` steps of `step` from the end.
    fn stop(step: f64, m: f64, n: f64) -> Vec<[f64; 3]> {
        let at = |k: f64| [7.0 + 3.0 * k * step, 5.0 - k * step, -3.0 + 2.0 * k * step];
        vec![
            at(0.0),
            at(0.0),
            at(m),
            at(n),
            [8.0, 9.0, 1.0],
            [2.0, 9.0, 1.0],
            [2.0, 7.0, 1.0],
            [1.0, 0.0, 3.0],
        ]
    }

    /// Row `PF6632`: a stop turned, moved, mirrored, scaled and stretched is a stop in the image's
    /// numbers, again after a second map, and is moved by under a hundredth of a resolution;
    /// a point off the line by one unit is not a stop and its image is the map's own.
    #[test]
    fn a_mapped_stop_is_a_stop() {
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
        let maps = [
            turn,
            Affine::translation(Vec3::new(900.0, -4000.0, 70.0)),
            Affine::translation(Vec3::new(1024.0, 0.0, 0.0)),
            Affine::translation(Vec3::new(0.1, 0.2, 0.3)),
            Affine::reflection(Point3::ORIGIN, Vec3::new(1.0, 1.0, 0.5)).unwrap(),
            Affine::uniform_scaling(Point3::ORIGIN, 25.4).unwrap(),
            Affine::uniform_scaling(Point3::ORIGIN, 1.0 / 3.0).unwrap(),
            Affine::from_axes(
                Vec3::new(1.1, 0.0, 0.2),
                Vec3::new(0.3, 0.7, 0.0),
                Vec3::new(0.0, 0.1, 1.9),
                Point3::new(0.3, 0.1, -0.7),
            ),
        ];
        let small = 1.0 / 1_048_576.0;
        let mut broken = 0;
        for (step, m, n) in [
            (0.125, 2.0, 5.0),
            (small, 4096.0, 14_763.0),
            (small, 1024.0, 0.0),
            (small, 1024.0, -511.0),
            (small, 3.0, 4_001.0),
        ] {
            for reversed in [false, true] {
                let mut points = stop(step, m, n);
                if reversed {
                    points.reverse();
                }
                let end = usize::from(reversed);
                assert!(stops_straight(&cubic(&points, None), end));
                assert!(stops_straight(&cubic(&points, Some(1.0)), end));
                assert!(!stops_straight(&cubic(&points, Some(1.3)), end));
                assert!(!stops_straight(&cubic(&points, None), 1 - end));
                for a in maps {
                    let mut from = points.clone();
                    for b in [a, turn] {
                        let plain: Vec<_> = from
                            .iter()
                            .map(|&p| b.apply(Point3::from(p)).to_array())
                            .collect();
                        let mut image = plain.clone();
                        let moved = restore(&cubic(&from, Some(1.0)), &mut image, &b);
                        let what = format!("{step:e} {m} {n} {reversed} {b:?}");
                        assert!(stops_straight(&cubic(&image, Some(1.0)), end), "{what}");
                        assert!(moved < 1e-7, "{what}: {moved:e}");
                        broken += usize::from(!in_line(&plain, end));
                        for (p, q) in image.iter().zip(&plain) {
                            let off = (Point3::from(*p) - Point3::from(*q)).length();
                            assert!(off <= moved, "{what}: {off:e} past {moved:e}");
                        }
                        from = image;
                    }
                }
            }
        }
        assert!(broken > 40, "the maps' own rounding broke {broken}");

        let mut points = stop(0.125, 2.0, 5.0);
        points[3][1] = points[3][1].next_up();
        assert!(!in_line(&points, 0));
        let mut image: Vec<_> = points
            .iter()
            .map(|&p| turn.apply(Point3::from(p)).to_array())
            .collect();
        let plain = image.clone();
        assert_eq!(
            restore(&cubic(&points, None), &mut image, &turn).to_bits(),
            0
        );
        assert_eq!(image, plain);
    }

    /// Seven points: the ends share the fourth, and both move it. The bound is of where it is
    /// left, not of the larger step, and the curve is at that point at its triple knot.
    #[test]
    fn a_point_both_ends_move_is_charged_for_both() {
        let knots = KnotVector::new(3, vec![0., 0., 0., 0., 0.5, 0.5, 0.5, 1., 1., 1., 1.]);
        let points = [6.0, 6.0, 12.0, 24.0, 30.0, 36.0, 36.0].map(|x| [x, x, 0.0]);
        let c = NurbsCurve::new(knots.unwrap(), points.to_vec(), None).unwrap();
        assert!(stops_straight(&c, 0) && stops_straight(&c, 1));
        let a = Affine::translation(Vec3::new(10.0 / 3.0, 4.0 / 3.0, 0.0));
        let plain = points.map(|p| a.apply(Point3::from(p)).to_array());
        let mut image = plain.to_vec();
        let moved = restore(&c, &mut image, &a);
        assert!(in_line(&image, 0) && in_line(&image, 1));
        let at_half = |p: Vec<[f64; 3]>| {
            let c = NurbsCurve::new(c.knot_vector().clone(), p, None).unwrap();
            Point3::from(c.point(0.5, scx_nurbs::Approach::Above).unwrap())
        };
        let off = (at_half(image.clone()) - at_half(plain.to_vec())).length();
        assert!(off > 1.5e-14, "the case no longer moves it twice: {off:e}");
        assert!(moved >= off && moved < 2.0 * off, "{moved:e} for {off:e}");
    }

    /// Row `PF6862`: far out along z the ends stay with the map's own points in x and y, whose
    /// numbers are fine there, and in z, where the line does not run. Turned out of the plane the
    /// line runs along z too, and the points move by a few of z's steps.
    #[test]
    fn a_far_coordinate_does_not_move_the_others() {
        let far = 68_719_476_736.0;
        let points = stop(0.125, 2.0, 5.0);
        let flat: Vec<_> = points.iter().map(|&[x, y, _]| [x, y, 2.0]).collect();
        let shift = Affine::translation(Vec3::new(1.0 / 3.0, 2.0 / 3.0, far));
        for (points, most) in [(flat, 1.0e-13), (points, 2.0e-4)] {
            let mut image: Vec<_> = points
                .iter()
                .map(|&p| shift.apply(Point3::from(p)).to_array())
                .collect();
            assert!(!in_line(&image, 0), "the shift's rounding breaks the line");
            let moved = restore(&cubic(&points, None), &mut image, &shift);
            assert!(in_line(&image, 0));
            assert!(moved > 0.0 && moved < most, "{moved:e}");
        }
    }

    /// Row `PF6862` (t2 1222lF): the end, the end, `V` and `r V` with `V` flat or leaning by
    /// `2^-40` along the far coordinate, whose numbers are `2^-16` apart: both images are flat
    /// there and off their line in x and y. The lean costs at most itself, whatever multiples
    /// carry it, so the search goes on to `r = 131073 / 65536` for both, and neither end moves.
    #[test]
    fn a_lean_too_small_to_show_does_not_end_the_search() {
        let r = 2.0 + 1.0 / 65_536.0;
        let far = 68_719_476_736.0;
        let shift = Affine::translation(Vec3::new(1.0 / 3.0, 2.0 / 3.0, far));
        for lean in [0.0, 1.0 / 1_099_511_627_776.0] {
            let points = [0.0, 0.0, 1.0, r].map(|k| [k, k, k * lean]);
            let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
            let c = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
            assert!(stops_straight(&c, 0) && !stops_straight(&c, 1));
            let plain = points.map(|p| shift.apply(Point3::from(p)).to_array());
            assert!(!in_line(&plain, 0), "the shift's rounding breaks the line");
            let mut image = plain.to_vec();
            let moved = restore(&c, &mut image, &shift);
            assert!(in_line(&image, 0));
            for k in [0, 3] {
                let off = (Point3::from(image[k]) - Point3::from(plain[k])).length();
                assert!(off <= moved && off < 1.0e-14, "{lean:e}, {k}: {off:e}");
            }
        }
    }

    /// A coordinate whose size is past the numbers has no grid. It is not taken for one too small
    /// to have any, which would put it at 0: the points stay as the map rounded them.
    #[test]
    fn a_size_past_the_numbers_is_not_put_at_zero() {
        let from = [[0.0; 3], [0.0; 3], [0.6, 0.5, 0.0], [1.2, 1.0, 0.0]];
        let map = Affine::from_axes(
            Vec3::new(1.0e308, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Point3::new(-1.0e308, 0.0, 0.0),
        );
        let rounded = from.map(|p| map.apply(Point3::from(p)).to_array());
        assert!(rounded.iter().flatten().all(|x| x.is_finite()));
        assert_eq!(on_line(from, rounded, &map), None);
    }

    /// The same points on knots not clamped at an end do not stop there: the curve is not at
    /// its end's control point, and the map's own image is kept.
    #[test]
    fn an_end_not_clamped_is_no_stop() {
        let points = stop(0.125, 2.0, 5.0);
        let open = vec![-3., -2., -1., 0., 1., 2., 3., 4., 5., 5., 5., 5.];
        let make = |p: &[[f64; 3]], knots: Vec<f64>| {
            NurbsCurve::new(KnotVector::new(3, knots).unwrap(), p.to_vec(), None).unwrap()
        };
        assert!(!stops_straight(&make(&points, open.clone()), 0));
        let shift = Affine::translation(Vec3::new(0.1, 0.2, 0.3));
        let plain: Vec<_> = points
            .iter()
            .map(|&p| shift.apply(Point3::from(p)).to_array())
            .collect();
        assert!(!in_line(&plain, 0), "the shift's rounding breaks the line");
        let mut image = plain.clone();
        let moved = restore(&make(&points, open.clone()), &mut image, &shift);
        assert_eq!((moved.to_bits(), &image), (0, &plain));
        // the other end of the same knots is clamped, and a stop there is one
        let back: Vec<_> = points.into_iter().rev().collect();
        assert!(stops_straight(&make(&back, open), 1));
    }
}
