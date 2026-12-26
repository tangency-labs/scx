// Written for solidcorex. Apache-2.0.
//! A traced polynomial cubic following a rational quartic (for example,
//! the boundary shared by unequal-radius cylinders). Their speeds can
//! differ enough to force repeated halvings with a linear correspondence.
//! Any correspondence into the same target interval suffices for the
//! one-sided distance. Prove one over the entire piece, or leave it to
//! the usual bend bound and subdivision.

use super::{Curve, Ivl, toward};
use scx_num::{interval::norm3_upper, taylor_model::TmN};
use scx_nurbs::{Approach, NurbsCurve};

type Model = TmN<5>;

// The cubic Bernstein polynomial at (1+t)/2 for t in [-1,1].
fn cubic([a, b, c, d]: [Ivl; 4]) -> Model {
    let three = Ivl::from(3.);
    let eighth = Ivl::from(0.125);
    Model::from_poly(
        &[
            (a + d + (b + c) * three) * eighth,
            (d - a + c - b) * three * eighth,
            (a - b + d - c) * three * eighth,
            (d - a + (b - c) * three) * eighth,
        ],
        Ivl::from(0.),
    )
}

// Likewise the quartic, composed with the quadratic correspondence.
// Model encloses the higher powers in its remainder.
fn quartic([a, b, c, d, e]: [Ivl; 5], s: Model) -> Model {
    let (two, four, six, r) = (
        Ivl::from(2.),
        Ivl::from(4.),
        Ivl::from(6.),
        Ivl::from(0.0625),
    );
    let q0 = (a + e + four * (b + d) + six * c) * r;
    let q1 = (e - a + two * (d - b)) * four * r;
    let q2 = (a + e - two * c) * six * r;
    let q3 = (e - a + two * (b - d)) * four * r;
    let q4 = (a + e - four * (b + d) + six * c) * r;
    (((s.scale(q4).add_ivl(q3) * s).add_ivl(q2) * s).add_ivl(q1) * s).add_ivl(q0)
}

/// A knot span with full multiplicity at both ends: the edge's stored control points there
/// are its Bernstein coefficients.
struct Span {
    /// `(w (P - o), w)`, each holding the stored numerators too: a curve is held both as
    /// `P` and as `w P`, which differ by a rounding.
    q: [[Ivl; 4]; 5],
    /// The span's first control point. Both curves are read from it, so a body far from the
    /// origin loses no digits in the products with the weights.
    o: [f64; 3],
    l: Ivl,
    r: Ivl,
}

// Reads only the span's five controls, even on a long curve.
fn controls(on: &NurbsCurve<3>, lo: f64, hi: f64) -> Option<Span> {
    let k = on.knot_vector().span(lo, Approach::Above).ok()?;
    let knots = on.knots();
    let left = *knots.get(k)?;
    let right = *knots.get(k + 1)?;
    if left > lo || right < hi || *knots.get(k - 3)? != left || *knots.get(k + 4)? != right {
        return None;
    }
    let o = *on.points().get(k - 4)?;
    let q = |index: usize| {
        let p = on.points().get(index)?;
        let h = on.weighted_points()?.get(index)?;
        let w = Ivl::from(*on.weights()?.get(index)?);
        let at = |i: usize| {
            let o = Ivl::from(*o.get(i)?);
            let from_point = w * (Ivl::from(*p.get(i)?) - o);
            Some(from_point.hull(Ivl::from(*h.get(i)?) - w * o))
        };
        Some([at(0)?, at(1)?, at(2)?, w])
    };
    Some(Span {
        q: [q(k - 4)?, q(k - 3)?, q(k - 2)?, q(k - 1)?, q(k)?],
        o,
        l: Ivl::from(left),
        r: Ivl::from(right),
    })
}

// The quadratic through sa, sm and sb stays within its endpoint
// interval if its middle Bernstein control does. Return it in the
// quartic's coordinates, mapping the full knot span [l,r] to [-1,1].
fn parameter(sa: f64, sm: f64, sb: f64, l: Ivl, r: Ivl) -> Option<Model> {
    let (lo, hi) = (sa.min(sb), sa.max(sb));
    let (sa, sb, sm) = (Ivl::from(sa), Ivl::from(sb), Ivl::from(sm));
    let ctrl = sm + sm - (sa + sb) * Ivl::from(0.5);
    if !(ctrl.lo >= lo && ctrl.hi <= hi) {
        return None;
    }
    let inv = Ivl::from(1.) / (r - l);
    Some(Model::from_poly(
        &[
            (sm + sm - l - r) * inv,
            (sb - sa) * inv,
            (sa + sb - sm - sm) * inv,
        ],
        Ivl::from(0.),
    ))
}

/// An upper bound on the distance from each point of `c` over `[ta, tb]` to `on` between
/// `sa` and `sb`; `None` where the curves are not of these kinds, the edge's piece is not
/// within one such [`Span`], or no bound is found.
pub(super) fn bound(
    c: &Curve,
    on: &Curve,
    (ta, sa): (f64, f64),
    (tb, sb): (f64, f64),
) -> Option<f64> {
    let (Curve::Nurbs(trace), Curve::Nurbs(edge)) = (c, on) else {
        return None;
    };
    if trace.degree() != 3
        || trace.is_rational()
        || edge.degree() != 4
        || !edge.is_rational()
        || sa == sb
        || !sa.is_finite()
        || !sb.is_finite()
    {
        return None;
    }
    let Span { q, o, l, r } = controls(edge, sa.min(sb), sa.max(sb))?;
    let sm = toward(on, c.point(ta + (tb - ta) * 0.5), sa + (sb - sa) * 0.5);
    let s = parameter(sa, sm, sb, l, r)?;
    let p = trace.bezier_points(ta, tb)?;
    let p: [[Ivl; 3]; 4] = p.try_into().ok()?;
    let p = p.map(|[x, y, z]| {
        [
            x - Ivl::from(o[0]),
            y - Ivl::from(o[1]),
            z - Ivl::from(o[2]),
        ]
    });
    let w = quartic(q.map(|v| v[3]), s);
    let weight = w.range();
    if !weight.is_finite() || weight.lo <= 0. {
        return None;
    }
    // Subtract in homogeneous coordinates before taking ranges,
    // keeping the common motion in the same variable on both sides.
    let residual = |a: [Ivl; 5], b: [Ivl; 4]| (quartic(a, s) - w * cubic(b)).range();
    let diff = [
        residual(q.map(|v| v[0]), p.map(|v| v[0])),
        residual(q.map(|v| v[1]), p.map(|v| v[1])),
        residual(q.map(|v| v[2]), p.map(|v| v[2])),
    ];
    if !diff.iter().all(|d| d.is_finite()) {
        return None;
    }
    let upper = (Ivl::from(norm3_upper(diff.map(Ivl::mag))) / Ivl::from(weight.lo)).hi;
    upper.is_finite().then_some(upper)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cross::{Halt, unbounded};
    use scx_num::budget::{Budget, Stop};
    use scx_nurbs::KnotVector;

    // x(t) = (3t + t^2)/4. The optional cubic bow vanishes at
    // both ends and the midpoint, where the correspondence is fitted.
    fn trace(bow: f64) -> Curve {
        let k = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let pts = vec![[0.; 3], [0.25, bow, 0.], [7. / 12., -bow, 0.], [1., 0., 0.]];
        Curve::Nurbs(NurbsCurve::new(k, pts, None).unwrap().into())
    }

    // x = (u + u^2)/(1 + u), u = (s - 2)/2, as a rational quartic.
    fn edge(reverse: bool) -> Curve {
        let k = KnotVector::new(4, vec![2., 2., 2., 2., 2., 4., 4., 4., 4., 4.]).unwrap();
        let mut pts = Vec::new();
        let mut weights = Vec::new();
        for i in 0..=4 {
            let j = f64::from(if reverse { 4 - i } else { i });
            let w = 1. + j / 4.;
            pts.push([(j / 4. + j * (j - 1.) / 12.) / w, 0., 0.]);
            weights.push(w);
        }
        Curve::Nurbs(NurbsCurve::new(k, pts, Some(weights)).unwrap().into())
    }

    #[test]
    fn homogeneous_controls_include_the_stored_numerators() {
        let k = KnotVector::new(4, vec![0., 0., 0., 0., 0., 1., 1., 1., 1., 1.]).unwrap();
        // The second coordinate vanishes on division by its weight.
        let edge =
            NurbsCurve::from_homogeneous(k, vec![[1., 1e-250, 0.]; 5], vec![1e100; 5]).unwrap();
        let span = controls(&edge, 0., 1.).unwrap();
        for [_, y, _, _] in span.q {
            assert!(y.lo <= 0. && y.hi >= 1e-250);
        }
    }

    #[test]
    fn uneven_speed_in_either_direction_takes_one_charged_piece() {
        let c = trace(0.);
        for reverse in [false, true] {
            let on = edge(reverse);
            let at = |t: f64| {
                let s = (3. + t) * t * 0.5;
                (t, if reverse { 4. - s } else { 2. + s })
            };
            for pairs in [[at(0.), at(1.)], [at(0.25), at(0.75)]] {
                assert!(bound(&c, &on, pairs[0], pairs[1]).unwrap() < 1e-9);
                let mut budget = Budget::new(1);
                let stop = Stop::new();
                let runs = unbounded(&c, &on, &pairs, false, 1e-9, &mut budget, &stop).unwrap();
                assert!(runs.is_empty());
                assert_eq!(budget.used(), 1);
                stop.set();
                let mut fresh = Budget::unlimited();
                assert!(matches!(
                    unbounded(&c, &on, &pairs, false, 1e-9, &mut fresh, &stop),
                    Err(Halt::Cancelled)
                ));
                assert_eq!(fresh.used(), 0);
            }
        }
    }

    #[test]
    fn coincidence_at_three_points_does_not_hide_a_bow() {
        let (c, on) = (trace(0.1), edge(false));
        let pairs = [(0., 2.), (1., 4.)];
        let upper = bound(&c, &on, pairs[0], pairs[1]).unwrap();
        for i in 0..=128 {
            let t = f64::from(i) / 128.;
            assert!((c.point(t) - on.point(2. + (3. + t) * t * 0.5)).length() <= upper);
        }
        let runs = unbounded(
            &c,
            &on,
            &pairs,
            false,
            0.01,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(runs.iter().any(|&(a, b)| a <= 0.25 && b >= 0.25));
    }

    #[test]
    fn curved_second_span_encloses_both_directions() {
        let k = KnotVector::new(
            4,
            vec![0., 0., 0., 0., 0., 2., 2., 2., 2., 4., 4., 4., 4., 4.],
        )
        .unwrap();
        let pts = vec![
            [-4., 0., 0.],
            [-3., 0., 0.],
            [-2., 0., 0.],
            [-1., 0., 0.],
            [0.; 3],
            [0.2, 0.01, 0.],
            [0.45, 0., 0.02],
            [0.7, -0.02, 0.],
            [1., 0., 0.],
        ];
        let weights = vec![1., 1., 1., 1., 1., 1.1, 0.9, 1.05, 1.];
        let on = Curve::Nurbs(NurbsCurve::new(k, pts, Some(weights)).unwrap().into());
        let c = trace(0.);
        assert!(bound(&c, &on, (0., 1.9), (1., 2.1)).is_none());
        for (sa, sb) in [(2., 4.), (4., 2.)] {
            let sm = toward(&on, c.point(0.5), 3.);
            let upper = bound(&c, &on, (0., sa), (1., sb)).unwrap();
            for i in 0..=128 {
                let t = f64::from(i) / 128.;
                let u = 2. * t - 1.;
                let s = sm + (sb - sa) * 0.5 * u + ((sa + sb) * 0.5 - sm) * u * u;
                assert!((c.point(t) - on.point(s)).length() <= upper);
            }
        }
    }

    #[test]
    fn no_extrapolation_or_crossing_an_internal_knot() {
        let c = trace(0.);
        let on = edge(false);
        assert!(bound(&c, &on, (0., 1.9), (1., 4.)).is_none());
        assert!(bound(&c, &on, (0., 2.), (1., 4.1)).is_none());
        assert!(bound(&c, &on, (0., 2.), (1., 2.)).is_none());
        assert!(parameter(2., 2.1, 4., Ivl::from(2.), Ivl::from(4.)).is_none());
        let k = KnotVector::new(4, vec![2., 2., 2., 2., 2., 3., 4., 4., 4., 4., 4.]).unwrap();
        let split = Curve::Nurbs(
            NurbsCurve::new(k, vec![[0.; 3]; 6], Some(vec![1.; 6]))
                .unwrap()
                .into(),
        );
        assert!(bound(&c, &split, (0., 2.), (1., 4.)).is_none());
        assert!(bound(&c, &split, (0., 2.), (1., 3.)).is_none());
    }

    /// A quarter of a turn about `z` leant off it, of radius 3, as a quartic whose weights run
    /// from 1 to `last`; the trace is the cubic through it at `t` = 0, 1/3, 2/3 and 1. `far` is
    /// where the arc's centre lies, and every weight is `scale` times as large.
    fn arc(last: f64, scale: f64, far: f64, reverse: bool) -> (Curve, Curve) {
        let (c, s) = (0.8, 0.6);
        let place = |x: f64, y: f64| [far + c * x, far + y, s * x - far];
        // The quadratic arc raised to a quartic, its parameter run by u / (u + m (1 - u)).
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let two = [[3., 0., 1.], [3. * h, 3. * h, h], [0., 3., 1.]];
        let raise = |a: &[[f64; 3]]| -> Vec<[f64; 3]> {
            let n = a.len();
            let part = |i: usize, k: usize| {
                let f = i as f64 / n as f64;
                let low = i.checked_sub(1).map_or(0., |j| a[j][k]);
                f * low + (1. - f) * a.get(i).map_or(0., |v| v[k])
            };
            (0..=n)
                .map(|i| [part(i, 0), part(i, 1), part(i, 2)])
                .collect()
        };
        let mut pts = Vec::new();
        let mut weights = Vec::new();
        for (i, [x, y, w]) in raise(&raise(&two)).into_iter().enumerate() {
            pts.push(place(x / w, y / w));
            weights.push(w * scale * scx_num::fmath::powf(last, i as f64 / 4.));
        }
        if reverse {
            pts.reverse();
            weights.reverse();
        }
        let k = KnotVector::new(4, vec![2., 2., 2., 2., 2., 4., 4., 4., 4., 4.]).unwrap();
        let on = Curve::Nurbs(NurbsCurve::new(k, pts, Some(weights)).unwrap().into());
        // The Hermite cubic of a quarter turn: within 3 * 2.8e-4 of the arc.
        let a = 3. * 0.552_284_75;
        let k = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let pts = [[3., 0.], [3., a], [a, 3.], [0., 3.]].map(|[x, y]| place(x, y));
        let c = Curve::Nurbs(NurbsCurve::new(k, pts.to_vec(), None).unwrap().into());
        (c, on)
    }

    #[test]
    fn the_bound_is_a_length_at_any_weight_and_place() {
        // The quarter turn's cubic is 3 * 2.73e-4 off its circle at the most.
        let off = 8.2e-4;
        for last in [0.5, 1., 2.] {
            for reverse in [false, true] {
                let ends = if reverse { (4., 2.) } else { (2., 4.) };
                let read = |scale: f64, far: f64| {
                    let (c, on) = arc(last, scale, far, reverse);
                    let upper = bound(&c, &on, (0., ends.0), (1., ends.1)).unwrap();
                    let worst = (0..=64)
                        .map(|i| {
                            let p = c.point(f64::from(i) / 64.);
                            let near = (0..=2048).map(|j| on.point(2. + f64::from(j) / 1024.));
                            near.map(|q| (p - q).length()).fold(f64::INFINITY, f64::min)
                        })
                        .fold(0., f64::max);
                    assert!(worst > 0.9 * off && worst <= upper, "{worst} {upper}");
                    upper
                };
                let near = read(1., 0.);
                for scale in [1e-6, 1e6] {
                    assert!((read(scale, 0.) - near).abs() < 1e-12);
                }
                for far in [1e4, 1e6] {
                    // Only the rounding of the controls there. Read from the origin instead,
                    // the bound of an uneven piece grows with the distance (77 at 1e4).
                    let moved = (read(1., far) - near).abs();
                    assert!(moved < 100. * f64::EPSILON * far, "{far:e} {moved:e}");
                }
            }
        }
    }

    #[test]
    fn a_bow_near_an_end_is_in_the_bound() {
        // Leaves the line only beside the start: the middle control of three is on it.
        let k = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let pts = vec![[0.; 3], [0.25, 0.01, 0.], [7. / 12., 0., 0.], [1., 0., 0.]];
        let c = Curve::Nurbs(NurbsCurve::new(k, pts, None).unwrap().into());
        let upper = bound(&c, &edge(false), (0., 2.), (1., 4.)).unwrap();
        // 3 t (1 - t)^2 / 100 at its largest, t = 1/3.
        assert!(upper >= 0.01 * 4. / 9., "{upper}");
    }
}
