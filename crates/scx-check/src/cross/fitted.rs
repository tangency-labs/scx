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

// A span with full knot multiplicity at both ends already has
// Bernstein controls. Read only these five, even on a long curve.
fn controls(on: &NurbsCurve<3>, lo: f64, hi: f64) -> Option<([[Ivl; 4]; 5], Ivl, Ivl)> {
    let k = on.knot_vector().span(lo, Approach::Above).ok()?;
    let knots = on.knots();
    let left = *knots.get(k)?;
    let right = *knots.get(k + 1)?;
    if left > lo || right < hi || *knots.get(k - 3)? != left || *knots.get(k + 4)? != right {
        return None;
    }
    let q = |index: usize| {
        let &[x, y, z] = on.points().get(index)?;
        let &[qx, qy, qz] = on.weighted_points()?.get(index)?;
        let w = Ivl::from(*on.weights()?.get(index)?);
        // With homogeneous input the stored numerator can differ
        // from the product after division and rounding.
        let enclose = |p, q| (Ivl::from(p) * w).hull(Ivl::from(q));
        Some([enclose(x, qx), enclose(y, qy), enclose(z, qz), w])
    };
    Some((
        [q(k - 4)?, q(k - 3)?, q(k - 2)?, q(k - 1)?, q(k)?],
        Ivl::from(left),
        Ivl::from(right),
    ))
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
    let (q, l, r) = controls(edge, sa.min(sb), sa.max(sb))?;
    let sm = toward(on, c.point(ta + (tb - ta) * 0.5), sa + (sb - sa) * 0.5);
    let s = parameter(sa, sm, sb, l, r)?;
    let p = trace.bezier_points(ta, tb)?;
    let p: [[Ivl; 3]; 4] = p.try_into().ok()?;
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
        let (q, _, _) = controls(&edge, 0., 1.).unwrap();
        for [_, y, _, _] in q {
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
}
