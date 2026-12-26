// Written for solidcorex. Apache-2.0.
//! Truth tests for NURBS evaluation, knots and compatible curves (research 81, TP-curve-a;
//! 02 §8.5): a common knot vector is the union of the curves' at the highest multiplicity, a
//! lower degree is raised with its corners kept, a corner has two sides, a joint is read from
//! each side as the pieces themselves, a rational quarter circle has the circle's derivatives,
//! the derivative rows above the degree are zero, empty and broken knot vectors are refused,
//! a degree-17 Bezier extends as its polynomial, and tiny coordinates are enclosed. Every
//! expected value is a closed form or an invariant; none is read from the pin or from an
//! earlier run of scx.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve, NurbsError};

const W: f64 = core::f64::consts::FRAC_1_SQRT_2;

fn curve3(p: usize, knots: &[f64]) -> NurbsCurve<3> {
    let n = knots.len() - p - 1;
    let points = (0..n)
        .map(|i| [i as f64, 0.5 * ((i * i) % 7) as f64, ((3 * i) % 5) as f64])
        .collect();
    NurbsCurve::new(KnotVector::new(p, knots.to_vec()).unwrap(), points, None).unwrap()
}

fn close3(a: [f64; 3], b: [f64; 3], tol: f64) -> bool {
    (0..3).all(|k| (a[k] - b[k]).abs() <= tol * (1.0 + b[k].abs()))
}

/// Three quadratics with different inner knots and multiplicities share the union of the
/// knots, each at the largest multiplicity any of them has; every curve stays itself.
#[test]
fn common_knots_are_the_union_at_the_highest_multiplicity() {
    let curves = [
        curve3(2, &[0.0, 0.0, 0.0, 0.2, 0.5, 0.5, 1.0, 1.0, 1.0]),
        curve3(2, &[0.0, 0.0, 0.0, 0.3, 0.3, 0.5, 1.0, 1.0, 1.0]),
        curve3(2, &[0.0, 0.0, 0.0, 0.2, 0.2, 0.7, 1.0, 1.0, 1.0]),
    ];
    let cc = CompatibleCurves::from_curves(&curves).unwrap();
    // 0.2 twice (the third), 0.3 twice (the second), 0.5 twice (the first), 0.7 once.
    assert_eq!(
        cc.knot_vector().knots(),
        [
            0.0, 0.0, 0.0, 0.2, 0.2, 0.3, 0.3, 0.5, 0.5, 0.7, 1.0, 1.0, 1.0
        ]
    );
    assert_eq!(cc.degree(), 2);
    for (i, src) in curves.iter().enumerate() {
        let c = cc.curve(i).unwrap();
        for k in 0..=40 {
            let u = f64::from(k) / 40.0;
            let want = src.point(u, Approach::Above).unwrap();
            let got = c.point(u, Approach::Above).unwrap();
            assert!(
                close3(got, want, 1e-12),
                "curve {i} at {u}: {got:?} {want:?}"
            );
        }
    }
}

/// A polyline of degree 1 and a quadratic share a quadratic knot vector: the line's one inner
/// knot, a corner, becomes a double knot (a corner at degree 2 is a knot of multiplicity 2), and
/// the raised line still has its two slopes at it.
#[test]
fn a_lower_degree_curve_is_raised_with_its_corner_kept() {
    let line = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
        None,
    )
    .unwrap();
    let quad = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 1.0, 0.0], [1.0, 2.0, 0.0], [2.0, 1.0, 0.0]],
        None,
    )
    .unwrap();
    let cc = CompatibleCurves::from_curves(&[line.clone(), quad]).unwrap();
    assert_eq!(cc.degree(), 2);
    assert_eq!(
        cc.knot_vector().knots(),
        [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]
    );
    let raised = cc.curve(0).unwrap();
    for k in 0..=40 {
        let u = f64::from(k) / 40.0;
        let want = line.point(u, Approach::Above).unwrap();
        assert!(close3(
            raised.point(u, Approach::Above).unwrap(),
            want,
            1e-13
        ));
    }
    // The segments' slopes: (1,1,0) over [0, 1/2], (1,-1,0) over [1/2, 1], per unit of u.
    let below = raised.derivs::<2>(0.5, Approach::Below).unwrap();
    let above = raised.derivs::<2>(0.5, Approach::Above).unwrap();
    assert!(close3(below[0], [1.0, 1.0, 0.0], 1e-13));
    assert!(close3(above[0], [1.0, 1.0, 0.0], 1e-13));
    assert!(close3(below[1], [2.0, 2.0, 0.0], 1e-12), "{below:?}");
    assert!(close3(above[1], [2.0, -2.0, 0.0], 1e-12), "{above:?}");
}

/// A corner of a degree-1 curve has two sides: the point is the same and the first derivative
/// is that of the segment asked for.
#[test]
fn a_corner_has_two_sides() {
    let c = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        None,
    )
    .unwrap();
    let left = c.derivs::<2>(1.0, Approach::Below).unwrap();
    let right = c.derivs::<2>(1.0, Approach::Above).unwrap();
    assert_eq!(left[0], [1.0, 0.0, 0.0]);
    assert_eq!(right[0], [1.0, 0.0, 0.0]);
    assert_eq!(left[1], [1.0, 0.0, 0.0]);
    assert_eq!(right[1], [0.0, 1.0, 0.0]);
    // Away from the corner the side does not matter.
    for u in [0.25, 1.75] {
        assert_eq!(
            c.derivs::<2>(u, Approach::Below).unwrap(),
            c.derivs::<2>(u, Approach::Above).unwrap()
        );
    }
}

fn quarter(from: [f64; 2], corner: [f64; 2], to: [f64; 2]) -> NurbsCurve<2> {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![from, corner, to],
        Some(vec![1.0, W, 1.0]),
    )
    .unwrap()
}

/// Two quarter circles of the unit circle joined at a double knot: read from each side of the
/// joint, to the third derivative, the curve gives the derivatives of the piece on that side (the
/// first from its end, the second from its start, a unit of parameter apart).
#[test]
fn a_joint_is_read_from_each_side_to_the_third_derivative() {
    let first = quarter([1.0, 0.0], [1.0, 1.0], [0.0, 1.0]);
    let second = quarter([0.0, 1.0], [-1.0, 1.0], [-1.0, 0.0]);
    let joined = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [-1.0, 1.0], [-1.0, 0.0]],
        Some(vec![1.0, W, 1.0, W, 1.0]),
    )
    .unwrap();
    let left = joined.derivs::<4>(1.0, Approach::Below).unwrap();
    let right = joined.derivs::<4>(1.0, Approach::Above).unwrap();
    let want_left = first.derivs::<4>(1.0, Approach::Below).unwrap();
    let want_right = second.derivs::<4>(0.0, Approach::Above).unwrap();
    for k in 0..4 {
        for d in 0..2 {
            let scale = 1.0 + want_left[k][d].abs();
            assert!(
                (left[k][d] - want_left[k][d]).abs() <= 1e-10 * scale,
                "left, derivative {k}: {:?} {:?}",
                left[k],
                want_left[k]
            );
            let scale = 1.0 + want_right[k][d].abs();
            assert!(
                (right[k][d] - want_right[k][d]).abs() <= 1e-10 * scale,
                "right, derivative {k}: {:?} {:?}",
                right[k],
                want_right[k]
            );
        }
    }
    // The point is on the circle at the joint and the whole way round.
    for k in 0..=32 {
        let u = 2.0 * f64::from(k) / 32.0;
        let p = joined.point(u, Approach::Above).unwrap();
        assert!((p[0].hypot(p[1]) - 1.0).abs() < 1e-14, "{u}: {p:?}");
    }
}

/// The rational quadratic quarter of the unit circle has, at the ends, the end tangents of the
/// closed form `C'(0) = 2 w (P1 - P0) = (0, sqrt 2)` and `C'(1) = 2 w (P2 - P1) = (-sqrt 2, 0)`,
/// and everywhere the circle's curvature 1 and its points on the circle.
#[test]
fn a_rational_quarter_circle_has_the_circles_ends_and_curvature() {
    let c = quarter([1.0, 0.0], [1.0, 1.0], [0.0, 1.0]);
    let s = core::f64::consts::SQRT_2;
    let at0 = c.derivs::<3>(0.0, Approach::Above).unwrap();
    let at1 = c.derivs::<3>(1.0, Approach::Below).unwrap();
    assert!((at0[0][0] - 1.0).abs() < 1e-15 && at0[0][1].abs() < 1e-15);
    assert!(
        at0[1][0].abs() < 1e-14 && (at0[1][1] - s).abs() < 1e-14,
        "{at0:?}"
    );
    assert!(at1[0][0].abs() < 1e-15 && (at1[0][1] - 1.0).abs() < 1e-15);
    assert!(
        (at1[1][0] + s).abs() < 1e-14 && at1[1][1].abs() < 1e-14,
        "{at1:?}"
    );
    for k in 0..=20 {
        let u = f64::from(k) / 20.0;
        let [p, d1, d2] = c.derivs::<3>(u, Approach::Above).unwrap();
        assert!((p[0].hypot(p[1]) - 1.0).abs() < 1e-14, "{u}");
        let speed = d1[0].hypot(d1[1]);
        let curvature = (d1[0] * d2[1] - d1[1] * d2[0]).abs() / speed.powi(3);
        assert!((curvature - 1.0).abs() < 1e-12, "{u}: {curvature}");
        // The tangent is perpendicular to the radius.
        assert!((p[0] * d1[0] + p[1] * d1[1]).abs() < 1e-13 * speed, "{u}");
    }
}

/// The derivative rows of the basis above the degree are zero, each row has `p + 1` entries, the
/// row after the last asked for is absent, and the first row sums to one and the rest to zero.
#[test]
fn the_derivative_rows_above_the_degree_are_zero() {
    for (p, knots) in [
        (3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]),
        (
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.5, 0.5, 0.7, 1.0, 1.0, 1.0, 1.0],
        ),
        (1, vec![0.0, 0.0, 1.0, 1.0]),
    ] {
        let kv = KnotVector::new(p, knots).unwrap();
        for side in [Approach::Below, Approach::Above] {
            for u in [0.0, 0.42, 0.5, 1.0] {
                let d = kv.basis_derivs::<20>(u, side).unwrap();
                for k in 0..20 {
                    assert_eq!(d.row(k).unwrap().len(), p + 1, "p {p} u {u} row {k}");
                    let sum: f64 = d.row(k).unwrap().iter().sum();
                    if k == 0 {
                        assert!((sum - 1.0).abs() < 1e-14);
                    } else if k <= p {
                        assert!(sum.abs() < 1e-8, "p {p} u {u} row {k}: {sum}");
                    } else {
                        assert!(d.row(k).unwrap().iter().all(|&v| v == 0.0));
                    }
                }
                assert!(d.row(20).is_none());
            }
        }
    }
}

/// Knot vectors with no domain are refused, in every degree; clamped ones of every shape are
/// accepted with their domain at the end knots; a knot count or a repeat past the degree and a
/// decreasing knot are refused; an interior knot of multiplicity `p + 1` makes the knot vector
/// a break, which a curve refuses; and a knot raised past the degree by any number of insertions
/// is refused without overflow.
#[test]
fn knot_vectors_of_no_domain_are_refused_and_clamped_ones_are_accepted() {
    for (p, knots) in [
        (3, vec![2.0; 8]),
        (1, vec![2.0, 2.0, 2.0, 2.0]),
        (2, vec![0.0; 6]),
    ] {
        // All knots equal: past the multiplicity a clamped end can have, or no domain.
        assert!(
            matches!(
                KnotVector::new(p, knots),
                Err(NurbsError::Multiplicity { .. } | NurbsError::EmptyDomain { .. })
            ),
            "degree {p}"
        );
    }
    // An interior knot pair at the end of a vector of degree 1 leaves no domain.
    for (p, knots) in [
        (1, vec![0.0, 1.0, 1.0, 2.0]),
        (2, vec![0.0, 1.0, 2.0, 2.0, 3.0, 4.0]),
    ] {
        assert!(
            matches!(
                KnotVector::new(p, knots),
                Err(NurbsError::EmptyDomain { .. })
            ),
            "degree {p}"
        );
    }
    assert!(KnotVector::new(1, vec![f64::NAN, f64::NAN, f64::NAN, f64::NAN]).is_err());
    for (p, knots, lo, hi) in [
        (1, vec![0.0, 0.0, 1.0, 1.0], 0.0, 1.0),
        (2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0], 0.0, 1.0),
        (3, vec![0.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0, 2.0], 0.0, 2.0),
        (2, vec![1.0, 1.0, 1.0, 4.0, 5.0, 5.0, 5.0], 1.0, 5.0),
    ] {
        let kv = KnotVector::new(p, knots).unwrap();
        assert!(kv.is_clamped());
        assert_eq!(kv.ends(), (lo, hi));
        assert_eq!((kv.domain().min(), kv.domain().max()), (lo, hi));
        // Degree 0 is not a degree here (the pin accepts the one-span constant).
    }
    assert!(KnotVector::new(0, vec![0.0, 1.0]).is_err());
    // A degree past the largest the routines handle is a Degree error, however well clamped.
    let high = scx_nurbs::MAX_DEGREE + 1;
    let mut knots = vec![0.0; high + 1];
    knots.extend(vec![1.0; high + 1]);
    assert!(matches!(
        KnotVector::new(high, knots),
        Err(NurbsError::Degree { .. })
    ));
    // A decreasing knot, and an interior knot of multiplicity p + 2.
    assert!(matches!(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 2.0, 1.0, 3.0, 3.0, 3.0]),
        Err(NurbsError::KnotsDecrease { .. })
    ));
    assert!(KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0]).is_err());
    // Not clamped: allowed as a vector, and said so.
    assert!(
        !KnotVector::new(2, (0..6).map(f64::from).collect())
            .unwrap()
            .is_clamped()
    );
    // An interior knot of multiplicity p + 1 is a break: the knot vector, not a curve.
    let broken = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0];
    let kv = KnotVector::new(2, broken).unwrap();
    assert!(NurbsCurve::new(kv, vec![[0.0, 0.0]; 6], None).is_err());
    // Insertions past the degree, however many, are errors.
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
    for times in [3, 1 << 31, usize::MAX] {
        assert!(kv.inserted(0.5, times).is_err(), "{times}");
    }
    assert_eq!(kv.inserted(0.5, 1).unwrap().multiplicity(0.5), 2);
}

/// De Casteljau's algorithm, which is the polynomial at any `t`, inside the interval or not.
fn casteljau(points: &[[f64; 3]], t: f64) -> [f64; 3] {
    let mut p = points.to_vec();
    for level in 1..p.len() {
        for i in 0..p.len() - level {
            for k in 0..3 {
                p[i][k] = (1.0 - t) * p[i][k] + t * p[i + 1][k];
            }
        }
    }
    p[0]
}

/// A Bezier curve of degree 17 continued past either end, or both, is its own polynomial there:
/// its points at the new parameters are those of de Casteljau's algorithm, and on its own
/// domain it is unchanged.
#[test]
fn a_degree_seventeen_bezier_extends_at_either_end_as_its_polynomial() {
    let points: Vec<[f64; 3]> = (0..18)
        .map(|i| [f64::from(i), f64::from(i % 3), f64::from(i % 5)])
        .collect();
    let mut knots = vec![0.0; 18];
    knots.extend([1.0; 18]);
    let c = NurbsCurve::new(KnotVector::new(17, knots).unwrap(), points.clone(), None).unwrap();
    for (lo, hi) in [(0.0, 2.0), (-1.0, 1.0), (-0.5, 1.5)] {
        let e = c.extended(Extent1d::new(lo, hi).unwrap()).unwrap();
        assert!(e.domain().min() <= lo && e.domain().max() >= hi);
        for k in 0..=40 {
            let t = lo + (hi - lo) * f64::from(k) / 40.0;
            let want = casteljau(&points, t);
            let got = e.point(t, Approach::Above).unwrap();
            let scale = want.iter().fold(1.0_f64, |m, x| m.max(x.abs()));
            assert!(
                (0..3).all(|j| (got[j] - want[j]).abs() <= 1e-9 * scale),
                "[{lo}, {hi}] at {t}: {got:?} {want:?}"
            );
        }
    }
}

/// Homogeneous control points and points with weights are the same rational curve: built either
/// way it has the same weighted points and the same values.
#[test]
fn homogeneous_control_points_are_the_weighted_points() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![[1.0, 0.0], [2.0, 1.5], [-1.0, 2.0], [0.5, -0.25]];
    let weights = vec![1.0, 0.5, 2.0, 1.25];
    let a = NurbsCurve::new(knots.clone(), points.clone(), Some(weights.clone())).unwrap();
    let weighted = a.weighted_points().unwrap().to_vec();
    for ((q, p), w) in weighted.iter().zip(&points).zip(&weights) {
        assert_eq!(*q, [p[0] * w, p[1] * w]);
    }
    let b = NurbsCurve::from_homogeneous(knots, weighted, weights.clone()).unwrap();
    assert_eq!(b.weights().unwrap(), weights);
    for k in 0..=20 {
        let u = f64::from(k) / 20.0;
        let (p, q) = (
            a.point(u, Approach::Above).unwrap(),
            b.point(u, Approach::Above).unwrap(),
        );
        assert!((0..2).all(|j| (p[j] - q[j]).abs() <= 1e-14 * (1.0 + p[j].abs())));
    }
    for (p, q) in a.points().iter().zip(b.points()) {
        assert!((0..2).all(|j| (p[j] - q[j]).abs() <= 1e-15 * (1.0 + p[j].abs())));
    }
}

/// A coordinate of the least subnormal, at the middle of its curve, is half of it: no float. The
/// enclosure over that parameter holds the real half, so it reaches from zero to the least.
#[test]
fn an_enclosure_holds_a_value_that_is_no_float() {
    let least = f64::from_bits(1);
    let c = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [least, 0.0, 0.0]],
        None,
    )
    .unwrap();
    let [x, y, z] = c.point_over(Ivl::from(0.5), Approach::Above);
    assert!(x.lo <= 0.0 && x.hi >= least, "{x:?}");
    assert!(y.lo <= 0.0 && y.hi >= 0.0 && z.lo <= 0.0 && z.hi >= 0.0);
    // And an interval over the whole domain holds the end points.
    let [x, ..] = c.point_over(Ivl::new(0.0, 1.0), Approach::Above);
    assert!(x.lo <= 0.0 && x.hi >= least);
}

/// [`NurbsCurve::weights_near_one`] (PF1833): scaling every weight by one power of two leaves a
/// rational curve's arithmetic the same to the bit, so a curve whose weights are already near
/// one is itself, one whose weights are `2^k` times another's encloses exactly as that one, and
/// a curve with weights near `1e306` (homogeneous points near `f64::MAX`) gets the finite
/// derivatives of its polynomial self, scaled or read as it is (that overflowed before PF9132).
#[test]
fn weights_scaled_near_one_give_the_same_curve_to_the_bit() {
    let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [-57.74, -4.79, -20.02],
        [3.65, -7.33, -5.68],
        [6.12, -0.788, 2.96],
    ];
    let with = |w: [f64; 3]| NurbsCurve::new(knots(), pts.clone(), Some(w.to_vec())).unwrap();
    // Already in [1, 2): the curve itself, not a copy.
    let arc = with([1.0, W, 1.0]);
    assert!(matches!(
        arc.weights_near_one(),
        Some(std::borrow::Cow::Borrowed(_))
    ));
    // 2^40 times an arc's weights: the same enclosures to the bit once scaled.
    let big = with([2f64.powi(40), W * 2f64.powi(40), 2f64.powi(40)]);
    let near = big.weights_near_one().unwrap();
    assert_eq!(near.weights().unwrap(), arc.weights().unwrap());
    let u = Ivl::new(0.25, 0.375);
    assert_eq!(
        format!("{:?}", near.jet_over::<Ivl, 3>(u, Approach::Above)),
        format!("{:?}", arc.jet_over::<Ivl, 3>(u, Approach::Above))
    );
    // Weights of 1e306, as they are and scaled: the first derivative is finite and holds the
    // polynomial curve's (equal weights cancel).
    let huge = with([1e306; 3]);
    let near = huge.weights_near_one().unwrap();
    let w = near.weights().unwrap()[0];
    assert!((1.0..2.0).contains(&w) && near.weights().unwrap().iter().all(|&x| x == w));
    let poly = NurbsCurve::new(knots(), pts.clone(), None).unwrap();
    for c in [&huge, &*near] {
        let (_, [d1, _, _]) = c.jet_over::<Ivl, 3>(u, Approach::Above);
        for t in [0.25, 0.3, 0.375] {
            let (_, [e1]) = poly.jet_over::<Ivl, 1>(Ivl::from(t), Approach::Above);
            for (x, y) in d1.iter().zip(e1) {
                assert!(x.lo.is_finite() && x.hi.is_finite(), "{x:?}");
                assert!(x.lo <= y.lo && y.hi <= x.hi, "{t}: {x:?} {y:?}");
            }
        }
    }
    // A weight the scale would carry into the subnormals: no exact scaling.
    assert!(with([1e300, 1e300, 1e-20]).weights_near_one().is_none());
}
