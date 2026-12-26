// Written for solidcorex. Apache-2.0.
//! Every enclosure of a rational curve holds the curve as it is stored, its numerators `w P`
//! rounded, which is what a point is read from: at ordinary weights, far from the origin, where
//! the control points' own curve has another derivative by more than any widening (row PF9132).
//! The truth is in rationals.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::fmath::powi;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_testkit::Rat;
use scx_testkit::nurbs as tk;

/// A curve of degree 1 to 3, a millimetre long and up to 1e6 mm out, under weights near 1.
fn curve(degree: usize, far: f64) -> NurbsCurve<3> {
    let knots = [vec![0.0; degree + 1], vec![0.5], vec![1.0; degree + 1]].concat();
    let n = degree + 2;
    let points = (0..n)
        .map(|i| {
            let t = i as f64 / (n - 1) as f64;
            [far * 0.7123 + t, far * 0.391 + t * t, far * 0.1 - t]
        })
        .collect();
    let weights = (0..n).map(|i| [0.7, 1.17, 0.9, 1.3, 0.83][i]).collect();
    NurbsCurve::new(
        KnotVector::new(degree, knots).unwrap(),
        points,
        Some(weights),
    )
    .unwrap()
}

fn holds(b: Ivl, x: &Rat) -> bool {
    let at = |x: f64| Rat::from_f64(x).unwrap();
    // an infinite end bounds nothing, so it is never false
    (b.lo == f64::NEG_INFINITY || at(b.lo) <= *x) && (b.hi == f64::INFINITY || *x <= at(b.hi))
}

fn hold(b: Vec3<Ivl>, x: &[Rat; 3]) -> bool {
    [b.x, b.y, b.z].iter().zip(x).all(|(b, x)| holds(*b, x))
}

/// Each enclosure of the point and its derivatives over a range holds the stored curve's at nine
/// places of it, and far out some first derivative it holds is one the control points' curve
/// does not have: a box about that curve, as narrow as this one, would not hold it.
#[test]
fn enclosures_are_of_the_stored_curve_at_ordinary_weights() {
    let mut told_apart = [0; 3];
    for degree in [1, 2, 3] {
        for far in [0.0, 1e3, 1e6] {
            let c = curve(degree, far);
            let (h, w) = (c.weighted_points().unwrap(), c.weights().unwrap());
            let stored = tk::Curve::from_homogeneous(degree, c.knots(), h, w).unwrap();
            let named = tk::Curve::new(degree, c.knots(), c.points(), Some(w)).unwrap();
            let e = Curve::Nurbs(Arc::new(c.clone()));
            for (a, b) in [
                (0.0, 0.5),
                (0.0, 1.0),
                (0.125, 0.25),
                (0.25, 0.25 + 1.0 / 4096.0),
            ] {
                let t = Ivl::new(a, b);
                let jets = [
                    e.enclose_derivs_over::<2>(t),
                    e.jet_over::<Ivl, 2>(t, Approach::Above),
                    e.enclose_derivs_centred::<2>(t),
                    e.enclose_jet2_hull_centred(t),
                ];
                let hull = e.enclose_jet_over(a, b);
                let point = e.enclose_over(a, b);
                for i in 0..=8 {
                    let u = a + (b - a) * f64::from(i) / 8.0;
                    let side = if u < b {
                        tk::Side::Above
                    } else {
                        tk::Side::Below
                    };
                    let at = stored.derivs(u, side, 2).unwrap();
                    let other = named.derivs(u, side, 1).unwrap();
                    let what = format!("degree {degree} at {far:e} over {t:?} at {u}");
                    assert!(hold(point.to_vec(), &at[0].exact), "{what}");
                    assert!(hold(hull.point.to_vec(), &at[0].exact), "{what}");
                    assert!(hold(hull.d[0], &at[1].exact), "{what}: {hull:?}");
                    for (k, j) in jets.iter().enumerate() {
                        assert!(hold(j.point.to_vec(), &at[0].exact), "{what} by {k}");
                        assert!(hold(j.d[0], &at[1].exact), "{what} by {k}: {j:?}");
                        assert!(hold(j.d[1], &at[2].exact), "{what} by {k}: {j:?}");
                    }
                    if !hold(hull.d[0], &other[1].exact) {
                        told_apart[degree - 1] += 1;
                    }
                }
            }
        }
    }
    assert!(told_apart[0] > 0, "{told_apart:?}");
}

/// The mean value theorem on a curve's own points: a straight degree-one curve's chord, its two
/// ends as [`Curve::point`] reads them before rounding, is its derivative times the parameter,
/// weighted. With equal weights that is the chord itself, and the derivative's box is within its
/// own few roundings of it. The control points' chord is 1.0e-10 off (row PF9132).
#[test]
fn a_chord_of_the_curves_own_points_is_in_its_derivatives_box() {
    let (x, w) = (712_300.3, 0.9);
    let points = vec![[x, 0.0, 0.0], [x + 0.001, 0.0, 0.0]];
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(knots, points, Some(vec![w, w])).unwrap();
    let r = |x: f64| Rat::from_f64(x).unwrap();
    let chord = |p: [f64; 2], w: f64| (&r(p[1]) - &r(p[0])).checked_div(&r(w)).unwrap();
    let h = c.weighted_points().unwrap();
    let (own, named) = (
        chord([h[0][0], h[1][0]], w),
        chord([c.points()[0][0], c.points()[1][0]], 1.0),
    );
    let e = Curve::Nurbs(Arc::new(c));
    for d in [
        e.enclose_jet_over(0.0, 1.0).d[0],
        e.enclose_derivs_over::<1>(Ivl::new(0.0, 1.0)).d[0],
    ] {
        assert!(holds(d.x, &own), "{d:?}");
        assert!(d.x.is_finite() && !holds(d.x, &named), "{d:?}");
    }
}

/// The point's own box, at the end of a short range of a line about 712 mm out. The box of the
/// control points' line ended below this point's x by part of a rounding: one of two misses among
/// 43,200 exact points of random curves (row PF9132).
#[test]
fn a_points_box_holds_the_stored_point_at_its_end() {
    let points = vec![
        [712.7039091347126, 712.5132049027047, 711.9024335288794],
        [712.569500910633, 711.9342228371161, 711.9071243434155],
    ];
    let weights = vec![0.37046090086445177, 0.8964002416411283];
    let (a, b) = (0.002514208185895106, 0.00286522420301263);
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(knots, points, Some(weights)).unwrap();
    let (h, w) = (c.weighted_points().unwrap(), c.weights().unwrap());
    let stored = tk::Curve::from_homogeneous(1, c.knots(), h, w).unwrap();
    let at = stored.point(b, tk::Side::Above).unwrap();
    let got = Curve::Nurbs(Arc::new(c)).enclose_over(a, b);
    assert!(hold(got.to_vec(), &at.exact), "{:?}: {got:?}", at.rounded);
}

/// A curve scaled again and again keeps control points and numerators that were each rounded at
/// every scaling, so they drift apart by more than one rounding, and the derivative of a short
/// span magnifies that. Every public enclosure still holds the derivatives of the stored curve,
/// in rationals: a line's first at the spans' size (1, and 1e6), a parabola's to the second, and
/// a line whose numerators underflowed to nothing (row PF9132).
#[test]
fn a_curve_scaled_again_and_again_keeps_its_derivatives() {
    let line = |x: f64, a: f64, w: f64| {
        let knots = KnotVector::new(1, vec![0.0, 0.0, a, a]).unwrap();
        let points = vec![[x, 0.0, 0.0], [x, 1.0, 0.0]];
        NurbsCurve::new(knots, points, Some(vec![w, 0.7 * w])).unwrap()
    };
    let short = powi(2.0, -40);
    let bent = {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, short, short, short]).unwrap();
        let points = vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 2.0, 1.0]];
        NurbsCurve::new(knots, points, Some(vec![1.0, 0.7, 0.9])).unwrap()
    };
    let tiny = {
        let (p, w) = (powi(2.0, -177), powi(2.0, -900));
        let knots = KnotVector::new(1, vec![0.0, 0.0, p / 8192.0, p / 8192.0]).unwrap();
        let points = vec![[0.0, 0.0, 0.0], [p, 1.0, 0.0]];
        NurbsCurve::new(knots, points, Some(vec![w, w])).unwrap()
    };
    for (name, c, times) in [
        ("one", line(1.0, short, 1.0), 8),
        ("far", line(1e6, short, 1.0), 9),
        ("bent", bent, 8),
        ("tiny", tiny, 0),
    ] {
        let c = (0..times).fold(c, |c, _| c.scaled([1.0 + f64::EPSILON, 1.0, 1.0]).unwrap());
        let (h, w) = (c.weighted_points().unwrap(), c.weights().unwrap());
        let stored = tk::Curve::from_homogeneous(c.degree(), c.knots(), h, w).unwrap();
        let a = c.knots().last().copied().unwrap();
        let e = Curve::Nurbs(Arc::new(c));
        for (lo, hi) in [(0.25 * a, 0.26 * a), (0.25 * a, 0.25 * a), (0.0, a)] {
            let t = Ivl::new(lo, hi);
            let first = e.enclose_jet_over(lo, hi);
            let jets = [
                e.enclose_derivs_over::<2>(t),
                e.enclose_derivs_centred::<2>(t),
                e.jet_over::<Ivl, 2>(t, Approach::Above),
                e.enclose_jet2_hull_centred(t),
            ];
            for u in [lo, 0.5 * lo + 0.5 * hi, hi] {
                let side = if u == a {
                    tk::Side::Below
                } else {
                    tk::Side::Above
                };
                let at = stored.derivs(u, side, 2).unwrap();
                assert!(hold(first.point.to_vec(), &at[0].exact), "{name} {u}");
                assert!(hold(first.d[0], &at[1].exact), "{name} {u}: {first:?}");
                for (i, j) in jets.iter().enumerate() {
                    assert!(hold(j.point.to_vec(), &at[0].exact), "{name} {i} {u}");
                    for k in [1, 2] {
                        let d = j.d[k - 1];
                        assert!(
                            hold(d, &at[k].exact),
                            "{name} {i} order {k} at {u} over {t:?}: {d:?}, {:?}",
                            at[k].rounded
                        );
                    }
                }
            }
        }
    }
}
