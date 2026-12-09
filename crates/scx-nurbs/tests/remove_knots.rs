// Written for solidcorex. Apache-2.0.
//! Removing every removable knot of a curve within a tolerance, with derivatives kept at the
//! ends ([`NurbsCurve::remove_knots`]; the pin's `crv_tool::p2::Curve::remove_knots` and
//! `crv_adv::p2::Curve::remove_knots_deriv_constraints`). The pin's own tests are ported
//! (`remove_knots_undoes_refinement`, `remove_knots_keeps_needed_knot`,
//! `remove_knots_deriv_constraints_keeps_ends`) with its goldens (`the_pins_goldens`, knots
//! compared); the rest check the certificate against sampled distances and the kept ends bit
//! for bit.
//!
//! Bringing a curve down to a control point cap ([`NurbsCurve::reduce_to_points`]; the pin's
//! `nurbs::crv_reduce::reduce_to_points`, SolidCraft's long-spline export) is checked at the end.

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

use scx_nurbs::deviation::DeviationError;
use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError, PointReduction};

fn kv(p: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(p, k.to_vec()).unwrap()
}

/// The pin's `crv_tool::p2` test cubic.
fn cubic() -> NurbsCurve<3> {
    NurbsCurve::new(
        kv(3, &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, -1.0, 1.0],
            [3.0, 3.0, 0.5],
            [4.0, 0.0, 2.0],
        ],
        None,
    )
    .unwrap()
}

/// The pin's `crv_adv::p2` test cubic.
fn adv_cubic() -> NurbsCurve<3> {
    NurbsCurve::new(
        kv(3, &[0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [3.0, 2.0, 1.0],
            [4.0, 0.0, 1.0],
            [6.0, -1.0, 0.0],
        ],
        None,
    )
    .unwrap()
}

fn refined<const D: usize>(c: &NurbsCurve<D>, knots: &[f64]) -> NurbsCurve<D> {
    knots
        .iter()
        .fold(c.clone(), |c, &u| c.insert_knot(u, 1).unwrap())
}

fn dist<const D: usize>(a: [f64; D], b: [f64; D]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

/// The largest distance between the curves at `n + 1` even parameters of `a`'s domain.
fn sampled<const D: usize>(a: &NurbsCurve<D>, b: &NurbsCurve<D>, n: usize) -> f64 {
    let d = a.domain();
    (0..=n)
        .map(|i| d.min() + d.length() * i as f64 / n as f64)
        .map(|t| {
            dist(
                a.point(t, Approach::Above).unwrap(),
                b.point(t, Approach::Above).unwrap(),
            )
        })
        .fold(0.0, f64::max)
}

fn close<const D: usize>(a: &NurbsCurve<D>, b: &NurbsCurve<D>, eps: f64) -> bool {
    a.knots().len() == b.knots().len()
        && a.points().len() == b.points().len()
        && a.knots()
            .iter()
            .zip(b.knots())
            .all(|(x, y)| (x - y).abs() <= eps)
        && a.points()
            .iter()
            .zip(b.points())
            .all(|(x, y)| dist(*x, *y) <= eps)
}

#[test]
fn remove_knots_undoes_refinement() {
    let c = cubic();
    let r = refined(&c, &[0.2, 0.3, 0.7]);
    let q = r.remove_knots(1e-9, [0, 0]).unwrap();
    assert_eq!(q.removed, 3);
    assert!(close(&q.curve, &c, 1e-9), "{:?}", q.curve);
    assert!(q.bound <= 1e-9);
}

#[test]
fn remove_knots_keeps_needed_knot() {
    let c = cubic();
    let q = c.remove_knots(1e-12, [0, 0]).unwrap();
    assert_eq!(q.curve, c);
    assert_eq!((q.removed, q.bound), (0, 0.0));
    // Any tolerance past the move removes the one interior knot: a single Bezier piece.
    let q = c.remove_knots(1e6, [0, 0]).unwrap();
    assert_eq!(q.curve.points().len(), 4);
    assert!(q.bound <= 1e6);
}

#[test]
fn remove_knots_deriv_constraints_keeps_ends() {
    let c = refined(&adv_cubic(), &[0.2, 0.7]);
    let free = c.remove_knots(1e-9, [0, 0]).unwrap();
    assert!(free.curve.points().len() < c.points().len());
    let both = c.remove_knots(1e-9, [3, 3]).unwrap();
    assert!(both.curve.points().len() >= free.curve.points().len());
}

/// The kept ends: the first `der + 1` points and the first `p + der + 1` knots (and the same
/// at the end) are those of the curve, bit for bit, so its derivatives of order `1..=der` at
/// the ends are; a free end of the same curve loses them.
#[test]
fn kept_derivatives_keep_the_end_points_and_knots() {
    let c = refined(&cubic(), &[0.1, 0.2, 0.3, 0.7, 0.8, 0.9]);
    let p = 3;
    for der in 1..=3 {
        for kept in [[der, 0], [0, der], [der, der]] {
            let q = c.remove_knots(1e3, kept).unwrap().curve;
            let (cp, qp) = (c.points(), q.points());
            let (ck, qk) = (c.knots(), q.knots());
            if kept[0] > 0 {
                assert_eq!(cp[..=der], qp[..=der], "{kept:?}");
                assert_eq!(ck[..=p + der], qk[..=p + der], "{kept:?}");
            }
            if kept[1] > 0 {
                assert_eq!(
                    cp[cp.len() - der - 1..],
                    qp[qp.len() - der - 1..],
                    "{kept:?}"
                );
                assert_eq!(
                    ck[ck.len() - p - der - 1..],
                    qk[qk.len() - p - der - 1..],
                    "{kept:?}"
                );
            }
            assert!(q.points().len() < c.points().len(), "{kept:?}");
        }
    }
    // With both ends free everything goes, down to one Bezier piece.
    let q = c.remove_knots(1e3, [0, 0]).unwrap();
    assert_eq!((q.curve.points().len(), q.removed), (4, 7));
}

/// The reported bound is never below the sampled distance from the curve, and stays within
/// the tolerance; a larger tolerance removes at least as much here.
#[test]
fn the_bound_covers_the_move_and_stays_within_the_tolerance() {
    let c = NurbsCurve::new(
        kv(
            3,
            &[
                0.0, 0.0, 0.0, 0.0, 0.15, 0.3, 0.45, 0.5, 0.62, 0.8, 1.0, 1.0, 1.0, 1.0,
            ],
        ),
        vec![
            [0.0, 0.0],
            [0.5, 1.2],
            [1.1, 1.5],
            [1.9, 1.0],
            [2.4, 0.2],
            [3.0, -0.4],
            [3.7, 0.1],
            [4.2, 0.9],
            [5.0, 1.0],
            [5.6, 0.4],
        ],
        None,
    )
    .unwrap();
    let mut last = 0;
    for tol in [1e-6, 1e-3, 1e-2, 5e-2, 0.2, 1.0] {
        let q = c.remove_knots(tol, [0, 0]).unwrap();
        assert!(q.bound <= tol, "{tol}: {}", q.bound);
        assert!(sampled(&c, &q.curve, 2000) <= q.bound, "{tol}");
        assert_eq!(q.curve.points().len() + q.removed, c.points().len());
        assert!(q.removed >= last, "{tol}");
        last = q.removed;
    }
    assert!(last > 0);
}

/// A rational curve is removed on its homogeneous points: a quarter circle refined comes back.
#[test]
fn a_rational_curve_comes_back() {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let c = NurbsCurve::new(
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        Some(vec![1.0, h, 1.0]),
    )
    .unwrap();
    let r = refined(&c, &[0.25, 0.5, 0.6]);
    let q = r.remove_knots(1e-9, [0, 0]).unwrap();
    assert_eq!(q.removed, 3);
    assert!(close(&q.curve, &c, 1e-9), "{:?}", q.curve);
    assert!(sampled(&c, &q.curve, 500) <= q.bound.max(1e-15));
}

/// A double knot is removed copy by copy, a corner stays.
#[test]
fn copies_go_one_at_a_time_and_a_corner_stays() {
    let c = cubic();
    let q = c
        .insert_knot(0.3, 2)
        .unwrap()
        .remove_knots(1e-9, [0, 0])
        .unwrap();
    assert_eq!(q.removed, 2);
    assert!(close(&q.curve, &c, 1e-9));
    // A polyline corner (degree 1) is not removable within a small tolerance.
    let l = NurbsCurve::new(
        kv(1, &[0.0, 0.0, 0.5, 1.0, 1.0]),
        vec![[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]],
        None,
    )
    .unwrap();
    let q = l.remove_knots(0.1, [0, 0]).unwrap();
    assert_eq!((q.removed, q.curve.clone()), (0, l.clone()));
    // The corner moves by its height, 1 at the knot: a tolerance past that removes it.
    let q = l.remove_knots(1.01, [0, 0]).unwrap();
    assert_eq!(q.removed, 1);
    assert!(q.bound >= 1.0);
}

#[test]
fn bad_tolerances_are_refused() {
    let c = cubic();
    for tol in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            c.remove_knots(tol, [0, 0]),
            Err(NurbsError::Tolerance { .. })
        ));
    }
}

struct Case {
    name: String,
    curve: NurbsCurve<3>,
    tol: f64,
    kept: [usize; 2],
    knots: Vec<f64>,
}

fn floats(s: &str, sep: char) -> Vec<f64> {
    s.split(sep).map(|x| x.parse().unwrap()).collect()
}

fn cases() -> Vec<Case> {
    include_str!("data/crv_remove_knots.txt")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('|').collect();
            let p: usize = f[1].parse().unwrap();
            let kv = kv(p, &floats(f[2], ' '));
            let pts: Vec<Vec<f64>> = f[3].split(';').map(|q| floats(q, ',')).collect();
            let xyz: Vec<[f64; 3]> = pts.iter().map(|q| [q[0], q[1], q[2]]).collect();
            let curve = if pts[0].len() == 4 {
                let w = pts.iter().map(|q| q[3]).collect();
                NurbsCurve::from_homogeneous(kv, xyz, w).unwrap()
            } else {
                NurbsCurve::new(kv, xyz, None).unwrap()
            };
            Case {
                name: f[0].to_string(),
                curve,
                tol: f[4].parse().unwrap(),
                kept: [f[5].parse().unwrap(), f[6].parse().unwrap()],
                knots: floats(f[7], ' '),
            }
        })
        .collect()
}

/// The pin's goldens (106 cases of its `nlib.crv_adv_p2` `remove_knots_deriv`, the inline
/// curves of its edge cases): every case succeeds here as there, within the tolerance, and
/// leaves the knots the pin left. The pin's control points are recorded only as block sums
/// that its polynomial weight marker overflows, so the points are checked by the bound.
#[test]
fn the_pins_goldens() {
    let cases = cases();
    assert_eq!(cases.len(), 106);
    for c in &cases {
        let q = c.curve.remove_knots(c.tol, c.kept).unwrap();
        assert!(q.bound <= c.tol, "{}", c.name);
        assert_eq!(q.curve.knots(), &c.knots[..], "{}", c.name);
        assert_eq!(
            q.curve.points().len() + q.removed,
            c.curve.points().len(),
            "{}",
            c.name
        );
    }
}

// --- reduce_to_points (the pin's `crv_reduce`; SolidCraft's long-spline export) ---

fn reached<const D: usize>(r: PointReduction<D>) -> scx_nurbs::KnotRemoval<D> {
    match r {
        PointReduction::Reached(k) => k,
        other => panic!("not reached: {other:?}"),
    }
}

/// A finely refined curve comes back down to its cap, near the curve it was refined from; the
/// certified bound covers the sampled distance.
#[test]
fn a_refined_curve_comes_down_to_its_cap() {
    let c = cubic();
    let ks: Vec<f64> = (1..60)
        .map(|i| f64::from(i) / 60.0)
        .filter(|u| *u != 0.5)
        .collect();
    let r = refined(&c, &ks);
    assert_eq!(r.points().len(), 5 + ks.len());
    let k = reached(r.reduce_to_points(5, 1e-9, &[]).unwrap());
    assert_eq!(k.removed, ks.len());
    assert_eq!(k.curve.points().len(), 5);
    assert!(close(&k.curve, &c, 1e-9), "{:?}", k.curve);
    assert!(k.bound <= 1e-9);
    assert!(sampled(&r, &k.curve, 2000) <= k.bound.max(1e-15));
    // A cap between takes out only as many as needed.
    let k = reached(r.reduce_to_points(30, 1e-9, &[]).unwrap());
    assert_eq!(k.curve.points().len(), 30);
    assert_eq!(k.removed, r.points().len() - 30);
}

/// A curve already within its cap comes back as it is.
#[test]
fn a_curve_within_its_cap_is_kept() {
    let c = cubic();
    let k = reached(c.reduce_to_points(5, 0.0, &[]).unwrap());
    assert_eq!((k.removed, k.bound), (0, 0.0));
    assert_eq!(k.curve, c);
}

/// A knot the curve needs moves it past a small budget: the certified bound is reported.
#[test]
fn a_needed_knot_is_past_the_budget() {
    let c = cubic();
    match c.reduce_to_points(4, 1e-6, &[]).unwrap() {
        PointReduction::PastBudget { bound } => {
            assert!(bound > 1e-6);
            let q = c.remove_knot(0.5, 1, f64::MAX).unwrap().curve;
            assert!(sampled(&c, &q, 2000) <= bound);
        }
        other => panic!("{other:?}"),
    }
    // Within a budget that allows it, the knot goes.
    let k = reached(c.reduce_to_points(4, 10.0, &[]).unwrap());
    assert_eq!(k.curve.points().len(), 4);
}

/// A corner of a polyline stays, and so does a knot whose removal moves a parameter held.
#[test]
fn corners_and_held_parameters_stay() {
    let corner = NurbsCurve::new(
        kv(1, &[0.0, 0.0, 0.5, 1.0, 1.0]),
        vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]],
        None,
    )
    .unwrap();
    assert_eq!(
        corner.reduce_to_points(2, 10.0, &[]).unwrap(),
        PointReduction::TooFewKnots { left: 3 }
    );
    let bend = NurbsCurve::new(
        kv(1, &[0.0, 0.0, 0.5, 1.0, 1.0]),
        vec![[0.0, 0.0], [1.0, 1e-6], [2.0, 0.0]],
        None,
    )
    .unwrap();
    assert_eq!(
        bend.reduce_to_points(2, 1.0, &[0.5]).unwrap(),
        PointReduction::TooFewKnots { left: 3 }
    );
    let k = reached(bend.reduce_to_points(2, 1.0, &[]).unwrap());
    assert!(k.bound >= 1e-6 && k.bound <= 1.1e-6, "{}", k.bound);
    assert_eq!(k.curve.points(), &[[0.0, 0.0], [2.0, 0.0]]);
}

#[test]
fn a_rational_curve_or_a_bad_budget_is_refused() {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let arc = NurbsCurve::new(
        kv(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        Some(vec![1.0, h, 1.0]),
    )
    .unwrap();
    assert!(matches!(
        arc.reduce_to_points(2, 1.0, &[]),
        Err(DeviationError::Curve(NurbsError::Rational))
    ));
    for b in [f64::NAN, -1.0, f64::INFINITY] {
        assert!(matches!(
            cubic().reduce_to_points(4, b, &[]),
            Err(DeviationError::Curve(NurbsError::Tolerance { .. }))
        ));
    }
    let open = NurbsCurve::new(
        kv(1, &[0.0, 0.5, 1.0, 1.5]),
        vec![[0.0, 0.0], [1.0, 0.0]],
        None,
    )
    .unwrap();
    assert!(matches!(
        open.reduce_to_points(1, 1.0, &[]),
        Err(DeviationError::Curve(NurbsError::Unclamped))
    ));
}

/// A long helix trace (the pin's measured case, smaller) reaches its cap with every unit kept
/// in order.
#[test]
fn a_long_trace_reaches_its_cap() {
    let n = 4001;
    let pts: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let t = f64::from(i) / 100.0;
            [t.cos(), t.sin(), 0.05 * t]
        })
        .collect();
    let mut k = vec![0.0; 4];
    k.extend((1..n - 3).map(f64::from));
    k.extend([f64::from(n - 3); 4]);
    let c = NurbsCurve::new(kv(3, &k), pts, None).unwrap();
    let r = reached(c.reduce_to_points(400, 1e-3, &[]).unwrap());
    assert_eq!(r.curve.points().len(), 400);
    assert!(r.bound <= 1e-3);
    assert!(sampled(&c, &r.curve, 20000) <= r.bound);
}

/// A curve of degree `p` with `2 p + 4` uniform interior knots and generic points: its knots
/// are all needed, so only a knot inserted into it can be removed within a tiny tolerance.
fn generic(p: usize) -> NurbsCurve<3> {
    let m = 2 * p + 4;
    let mut knots = vec![0.0; p + 1];
    knots.extend((1..=m).map(|i| i as f64 / (m + 1) as f64));
    knots.extend(vec![1.0; p + 1]);
    let n = knots.len() - p - 1;
    let pts = (0..n)
        .map(|i| {
            let t = i as f64;
            [
                t + 0.3 * (1.7 * t).sin(),
                2.0 * (0.9 * t).cos(),
                0.5 * (0.4 * t * t).sin(),
            ]
        })
        .collect();
    NurbsCurve::new(kv(p, &knots), pts, None).unwrap()
}

/// Inline stand-ins for the pin's `remove_deriv_*` goldens on upstream `.smc` curves (36 of
/// its 142; the curves are not in the pin repo, so the 106 inline ones are `the_pins_goldens`):
/// curves of degree 2 to 5 with a dozen or more knots, each refined by three knots in the
/// middle of its domain, with every pair of end derivative orders `0..=p` kept. The truth is
/// the original: within `1e-9` the three knots (and only they) are removed and the curve
/// comes back, its kept ends (the first and last `der + 1` points and `p + der + 1` knots, so
/// its derivatives there) bit for bit, and the reported bound is within the tolerance.
#[test]
fn a_refined_curve_of_any_degree_comes_back_with_any_kept_ends() {
    for p in 2..=5 {
        let c = generic(p);
        let m = c.knots().len() - 2 * (p + 1);
        let mid = m / 2;
        let at = |k: usize| (k as f64 + 0.5) / (m + 1) as f64;
        let r = refined(&c, &[at(mid - 1), at(mid), at(mid + 1)]);
        assert_eq!(r.points().len(), c.points().len() + 3, "degree {p}");
        for kept in (0..=p).flat_map(|a| (0..=p).map(move |b| [a, b])) {
            let what = format!("degree {p}, kept {kept:?}");
            let q = r.remove_knots(1e-9, kept).unwrap();
            assert_eq!(q.removed, 3, "{what}");
            assert!(q.bound <= 1e-9, "{what}: {}", q.bound);
            assert!(close(&q.curve, &c, 1e-9), "{what}");
            assert!(sampled(&c, &q.curve, 1000) <= 1e-9, "{what}");
            let (cp, qp) = (c.points(), q.curve.points());
            let (ck, qk) = (c.knots(), q.curve.knots());
            if kept[0] > 0 {
                assert_eq!(cp[..=kept[0]], qp[..=kept[0]], "{what}");
                assert_eq!(ck[..=p + kept[0]], qk[..=p + kept[0]], "{what}");
            }
            if kept[1] > 0 {
                let d = kept[1];
                assert_eq!(cp[cp.len() - d - 1..], qp[qp.len() - d - 1..], "{what}");
                assert_eq!(
                    ck[ck.len() - p - d - 1..],
                    qk[qk.len() - p - d - 1..],
                    "{what}"
                );
            }
        }
    }
}

/// The pin's `curve_knots` test polygon (`WAVE`).
const WAVE: [[f64; 3]; 6] = [
    [0.0, 0.0, 0.0],
    [1.0, 2.0, 0.0],
    [2.0, -1.0, 0.0],
    [3.0, 3.0, 0.0],
    [4.0, 0.0, 1.0],
    [5.0, 1.0, 0.0],
];

/// `WAVE` as a clamped cubic on uniform knots (the pin's `cv_curve(&WAVE, 3)`), plain or
/// with the weights `w`.
fn wave(w: Option<[f64; 6]>) -> NurbsCurve<3> {
    let third = 1.0 / 3.0;
    let k = kv(
        3,
        &[0.0, 0.0, 0.0, 0.0, third, 2.0 * third, 1.0, 1.0, 1.0, 1.0],
    );
    match w {
        None => NurbsCurve::new(k, WAVE.to_vec(), None).unwrap(),
        Some(w) => NurbsCurve::from_homogeneous(
            k,
            WAVE.iter()
                .zip(w)
                .map(|(p, w)| [p[0] * w, p[1] * w, p[2] * w])
                .collect(),
            w.to_vec(),
        )
        .unwrap(),
    }
}

/// The pin's `smooth_joints_come_out_and_a_corner_stays` (`curve_knots`, #27859): a smooth
/// curve put into Bezier form (each inner knot inserted until held three times) loses every
/// copy again under `without_smooth_joints`, plain and rational (weights not all one): the same
/// six control points, every point within the tolerance (sampled at 1001 parameters) and the
/// bound returned within it and above the sampled move. A joint where the curve turns a corner
/// keeps all its copies, bound 0.
#[test]
fn smooth_joints_come_out_and_a_corner_stays() {
    for c in [wave(None), wave(Some([1.0, 2.0, 0.5, 1.5, 1.0, 1.0]))] {
        let inner: Vec<f64> = c
            .knots()
            .iter()
            .copied()
            .filter(|k| *k > 0.0 && *k < 1.0)
            .collect();
        let bezier = inner
            .iter()
            .fold(c.clone(), |b, &t| b.insert_knot(t, 2).unwrap());
        assert_eq!(
            bezier.points().len(),
            3 * (inner.len() + 1) + 1,
            "Bezier form"
        );
        let q = bezier.without_smooth_joints(1e-9).unwrap();
        assert_eq!(q.curve.points().len(), 6, "{:?}", q.curve);
        assert_eq!(q.removed, 4);
        assert!(q.bound <= 1e-9, "{}", q.bound);
        assert!(sampled(&c, &q.curve, 1000) <= 1e-9);
        let moved = sampled(&bezier, &q.curve, 1000);
        assert!(
            moved <= q.bound,
            "sampled {moved} past the bound {}",
            q.bound
        );
    }
    // a corner: two lines' worth of a cubic meeting at a right angle at t = 0.5
    let corner = NurbsCurve::new(
        kv(3, &[0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0]),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
            [3.0, 1.0, 0.0],
            [3.0, 2.0, 0.0],
            [3.0, 3.0, 0.0],
        ],
        None,
    )
    .unwrap();
    let q = corner.without_smooth_joints(1e-9).unwrap();
    assert_eq!((q.removed, q.bound), (0, 0.0));
    assert_eq!(q.curve, corner);
}

/// Only joints come out: a knot held fewer than `p` times stays, though `remove_knots` would
/// take it (the wave's own inner knots, each once, and one inserted twice). The pin's
/// SolidCraft adapter test (`without_smooth_joints_takes_a_clamped_spline_and_refuses_the_rest`):
/// one polynomial in two Bezier spans, plain and with every weight 3, loses its joint (four
/// points); an unclamped curve and a bad tolerance are refused.
#[test]
fn only_joints_come_out_and_an_unclamped_curve_is_refused() {
    let c = wave(None);
    let doubled = c.insert_knot(0.5, 2).unwrap();
    let q = doubled.without_smooth_joints(1e-9).unwrap();
    assert_eq!((q.removed, q.bound), (0, 0.0));
    assert!(doubled.remove_knots(1e-9, [0, 0]).unwrap().removed >= 2);
    // (t, t^3) on [0, 2], one joint at 1 held three times
    let third = 1.0 / 3.0;
    let knots = kv(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0]);
    let points = vec![
        [0.0, 0.0, 0.0],
        [third, 0.0, 0.0],
        [2.0 * third, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [4.0 * third, 2.0, 0.0],
        [5.0 * third, 4.0, 0.0],
        [2.0, 8.0, 0.0],
    ];
    let plain = NurbsCurve::new(knots.clone(), points.clone(), None).unwrap();
    let weighted = NurbsCurve::from_homogeneous(
        knots,
        points.iter().map(|p| p.map(|x| 3.0 * x)).collect(),
        vec![3.0; 7],
    )
    .unwrap();
    for two in [plain, weighted] {
        let q = two.without_smooth_joints(1e-9).unwrap();
        assert_eq!(q.curve.points().len(), 4, "{:?}", q.curve);
        assert!(sampled(&two, &q.curve, 1000) <= 1e-9);
    }
    let unclamped = NurbsCurve::new(
        kv(3, &[-1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 3.0]),
        points,
        None,
    )
    .unwrap();
    assert!(matches!(
        unclamped.without_smooth_joints(1e-9),
        Err(NurbsError::Unclamped)
    ));
    for tol in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            c.without_smooth_joints(tol),
            Err(NurbsError::Tolerance { .. })
        ));
    }
}
