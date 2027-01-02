// Written for solidcorex. Apache-2.0.
//! Tests of fairing against its own definitions: the energy measured independently by
//! composite Simpson over the evaluated second derivatives, zero for an affine net, never
//! rising over a run; the held points bit for bit; the movement within the tolerance; the
//! weights kept; and the typed refusals.

use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use crate::fair::{
    FairError, FairOptions, Hold, MAX_FAIR_POINTS, bending_energy, fair_curve, fair_net,
    fair_points, fair_surface, fairness_energy,
};
use crate::{Net, NurbsSurface, ParamAxis};

const ABOVE: [Approach; 2] = [Approach::Above; 2];

/// A clamped uniform knot vector of `count` points and degree `p` on `[0, 1]`.
fn clamped(p: usize, count: usize) -> KnotVector {
    let inner = count - p;
    let mut k = vec![0.0; p + 1];
    for i in 1..inner {
        k.push(i as f64 / inner as f64);
    }
    k.extend(std::iter::repeat_n(1.0, p + 1));
    KnotVector::new(p, k).unwrap()
}

/// The Greville abscissae of `kv`: an affine map of them gives an affine spline.
fn greville(kv: &KnotVector) -> Vec<f64> {
    let p = kv.degree();
    let k = kv.knots();
    (0..kv.point_count())
        .map(|i| k[i + 1..=i + p].iter().sum::<f64>() / p as f64)
        .collect()
}

/// Composite Simpson weights over `[0, 1]` with `n` (even) intervals.
fn simpson(n: usize) -> Vec<(f64, f64)> {
    let h = 1.0 / n as f64;
    (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            (i as f64 * h, w * h / 3.0)
        })
        .collect()
}

fn norm2(a: [f64; 3]) -> f64 {
    a.iter().map(|x| x * x).sum()
}

/// `∫∫ ‖S_uu‖² + 2‖S_uv‖² + ‖S_vv‖²` from the evaluated surface, independent of the Gram
/// matrices. The knots are uniform with 4 spans, so 512 intervals put Simpson nodes on every
/// knot and each piece is integrated smoothly (error of order `h^4`, about 1e-11 relative).
fn sampled_surface_energy(s: &NurbsSurface<3>) -> f64 {
    let q = simpson(512);
    let mut e = 0.0;
    for &(u, wu) in &q {
        for &(v, wv) in &q {
            let j = s.jet::<2>([u, v], ABOVE).unwrap();
            let suu = j.get(2, 0).unwrap();
            let suv = j.get(1, 1).unwrap();
            let svv = j.get(0, 2).unwrap();
            e += wu * wv * (norm2(suu) + 2.0 * norm2(suv) + norm2(svv));
        }
    }
    e
}

/// `∫‖C''‖²` from the evaluated curve; 6 uniform spans, so 1536 intervals meet every knot.
fn sampled_curve_energy(c: &NurbsCurve<3>) -> f64 {
    simpson(1536)
        .iter()
        .map(|&(t, w)| w * norm2(c.derivs::<3>(t, Approach::Above).unwrap()[2]))
        .sum()
}

/// A wavy cubic curve of 9 points.
fn wavy_curve() -> NurbsCurve<3> {
    let kv = clamped(3, 9);
    let pts = (0..9)
        .map(|i| {
            let x = f64::from(i) * 10.0;
            let y = if i % 2 == 0 { 3.0 } else { -3.0 };
            [x, y, 0.5 * sin(f64::from(i))]
        })
        .collect();
    NurbsCurve::new(kv, pts, None).unwrap()
}

/// A bicubic 7 x 7 net over a 60 mm square with a bump and some noise in it.
fn bumpy_surface() -> NurbsSurface<3> {
    let (u, v) = (clamped(3, 7), clamped(3, 7));
    let mut pts = Vec::new();
    for i in 0..7 {
        for j in 0..7 {
            let z = if (2..5).contains(&i) && (2..5).contains(&j) {
                4.0 + sin(f64::from(i * 7 + j))
            } else {
                0.3 * cos(f64::from(i + 2 * j))
            };
            pts.push([f64::from(i) * 10.0, f64::from(j) * 10.0, z]);
        }
    }
    NurbsSurface::new(u, v, Net::new(7, 7, pts).unwrap(), None).unwrap()
}

fn opts(iterations: usize, hold: Hold, tolerance: f64) -> FairOptions {
    FairOptions::new(1.0, iterations, hold, tolerance).unwrap()
}

#[test]
fn surface_energy_matches_the_evaluated_integral() {
    let s = bumpy_surface();
    let gram = fairness_energy(&s).unwrap();
    let sampled = sampled_surface_energy(&s);
    assert!(gram > 0.0);
    assert!(
        (gram - sampled).abs() <= 1e-9 * sampled,
        "gram {gram} sampled {sampled}"
    );
}

#[test]
fn curve_energy_matches_the_evaluated_integral() {
    let c = wavy_curve();
    let gram = bending_energy(c.knot_vector(), c.points()).unwrap();
    let sampled = sampled_curve_energy(&c);
    assert!((gram - sampled).abs() <= 1e-9 * sampled, "{gram} {sampled}");
}

#[test]
fn an_affine_net_has_no_energy_and_does_not_move() {
    let (u, v) = (clamped(3, 6), clamped(2, 5));
    let (gu, gv) = (greville(&u), greville(&v));
    let mut pts = Vec::new();
    for &a in &gu {
        for &b in &gv {
            pts.push([
                10.0 + 40.0 * a + 3.0 * b,
                -5.0 + 25.0 * b,
                2.0 * a - 7.0 * b,
            ]);
        }
    }
    let s = NurbsSurface::new(u, v, Net::new(6, 5, pts).unwrap(), None).unwrap();
    let e = fairness_energy(&s).unwrap();
    // Zero up to the rounding of sums whose terms are of order 1e5.
    assert!(e <= 1e-8, "{e}");
    assert!(sampled_surface_energy(&s) <= 1e-8);
    let (out, report) = fair_surface(&s, &opts(5, Hold::Boundary, 1.0)).unwrap();
    assert!(report.movement <= 1e-9, "{}", report.movement);
    assert!(report.energy_after <= report.energy_before);
    for (a, b) in out.points().points().iter().zip(s.points().points()) {
        for c in 0..3 {
            assert!((a[c] - b[c]).abs() <= 1e-9);
        }
    }
}

#[test]
fn a_surface_run_lowers_the_measured_energy_and_never_raises_it() {
    let s = bumpy_surface();
    for hold in [Hold::Boundary, Hold::Tangent] {
        let tol = 2.5;
        let (out, report) = fair_surface(&s, &opts(20, hold, tol)).unwrap();
        // The trace never rises, from the input on, and ends at the reported energy.
        let mut last = report.energy_before;
        for &e in &report.energy_trace {
            assert!(e <= last, "trace rose: {e} after {last}");
            last = e;
        }
        assert_eq!(report.energy_after, last);
        assert!(report.steps >= 1 && report.energy_after < report.energy_before);
        // The independent measure agrees the result is fairer.
        let before = sampled_surface_energy(&s);
        let after = sampled_surface_energy(&out);
        assert!(after < before, "{after} {before}");
        assert!((after - report.energy_after).abs() <= 1e-9 * before);
        // Held layers bit for bit; every point within the tolerance.
        let keep = hold.layers();
        let (a, b) = (s.points(), out.points());
        let mut moved = 0.0_f64;
        for i in 0..7 {
            for j in 0..7 {
                let (p, q) = (a.get(i, j).unwrap(), b.get(i, j).unwrap());
                let d = norm2([p[0] - q[0], p[1] - q[1], p[2] - q[2]]).sqrt();
                moved = moved.max(d);
                let held = i < keep || j < keep || i >= 7 - keep || j >= 7 - keep;
                if held {
                    assert_eq!(p, q, "held ({i}, {j}) moved");
                }
            }
        }
        assert!(moved <= tol, "{moved}");
        assert_eq!(moved, report.movement);
        // The boundary curves are therefore the same curves.
        for t in [0.0, 0.3, 0.71, 1.0] {
            for uv in [[t, 0.0], [t, 1.0], [0.0, t], [1.0, t]] {
                assert_eq!(s.point(uv, ABOVE).unwrap(), out.point(uv, ABOVE).unwrap());
            }
        }
    }
}

#[test]
fn an_unclamped_full_step_reaches_the_minimum() {
    // One full Newton step solves the quadratic: a second run finds nothing to lower.
    let s = bumpy_surface();
    let (once, r1) = fair_surface(&s, &opts(1, Hold::Boundary, 100.0)).unwrap();
    assert_eq!(r1.steps, 1);
    let (_, r2) = fair_surface(&once, &opts(5, Hold::Boundary, 100.0)).unwrap();
    assert!(
        r1.energy_after - r2.energy_after <= 1e-9 * r1.energy_before,
        "{} {}",
        r1.energy_after,
        r2.energy_after
    );
}

#[test]
fn a_small_tolerance_bounds_the_movement() {
    let s = bumpy_surface();
    let tol = 0.05;
    let (out, report) = fair_surface(&s, &opts(50, Hold::Boundary, tol)).unwrap();
    assert!(report.movement <= tol);
    assert!(report.energy_after < report.energy_before);
    // The surface stays within the tolerance of the input at the same parameters (hull).
    for i in 0..=10 {
        for j in 0..=10 {
            let uv = [f64::from(i) / 10.0, f64::from(j) / 10.0];
            let (p, q) = (s.point(uv, ABOVE).unwrap(), out.point(uv, ABOVE).unwrap());
            assert!(norm2([p[0] - q[0], p[1] - q[1], p[2] - q[2]]).sqrt() <= tol);
        }
    }
}

#[test]
fn a_curve_run_holds_its_ends() {
    let c = wavy_curve();
    for hold in [Hold::Boundary, Hold::Tangent] {
        let (out, report) = fair_curve(&c, &opts(10, hold, 4.0)).unwrap();
        let keep = hold.layers();
        let (a, b) = (c.points(), out.points());
        assert_eq!(&a[..keep], &b[..keep]);
        assert_eq!(&a[9 - keep..], &b[9 - keep..]);
        assert!(report.movement <= 4.0);
        let mut last = report.energy_before;
        for &e in &report.energy_trace {
            assert!(e <= last);
            last = e;
        }
        let after = sampled_curve_energy(&out);
        assert!(after < sampled_curve_energy(&c));
        assert!((after - report.energy_after).abs() <= 1e-9 * report.energy_before);
    }
}

#[test]
fn a_planar_curve_stays_in_its_plane() {
    let kv = clamped(3, 8);
    let pts: Vec<[f64; 2]> = (0..8)
        .map(|i| [f64::from(i), if i % 2 == 0 { 1.0 } else { 0.0 }])
        .collect();
    let (out, report) = fair_points(&kv, &pts, &opts(3, Hold::Boundary, 1.0)).unwrap();
    assert_eq!(out.len(), 8);
    assert!(report.energy_after < report.energy_before);
}

#[test]
fn a_rational_surface_keeps_its_weights() {
    let s = bumpy_surface();
    let w: Vec<f64> = (0..49).map(|k| 1.0 + 0.1 * f64::from(k % 3)).collect();
    let r = NurbsSurface::new(
        s.knot_vector(ParamAxis::U).clone(),
        s.knot_vector(ParamAxis::V).clone(),
        s.points().clone(),
        Some(Net::new(7, 7, w).unwrap()),
    )
    .unwrap();
    let (out, report) = fair_surface(&r, &opts(3, Hold::Boundary, 1.0)).unwrap();
    assert_eq!(out.weights(), r.weights());
    assert!(report.energy_after < report.energy_before);
}

#[test]
fn a_net_run_agrees_with_the_surface_run() {
    let s = bumpy_surface();
    let o = opts(4, Hold::Tangent, 2.0);
    let (net, r1) = fair_net(
        s.knot_vector(ParamAxis::U),
        s.knot_vector(ParamAxis::V),
        s.points(),
        &o,
    )
    .unwrap();
    let (out, r2) = fair_surface(&s, &o).unwrap();
    assert_eq!(&net, out.points());
    assert_eq!(r1, r2);
}

/// A strip of `rows` by `cols` bicubic control points with some waves in it.
fn strip(rows: usize, cols: usize) -> (KnotVector, KnotVector, Net<[f64; 3]>) {
    let points = (0..rows * cols)
        .map(|at| [(at / cols) as f64, (at % cols) as f64, sin(at as f64)])
        .collect();
    (
        clamped(3, rows),
        clamped(3, cols),
        Net::new(rows, cols, points).unwrap(),
    )
}

/// The entries are what is limited, not the points alone: a long narrow net of as many points
/// as a run accepts is faired, and a square one of as many is refused.
#[test]
fn a_long_net_is_faired_where_a_square_one_is_too_large() {
    let o = opts(1, Hold::Boundary, 10.0);
    let (u, v, net) = strip(MAX_FAIR_POINTS / 8, 8);
    let (_, report) = fair_net(&u, &v, &net, &o).unwrap();
    assert_eq!(report.steps, 1);
    assert!(report.energy_after < report.energy_before);
    let (u, v, net) = strip(128, 128);
    assert_eq!(
        fair_net(&u, &v, &net, &o).unwrap_err(),
        FairError::TooLarge {
            unknowns: 126 * 126,
            band: 3 * 126 + 3
        }
    );
}

/// A quadratic curve whose two spans meet with a kink: moving the free points to a straight
/// line on each side costs no energy, so the free points have no one best place.
#[test]
fn a_curve_free_to_kink_is_singular() {
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let points = [[0.0, 0.0], [1.0, 1.0], [2.0, -1.0], [3.0, 1.0], [4.0, 0.0]];
    let e = fair_points(&kv, &points, &opts(1, Hold::Boundary, 1.0)).unwrap_err();
    assert_eq!(e, FairError::Singular);
}

#[test]
fn refusals_are_typed() {
    let bad = [
        FairOptions::new(0.0, 1, Hold::Boundary, 1.0),
        FairOptions::new(1.5, 1, Hold::Boundary, 1.0),
        FairOptions::new(1.0, 0, Hold::Boundary, 1.0),
        FairOptions::new(1.0, 1001, Hold::Boundary, 1.0),
        FairOptions::new(1.0, 1, Hold::Boundary, 0.0),
        FairOptions::new(1.0, 1, Hold::Boundary, f64::NAN),
    ];
    for b in bad {
        let e = b.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Refused);
        assert!(!e.to_string().is_empty());
    }
    // Four points, two held at each end: nothing to move.
    let kv = clamped(3, 4);
    let pts = [[0.0, 0.0], [1.0, 1.0], [2.0, -1.0], [3.0, 0.0]];
    let e = fair_points(&kv, &pts, &opts(1, Hold::Tangent, 1.0)).unwrap_err();
    assert!(matches!(e, FairError::AllHeld { points: 4, .. }));
    assert_eq!(e.name(), "fair_all_held");
    // A polyline does not bend.
    let kv = clamped(1, 5);
    let pts = [[0.0, 0.0]; 5];
    let e = fair_points(&kv, &pts, &opts(1, Hold::Boundary, 1.0)).unwrap_err();
    assert_eq!(e, FairError::Flat);
    // Points that do not fit, or are not finite.
    let kv = clamped(3, 6);
    let e = fair_points(&kv, &[[0.0, 0.0]; 5], &FairOptions::default()).unwrap_err();
    assert!(matches!(
        e,
        FairError::Count {
            points: 5,
            expected: 6
        }
    ));
    let mut pts = [[0.0, 0.0]; 6];
    pts[2][1] = f64::INFINITY;
    let e = fair_points(&kv, &pts, &FairOptions::default()).unwrap_err();
    assert_eq!(e, FairError::NotFinite);
}
