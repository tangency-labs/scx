// Written for solidcorex. Apache-2.0.
//! Tests of skinning against closed forms: the cylinder, the cone, a surface of revolution of
//! a parabolic radius law, rings closed across a seam, held and homogeneous boundary
//! derivatives on rational rows, the pin's skin cases, and the typed refusals.

use scx_base::hash::Rng;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_nurbs::fit::End;
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};

use crate::fit::{Edge, SurfaceFitError};
use crate::fit_tests::{circle, params, ring};
use crate::skin::{
    MAX_CLOSED_DEGREE, Skin, SkinError, Skinned, measured, skin, skin_cornered, skin_turned,
};
use crate::{Net, NurbsSurface, ParamAxis};

const ABOVE: [Approach; 2] = [Approach::Above; 2];

const OPEN: Skin<3> = Skin::Open {
    start: Edge::Point,
    end: Edge::Point,
};

fn at<const D: usize>(s: &NurbsSurface<D>, u: f64, v: f64) -> [f64; D] {
    s.point([u, v], ABOVE).unwrap()
}

fn dist<const D: usize>(a: &[f64; D], b: &[f64; D]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

fn circle_knots() -> KnotVector {
    KnotVector::new(
        2,
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
    )
    .unwrap()
}

/// Circles about the z axis of radius `r[k]` at height `z[k]`, as compatible rational curves.
fn circles(r: &[f64], z: &[f64]) -> CompatibleCurves<3> {
    let (unit, w) = ring(1.0);
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (&rk, &h) in r.iter().zip(z) {
        points.extend(unit.iter().map(|p| [rk * p[0], rk * p[1], h]));
        weights.extend_from_slice(&w);
    }
    CompatibleCurves::new(circle_knots(), z.len(), points, Some(weights)).unwrap()
}

/// The largest sampled `|S(u, v_k) - section_k(u)|`.
fn sampled_miss(s: &Skinned<3>, rows: &CompatibleCurves<3>, v: &[f64]) -> f64 {
    let mut most = 0.0_f64;
    for (k, &t) in v.iter().enumerate() {
        let c = rows.curve(k).unwrap();
        for j in 0..=64 {
            let u = f64::from(j) / 64.0;
            let want = c.point(u, Approach::Above).unwrap();
            most = most.max(dist(&at(&s.surface, u, t), &want));
        }
    }
    most
}

/// Checks `S(u, v) = f(u, v)` at random points to `tol`, and that the certified `through`
/// covers the sampled miss and is small.
fn matches(
    s: &Skinned<3>,
    rows: &CompatibleCurves<3>,
    v: &[f64],
    f: impl Fn(f64, f64) -> [f64; 3],
    tol: f64,
) {
    let mut rng = Rng::new(7);
    for _ in 0..400 {
        let (u, t) = (rng.next_f64(), rng.next_f64());
        let got = at(&s.surface, u, t);
        let want = f(u, t);
        assert!(dist(&got, &want) <= tol, "at ({u}, {t}): {got:?} {want:?}");
    }
    let miss = sampled_miss(s, rows, v);
    assert!(
        s.through >= miss,
        "through {} below the miss {miss}",
        s.through
    );
    assert!(s.through <= 1e-11, "through {}", s.through);
}

#[test]
fn equal_circles_on_degree_one_give_the_cylinder() {
    let (r, h) = (2.5, 3.0);
    let mut rng = Rng::new(1);
    for n in [1, 3, 6] {
        let v = params(&mut rng, n);
        let z: Vec<f64> = v.iter().map(|t| t * h).collect();
        let rows = circles(&vec![r; z.len()], &z);
        let s = skin(&rows, &v, 1, &OPEN).unwrap();
        assert!(s.surface.is_rational());
        matches(&s, &rows, &v, |u, t| circle(r, t * h, u), 1e-12);
    }
}

#[test]
fn a_radius_linear_in_height_gives_the_cone() {
    let (r0, c, h) = (1.0, 0.75, 2.0);
    let radius = |z: f64| r0 + c * z;
    let mut rng = Rng::new(2);
    for (n, q) in [(1, 1), (4, 1), (4, 2), (6, 3)] {
        let v = params(&mut rng, n);
        let z: Vec<f64> = v.iter().map(|t| t * h).collect();
        let r: Vec<f64> = z.iter().map(|&x| radius(x)).collect();
        let rows = circles(&r, &z);
        let s = skin(&rows, &v, q, &OPEN).unwrap();
        matches(&s, &rows, &v, |u, t| circle(radius(t * h), t * h, u), 1e-12);
    }
}

#[test]
fn radii_on_a_parabola_give_the_surface_of_revolution() {
    // r(z) = 1 + z/2 - z^2/5: three circles at z = 0, 1, 3 at degree 2 are the quadratic
    // law exactly (z linear in v, r quadratic); five circles at degree 2 or 3 too, since
    // the spline space holds the quadratics.
    let radius = |z: f64| 1.0 + 0.5 * z - 0.2 * z * z;
    for (z, q) in [
        (vec![0.0, 1.0, 3.0], 2),
        (vec![0.0, 0.4, 1.0, 2.2, 3.0], 2),
        (vec![0.0, 0.4, 1.0, 2.2, 3.0], 3),
    ] {
        let v: Vec<f64> = z.iter().map(|x| x / 3.0).collect();
        let r: Vec<f64> = z.iter().map(|&x| radius(x)).collect();
        let rows = circles(&r, &z);
        let s = skin(&rows, &v, q, &OPEN).unwrap();
        matches(
            &s,
            &rows,
            &v,
            |u, t| circle(radius(3.0 * t), 3.0 * t, u),
            1e-12,
        );
    }
}

/// Circles of radius `r` in the planes through the z axis at `theta[k]`, centred `big` from
/// the axis: sections of the torus, as compatible rational curves.
fn torus_sections(big: f64, r: f64, theta: &[f64]) -> CompatibleCurves<3> {
    let (unit, w) = ring(1.0);
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for &a in theta {
        let (s, c) = fmath::sin_cos(a);
        points.extend(unit.iter().map(|p| {
            let rho = big + r * p[0];
            [rho * c, rho * s, r * p[1]]
        }));
        weights.extend_from_slice(&w);
    }
    CompatibleCurves::new(circle_knots(), theta.len(), points, Some(weights)).unwrap()
}

/// Open polynomial sections in rotating planes, the last the first again.
fn polygon_ring(m: usize, lift: f64) -> (CompatibleCurves<3>, Vec<f64>) {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let profile = [[1.0, 0.0], [1.5, 0.4], [2.0, -0.2], [2.2, 0.5]];
    let mut points = Vec::new();
    let mut v = Vec::new();
    for k in 0..=m {
        let t = k as f64 / m as f64;
        // Uneven parameters, so the seam's conditions are not symmetric.
        v.push(t + 0.05 * fmath::sin(core::f64::consts::TAU * t));
        // The seam's angle is 0 exactly, so only `lift` parts the ends.
        let (s, c) = fmath::sin_cos(core::f64::consts::TAU * (k % m) as f64 / m as f64);
        let scale =
            1.0 + 0.3 * fmath::cos(2.0 * core::f64::consts::TAU * (k % m) as f64 / m as f64);
        let z = if k == m { lift } else { 0.0 };
        points.extend(
            profile
                .iter()
                .map(|p| [scale * p[0] * c, scale * p[0] * s, p[1] + z]),
        );
    }
    (
        CompatibleCurves::new(knots, m + 1, points, None).unwrap(),
        v,
    )
}

/// The control curve across `v` of u index `i`: homogeneous coordinates and weight.
fn column_curve(s: &NurbsSurface<3>, i: usize) -> NurbsCurve<4> {
    let kv = s.knot_vector(ParamAxis::V).clone();
    let pts: Vec<[f64; 4]> = match (s.weighted_points(), s.weights()) {
        (Some(wp), Some(w)) => wp
            .row(i)
            .unwrap()
            .iter()
            .zip(w.row(i).unwrap())
            .map(|(p, &x)| [p[0], p[1], p[2], x])
            .collect(),
        _ => s
            .points()
            .row(i)
            .unwrap()
            .iter()
            .map(|p| [p[0], p[1], p[2], 1.0])
            .collect(),
    };
    NurbsCurve::new(kv, pts, None).unwrap()
}

/// The seam is bitwise one row, and every column is `C^(q-1)` across it.
fn check_seam(s: &NurbsSurface<3>, q: usize) {
    let kv = s.knot_vector(ParamAxis::V);
    let (v0, vm) = (kv.knots()[0], *kv.knots().last().unwrap());
    let n = s.knot_vector(ParamAxis::U).point_count();
    for i in 0..n {
        let row = s.points().row(i).unwrap();
        assert_eq!(row.first(), row.last(), "seam row {i}");
        let c = column_curve(s, i);
        let a = c.derivs::<8>(v0, Approach::Above).unwrap();
        let b = c.derivs::<8>(vm, Approach::Below).unwrap();
        let scale = a[0].iter().fold(1.0_f64, |m, x| m.max(x.abs()));
        for k in 1..q {
            let size = scale.max(dist(&a[k], &[0.0; 4]));
            assert!(
                dist(&a[k], &b[k]) <= 1e-9 * size,
                "q {q} column {i} derivative {k}: {:?} {:?}",
                a[k],
                b[k]
            );
        }
        if q >= 2 {
            // Not trivially smooth: the first derivative is not zero.
            assert!(dist(&a[1], &[0.0; 4]) > 1e-3);
        }
    }
    if let Some(w) = s.weights() {
        for i in 0..n {
            let row = w.row(i).unwrap();
            assert_eq!(row.first(), row.last());
        }
    }
}

#[test]
fn a_closed_ring_is_smooth_and_exact_across_the_seam() {
    for q in 1..=5 {
        let (rows, v) = polygon_ring(8, 0.0);
        let s = skin(&rows, &v, q, &Skin::Closed { coincidence: 0.0 }).unwrap();
        check_seam(&s.surface, q);
        let miss = sampled_miss(&s, &rows, &v);
        assert!(
            s.through >= miss && s.through <= 1e-12,
            "q {q}: {} {miss}",
            s.through
        );
    }
    // The torus: rational sections, the last one the first rotated by a full turn (its
    // points off by the rounding of sin 2 pi).
    let theta: Vec<f64> = (0..=12)
        .map(|k| core::f64::consts::TAU * f64::from(k) / 12.0)
        .collect();
    let v: Vec<f64> = (0..=12).map(|k| f64::from(k) / 12.0).collect();
    let rows = torus_sections(3.0, 1.0, &theta);
    for q in 1..=MAX_CLOSED_DEGREE {
        let s = skin(&rows, &v, q, &Skin::Closed { coincidence: 1e-12 }).unwrap();
        assert!(s.surface.is_rational());
        check_seam(&s.surface, q);
        let miss = sampled_miss(&s, &rows, &v);
        assert!(
            s.through >= miss && s.through <= 1e-11,
            "q {q}: {} {miss}",
            s.through
        );
        // A torus point stays within the skin's reach of the tube: |dist to the core - 1|.
        let mut rng = Rng::new(q as u64);
        for _ in 0..50 {
            let p = at(&s.surface, rng.next_f64(), rng.next_f64());
            let rho = (p[0] * p[0] + p[1] * p[1]).sqrt();
            let tube = ((rho - 3.0) * (rho - 3.0) + p[2] * p[2]).sqrt();
            assert!((tube - 1.0).abs() < 0.2, "q {q}: tube {tube}");
        }
    }
}

#[test]
fn a_closed_skin_within_the_coincidence_counts_the_gap() {
    let lift = 1e-10;
    let (rows, v) = polygon_ring(6, lift);
    let s = skin(&rows, &v, 3, &Skin::Closed { coincidence: 1e-9 }).unwrap();
    check_seam(&s.surface, 3);
    // The last section is missed by its gap, and through says so.
    let miss = sampled_miss(&s, &rows, &v);
    assert!(miss >= lift * 0.99);
    assert!(
        s.through >= miss && s.through <= 2.0 * lift,
        "{} {miss}",
        s.through
    );
}

#[test]
fn a_closed_skin_whose_ends_are_apart_is_refused_with_the_gap() {
    for h in [1e-6, 0.5] {
        let (rows, v) = polygon_ring(5, h);
        let e = skin(&rows, &v, 3, &Skin::Closed { coincidence: 1e-7 }).unwrap_err();
        let SkinError::NotClosed { gap, coincidence } = e else {
            panic!("{e:?}");
        };
        assert_eq!(coincidence, 1e-7);
        assert!(gap >= h && gap <= h + 1e-13, "h {h}: gap {gap}");
        assert_eq!(e.kind(), ErrorKind::Refused);
    }
}

#[test]
fn held_ends_on_rational_rows_are_derivatives_on_the_rows_weights() {
    // Two circles, cubic across, the tangent at both ends (c x_i, c y_i, h) on the unit
    // circle's control points: the radius' cubic Hermite with slope c is linear, the cone.
    let (r0, c, h) = (1.5, 0.6, 2.0);
    let (unit, _) = ring(1.0);
    for c in [0.0, c] {
        let d: Vec<End<3>> = unit
            .iter()
            .map(|p| End::Tangent {
                d1: [c * p[0], c * p[1], h],
            })
            .collect();
        let rows = circles(&[r0, r0 + c], &[0.0, h]);
        let v = [0.0, 1.0];
        let how = Skin::Open {
            start: Edge::Held(d.clone()),
            end: Edge::Held(d),
        };
        let s = skin(&rows, &v, 3, &how).unwrap();
        assert_eq!(s.surface.knot_vector(ParamAxis::V).point_count(), 4);
        matches(&s, &rows, &v, |u, t| circle(r0 + c * t, h * t, u), 1e-12);
    }
}

#[test]
fn homogeneous_ends_carry_the_weights_derivative() {
    // Two vertical segments at (1, 0) and (0, 1), quadratic across with the quarter circle's
    // homogeneous derivative at the start: the quarter cylinder, rational from polynomial
    // rows. The numerator is W (x, y, z_i), so its derivative is (W'x + W x', ..., W' z_i).
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let rows = CompatibleCurves::new(
        knots,
        2,
        vec![
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 0.0],
            [0.0, 1.0, 1.0],
        ],
        None,
    )
    .unwrap();
    let s2 = core::f64::consts::FRAC_1_SQRT_2;
    let dw = 2.0 * s2 - 2.0;
    let points: Vec<End<3>> = [0.0, 1.0]
        .iter()
        .map(|&z| End::Tangent {
            d1: [dw, 2.0 * s2, dw * z],
        })
        .collect();
    let weights = vec![End::Tangent { d1: [dw] }; 2];
    let how = Skin::Open {
        start: Edge::Homogeneous { points, weights },
        end: Edge::Point,
    };
    let v = [0.0, 1.0];
    let s = skin(&rows, &v, 2, &how).unwrap();
    assert!(s.surface.is_rational());
    let mut rng = Rng::new(5);
    for _ in 0..300 {
        let (u, t) = (rng.next_f64(), rng.next_f64());
        let p = at(&s.surface, u, t);
        assert!(
            ((p[0] * p[0] + p[1] * p[1]).sqrt() - 1.0).abs() <= 1e-14,
            "{p:?}"
        );
        assert!((p[2] - u).abs() <= 1e-14);
        assert!(p[0] >= -1e-15 && p[1] >= -1e-15);
    }
    let miss = sampled_miss(&s, &rows, &v);
    assert!(s.through >= miss && s.through <= 1e-13, "{}", s.through);
}

#[test]
fn homogeneous_with_still_weights_is_held_on_polynomial_rows() {
    let (rows, v) = pin_sections();
    let d: Vec<End<3>> = (0..4)
        .map(|j| End::Curvature {
            d1: [0.1 * f64::from(j), -0.2, 3.0],
            d2: [0.0, 0.5, -0.3 * f64::from(j)],
        })
        .collect();
    let w = vec![
        End::Curvature {
            d1: [0.0],
            d2: [0.0]
        };
        4
    ];
    let held = skin(
        &rows,
        &v,
        3,
        &Skin::Open {
            start: Edge::Held(d.clone()),
            end: Edge::Point,
        },
    )
    .unwrap();
    let homog = skin(
        &rows,
        &v,
        3,
        &Skin::Open {
            start: Edge::Homogeneous {
                points: d,
                weights: w,
            },
            end: Edge::Point,
        },
    )
    .unwrap();
    assert!(!held.surface.is_rational() && homog.surface.is_rational());
    let mut rng = Rng::new(6);
    for _ in 0..300 {
        let (u, t) = (rng.next_f64(), rng.next_f64());
        assert!(dist(&at(&held.surface, u, t), &at(&homog.surface, u, t)) <= 1e-12);
    }
}

#[test]
fn pin_skins_lines_into_a_bilinear_patch() {
    // srf_adv `skins`: lines (0, 0, z) to (1, 0.1 z, z), z = 0..3, degree 2.
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = (0..4)
        .flat_map(|z| {
            let z = f64::from(z);
            [[0.0, 0.0, z], [1.0, 0.1 * z, z]]
        })
        .collect();
    let rows = CompatibleCurves::new(knots, 4, points, None).unwrap();
    let v = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
    let s = skin(&rows, &v, 2, &OPEN).unwrap();
    assert!(dist(&at(&s.surface, 1.0, 1.0), &[1.0, 0.3, 3.0]) <= 1e-14);
    matches(&s, &rows, &v, |u, t| [u, 0.3 * t * u, 3.0 * t], 1e-13);
    // One curve does not close on itself.
    let one = CompatibleCurves::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        1,
        vec![[0.0; 3], [1.0, 0.0, 0.0]],
        None,
    )
    .unwrap();
    let e = skin(&one, &[0.0], 1, &Skin::Closed { coincidence: 1.0 }).unwrap_err();
    assert!(
        matches!(
            e,
            SkinError::TooFewSections {
                count: 1,
                needed: 3
            }
        ),
        "{e:?}"
    );
}

/// `srf_adv` `interpolates_cross_sections`: four sections at z = 2i of radius 0.5 + 0.1i.
fn pin_sections() -> (CompatibleCurves<3>, Vec<f64>) {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let points = (0..4)
        .flat_map(|i| {
            let (z, r) = (2.0 * f64::from(i), 0.5 + 0.1 * f64::from(i));
            (0..4).map(move |j| [f64::from(j), r * f64::from(j % 2), z])
        })
        .collect();
    let rows = CompatibleCurves::new(knots, 4, points, None).unwrap();
    (rows, vec![0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0])
}

#[test]
fn pin_interpolates_cross_sections() {
    let (rows, v) = pin_sections();
    let s = skin(&rows, &v, 3, &OPEN).unwrap();
    let want = rows.curve(3).unwrap().point(0.25, Approach::Above).unwrap();
    assert!(dist(&at(&s.surface, 0.25, 1.0), &want) <= 1e-13);
    assert!(s.through >= sampled_miss(&s, &rows, &v) && s.through <= 1e-12);
    // Every section is linear in i, so the skin is too (z = 6 v, r = 0.5 + 0.3 v).
    let mut rng = Rng::new(8);
    for _ in 0..100 {
        let (u, t) = (rng.next_f64(), rng.next_f64());
        let mut c = rows.curve(0).unwrap().point(u, Approach::Above).unwrap();
        let odd = c[1] / 0.5;
        c[1] = (0.5 + 0.3 * t) * odd;
        c[2] = 6.0 * t;
        assert!(dist(&at(&s.surface, u, t), &c) <= 1e-12);
    }
}

#[test]
fn pin_derivative_strips_add_rows() {
    let (rows, v) = pin_sections();
    let up = vec![
        End::Tangent {
            d1: [0.0, 0.0, 1.0]
        };
        4
    ];
    let how = Skin::Open {
        start: Edge::Held(up.clone()),
        end: Edge::Held(up),
    };
    let s = skin(&rows, &v, 3, &how).unwrap();
    assert_eq!(s.surface.knot_vector(ParamAxis::V).point_count(), 6);
    assert!(s.through >= sampled_miss(&s, &rows, &v) && s.through <= 1e-12);
    let d = column_curve(&s.surface, 2)
        .derivs::<2>(0.0, Approach::Above)
        .unwrap();
    assert!(dist(&d[1], &[0.0, 0.0, 1.0, 0.0]) <= 1e-12);
}

#[test]
fn refusals_are_typed() {
    let (rows, v) = pin_sections();
    // srf_adv `rejects_bad_input`: degree 5 on four sections.
    let e = skin(&rows, &v, 5, &OPEN).unwrap_err();
    assert!(matches!(e, SkinError::Fit(_)), "{e:?}");
    assert_eq!(e.kind(), ErrorKind::Refused);
    let e = skin(&rows, &v[..3], 2, &OPEN).unwrap_err();
    assert!(matches!(e, SkinError::Fit(_)), "{e:?}");
    let (ring_rows, rv) = polygon_ring(8, 0.0);
    let e = skin(
        &ring_rows,
        &rv,
        MAX_CLOSED_DEGREE + 1,
        &Skin::Closed { coincidence: 0.0 },
    )
    .unwrap_err();
    assert_eq!(
        e,
        SkinError::ClosedDegree {
            degree: MAX_CLOSED_DEGREE + 1,
            most: MAX_CLOSED_DEGREE
        }
    );
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        let e = skin(&ring_rows, &rv, 2, &Skin::Closed { coincidence: bad }).unwrap_err();
        assert!(matches!(e, SkinError::Coincidence { .. }), "{e:?}");
    }
    let names = [
        SkinError::Fit(SurfaceFitError::EdgeOrders).name(),
        SkinError::NotClosed {
            gap: 1.0,
            coincidence: 0.0,
        }
        .name(),
        SkinError::Coincidence { value: -1.0 }.name(),
        SkinError::TooFewSections {
            count: 1,
            needed: 3,
        }
        .name(),
        SkinError::ClosedDegree { degree: 9, most: 7 }.name(),
        SkinError::Seam.name(),
        SkinError::Gap(scx_nurbs::deviation::DeviationError::Empty).name(),
        SkinError::Through(scx_nurbs::deviation::DeviationError::Empty).name(),
        SkinError::WeightsLost.name(),
        SkinError::Defect { why: "x" }.name(),
    ];
    for (i, a) in names.iter().enumerate() {
        assert!(names.iter().skip(i + 1).all(|b| a != b), "{a}");
    }
}

/// A section that turns no part of a corner is checked as one that turns all of it: an end, a section
/// past the last and two out of order are refused, and so is a share past 1. All of it at every
/// corner is the cornered skin, none of it the smooth one.
#[test]
fn the_corners_a_skin_turns_are_checked_whatever_their_shares() {
    let z = [0.0, 1.0, 2.0, 3.0];
    let rows = circles(&[1.0, 2.0, 1.0, 2.0], &z);
    for share in [0.0, 0.5, 1.0] {
        for bad in [vec![0], vec![3], vec![4], vec![2, 1], vec![1, 1]] {
            let bad: Vec<(usize, f64)> = bad.into_iter().map(|k| (k, share)).collect();
            let got = skin_turned(&rows, &z, 3, &bad, |_| Ok::<(), SkinError>(()));
            assert!(matches!(got, Err(SkinError::Defect { .. })), "{bad:?}");
        }
    }
    assert!(skin_turned(&rows, &z, 3, &[(1, 1.5)], |_| Ok::<(), SkinError>(())).is_err());
    let whole = skin_turned(&rows, &z, 3, &[(1, 1.0), (2, 1.0)], |_| {
        Ok::<(), SkinError>(())
    })
    .unwrap();
    let cornered = skin_cornered(&rows, &z, 3, &[1, 2]).unwrap();
    assert_eq!(whole.surface, cornered.surface);
    let none = skin_turned(&rows, &z, 3, &[(1, 0.0)], |_| Ok::<(), SkinError>(())).unwrap();
    assert_eq!(none.surface, skin(&rows, &z, 3, &OPEN).unwrap().surface);
}

/// Half a corner comes in and leaves by the mean of the smooth skin's and the cornered one's
/// derivatives, on rational rows.
#[test]
fn half_a_corner_leaves_by_the_mean_of_both_skins() {
    let z = [0.0, 1.0, 2.0, 3.0];
    let rows = circles(&[1.0, 2.0, 1.5, 3.0], &z);
    let smooth = skin(&rows, &z, 3, &OPEN).unwrap().surface;
    let sharp = skin_cornered(&rows, &z, 3, &[1]).unwrap().surface;
    let half = skin_turned(&rows, &z, 3, &[(1, 0.5)], |_| Ok::<(), SkinError>(()))
        .unwrap()
        .surface;
    let step = 1e-6;
    for side in [-step, step] {
        // the slope of the radius beside the corner, at u = 0
        let slope = |s: &NurbsSurface<3>| (at(s, 0.0, 1.0 + side)[0] - 2.0) / side;
        let mean = 0.5 * (slope(&smooth) + slope(&sharp));
        assert!((slope(&half) - mean).abs() < 1e-4, "{side}");
    }
}

#[derive(Debug)]
enum Ended {
    Skin,
    Short,
    Stopped,
}

impl From<SkinError> for Ended {
    fn from(_: SkinError) -> Self {
        Self::Skin
    }
}

/// The rows read beside many partial corners are paid as they are read: the same for every corner, one
/// unit less is refused, and a stop that comes late is met at the next corner.
#[test]
fn the_rows_read_beside_partial_corners_are_paid_and_polled() {
    let n = 60;
    let z: Vec<f64> = (0..n).map(f64::from).collect();
    let r: Vec<f64> = (0..n).map(|i| 2.0 + f64::from(i % 3)).collect();
    let rows = circles(&r, &z);
    let corners: Vec<(usize, f64)> = (1..z.len() - 1).map(|k| (k, 0.5)).collect();
    // `late`: the read before which the stop comes.
    let ask = |budget: &mut Budget, late: usize| {
        let stop = Stop::new();
        let mut reads = 0;
        let made = skin_turned(&rows, &z, 3, &corners, |work| {
            reads += 1;
            if reads == late {
                stop.set();
            }
            budget.charge(work).map_err(|_| Ended::Short)?;
            stop.check().map_err(|_| Ended::Stopped)
        });
        (made, reads)
    };
    let mut budget = Budget::new(1 << 30);
    let (made, reads) = ask(&mut budget, usize::MAX);
    made.unwrap();
    // Both sides of each corner; nine points and nine weights of two skins.
    assert_eq!(reads, 2 * corners.len());
    assert_eq!(budget.used(), (reads * 36) as u64);
    let (short, last) = ask(&mut Budget::new(budget.used() - 1), usize::MAX);
    assert!(matches!(short, Err(Ended::Short)), "{short:?}");
    assert_eq!(last, reads);
    let (stopped, last) = ask(&mut Budget::new(1 << 30), 100);
    assert!(matches!(stopped, Err(Ended::Stopped)), "{stopped:?}");
    assert_eq!(last, 100);
}

/// Two sections at z = 0 and 1, each of the controls (0, 0), (1, 1), (2, 0) on `knots`, and the surface of
/// straight lines between such rows on `on`.
fn hats(
    (knots, weights): (&KnotVector, Option<[f64; 3]>),
    (on, by): (&KnotVector, Option<[f64; 3]>),
) -> (CompatibleCurves<3>, NurbsSurface<3>) {
    let p = [[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]];
    let rows = [0.0, 1.0].map(|z| p.map(|[x, y]| [x, y, z])).concat();
    let net = p.iter().flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]]);
    let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let surface = NurbsSurface::new(
        on.clone(),
        across,
        Net::new(3, 2, net.collect()).unwrap(),
        by.map(|w| Net::new(3, 2, w.iter().flat_map(|&w| [w, w]).collect()).unwrap()),
    );
    let weights = weights.map(|w| [w, w].concat());
    let sections = CompatibleCurves::new(knots.clone(), 2, rows, weights).unwrap();
    (sections, surface.unwrap())
}

fn hat_knots(inner: f64) -> KnotVector {
    KnotVector::new(1, vec![0.0, 0.0, inner, 1.0, 1.0]).unwrap()
}

/// A surface with the sections' control points on other knots, or of another degree, is another surface:
/// at u = 0.25 one with its inner knot at 0.75 is at x = y = 1/3, the section at 1.
#[test]
fn a_surface_on_other_knots_than_its_sections_is_not_measured() {
    let (a, b) = (hat_knots(0.25), hat_knots(0.75));
    let bent = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let (sections, surface) = hats((&a, None), (&b, None));
    let p = at(&surface, 0.25, 0.0);
    assert!(dist(&p, &[1.0 / 3.0, 1.0 / 3.0, 0.0]) < 1e-15, "{p:?}");
    let q = at(&hats((&a, None), (&a, None)).1, 0.25, 0.0);
    assert!(dist(&q, &[1.0, 1.0, 0.0]) < 1e-15, "{q:?}");
    let w = Some([1.0, 3.0, 1.0]);
    let refused = |r| matches!(r, Err(SkinError::Defect { .. }));
    assert!(refused(measured(surface, &sections, &[0.0, 1.0])));
    for (u, v) in [(&a, &b), (&b, &a), (&a, &bent), (&bent, &a)] {
        for (of, by) in [(None, None), (w, w), (w, None), (None, w)] {
            let (sections, surface) = hats((u, of), (v, by));
            assert!(refused(measured(surface, &sections, &[0.0, 1.0])));
        }
    }
    let (sections, surface) = hats((&a, None), (&a, None));
    assert!(refused(measured(surface, &sections, &[0.0])));
}

/// Weights count whichever of the two has them: the bound is no less than the distance, and it is
/// rounding only where both are one surface.
#[test]
fn a_surface_is_measured_with_the_weights_of_both() {
    let knots = hat_knots(0.25);
    let v = [0.0, 1.0];
    let [one, three, near] = [[1.0; 3], [1.0, 3.0, 1.0], [1.0, 1.001, 1.0]];
    for (of, by, same) in [
        (None, None, true),
        (Some(three), Some(three), true),
        (Some(one), None, true),
        (None, Some(one), true),
        (Some(three), None, false),
        (Some(near), None, false),
        (None, Some(near), false),
        (Some(three), Some(near), false),
    ] {
        let what = format!("sections {of:?}, surface {by:?}");
        let (sections, surface) = hats((&knots, of), (&knots, by));
        // The surface its sections make, for where they are.
        let (_, right) = hats((&knots, of), (&knots, of));
        let miss = (0..=64).fold(0.0_f64, |m, i| {
            let u = f64::from(i) / 64.0;
            (v.iter()).fold(m, |m, &v| {
                m.max(dist(&at(&surface, u, v), &at(&right, u, v)))
            })
        });
        match measured(surface, &sections, &v) {
            Ok(got) if same => assert!(got.through < 1e-13, "{what}: {}", got.through),
            Ok(got) => {
                assert!(miss > 1e-4, "{what}: {miss}");
                assert!(got.through >= miss, "{what}: {} < {miss}", got.through);
            }
            // The weights are too far apart to divide by.
            Err(SkinError::WeightsLost) => assert!(by == Some(near) && of == Some(three), "{what}"),
            Err(e) => panic!("{what}: {e}"),
        }
    }
    // At u = 0.125 the surface is at 0.5, the sections at 0.75.
    let (sections, surface) = hats((&knots, Some(three)), (&knots, None));
    let p = at(&surface, 0.125, 0.0);
    assert!(dist(&p, &[0.5, 0.5, 0.0]) < 1e-15, "{p:?}");
    let off = 0.25 * 2.0_f64.sqrt();
    assert!(measured(surface, &sections, &v).unwrap().through >= off);
    // Plain sections under the weights 1, 3, 1: no small bound either.
    let (sections, surface) = hats((&knots, None), (&knots, Some(three)));
    match measured(surface, &sections, &v) {
        Ok(got) => assert!(got.through >= off, "{}", got.through),
        Err(e) => assert_eq!(e, SkinError::WeightsLost),
    }
}

/// Coordinates whose squares vanish count all the same: sections from (0, 0, z) to (m, 0, z) at z = 0 and
/// m, of weights 1 / m, have the control columns of the unit square once multiplied out, and are all but
/// a whole diagonal from it. The expected bounds are the distance at (1, 1), `sqrt(2) (1 - m)`.
#[test]
fn a_tiny_section_s_reach_is_not_lost() {
    let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let square = vec![
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 1.0],
    ];
    let net = Net::new(2, 2, square).unwrap();
    for m in [1e-200, 1e-160, 1e-154, 1e-100, 1e-3] {
        let across = [0.0, m].map(|z| {
            let ends = vec![[0.0, 0.0, z], [m, 0.0, z]];
            NurbsCurve::new(line.clone(), ends, Some(vec![1.0 / m; 2])).unwrap()
        });
        let sections = CompatibleCurves::from_curves(&across).unwrap();
        let apart = 2.0_f64.sqrt() * (1.0 - m);
        let surface = NurbsSurface::new(line.clone(), line.clone(), net.clone(), None).unwrap();
        let got = measured(surface, &sections, &[0.0, 1.0]).unwrap().through;
        assert!(got >= apart && got < 1.5, "{m}: {got} under {apart}");
        // The same with the weights of one written out: too far apart to divide, or no smaller.
        let ones = Some(Net::new(2, 2, vec![1.0; 4]).unwrap());
        let surface = NurbsSurface::new(line.clone(), line.clone(), net.clone(), ones).unwrap();
        match measured(surface, &sections, &[0.0, 1.0]) {
            Ok(got) => assert!(got.through >= apart, "{m}: {} under {apart}", got.through),
            Err(e) => assert_eq!(e, SkinError::WeightsLost),
        }
    }
}

/// A reach and a difference of weights whose product vanishes are still a distance once divided by the
/// least weight: weights 5/4 of the sections' on control points 4/5 of theirs are m / 5 away.
#[test]
fn a_tiny_reach_over_tiny_weights_is_not_lost() {
    let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    for (m, w) in [
        (1e-200, 1e-130),
        (1e-160, 1e-150),
        (1.0, 1e-200),
        (1e-200, 1.0),
    ] {
        let rows = vec![[0.0; 3], [m, 0.0, 0.0], [0.0; 3], [m, 0.0, 0.0]];
        let sections = CompatibleCurves::new(line.clone(), 2, rows, Some(vec![w; 4])).unwrap();
        let near = vec![[0.0; 3], [0.0; 3], [0.8 * m, 0.0, 0.0], [0.8 * m, 0.0, 0.0]];
        let surface = NurbsSurface::new(
            line.clone(),
            line.clone(),
            Net::new(2, 2, near).unwrap(),
            Some(Net::new(2, 2, vec![1.25 * w; 4]).unwrap()),
        );
        let got = measured(surface.unwrap(), &sections, &[0.0, 1.0]).unwrap();
        assert!(got.through >= 0.19999 * m, "{m} {w}: {}", got.through);
    }
}
