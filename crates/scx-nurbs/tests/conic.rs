// Written for solidcorex. Apache-2.0.
//! Circular and elliptical arcs of degree 2, 4 and 5 (the pin's `crv_common` tests) and the
//! pin's `nlib.crv_common` goldens whose inputs are named cases.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use scx_nurbs::conic::{DEFAULT_ANGLE_TOL, circle_weights};
use scx_nurbs::{
    Approach, CircularArc, ConicDegree, ConicError, EllipseAngle, EllipticalArc, NurbsCurve,
};

const DEGREES: [ConicDegree; 3] = [
    ConicDegree::Quadratic,
    ConicDegree::Quartic,
    ConicDegree::Quintic,
];

fn unit_arc(start: f64, end: f64) -> CircularArc {
    CircularArc {
        center: [1.0, 2.0, 3.0],
        x: [2.0, 0.0, 0.0],
        y: [0.0, 3.0, 0.0],
        radius: 2.0,
        start,
        end,
    }
}

/// The homogeneous control points `(x w, y w, z w, w)`.
fn homogeneous(c: &NurbsCurve<3>) -> Vec<[f64; 4]> {
    let n = c.points().len();
    let w = c.weights().map_or_else(|| vec![1.0; n], <[f64]>::to_vec);
    let p = c.weighted_points().unwrap_or_else(|| c.points());
    p.iter()
        .zip(&w)
        .map(|(p, &w)| [p[0], p[1], p[2], w])
        .collect()
}

fn on_circle(c: &NurbsCurve<3>, arc: &CircularArc) {
    let d = c.domain();
    for k in 0..=20 {
        let t = d.min() + (d.max() - d.min()) * f64::from(k) / 20.0;
        let p = c.point(t, Approach::Above).unwrap();
        let r = (0..3)
            .map(|i| (p[i] - arc.center[i]) * (p[i] - arc.center[i]))
            .sum::<f64>()
            .sqrt();
        assert!((r - arc.radius).abs() < 1e-9, "t={t} |d|={r}");
    }
}

/// The pin's `quadratic_quarter_circle`.
#[test]
fn quadratic_quarter_circle() {
    let arc = unit_arc(0.0, 90.0);
    let c = NurbsCurve::quadratic_arc(&arc, DEFAULT_ANGLE_TOL, 0).unwrap();
    assert_eq!((c.points().len(), c.degree()), (3, 2));
    assert_eq!(c.knots(), &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let w = c.weights().unwrap()[1];
    assert!((w - core::f64::consts::FRAC_1_SQRT_2).abs() < 1e-15);
    on_circle(&c, &arc);
}

/// The pin's `full_circles_close`.
#[test]
fn full_circles_close() {
    for degree in DEGREES {
        let arc = unit_arc(30.0, 30.0);
        let c = NurbsCurve::circular_arc(&arc, DEFAULT_ANGLE_TOL, degree).unwrap();
        let pw = homogeneous(&c);
        assert_eq!(pw[0], pw[pw.len() - 1], "{degree:?}");
        on_circle(&c, &arc);
    }
}

/// The pin's `partial_arcs_lie_on_circle`.
#[test]
fn partial_arcs_lie_on_circle() {
    for degree in DEGREES {
        for (s, e) in [(0.0, 45.0), (10.0, 200.0), (-30.0, 250.0), (100.0, 50.0)] {
            let arc = unit_arc(s, e);
            let c = NurbsCurve::circular_arc(&arc, DEFAULT_ANGLE_TOL, degree).unwrap();
            on_circle(&c, &arc);
        }
    }
}

/// The pin's `weights_of_half_circle`.
#[test]
fn weights_of_half_circle() {
    let w = circle_weights(0.0, 180.0, ConicDegree::Quadratic).unwrap();
    assert_eq!(w.len(), 5);
    assert_eq!(w[0], 1.0);
    assert_eq!(w[2], 1.0);
    assert!((w[1] - core::f64::consts::FRAC_1_SQRT_2).abs() < 1e-15);
}

/// The pin's `zero_axis_fails`.
#[test]
fn zero_axis_fails() {
    let mut arc = unit_arc(0.0, 90.0);
    arc.x = [0.0; 3];
    assert_eq!(
        NurbsCurve::quadratic_arc(&arc, DEFAULT_ANGLE_TOL, 0),
        Err(ConicError::ZeroAxis)
    );
}

/// The pin's `parallel_tangents_fail_as_typed_input_failures`: a sweep so short that its
/// tangents are parallel defeats the quartic.
#[test]
fn parallel_tangents_defeat_the_quartic() {
    let arc = CircularArc {
        center: [1.0, 2.0, 3.0],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        radius: 10.0,
        start: 0.0,
        end: 1.2e-6,
    };
    for e in [
        NurbsCurve::quartic_arc(&arc, DEFAULT_ANGLE_TOL).unwrap_err(),
        NurbsCurve::circular_arc(&arc, DEFAULT_ANGLE_TOL, ConicDegree::Quartic).unwrap_err(),
    ] {
        assert_eq!(e, ConicError::ParallelTangents);
        assert_eq!(e.name(), "conic_parallel_tangents");
    }
}

/// The pin's `ellipse_points_satisfy_equation`.
#[test]
fn ellipse_points_satisfy_equation() {
    let e = EllipticalArc {
        center: [0.0; 3],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        major: 3.0,
        minor: 1.5,
        start: 20.0,
        end: 300.0,
    };
    for angle in [EllipseAngle::Circle, EllipseAngle::Polar] {
        for degree in DEGREES {
            let c = NurbsCurve::elliptical_arc(&e, 0.01, angle, degree).unwrap();
            let d = c.domain();
            for k in 0..=10 {
                let t = d.min() + (d.max() - d.min()) * f64::from(k) / 10.0;
                let p = c.point(t, Approach::Above).unwrap();
                let (a, b) = (p[0] / 3.0, p[1] / 1.5);
                let v = a * a + b * b;
                assert!((v - 1.0).abs() < 1e-9, "{angle:?} {degree:?} {v}");
            }
        }
    }
}

/// The pin's `non_finite_end_angle_is_rejected`, and the turn limit (the pin's
/// `optional_elliptical_arc_work_..._stops_actual_turns` without its work meter).
#[test]
fn non_finite_and_far_end_angles_are_rejected() {
    let e = EllipticalArc {
        center: [0.0; 3],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        major: 3.0,
        minor: 1.5,
        start: 0.0,
        end: f64::INFINITY,
    };
    let q = ConicDegree::Quadratic;
    assert!(matches!(
        NurbsCurve::elliptical_arc(&e, DEFAULT_ANGLE_TOL, EllipseAngle::Circle, q),
        Err(ConicError::AngleNotFinite { .. })
    ));
    let far = EllipticalArc { end: 1.0e9, ..e };
    assert_eq!(
        NurbsCurve::elliptical_arc(&far, DEFAULT_ANGLE_TOL, EllipseAngle::Circle, q),
        Err(ConicError::TooManyTurns)
    );
    let full = EllipticalArc { end: 360.0, ..e };
    let c = NurbsCurve::elliptical_arc(&full, DEFAULT_ANGLE_TOL, EllipseAngle::Circle, q).unwrap();
    assert_eq!(c.points().len(), 9);
    assert_eq!(c.knots().len(), 12);
}

/// Each angle that is not finite is named as such, the start as the end, by the ellipse as by
/// the circle.
#[test]
fn an_angle_that_is_not_finite_is_named() {
    for (start, end, bad) in [
        (f64::NAN, 90.0, f64::NAN),
        (f64::INFINITY, 90.0, f64::INFINITY),
        (f64::NEG_INFINITY, 90.0, f64::NEG_INFINITY),
        (0.0, f64::NAN, f64::NAN),
        (0.0, f64::INFINITY, f64::INFINITY),
        (0.0, f64::NEG_INFINITY, f64::NEG_INFINITY),
    ] {
        let e = EllipticalArc {
            center: [0.0; 3],
            x: [1.0, 0.0, 0.0],
            y: [0.0, 1.0, 0.0],
            major: 3.0,
            minor: 1.5,
            start,
            end,
        };
        for degree in DEGREES {
            let circle = NurbsCurve::circular_arc(&unit_arc(start, end), DEFAULT_ANGLE_TOL, degree);
            let ellipse = [EllipseAngle::Circle, EllipseAngle::Polar]
                .map(|angle| NurbsCurve::elliptical_arc(&e, DEFAULT_ANGLE_TOL, angle, degree));
            for got in ellipse.into_iter().chain([circle]) {
                match got {
                    Err(ConicError::AngleNotFinite { angle }) => {
                        assert_eq!(angle.to_bits(), bad.to_bits(), "{start} to {end}");
                    }
                    got => panic!("{start} to {end}, {degree:?}: {got:?}"),
                }
            }
        }
    }
}

/// The pin's `NL_*_ERR` number of an error.
fn status(e: &ConicError) -> f64 {
    match e {
        ConicError::ZeroAxis => 17.0,
        ConicError::ParallelTangents | ConicError::EmptySegment => 14.0,
        ConicError::NotConverged => 12.0,
        ConicError::Numerical => 11.0,
        e => panic!("no status: {e}"),
    }
}

fn nums(s: &str) -> Vec<f64> {
    s.split_whitespace().map(|x| x.parse().unwrap()).collect()
}

fn near(a: f64, b: f64, scale: f64) -> bool {
    (a - b).abs() <= 1e-9 * scale.max(a.abs()).max(b.abs()).max(1.0)
}

/// `F` values in full, or `B count` then `sum, |sum|, sum (j + 1) x_j` per 256 entries.
fn same_values(name: &str, field: &str, got: &[f64]) {
    let (tag, rest) = field.trim().split_at(1);
    let want = nums(rest);
    match tag {
        "F" | "W" => {
            assert_eq!(got.len(), want.len(), "{name}");
            for (a, b) in got.iter().zip(&want) {
                assert!(near(*a, *b, 0.0), "{name}: {got:?} {want:?}");
            }
        }
        "B" => {
            assert_eq!(got.len(), want[0] as usize, "{name}");
            for (block, sums) in got.chunks(256).zip(want[1..].chunks(3)) {
                let abs: f64 = block.iter().map(|x| x.abs()).sum();
                let sum: f64 = block.iter().sum();
                let weighted: f64 = block
                    .iter()
                    .enumerate()
                    .map(|(j, x)| (j + 1) as f64 * x)
                    .sum();
                assert!(near(sum, sums[0], abs), "{name}: sum {sum} {}", sums[0]);
                assert!(near(abs, sums[1], abs), "{name}: abs {abs} {}", sums[1]);
                assert!(
                    near(weighted, sums[2], abs * block.len() as f64),
                    "{name}: weighted {weighted} {}",
                    sums[2]
                );
            }
        }
        t => panic!("{name}: {t}"),
    }
}

/// Every golden: the same status, and for a curve the same counts, homogeneous control
/// points and knots (to 1e-9 relative); for the weights, the same weights.
#[test]
fn the_pins_goldens() {
    let text = include_str!("data/crv_common_arcs.txt");
    let mut count = 0;
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.split(" | ").collect();
        let (name, op) = (f[0], f[1]);
        let v3 = |s: &str| -> [f64; 3] {
            let v = nums(s);
            [v[0], v[1], v[2]]
        };
        let (center, x, y) = (v3(f[2]), v3(f[3]), v3(f[4]));
        let r = nums(f[5]);
        let se = nums(f[6]);
        let at: f64 = f[7].parse().unwrap();
        let angle = match f[8] {
            "0" => EllipseAngle::Circle,
            "1" => EllipseAngle::Polar,
            a => panic!("{name}: {a}"),
        };
        let degree = match f[9] {
            "2" => ConicDegree::Quadratic,
            "4" => ConicDegree::Quartic,
            "5" => ConicDegree::Quintic,
            d => panic!("{name}: {d}"),
        };
        let want_status: f64 = f[10].parse().unwrap();
        let arc = CircularArc {
            center,
            x,
            y,
            radius: r[0],
            start: se[0],
            end: se[1],
        };
        let ellipse = EllipticalArc {
            center,
            x,
            y,
            major: r[0],
            minor: r[1],
            start: se[0],
            end: se[1],
        };
        count += 1;
        if op == "circ_weights" {
            let w = circle_weights(se[0], se[1], degree);
            match w {
                Ok(w) => {
                    assert_eq!(want_status, 0.0, "{name}");
                    same_values(name, f[11], &w);
                }
                Err(e) => assert_eq!(status(&e), want_status, "{name}"),
            }
            continue;
        }
        let got = match op {
            "circ_arc" => NurbsCurve::circular_arc(&arc, DEFAULT_ANGLE_TOL, degree),
            "circ_arc_tol" => NurbsCurve::circular_arc(&arc, at, degree),
            "quadratic_arc_tol" => NurbsCurve::quadratic_arc(&arc, at, 0),
            "quartic_arc_tol" => NurbsCurve::quartic_arc(&arc, at),
            "quintic_arc_tol" => NurbsCurve::quintic_arc(&arc, at),
            "elliptical_arc_tol" => {
                let at = if at <= 0.0 { DEFAULT_ANGLE_TOL } else { at };
                NurbsCurve::elliptical_arc(&ellipse, at, EllipseAngle::Circle, degree)
            }
            "elliptical_arc_ang_type_tol" => {
                NurbsCurve::elliptical_arc(&ellipse, at, angle, degree)
            }
            op => panic!("{name}: {op}"),
        };
        match got {
            Err(e) => assert_eq!(status(&e), want_status, "{name}: {e}"),
            Ok(c) => {
                assert_eq!(want_status, 0.0, "{name}");
                let dims = nums(f[11].trim().trim_start_matches('C'));
                assert_eq!(
                    [c.points().len() - 1, c.degree(), c.knots().len() - 1],
                    [dims[0] as usize, dims[1] as usize, dims[2] as usize],
                    "{name}"
                );
                let pw: Vec<f64> = homogeneous(&c).concat();
                same_values(name, f[12], &pw);
                same_values(name, f[13], c.knots());
            }
        }
    }
    assert_eq!(count, 140);
}
