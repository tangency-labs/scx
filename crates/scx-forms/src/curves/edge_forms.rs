// Written for solidcorex. Apache-2.0.
//! PF1534: SolidCraft's non-display uses of the pin's `EvalCurve` (its kernel
//! `eval_geometry::CurveGeometry`: control hulls, chord samples, swept controls) read an
//! edge's curve over its interval as the curve's NURBS form ([`Curve::nurbs_form`]) and pass
//! that form, on its own domain, to [`chord_samples`] and [`swept_controls`]. These tests
//! hold that composition to each kind's own curve (truth), not to the form alone: the
//! circle's, ellipse's and hyperbola's forms run on a parameter of their own
//! ([`scx_curve::nurbs_form::FormMap`]), which a caller never has to map.

use core::f64::consts::FRAC_1_SQRT_2;

use scx_curve::{Circle, Curve, Ellipse, Hyperbola, Line, Parabola};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::parameter_line::homogeneous_points;

use super::{chord_samples, swept_controls};

fn frame() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 3.0),
        Vec3::new(0.3, -0.4, 1.0),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// One edge of every kind, with its interval.
fn edges() -> Vec<(&'static str, Curve, Extent1d)> {
    let f = frame();
    let ext = |a, b| Extent1d::new(a, b).unwrap();
    // A rational quarter circle of radius 4 about the origin, in z = 1.
    let w = FRAC_1_SQRT_2;
    let quarter = NurbsCurve::from_homogeneous(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[4.0, 0.0, 1.0], [4.0 * w, 4.0 * w, w], [0.0, 4.0, 1.0]],
        vec![1.0, w, 1.0],
    )
    .unwrap();
    vec![
        (
            "line",
            Line::new(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.5, -1.0, 2.0))
                .unwrap()
                .into(),
            ext(-0.5, 1.5),
        ),
        (
            "circle",
            Circle::new(f, mm(7.0), Sense::Forward).unwrap().into(),
            ext(0.3, 5.9),
        ),
        (
            "reversed circle",
            Circle::new(f, mm(7.0), Sense::Reversed).unwrap().into(),
            ext(-2.0, 1.0),
        ),
        (
            "ellipse",
            Ellipse::new(f, mm(7.0), mm(3.0), Sense::Forward)
                .unwrap()
                .into(),
            ext(0.0, core::f64::consts::TAU),
        ),
        (
            "parabola",
            Parabola::new(f, mm(2.5), Sense::Forward).unwrap().into(),
            ext(-3.0, 2.0),
        ),
        (
            "hyperbola",
            Hyperbola::new(f, mm(2.0), mm(1.5), Sense::Reversed)
                .unwrap()
                .into(),
            ext(-0.7, 1.9),
        ),
        ("nurbs", Curve::Nurbs(quarter.into()), ext(0.2, 0.9)),
    ]
}

/// The edge itself, densely, from `lo` to `hi`.
fn truth(curve: &Curve, over: Extent1d) -> Vec<Point3> {
    const N: usize = 20_000;
    (0..=N)
        .map(|i| curve.point(over.min() + over.length() * i as f64 / N as f64))
        .collect()
}

fn to_segment(p: Point3, a: Point3, b: Point3) -> f64 {
    p.distance(scx_num::line::nearest_on_segment(p, a, b).0)
}

fn to_path(p: Point3, path: &[Point3]) -> f64 {
    path.windows(2)
        .map(|w| to_segment(p, w[0], w[1]))
        .fold(f64::INFINITY, f64::min)
}

fn close(a: Point3, b: Point3, tol: f64) -> bool {
    (a - b).length() <= tol
}

// The pin's `CurveGeometry::path_samples` (pipe paths): the form sampled on its own domain
// is a path from the edge's start to its end whose chords stay within the tolerance of the
// edge itself, every kind, and the domain reversed gives the same path reversed.
#[test]
fn an_edge_s_form_is_sampled_within_the_tolerance_of_the_edge_both_ways() {
    const TOL: f64 = 1e-3;
    for (name, curve, over) in edges() {
        let form = curve.nurbs_form(over).unwrap();
        let d = form.curve.domain();
        let path = chord_samples(&form.curve, [d.min(), d.max()], TOL, 32_768).unwrap();
        let (start, end) = (curve.point(over.min()), curve.point(over.max()));
        assert!(close(path[0], start, 1e-9), "{name}: start");
        assert!(close(*path.last().unwrap(), end, 1e-9), "{name}: end");
        let dense = truth(&curve, over);
        // Every station is on the edge (the dense truth's own chords are under 1e-6 here).
        let off = path.iter().map(|&p| to_path(p, &dense)).fold(0.0, f64::max);
        assert!(off < 1e-5, "{name}: a station {off} off the edge");
        // The edge stays within the tolerance of the path.
        let gap = dense.iter().map(|&p| to_path(p, &path)).fold(0.0, f64::max);
        assert!(
            gap <= TOL + 1e-9,
            "{name}: the edge strays {gap} from its samples"
        );
        let back = chord_samples(&form.curve, [d.max(), d.min()], TOL, 32_768).unwrap();
        assert_eq!(back.len(), path.len(), "{name}");
        assert!(
            back.iter()
                .rev()
                .zip(&path)
                .all(|(&a, &b)| close(a, b, 1e-12)),
            "{name}: reversed"
        );
    }
}

// The pin's `CurveGeometry::control_points` (surface_replace's support boundary,
// support_binding's capture): the form's homogeneous controls have positive weights, start
// and end at the edge's ends, and hull the edge (their box holds every point of it).
#[test]
fn an_edge_s_form_controls_hull_the_edge() {
    for (name, curve, over) in edges() {
        let form = curve.nurbs_form(over).unwrap();
        let controls = homogeneous_points(&form.curve);
        assert!(controls.iter().all(|c| c[3] > 0.0), "{name}: weights");
        let points: Vec<Point3> = controls
            .iter()
            .map(|c| Point3::new(c[0] / c[3], c[1] / c[3], c[2] / c[3]))
            .collect();
        assert!(close(points[0], curve.point(over.min()), 1e-9), "{name}");
        assert!(
            close(*points.last().unwrap(), curve.point(over.max()), 1e-9),
            "{name}"
        );
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in &points {
            for (k, x) in p.to_array().into_iter().enumerate() {
                lo[k] = lo[k].min(x);
                hi[k] = hi[k].max(x);
            }
        }
        let slack = 1e-9;
        for p in truth(&curve, over) {
            let p = p.to_array();
            assert!(
                (0..3).all(|k| lo[k] - slack <= p[k] && p[k] <= hi[k] + slack),
                "{name}: {p:?} outside the control box"
            );
        }
    }
}

// The pin's `CurveGeometry::planar_wall_strip` (a planar Form's thicken walls): the strip
// swept from the form between two offsets has the edge itself, translated, along both of
// its sides, and its corners at the edge's translated ends.
#[test]
fn an_edge_s_swept_strip_has_the_edge_along_both_sides() {
    let offsets = [Vec3::new(0.0, 0.0, -0.5), Vec3::new(0.2, -0.1, 1.5)];
    for (name, curve, over) in edges() {
        let form = curve.nurbs_form(over).unwrap();
        let d = form.curve.domain();
        let strip = swept_controls(
            &form.curve,
            [d.min(), d.max()],
            offsets,
            &mut Budget::unlimited(),
        )
        .unwrap();
        for (side, offset) in offsets.into_iter().enumerate() {
            let u = side as f64;
            for k in 0..=64 {
                let s = d.min() + d.length() * f64::from(k) / 64.0;
                let p = Point3::from_array(
                    strip
                        .point([u, s], [Approach::Above, Approach::Above])
                        .unwrap(),
                );
                // the strip's point is the form's, which is the edge's at its own parameter
                let q = Point3::from_array(form.curve.point(s, Approach::Above).unwrap()) + offset;
                assert!(close(p, q, 1e-9), "{name}: side {side} at {s}");
                let t = form.map.from_form(s);
                assert!(
                    close(p, curve.point(t) + offset, 1e-8),
                    "{name}: side {side} off the edge at {t}"
                );
            }
        }
    }
}
