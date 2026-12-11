// Written for solidcorex. Apache-2.0.
//! PF2982: a curve's length bracket encloses its exact length, strictly, for every conic and
//! for a NURBS curve over part of its domain, short arcs included. Truth: `data/conic_lengths.txt`,
//! each length by 50-digit mpmath quadrature of the curve's own speed on the exact double
//! inputs (`data/conic_lengths.py`), as the doubles just below and just above it. Before
//! PF2982 the conics took their B-spline twin's bracket, certified for the twin's rounded
//! control points and not for the conic, and a NURBS curve its restriction's, whose inserted
//! knots round its points: the ellipse 15 by 8 over `[0.1, 0.1000001]` was bracketed within
//! `3e-20` of `8.099669259340138e-7`, its length `8.0996692567433115e-7`.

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

use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse, Hyperbola, Parabola};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::length::{MAX_PIECES, Short};
use scx_nurbs::{KnotVector, NurbsCurve};

/// A frame away from the origin and turned, so a form's control points round at its size.
fn away() -> Frame {
    Frame::new(
        Point3::new(31.0, -12.5, 7.25),
        Vec3::new(0.3, -0.4, 1.0),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn bezier(points: &[[f64; 3]], weights: Option<Vec<f64>>) -> Curve {
    let p = points.len() - 1;
    let mut knots = vec![0.0; p + 1];
    knots.extend(vec![1.0; p + 1]);
    let k = KnotVector::new(p, knots).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(k, points.to_vec(), weights).unwrap(),
    ))
}

/// A line of the truth file as its curve, range and truth's doubles below and above.
fn case(line: &str) -> (String, Curve, f64, f64, f64, f64) {
    let line = line.split('#').next().unwrap();
    let words: Vec<&str> = line.split_whitespace().collect();
    let num: Vec<f64> = words[1..].iter().map(|w| w.parse().unwrap()).collect();
    let n = num.len();
    let (t1, t2, below, above) = (num[n - 4], num[n - 3], num[n - 2], num[n - 1]);
    let cubic = [
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.0],
        [3.0, -1.0, 1.0],
        [4.0, 1.0, 0.5],
    ];
    let curve: Curve = match words[0] {
        "ellipse" => Ellipse::new(away(), mm(num[0]), mm(num[1]), Sense::Forward)
            .unwrap()
            .into(),
        "hyperbola" => Hyperbola::new(away(), mm(num[0]), mm(num[1]), Sense::Reversed)
            .unwrap()
            .into(),
        "parabola" => Parabola::new(away(), mm(num[0]), Sense::Forward)
            .unwrap()
            .into(),
        "circle" => Circle::new(away(), mm(num[0]), Sense::Forward)
            .unwrap()
            .into(),
        "cubic" => bezier(&cubic, None),
        "cubic_far" => bezier(
            &cubic.map(|p| [100.0 + p[0], -250.0 + p[1], 75.0 + p[2]]),
            None,
        ),
        "quarter" => bezier(
            &[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
            Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
        ),
        k => panic!("kind {k}"),
    };
    (line.trim().to_owned(), curve, t1, t2, below, above)
}

fn cases() -> Vec<(String, Curve, f64, f64, f64, f64)> {
    include_str!("data/conic_lengths.txt")
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(case)
        .collect()
}

/// Every case's bracket holds its exact length strictly, asked no width (to its floor) and
/// a width a millionth of the length (met, but where the ellipse's series stops at its
/// floor); short arcs of a circle, a parabola or a hyperbola end
/// within a few hundred `eps` of their length, as the B-spline twins' rounding no longer
/// enters, and so does a flat ellipse's past the series' cost.
#[test]
fn every_curve_s_length_bracket_holds_its_exact_length() {
    for (name, c, t1, t2, below, above) in cases() {
        let range = Extent1d::new(t1, t2).unwrap();
        for width in [0.0, 1e-6 * above] {
            let br = c.length_bracket(range, width).unwrap();
            assert!(
                br.lower <= below && above <= br.upper,
                "{name} at {width}: {br:?}"
            );
            // the series stops at its floor, wider than asked on a tiny ellipse's short arc
            let series_floor = name.starts_with("ellipse") && br.short == Some(Short::Floor);
            if width > 0.0 && !series_floor {
                assert!(
                    br.short.is_none() && br.width() <= width,
                    "{name} at {width}: {br:?}"
                );
            }
            // the ellipse's series (PF2976), where it answers, has its own floor, about
            // `eps` times its size (ellipse-review-1 note 2); the pieces' is the arc's
            let conic = ["hyperbola", "parabola", "circle"]
                .iter()
                .any(|k| name.starts_with(k));
            if t2 - t1 < 1e-5 && conic {
                assert!(
                    br.width() <= 512.0 * f64::EPSILON * above,
                    "{name} at {width}: {br:?}"
                );
            }
        }
    }
}

/// A flat ellipse's short arc, past the series' cost, is bracketed from the ellipse's own
/// pieces to within a few hundred `eps` of its length (its B-spline twin's bracket missed
/// it).
#[test]
fn a_flat_ellipse_s_short_arc_is_bracketed_to_its_rounding() {
    let (_, c, t1, t2, below, above) = cases()
        .into_iter()
        .find(|k| k.0.starts_with("ellipse 10.0 0.01 0.3"))
        .unwrap();
    let br = c
        .length_bracket(Extent1d::new(t1, t2).unwrap(), 0.0)
        .unwrap();
    assert!(br.lower <= below && above <= br.upper, "{br:?}");
    assert!(br.width() <= 512.0 * f64::EPSILON * above, "{br:?}");
}

/// Every case's length is proved at most a millionth above its truth and more than a
/// millionth below it ([`Curve::length_at_most`], which took the B-spline twin for every
/// ellipse).
#[test]
fn every_curve_s_length_is_proved_either_side_of_its_exact_length() {
    for (name, c, t1, t2, below, above) in cases() {
        let range = Extent1d::new(t1, t2).unwrap();
        let hair = 1e-6 * above;
        assert_eq!(
            c.length_at_most(range, above + hair, MAX_PIECES),
            Ok(Some(true)),
            "{name}"
        );
        assert_eq!(
            c.length_at_most(range, below - hair, MAX_PIECES),
            Ok(Some(false)),
            "{name}"
        );
    }
}

/// Copies of a conic (moved, turned, run the other way) have the same bracket bit for bit:
/// it is the conic's, from its sizes and range alone.
#[test]
fn copies_of_a_conic_share_its_length_bracket() {
    let f = |o: [f64; 3], x: [f64; 3]| {
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(x[0], x[1], x[2]),
        )
        .unwrap()
    };
    let frames = [
        f([0.0; 3], [1.0, 0.0, 0.0]),
        f([123.4, -5.6, 7.8], [0.6, 0.8, 0.0]),
    ];
    let range = Extent1d::new(0.3, 1.7).unwrap();
    for sense in [Sense::Forward, Sense::Reversed] {
        let kinds = |fr: &Frame| -> [Curve; 3] {
            [
                Ellipse::new(*fr, mm(10.0), mm(0.01), sense).unwrap().into(),
                Hyperbola::new(*fr, mm(3.0), mm(2.0), sense).unwrap().into(),
                Parabola::new(*fr, mm(0.4), sense).unwrap().into(),
            ]
        };
        let base = kinds(&frames[0]);
        for fr in &frames[1..] {
            for (a, b) in base.iter().zip(kinds(fr).iter()) {
                assert_eq!(
                    a.length_bracket(range, 1e-9).unwrap(),
                    b.length_bracket(range, 1e-9).unwrap()
                );
            }
        }
    }
}
