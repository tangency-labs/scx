// Written for solidcorex. Apache-2.0.
//! PF2982: a curve's length bracket encloses its exact length, strictly, for every conic and
//! for a NURBS curve over part of its domain, short arcs included. Truth: `data/conic_lengths.txt`,
//! each length by 50-digit mpmath quadrature of the curve's own speed on the exact double
//! inputs (`data/conic_lengths.py`), as the doubles just below and just above it. Before
//! PF2982 the conics took their B-spline twin's bracket, certified for the twin's rounded
//! control points and not for the conic, and a NURBS curve its restriction's, whose inserted
//! knots round its points: the ellipse 15 by 8 over `[0.1, 0.1000001]` was bracketed within
//! `3e-20` of `8.099669259340138e-7`, its length `8.0996692567433115e-7`. Before PF2990 a
//! NURBS piece floored at its whole knot span's rounding (the rational cubic `rational_far`
//! over `[0.5, 0.5 + 3e-13]` missed a millionth of its length); before PF2991 a hyperbola past
//! `|t|` near 355 had no bracket.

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

use scx_curve::{Circle, Curve, CurveError, Ellipse, Hyperbola, Parabola};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::arc_length::{AtLength, point_rounding};
use scx_nurbs::length::{LengthError, MAX_PIECES};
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

/// A curve of the truth files by its kind and sizes.
fn curve(kind: &str, num: &[f64]) -> Curve {
    let cubic = [
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.0],
        [3.0, -1.0, 1.0],
        [4.0, 1.0, 0.5],
    ];
    match kind {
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
        "rational_far" => bezier(
            &cubic.map(|p| [1e4 + 1e3 * p[0], 1e4 + 1e3 * p[1], 1e4 + 1e3 * p[2]]),
            Some(vec![1.0, 2e-9, 5e-9, 1.0]),
        ),
        "quarter" => bezier(
            &[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
            Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
        ),
        k => panic!("kind {k}"),
    }
}

/// A line of a truth file as its text, kind and numbers.
fn words(line: &str) -> (String, String, Vec<f64>) {
    let line = line.split('#').next().unwrap();
    let words: Vec<&str> = line.split_whitespace().collect();
    let num = words[1..].iter().map(|w| w.parse().unwrap()).collect();
    (line.trim().to_owned(), words[0].to_owned(), num)
}

/// A line of the truth file as its curve, range and truth's doubles below and above.
fn case(line: &str) -> (String, Curve, f64, f64, f64, f64) {
    let (line, kind, num) = words(line);
    let n = num.len();
    let (t1, t2, below, above) = (num[n - 4], num[n - 3], num[n - 2], num[n - 1]);
    (line, curve(&kind, &num), t1, t2, below, above)
}

fn cases() -> Vec<(String, Curve, f64, f64, f64, f64)> {
    include_str!("data/conic_lengths.txt")
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(case)
        .collect()
}

/// Every case's bracket holds its exact length strictly, asked no width (to its floor) and
/// a width a millionth of the length (met); short arcs of a circle, a parabola or a hyperbola end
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
            // met everywhere: where the ellipse's series stops at its floor (a tiny ellipse's
            // short arc) its pieces take it (PF2985)
            if width > 0.0 {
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

/// PF2985 (ellipse-review-1 note 2): where the series' floor, about `eps` times the
/// ellipse's size and more far from 0, is past the width asked, an arc whose own pieces
/// reach it takes them: a short arc of a large ellipse, and an arc far from 0, are
/// bracketed as narrow as their cap allows (before, the series stopped at its floor: `3e-9` wide on
/// the 74514 by 859081 arc of length 3.35, `0.49` wide on an arc near `7.5e8`).
#[test]
fn an_ellipse_arc_past_the_series_floor_takes_its_pieces() {
    for (name, c, t1, t2, below, above) in cases() {
        let big = name.starts_with("ellipse 74514.0 859081.0");
        let far = t1.abs() > 1e6;
        if !(name.starts_with("ellipse") && (big || far)) {
            continue;
        }
        // far from 0 the pieces reach a billionth of the length within their cap (a
        // trillionth would take about 2e5)
        let width = if far { 1e-9 } else { 1e-12 } * above;
        let br = c
            .length_bracket(Extent1d::new(t1, t2).unwrap(), width)
            .unwrap();
        assert!(br.lower <= below && above <= br.upper, "{name}: {br:?}");
        assert!(br.short.is_none() && br.width() <= width, "{name}: {br:?}");
    }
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

/// A case of `data/conic_params.txt`: the curve, its range, the start, the signed length and
/// the accuracy asked, the exact parameter's doubles below and above, and the speed there.
struct ParamCase {
    name: String,
    curve: Curve,
    range: Extent1d,
    start: f64,
    length: f64,
    accuracy: f64,
    below: f64,
    above: f64,
    speed: f64,
}

fn param_cases() -> Vec<ParamCase> {
    include_str!("data/conic_params.txt")
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| {
            let (name, kind, num) = words(l);
            let n = num.len();
            let at = |k: usize| num[n - 8 + k];
            ParamCase {
                name,
                curve: curve(&kind, &num),
                range: Extent1d::new(at(0), at(1)).unwrap(),
                start: at(2),
                length: at(3),
                accuracy: at(4),
                below: at(5),
                above: at(6),
                speed: at(7),
            }
        })
        .collect()
}

/// PF2985: the parameter a length along every curve kind but the line and the circle lies
/// within its bound of the exact parameter (50-digit truths, `data/conic_params.txt`),
/// strictly: the bound less the evaluated point's rounding still covers the distance, as
/// the parameter is enclosed from the curve's own brackets in its own parameter. Before
/// PF2985 it was the NURBS form's, its brackets certified for the form's rounded control
/// points and its parameter mapped back through a rounded map.
#[test]
fn the_parameter_at_a_length_holds_the_exact_parameter() {
    let mut wrong = Vec::new();
    for k in param_cases() {
        let at = match k
            .curve
            .parameter_at_length(k.range, k.start, k.length, k.accuracy)
        {
            Ok(at) => at,
            Err(e) => {
                wrong.push(format!("{}: {e}", k.name));
                continue;
            }
        };
        let AtLength::Reached { param, bound } = at else {
            wrong.push(format!("{}: {at:?}", k.name));
            continue;
        };
        // the least distance in parameter to the exact one, as length along the curve
        // (the speed is all but constant over it)
        let off = if param < k.below {
            k.below - param
        } else if param > k.above {
            param - k.above
        } else {
            0.0
        };
        let along = off * k.speed * (1.0 - 1e-6);
        let p = k.curve.point(param);
        let size = p.x.abs().max(p.y.abs()).max(p.z.abs());
        let degree = match &k.curve {
            Curve::Nurbs(n) => n.degree(),
            _ => 2,
        };
        let rounding = point_rounding(degree, size);
        if !(bound <= k.accuracy && along <= bound - rounding) {
            wrong.push(format!(
                "{}: {along:e} along, bound {bound:e}, rounding {rounding:e}",
                k.name
            ));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// An ellipse so far from 0 that a quarter turn's number and the next one's are the same `f64`: its
/// length is refused by name, where the cut into quarters went on for ever; so is one where they are
/// told apart but not located. A stop comes first, and the allowance next.
#[test]
fn an_ellipse_too_far_from_0_for_its_quarters_is_refused_and_a_stop_is_asked_first() {
    let world = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let e = Curve::Ellipse(Ellipse::new(world, mm(3.0), mm(1.0), Sense::Forward).unwrap());
    let quarter = core::f64::consts::FRAC_PI_2;
    let (go, stop) = (Stop::new(), Stop::new());
    stop.set();
    let ask = |lo: f64, allowed: u64, stop: &Stop| {
        let mut budget = Budget::new(allowed);
        let range = Extent1d::new(lo, lo + 2.0).unwrap();
        (
            e.length_up_to(range, 100.0, 1e-6, &mut budget, stop),
            budget.used(),
        )
    };
    let refused = |e: &CurveError| matches!(e, CurveError::Length(LengthError::Quarters { .. }));
    for turns in [(1_u64 << 53) as f64, (1_u64 << 50) as f64] {
        for lo in [turns * quarter, -turns * quarter] {
            assert_eq!(ask(lo, 0, &stop), (Err(CurveError::Stopped), 0), "{lo}");
            let spent = ask(lo, 0, &go).0;
            assert!(matches!(spent, Err(CurveError::Exhausted(_))), "{spent:?}");
            let got = ask(lo, u64::MAX, &go).0;
            assert!(got.as_ref().is_err_and(refused), "{lo}: {got:?}");
            let range = Extent1d::new(lo, lo + 2.0).unwrap();
            let got = e.length_at_most(range, 100.0, 64);
            assert!(got.as_ref().is_err_and(refused), "{lo}: {got:?}");
            // by its series where that is within its cost, else refused: the speed is 1 to 3
            match e.length_bracket(range, 1e-6) {
                Ok(b) => assert!(b.lower <= 6.0 && b.upper >= 2.0, "{lo}: {b:?}"),
                Err(e) => assert!(refused(&e), "{lo}: {e:?}"),
            }
        }
    }
    // near 0 each is answered, for its pieces alone
    let near = Extent1d::new(0.0, 2.0).unwrap();
    let truth = e.length_bracket(near, 1e-9).unwrap();
    let (got, used) = ask(0.0, u64::MAX, &go);
    let got = got.unwrap().unwrap();
    assert!(got.lower <= truth.upper && got.upper >= truth.lower);
    assert_eq!(used, got.pieces as u64);
    assert!(used > 2);
    assert_eq!(ask(0.0, used, &go).0, Ok(Some(got)));
    let spent = ask(0.0, used - 1, &go).0;
    assert!(matches!(spent, Err(CurveError::Exhausted(_))), "{spent:?}");
    assert_eq!(ask(0.0, used, &stop), (Err(CurveError::Stopped), 0));
}

/// Whether a length is at most a limit, each piece charged: the answer of the same question asked for
/// nothing, for every kind of curve, with the exact grant; one short and a set stop end it by name.
#[test]
fn a_length_at_most_a_limit_is_charged_and_answers_the_same() {
    let world = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ellipse = Curve::Ellipse(Ellipse::new(world, mm(3.0), mm(1.0), Sense::Forward).unwrap());
    let over = Extent1d::new(0.0, 2.0).unwrap();
    let spline = Curve::Nurbs(ellipse.nurbs_form(over).unwrap().curve);
    let line = Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap());
    let (go, stop) = (Stop::new(), Stop::new());
    stop.set();
    for curve in [line, ellipse, spline] {
        let over = match curve.domain() {
            scx_num::domain::ParamDomain::Bounded(whole) => whole,
            _ => over,
        };
        let truth = curve.length_bracket(over, 1e-9).unwrap();
        for part in [0.5, 1.0 - 1e-3, 1.0 + 1e-3, 2.0] {
            let limit = part * truth.upper;
            let ask = |allowed: u64, stop: &Stop| {
                let mut budget = Budget::new(allowed);
                let got = curve.length_at_most_paid(over, limit, 64, &mut budget, stop);
                (got, budget.used())
            };
            let free = curve.length_at_most(over, limit, 64);
            let (got, used) = ask(u64::MAX, &go);
            assert_eq!(got, free, "{curve:?}, {limit}");
            // near the length the pieces may leave it open, and never say the wrong thing
            let told = got.unwrap();
            assert_ne!(told, Some(part < 1.0), "{curve:?}, {limit}");
            let far = part == 0.5 || part == 2.0;
            assert!(told.is_some() || !far, "{curve:?}, {limit}");
            // the spline's double knot is charged as the two it is
            assert!((1..=65).contains(&used), "{curve:?}, {limit}: {used}");
            assert_eq!(ask(used, &go).0, free, "{curve:?}, {limit}");
            let short = ask(used - 1, &go).0;
            assert!(matches!(short, Err(CurveError::Exhausted(_))), "{short:?}");
            assert_eq!(ask(used, &stop), (Err(CurveError::Stopped), 0));
        }
    }
}
