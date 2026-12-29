// Written for solidcorex. Apache-2.0.
//! The certificates against closed forms: exact rational forms proved, perturbed ones
//! refuted with a witness whose bound is at most its true distance, and every proved bound
//! at least the largest sampled distance (research 75 §8.2, MK10's row).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use super::forms::{curve_spans, curve_spans_at, forms, max_ratio, restricted, widen};
use super::*;
use crate::Circle;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn acc(x: f64) -> Accuracy {
    Accuracy::new(mm(x)).unwrap()
}

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap()
}

fn curve(points: &[[f64; 4]], degree: usize, knots: &[f64]) -> NurbsCurve<3> {
    let pts = points.iter().map(|&[x, y, z, _]| [x, y, z]).collect();
    let w = points.iter().map(|p| p[3]).collect();
    NurbsCurve::new(
        KnotVector::new(degree, knots.to_vec()).unwrap(),
        pts,
        Some(w),
    )
    .unwrap()
}

fn point(c: &NurbsCurve<3>, t: f64) -> Point3 {
    let p = c.point(t, Approach::Above).unwrap();
    Point3::new(p[0], p[1], p[2])
}

/// The distance of `p` from the circle in closed form.
fn off_circle(circle: &Circle, p: Point3) -> f64 {
    let f = circle.frame();
    let d = p - f.origin();
    let (x, y, z) = (
        d.dot(f.x().as_vec()),
        d.dot(f.y().as_vec()),
        d.dot(f.z().as_vec()),
    );
    fmath::hypot(fmath::hypot(x, y) - circle.radius().mm(), z)
}

fn largest_off(c: &NurbsCurve<3>, circle: &Circle) -> f64 {
    (0..=1000)
        .map(|i| off_circle(circle, point(c, f64::from(i) / 1000.0)))
        .fold(0.0, f64::max)
}

// ---------------------------------------------------------------- on_circle

/// The quarter circle r 2 about (5, 0, 1) in the plane z = 1, one rational quadratic arc, its
/// middle control point moved out by `bulge` of its distance from the centre (solidcore's
/// `certificate.rs` circle tests).
fn quarter(bulge: f64) -> NurbsCurve<3> {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let m = 2.0 * (1.0 + bulge);
    curve(
        &[
            [7.0, 0.0, 1.0, 1.0],
            [5.0 + m, m, 1.0, h],
            [5.0, 2.0, 1.0, 1.0],
        ],
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
    )
}

fn circle(o: [f64; 3], z: [f64; 3], r: f64) -> Circle {
    Circle::new(frame(o, z), mm(r), Sense::Forward).unwrap()
}

fn on(c: &NurbsCurve<3>, k: &Circle, tol: Accuracy) -> Proof<f64> {
    on_circle(c, k, tol, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

const C: [f64; 3] = [5.0, 0.0, 1.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

/// Solidcore `certificate.rs:1658`: an exact arc is proved on its circle at once; at a
/// tolerance of zero (its rounding is never below it, and no point is off by more) it is
/// neither proved nor refuted.
#[test]
fn an_exact_arc_is_proved_on_its_circle() {
    let c = quarter(0.0);
    let k = circle(C, Z, 2.0);
    let Proof::Proved { bound } = on(&c, &k, acc(1e-9)) else {
        panic!("the exact arc is proved");
    };
    assert!(bound.mm() <= 1e-12, "{bound:?}");
    let k3 = circle(C, [0.0, 0.0, 3.0], 2.0);
    assert!(matches!(on(&c, &k3, acc(1e-12)), Proof::Proved { .. }));
    assert!(matches!(
        on(&c, &k, Accuracy::ZERO),
        Proof::Undecided { bound: Some(_) }
    ));
}

/// Solidcore `certificate.rs:1678`: a bulge of 1e-4 of the radius is found past a tolerance
/// of 1e-7 with its point as a witness, and proved within a tolerance above the bulge's
/// height; another radius, centre or plane is refuted. The witness's bound is at most its
/// true distance, and the proved bound at least the largest sampled one.
#[test]
fn a_bulge_or_another_circle_is_refuted() {
    let c = quarter(1e-4);
    let k = circle(C, Z, 2.0);
    let Proof::Refuted { at, by } = on(&c, &k, acc(1e-7)) else {
        panic!("the bulge is a witness");
    };
    assert!((0.0..=1.0).contains(&at), "{at}");
    let truth = off_circle(&k, point(&c, at));
    assert!(1e-7 < by.mm() && by.mm() <= truth, "{by:?} {truth}");
    let Proof::Proved { bound } = on(&c, &k, acc(1e-3)) else {
        panic!("the bulge is within 1e-3");
    };
    let seen = largest_off(&c, &k);
    assert!(seen <= bound.mm() && bound.mm() <= 1e-3, "{seen} {bound:?}");
    let exact = quarter(0.0);
    for other in [
        circle(C, Z, 2.001),
        circle([5.0, 0.0, 1.01], Z, 2.0),
        circle(C, [0.0, 0.1, 1.0], 2.0),
    ] {
        let Proof::Refuted { at, by } = on(&exact, &other, acc(1e-7)) else {
            panic!("{other:?} is refuted");
        };
        assert!(by.mm() <= off_circle(&other, point(&exact, at)));
    }
}

/// Solidcore `certificate.rs:1709`: an exact arc far from the origin is still proved at a
/// tolerance of 1e-9 (the translation about the centre rounds as a length).
#[test]
fn an_exact_arc_far_from_the_origin_is_proved() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let f = 1e4;
    let c = curve(
        &[
            [7.0 + f, f, 1.0, 1.0],
            [7.0 + f, 2.0 + f, 1.0, h],
            [5.0 + f, 2.0 + f, 1.0, 1.0],
        ],
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
    );
    let k = circle([5.0 + f, f, 1.0], Z, 2.0);
    assert!(matches!(on(&c, &k, acc(1e-9)), Proof::Proved { .. }));
}

/// A budget of one piece runs out on a curve that needs halving; a set stop stops it.
#[test]
fn on_circle_charges_the_budget_and_polls_the_stop() {
    let c = quarter(1e-4);
    let k = circle(C, Z, 2.0);
    // At 1.5e-4 the whole arc's bound (2e-4) is too wide and its middle (1e-4 off) no
    // witness, so it is halved: a second piece.
    let r = on_circle(&c, &k, acc(1.5e-4), &mut Budget::new(1), &Stop::new());
    assert!(matches!(r, Err(CertificateError::Exhausted(_))), "{r:?}");
    let stop = Stop::new();
    stop.set();
    let r = on_circle(&c, &k, acc(1e-3), &mut Budget::unlimited(), &stop);
    assert!(matches!(r, Err(CertificateError::Stopped)), "{r:?}");
}

// ---------------------------------------------------------------- arc_sweep

fn sweep(c: &NurbsCurve<3>, k: &Circle) -> Option<f64> {
    arc_sweep(c, k, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The whole circle r 2 about the origin in z = 0, four rational quadratic quarters.
fn whole() -> NurbsCurve<3> {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    curve(
        &[
            [2.0, 0.0, 0.0, 1.0],
            [2.0, 2.0, 0.0, h],
            [0.0, 2.0, 0.0, 1.0],
            [-2.0, 2.0, 0.0, h],
            [-2.0, 0.0, 0.0, 1.0],
            [-2.0, -2.0, 0.0, h],
            [0.0, -2.0, 0.0, 1.0],
            [2.0, -2.0, 0.0, h],
            [2.0, 0.0, 0.0, 1.0],
        ],
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
    )
}

/// A quarter's sweep is a quarter turn, its sign the way it turns about the circle's axis;
/// a whole circle's is a whole turn, span by span.
#[test]
fn an_arcs_sweep_is_its_turn() {
    use core::f64::consts::{FRAC_PI_2, TAU};
    let q = quarter(0.0);
    let s = sweep(&q, &circle(C, Z, 2.0)).unwrap();
    assert!((s - FRAC_PI_2).abs() < 1e-12, "{s}");
    let s = sweep(&q, &circle(C, [0.0, 0.0, -1.0], 2.0)).unwrap();
    assert!((s + FRAC_PI_2).abs() < 1e-12, "{s}");
    let s = sweep(&whole(), &circle([0.0; 3], Z, 2.0)).unwrap();
    assert!((s - TAU).abs() < 1e-12, "{s}");
}

/// A span that turns more than a half turn about the centre is halved until each piece lies
/// in its half plane; a curve that turns back is not swept.
#[test]
fn a_long_span_is_halved_and_a_turn_back_is_none() {
    use core::f64::consts::PI;
    // Three quarters of the circle r 2 about the origin, one cubic polynomial span from
    // (2, 0) round to (0, -2): it turns one way but its controls straddle its ends'
    // bisector, so it is halved.
    let long = curve(
        &[
            [2.0, 0.0, 0.0, 1.0],
            [2.0, 5.0, 0.0, 1.0],
            [-5.0, 2.0, 0.0, 1.0],
            [0.0, -2.0, 0.0, 1.0],
        ],
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
    );
    let s = sweep(&long, &circle([0.0; 3], Z, 2.0)).unwrap();
    assert!((s - 1.5 * PI).abs() < 1e-12, "{s}");
    // Out along x and back: no one way about the origin.
    let back = curve(
        &[
            [2.0, 0.0, 0.0, 1.0],
            [3.0, 1.0, 0.0, 1.0],
            [4.0, -1.0, 0.0, 1.0],
            [5.0, 0.0, 0.0, 1.0],
        ],
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
    );
    assert_eq!(sweep(&back, &circle([0.0; 3], Z, 2.0)), None);
}

// ---------------------------------------------------------------- turn_about_axis

fn interval(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// Solidcore `certificate.rs:1575`: a quarter circle about the z axis turns one way, the
/// other way about the opposite axis or run backwards.
#[test]
fn a_quarter_circle_turns_one_way_round_its_axis() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let pts = [
        [1.0, 0.0, 3.0, 1.0],
        [1.0, 1.0, 3.0, h],
        [0.0, 1.0, 3.0, 1.0],
    ];
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let c = curve(&pts, 2, &knots);
    let o = Point3::new(0.0, 0.0, 0.0);
    let z = Vec3::new(0.0, 0.0, 1.0).normalized().unwrap();
    let down = Vec3::new(0.0, 0.0, -2.0).normalized().unwrap();
    let turn = |c: &NurbsCurve<3>, a, over| turn_about_axis(c, o, a, over).unwrap();
    assert_eq!(turn(&c, z, interval(0.0, 1.0)), Turn::Positive);
    assert_eq!(turn(&c, down, interval(0.0, 1.0)), Turn::Negative);
    assert_eq!(turn(&c, z, interval(0.25, 0.5)), Turn::Positive);
    let mut back = pts;
    back.reverse();
    assert_eq!(
        turn(&curve(&back, 2, &knots), z, interval(0.0, 1.0)),
        Turn::Negative
    );
}

/// Solidcore `certificate.rs:1601`: a curve that swings round the axis and comes back is not
/// proved, nor is a line through the axis's plane that stands still about it; the part
/// before the turn is.
#[test]
fn a_curve_that_turns_back_or_stands_still_is_not_proved() {
    let o = Point3::new(0.0, 0.0, 0.0);
    let z = Vec3::new(0.0, 0.0, 1.0).normalized().unwrap();
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let back = curve(
        &[
            [1.0, 0.0, 0.0, 1.0],
            [0.0, 3.0, 0.0, 1.0],
            [1.0, 0.5, 0.0, 1.0],
        ],
        2,
        &knots,
    );
    let turn = |c: &NurbsCurve<3>, over| turn_about_axis(c, o, z, over).unwrap();
    assert_eq!(turn(&back, interval(0.0, 1.0)), Turn::Undecided);
    assert_eq!(turn(&back, interval(0.0, 0.2)), Turn::Positive);
    let radial = curve(
        &[[1.0, 0.0, 0.0, 1.0], [2.0, 0.0, 1.0, 1.0]],
        1,
        &[0.0, 0.0, 1.0, 1.0],
    );
    assert_eq!(turn(&radial, interval(0.0, 1.0)), Turn::Undecided);
}

// ---------------------------------------------------------------- the forms

/// The spans of a line asked for by knot: its one, and none for a range it does not have.
#[test]
#[allow(clippy::reversed_empty_ranges)]
fn a_range_of_knots_the_curve_does_not_have_has_no_spans() {
    let c = curve(
        &[[0.0, 0.0, 0.0, 1.0], [4.0, 0.0, 0.0, 1.0]],
        1,
        &[0.0, 0.0, 1.0, 1.0],
    );
    let world = [Vec3::X, Vec3::Y, Vec3::Z];
    let o = Point3::new(0.0, 0.0, 0.0);
    let at = |r| curve_spans_at(&c, r, o, world);
    assert_eq!(at(1..=1), curve_spans(&c, o, world));
    assert_eq!(at(1..=1).len(), 1);
    let max = usize::MAX;
    for r in [
        1..=max,
        max..=max,
        0..=1,
        0..=0,
        1..=2,
        2..=2,
        1..=0,
        0..=max,
    ] {
        assert!(at(r.clone()).is_empty(), "{r:?}");
    }
}

fn form(du: usize, c: &[f64], err: f64) -> Bounded {
    Bounded {
        f: Bernstein2::new(du, 0, c.to_vec()).unwrap(),
        err,
    }
}

/// No quotient is bounded from forms of two degrees, nor from one whose error is lost.
#[test]
fn a_form_outside_its_premise_bounds_nothing() {
    let (num, one) = (form(2, &[1.0, 2.0, 8.0], 0.0), form(2, &[1.0; 3], 0.0));
    let whole = max_ratio(&num, &one).unwrap();
    assert!((8.0..8.0 + 1e-12).contains(&whole));
    assert_eq!(max_ratio(&num, &form(1, &[1.0; 2], 0.0)), None);
    assert_eq!(max_ratio(&form(1, &[1.0; 2], 0.0), &one), None);
    let all = (0.0, 1.0);
    let half = max_ratio(&restricted(&num, (0.0, 0.5), all), &one).unwrap();
    // The first half's last coefficient: `(1 + 2 * 2 + 8) / 4`.
    assert!((half - 3.25).abs() < 1e-12);
    assert_eq!(
        max_ratio(&restricted(&num, (-1.0, 2.0), all), &one),
        Some(whole)
    );
    for r in [(0.7, 0.2), (1.5, 2.0), (-2.0, -1.0), (f64::NAN, 1.0)] {
        assert_eq!(max_ratio(&restricted(&num, r, all), &one), None, "{r:?}");
        assert_eq!(max_ratio(&restricted(&num, all, r), &one), None, "{r:?}");
    }
    assert!(max_ratio(&widen(num.clone(), 1.0), &one).unwrap() >= 9.0);
    for extra in [-1.0, f64::NAN] {
        assert_eq!(max_ratio(&widen(num.clone(), extra), &one), None);
    }
}

/// A net that does not fit its degrees has no forms, and an error that is not a number stays.
#[test]
fn a_net_that_does_not_fit_has_no_forms() {
    let p = |x: f64, e: f64| ([x, 0.0, 0.0, 1.0], [e; 4]);
    let net = [p(0.0, 0.0), p(4.0, 1e-9)];
    let [x, ..] = forms(&net, (1, 0)).unwrap();
    assert_eq!((x.f.coefficients(), x.err), (&[0.0, 4.0][..], 1e-9));
    for d in [
        (0, 0),
        (1, 1),
        (usize::MAX, 0),
        (0, usize::MAX),
        (usize::MAX, usize::MAX),
    ] {
        let defect = |r| matches!(r, Err(CertificateError::Defect { .. }));
        assert!(defect(forms(&net, d)), "{d:?}");
        assert!(defect(forms(&[], d)), "{d:?}");
    }
    for net in [
        [p(0.0, f64::NAN), p(4.0, 1.0)],
        [p(0.0, 1.0), p(4.0, f64::NAN)],
    ] {
        assert!(forms(&net, (1, 0)).unwrap().iter().all(|f| f.err.is_nan()));
    }
}

/// A range past the square is that range cut at the square's edge, to the bit, along each axis;
/// one inside is the polynomial's own restriction. The quotient's bound then holds.
#[test]
fn a_range_past_the_square_is_cut_at_its_edge() {
    let whole = (0.0, 1.0);
    for along_u in [true, false] {
        let line = |c: [f64; 2]| Bounded {
            f: Bernstein2::new(usize::from(along_u), usize::from(!along_u), c.to_vec()).unwrap(),
            err: 0.0,
        };
        let on = |f: &Bounded, r| {
            if along_u {
                restricted(f, r, whole)
            } else {
                restricted(f, whole, r)
            }
        };
        let (x, w) = (line([0.0, 1.0]), line([1.0, 2.0]));
        for (past, cut, ends) in [
            ((-1.0, 0.5), (0.0, 0.5), [1.0, 1.5]),
            ((0.25, 3.0), (0.25, 1.0), [1.25, 2.0]),
            ((-1.0, 0.0), (0.0, 0.0), [1.0, 1.0]),
            ((1.0, 2.0), (1.0, 1.0), [2.0, 2.0]),
            ((-2.0, 2.0), whole, [1.0, 2.0]),
            ((f64::NEG_INFINITY, 0.5), (0.0, 0.5), [1.0, 1.5]),
        ] {
            let got = on(&w, past);
            assert_eq!(got, on(&w, cut), "{past:?}");
            for (c, end) in got.f.coefficients().iter().zip(ends) {
                assert!((c - end).abs() <= got.err, "{past:?} {c} {end}");
            }
            // `u / (1 + u)` rises: its largest value over the range is at the range's end.
            let most = cut.1 / (1.0 + cut.1);
            let bound = max_ratio(&on(&x, past), &got).unwrap();
            assert!((most..=most + 1e-12).contains(&bound), "{past:?} {bound}");
        }
        for (a, b) in [(0.0, 0.3), (0.1, 0.7), (0.6, 1.0), (0.5, 0.5)] {
            let own = if along_u {
                w.f.restrict(a, b, 0.0, 1.0)
            } else {
                w.f.restrict(0.0, 1.0, a, b)
            };
            assert_eq!(on(&w, (a, b)).f, own);
        }
    }
}
