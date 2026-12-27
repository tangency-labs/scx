// Written for solidcorex. Apache-2.0.
//! DX6: `EllipseArc2`, as DXF's `ELLIPSE` gives it. Truth (research 79 §6): the arc's points
//! satisfy the ellipse's implicit equation to rounding, and its box contains dense samples
//! of it. Also: the ends at the parameters given, closed forms at the axis points, the sweep
//! rules, the typed refusals, and the conversion to the curve layer's ellipse.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_base::hash::Rng;
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{EllipseArc2, EllipseArcError};

fn arc(c: (f64, f64), m: (f64, f64), ratio: f64, s: f64, e: f64) -> EllipseArc2 {
    EllipseArc2::new(Point2::new(c.0, c.1), Vec2::new(m.0, m.1), ratio, s, e).unwrap()
}

#[test]
fn axis_points_are_the_closed_forms() {
    // Major axis along (3, 4) of length 5, ratio 0.5: minor semi-axis 2.5 along (-4, 3)/5.
    let a = arc((1.0, -2.0), (3.0, 4.0), 0.5, 0.0, TAU);
    let near = |p: Point2, x: f64, y: f64| {
        assert!(
            (p.x - x).abs() < 1e-15 && (p.y - y).abs() < 1e-15,
            "{p:?} {x} {y}"
        );
    };
    near(a.point(0.0), 4.0, 2.0);
    near(a.point(PI), -2.0, -6.0);
    near(a.point(FRAC_PI_2), 1.0 - 2.0, -2.0 + 1.5);
    near(a.point(3.0 * FRAC_PI_2), 1.0 + 2.0, -2.0 - 1.5);
    // The ends are the points at the parameters given.
    let b = arc((0.0, 0.0), (2.0, 0.0), 0.25, 0.5, 2.0);
    assert_eq!(b.start_point(), b.point(0.5));
    assert_eq!(b.end_point(), b.point(0.5 + b.sweep()));
    assert!((b.sweep() - 1.5).abs() < 1e-15);
}

#[test]
fn the_sweep_runs_counter_clockwise_through_a_turn() {
    // End below start runs through 2 pi; a whole number of turns is one turn.
    let a = arc((0.0, 0.0), (1.0, 0.0), 1.0, 5.0, 1.0);
    assert!((a.sweep() - (1.0 - 5.0 + TAU)).abs() < 1e-15);
    assert_eq!(arc((0.0, 0.0), (1.0, 0.0), 1.0, 0.0, TAU).sweep(), TAU);
    assert_eq!(
        arc((0.0, 0.0), (1.0, 0.0), 1.0, 1.0, 1.0 + TAU).sweep(),
        TAU
    );
}

#[test]
fn the_refusals_are_typed() {
    let p = Point2::new(0.0, 0.0);
    let m = Vec2::new(1.0, 0.0);
    let e = |c, m, r, s, t| EllipseArc2::new(c, m, r, s, t).unwrap_err();
    assert_eq!(e(p, m, 1.0, 0.0, f64::NAN), EllipseArcError::NotFinite);
    assert_eq!(
        e(Point2::new(f64::INFINITY, 0.0), m, 1.0, 0.0, 1.0),
        EllipseArcError::NotFinite
    );
    assert_eq!(
        e(p, Vec2::new(0.0, 0.0), 1.0, 0.0, 1.0),
        EllipseArcError::ZeroMajor
    );
    for r in [0.0, -0.5, 1.5, f64::MIN_POSITIVE * 0.0] {
        assert_eq!(e(p, m, r, 0.0, 1.0), EllipseArcError::Ratio, "{r}");
    }
    assert_eq!(e(p, m, 1.0, 2.0, 2.0), EllipseArcError::ZeroSweep);
    assert_eq!(
        EllipseArcError::Ratio.kind(),
        scx_num::error::ErrorKind::Refused
    );
}

/// A random arc: centre, major axis, ratio and parameters over every scale tried.
fn random_arc(rng: &mut Rng) -> EllipseArc2 {
    let u = |rng: &mut Rng, lo: f64, hi: f64| lo + (hi - lo) * rng.next_f64();
    let scale = fmath::powi(10.0, u(rng, -3.0, 4.0).floor() as i32);
    let c = (u(rng, -50.0, 50.0) * scale, u(rng, -50.0, 50.0) * scale);
    let ang = u(rng, 0.0, TAU);
    let len = u(rng, 0.1, 10.0) * scale;
    let m = (len * fmath::cos(ang), len * fmath::sin(ang));
    let ratio = u(rng, 0.02, 1.0);
    let s = u(rng, -8.0, 8.0);
    let e = s + u(rng, 0.01, 6.5);
    arc(c, m, ratio, s, e)
}

#[test]
fn points_satisfy_the_implicit_equation_to_rounding() {
    let mut rng = Rng::new(0xE111_95E0);
    let mut worst = 0.0_f64;
    for _ in 0..3000 {
        let a = random_arc(&mut rng);
        for k in 0..=40 {
            let t = a.start() + a.sweep() * f64::from(k) / 40.0;
            let r = a.residual(a.point(t)).abs();
            // The residual's own rounding grows with the centre's offset from the axis scale.
            let c = a.centre();
            let lift = (c.x.abs() + c.y.abs()) / fmath::hypot(a.major().x, a.major().y) + 1.0;
            assert!(
                r <= 1e-14 * lift / (a.ratio() * a.ratio()).max(1e-3),
                "{a:?} t = {t}: {r}"
            );
            worst = worst.max(r / lift);
        }
    }
    println!("largest residual (scaled): {worst:e}");
}

#[test]
fn the_box_contains_dense_samples_and_is_tight() {
    let mut rng = Rng::new(0xB0C5_0F00);
    let mut slack = 0.0_f64;
    for _ in 0..3000 {
        let a = random_arc(&mut rng);
        let b = a.bounding_box().unwrap();
        let (mut lo, mut hi) = ((f64::MAX, f64::MAX), (f64::MIN, f64::MIN));
        for k in 0..=2000 {
            let t = a.start() + a.sweep() * f64::from(k) / 2000.0;
            let p = a.point(t);
            assert!(
                p.x >= b.x_min() && p.x <= b.x_max() && p.y >= b.y_min() && p.y <= b.y_max(),
                "{a:?}: {p:?} outside {b:?}"
            );
            lo = (lo.0.min(p.x), lo.1.min(p.y));
            hi = (hi.0.max(p.x), hi.1.max(p.y));
        }
        // Tight: no more than the sampling's miss (the curve is flat at an extreme: a step of
        // sweep/2000 misses by about a (sweep/4000)^2 / 2 at most) plus the widening.
        let a_len = fmath::hypot(a.major().x, a.major().y);
        let miss = a_len * {
            let h = a.sweep() / 2000.0;
            h * h
        } / 2.0
            + 1e-13 * a_len;
        // How far each box side lies beyond the samples' extreme: at least 0 (contained).
        for (got, want) in [
            (lo.0, b.x_min()),
            (lo.1, b.y_min()),
            (b.x_max(), hi.0),
            (b.y_max(), hi.1),
        ] {
            assert!(got - want >= 0.0, "{a:?}");
            assert!(
                got - want <= miss + 1e-12 * (a.centre().x.abs() + a.centre().y.abs()),
                "{a:?}: {got} {want}"
            );
            slack = slack.max((got - want).abs() / a_len);
        }
    }
    println!("largest box slack over the samples, in major semi-axes: {slack:e}");
}

#[test]
fn a_whole_ellipse_has_the_exact_box() {
    let a = arc((10.0, 20.0), (3.0, 0.0), 0.5, 0.0, TAU);
    let b = a.bounding_box().unwrap();
    assert!((b.x_min() - 7.0).abs() < 1e-12 && (b.x_max() - 13.0).abs() < 1e-12);
    assert!((b.y_min() - 18.5).abs() < 1e-12 && (b.y_max() - 21.5).abs() < 1e-12);
    // A quarter from the major axis to the minor one is the box of its two ends.
    let q = arc((0.0, 0.0), (4.0, 0.0), 0.5, 0.0, FRAC_PI_2);
    let b = q.bounding_box().unwrap();
    assert!(b.x_min() <= 1e-12 && (b.x_max() - 4.0).abs() < 1e-12);
    assert!(b.y_min() <= 1e-12 && (b.y_max() - 2.0).abs() < 1e-12);
}

#[test]
fn it_converts_to_the_curve_layers_ellipse() {
    let mut rng = Rng::new(0xC0DE_0006);
    for _ in 0..500 {
        let a = random_arc(&mut rng);
        let (e, range) = a.to_curve().unwrap();
        assert_eq!(range.min(), a.start());
        assert!((range.max() - (a.start() + a.sweep())).abs() < 1e-12);
        for k in 0..=8 {
            let t = range.min() + (range.max() - range.min()) * f64::from(k) / 8.0;
            let (p, q) = (a.point(t), e.point(t));
            let scale =
                fmath::hypot(a.major().x, a.major().y) + a.centre().x.abs() + a.centre().y.abs();
            assert!(
                (p.x - q.x).abs() <= 1e-13 * scale && (p.y - q.y).abs() <= 1e-13 * scale,
                "{p:?} {q:?}"
            );
        }
    }
}

#[test]
fn from_sweep_holds_the_sweep_as_given_and_a_turn_from_any_start() {
    let (c, m) = (Point2::new(1.0, 2.0), Vec2::new(3.0, 4.0));
    // `new` reads `start + 2 pi - start` as the sweep, which need not round to `2 pi`.
    let start = 0.1;
    let a = EllipseArc2::from_sweep(c, m, 0.5, start, TAU).unwrap();
    assert_eq!((a.start(), a.sweep()), (start, TAU));
    let b = EllipseArc2::from_sweep(c, m, 0.5, 1.0, 0.75).unwrap();
    assert_eq!((b.start(), b.sweep()), (1.0, 0.75));
    // The same arc as `new` where the difference is exact.
    let n = EllipseArc2::new(c, m, 0.5, 0.0, 2.0).unwrap();
    assert_eq!(n, EllipseArc2::from_sweep(c, m, 0.5, 0.0, 2.0).unwrap());
    // Refusals: the sweep's range, and what `new` refuses.
    for s in [0.0, -1.0, 6.3, f64::NAN] {
        assert!(EllipseArc2::from_sweep(c, m, 0.5, 0.0, s).is_err(), "{s}");
    }
    assert_eq!(
        EllipseArc2::from_sweep(c, m, 0.5, 0.0, 7.0),
        Err(EllipseArcError::SweepRange)
    );
    assert_eq!(
        EllipseArc2::from_sweep(c, m, 0.5, 0.0, f64::INFINITY),
        Err(EllipseArcError::NotFinite)
    );
    assert_eq!(
        EllipseArc2::from_sweep(c, m, 2.0, 0.0, 1.0),
        Err(EllipseArcError::Ratio)
    );
    assert_eq!(
        EllipseArc2::from_sweep(c, Vec2::new(0.0, 0.0), 0.5, 0.0, 1.0),
        Err(EllipseArcError::ZeroMajor)
    );
}
