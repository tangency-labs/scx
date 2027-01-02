// Written for solidcorex. Apache-2.0.
//! FT5's truth tests (77 §2): each fitted pcurve's certified gap within its aim, and its
//! image checked against the closed form of the curve and of the surface.

use super::*;
use crate::{Cylinder, ImageBound, Plane, Sphere, Torus, certify_image};
use core::f64::consts::{FRAC_PI_2, TAU};
use scx_curve::{Circle, Line};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs_surface::Net;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The resolution whose approximation tolerance is `approx` (twice it is exact).
fn res(approx: f64) -> Resolution {
    Resolution::new(mm(approx * 2.0)).unwrap()
}

fn span(lo: f64, hi: f64) -> Extent1d {
    Extent1d::new(lo, hi).unwrap()
}

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The cubic interpolating `f` at `count + 1` even parameters over `[lo, hi]`, at those
/// parameters, with `f`'s tangent at each end (by a central difference): its parameter is
/// `f`'s to the interpolation's error, which is fourth order up to the ends.
fn through(f: impl Fn(f64) -> [f64; 3], lo: f64, hi: f64, count: u32) -> Curve {
    let t: Vec<f64> = (0..=count)
        .map(|i| lo + (hi - lo) * f64::from(i) / f64::from(count))
        .collect();
    let points: Vec<[f64; 3]> = t.iter().map(|&t| f(t)).collect();
    let h = 1e-4;
    let d1 = |t: f64| {
        let (a, b) = (f(t - h), f(t + h));
        End::Tangent {
            d1: core::array::from_fn(|k| (b[k] - a[k]) / (2.0 * h)),
        }
    };
    let spline = interpolate(&points, &t, 3, &d1(lo), &d1(hi)).unwrap();
    Curve::Nurbs(Arc::new(spline.into_curve().unwrap()))
}

fn point(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// The largest `|S(p(t)) - C(t)|` over `n + 1` even parameters of `over`, and of
/// `|S(p(t)) - truth(t)|`.
fn sampled(
    surface: &Surface,
    pc: &Curve2,
    curve: &Curve,
    truth: impl Fn(f64) -> Point3,
    over: Extent1d,
    n: u32,
) -> (f64, f64) {
    let (mut edge, mut exact) = (0.0_f64, 0.0_f64);
    for i in 0..=n {
        let t = over.min() + (over.max() - over.min()) * f64::from(i) / f64::from(n);
        let s = surface.point(pc.point(t));
        edge = edge.max((s - curve.point(t)).length());
        exact = exact.max((s - truth(t)).length());
    }
    (edge, exact)
}

/// The oblique plane through a torus's centre, tilted by `alpha` about `x`, cuts it in a
/// spiric quartic; its outer branch at the angle `t` in the plane is at
/// `rho = R k + sqrt(R^2 k^2 - R^2 + r^2)`, `k = sqrt(cos^2 t + sin^2 t cos^2 alpha)`.
fn spiric(major: f64, minor: f64, alpha: f64) -> impl Fn(f64) -> [f64; 3] {
    move |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        let k = (c * c + s * s * fmath::cos(alpha) * fmath::cos(alpha)).sqrt();
        let rho = major * k + (major * major * k * k - major * major + minor * minor).sqrt();
        [
            rho * c,
            rho * s * fmath::cos(alpha),
            rho * s * fmath::sin(alpha),
        ]
    }
}

/// The closed-form distance from a torus about the world's `z`.
fn torus_distance(p: Point3, major: f64, minor: f64) -> f64 {
    (fmath::hypot(fmath::hypot(p.x, p.y) - major, p.z) - minor).abs()
}

/// 77 §2: the spiric section of a torus, a whole turn, fitted in uv for a ladder of aims:
/// each fit's certified gap within its aim, its image within the aim of the edge and of
/// the closed-form spiric (to the edge's own interpolation error) at dense samples, and the
/// edge itself on the torus by the closed-form distance. `fit_pcurve` gives the exact
/// pcurve through the chart where the resolution covers the edge, and fits where not.
#[test]
fn a_spiric_section_of_a_torus_fits_within_each_aim() {
    let (major, minor, alpha) = (3.0, 1.0, 0.25);
    let torus = Surface::Torus(Torus::new(world(), mm(major), mm(minor), Sense::Forward).unwrap());
    let f = spiric(major, minor, alpha);
    let over = span(0.0, TAU);
    let edge = through(&f, 0.0, TAU, 480);
    // The edge's own error: from the torus, and from the spiric at the same parameter.
    let (mut off, mut interp) = (0.0_f64, 0.0_f64);
    for i in 0..=4000 {
        let t = TAU * f64::from(i) / 4000.0;
        let p = edge.point(t);
        off = off.max(torus_distance(p, major, minor));
        interp = interp.max((p - point(f(t))).length());
    }
    assert!(off < 1e-8 && interp < 1e-8, "{off} {interp}");
    let stop = Stop::new();
    let mut spans = Vec::new();
    for within in [1e-3, 1e-5] {
        let mut budget = Budget::unlimited();
        let fit = spline_pcurve(
            &edge,
            &torus,
            over,
            PcurveAim::within(within),
            res(1e-9),
            &mut budget,
            &stop,
        )
        .unwrap();
        assert!(fit.bound <= within, "{} past {within}", fit.bound);
        assert!(fit.spans.iter().all(|s| s.bound <= within));
        let pc = fit.curve();
        let (to_edge, to_truth) = sampled(&torus, &pc, &edge, |t| point(f(t)), over, 4000);
        assert!(to_edge <= within, "{to_edge} past {within}");
        assert!(to_truth <= within + interp, "{to_truth} past {within}");
        // A closed lift: the pcurve ends a whole turn of `u` from where it starts, `v`
        // where it started.
        let (a, b) = (pc.point(0.0), pc.point(TAU));
        assert!(
            ((b.x - a.x) - 1.0).abs() < 1e-12 && (b.y - a.y).abs() < 1e-12,
            "{a:?} {b:?}"
        );
        spans.push(fit.spans.len());
    }
    assert!(spans.windows(2).all(|w| w[0] <= w[1]), "{spans:?}");
    let mut budget = Budget::unlimited();
    let aim = PcurveAim::within(1e-5);
    let exact = fit_pcurve(&edge, &torus, over, aim, res(1e-6), &mut budget, &stop).unwrap();
    assert!(
        matches!(exact, PcurveFit::Exact(Curve2::OnChart(_))),
        "{exact:?}"
    );
}

/// 77 §2's helix. The cylinder's `u` (63 D13) is the pin's: each quarter arc's rational
/// parameter, stretched to a quarter of `2 pi r`, not the angle, so a helix is not a line in
/// it (77 assumed it was). What 77's row asks holds for the curve that is a line in this uv,
/// `S(u0 + a t, v0 + b t)`: a degree-1 pcurve of one span, its points the line's, within the
/// aim. The helix itself, at degree 3, is fitted within the aim, its image within the aim
/// of the helix's closed form.
#[test]
fn a_helix_on_a_cylinder_fits_one_line() {
    let (r, pitch) = (2.0, 0.3);
    let analytic = Cylinder::new(world(), mm(r), Sense::Forward).unwrap();
    let cyl = Surface::Cylinder(analytic);
    let (lo, hi) = (0.2, 2.8);
    let over = span(lo, hi);
    let uv_line = |t: f64| Point2::new(1.1 * t, pitch * t);
    let on_line = |t: f64| cyl.point(uv_line(t)).to_array();
    let edge = through(on_line, lo, hi, 400);
    let mut budget = Budget::unlimited();
    let aim = PcurveAim {
        within: 1e-6,
        degree: 1,
        ..PcurveAim::within(1e-6)
    };
    let fit = spline_pcurve(&edge, &cyl, over, aim, res(1e-9), &mut budget, &Stop::new()).unwrap();
    assert_eq!((fit.spans.len(), fit.fits), (1, 1), "{:?}", fit.spans);
    assert!(fit.bound <= 1e-6, "{}", fit.bound);
    let pc = fit.curve();
    for t in [lo, 1.0, 2.5, hi] {
        let (p, q) = (pc.point(t), uv_line(t));
        assert!(
            (p.x - q.x).abs() < 1e-6 && (p.y - q.y).abs() < 1e-6,
            "{t} {p:?}"
        );
    }
    let (to_edge, to_truth) = sampled(&cyl, &pc, &edge, |t| point(on_line(t)), over, 2000);
    assert!(to_edge <= 1e-6 && to_truth <= 2e-6, "{to_edge} {to_truth}");
    // The helix, at degree 3.
    let helix = |t: f64| [r * fmath::cos(t), r * fmath::sin(t), pitch * t];
    let edge = through(helix, 0.5, 5.0, 240);
    let interp = (0..=2000)
        .map(|i| 0.5 + 4.5 * f64::from(i) / 2000.0)
        .map(|t| (edge.point(t) - point(helix(t))).length())
        .fold(0.0_f64, f64::max);
    assert!(interp < 1e-8, "{interp}");
    let over = span(0.5, 5.0);
    let fit = spline_pcurve(
        &edge,
        &cyl,
        over,
        PcurveAim::within(1e-6),
        res(1e-9),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    let (to_edge, to_truth) = sampled(&cyl, &fit.curve(), &edge, |t| point(helix(t)), over, 2000);
    assert!(
        fit.bound <= 1e-6 && to_edge <= 1e-6 && to_truth <= 1e-6 + interp,
        "{to_edge} {to_truth}"
    );
}

/// Fast mode (research 99, PF2481): the helix fitted under `Proofs::Defer` states twice the
/// distance its samples saw on each span seen within half the aim and skips that span's proof,
/// so it charges the budget less than under `Prove` and is marked deferred, its bound within
/// the aim; under `Prove` nothing is deferred. Truth: the deferred fit's certified gap
/// ([`pcurve_edge_gap`] over every span) and its distance from the closed-form helix are
/// within the aim, and each span's stated bound is at least what it reaches at 2000 points.
///
/// [`pcurve_edge_gap`]: crate::pcurve_edge_gap
#[test]
fn a_fit_under_defer_states_twice_what_it_saw_and_skips_the_proof() {
    let (r, pitch) = (2.0, 0.3);
    let cyl = Surface::Cylinder(Cylinder::new(world(), mm(r), Sense::Forward).unwrap());
    let helix = |t: f64| [r * fmath::cos(t), r * fmath::sin(t), pitch * t];
    let edge = through(helix, 0.5, 5.0, 240);
    let over = span(0.5, 5.0);
    let within = 1e-6;
    let fit = |proofs| {
        let mut budget = Budget::unlimited();
        let aim = PcurveAim::within(within).with_proofs(proofs);
        let f = spline_pcurve(&edge, &cyl, over, aim, res(1e-9), &mut budget, &Stop::new());
        (f.unwrap(), budget.used())
    };
    let ((proved, prove_work), (fast, fast_work)) = (fit(Proofs::Prove), fit(Proofs::Defer));
    assert!(!proved.deferred && proved.bound <= within, "{proved:?}");
    assert!(fast.deferred && fast.bound <= within, "{:?}", fast.spans);
    assert!(fast_work < prove_work, "{fast_work} {prove_work}");
    let pc = fast.curve();
    for s in &fast.spans {
        let gap = crate::pcurve_edge_gap(
            &cyl,
            &pc,
            &edge,
            &s.span,
            Aim::Width(within / 64.0),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(gap.upper() <= within, "{:?} {gap:?}", s.span);
        let (seen, _) = sampled(&cyl, &pc, &edge, |t| point(helix(t)), s.span, 2000);
        assert!(seen <= s.bound, "{:?} {seen} {}", s.span, s.bound);
    }
    let (_, to_truth) = sampled(&cyl, &pc, &edge, |t| point(helix(t)), over, 2000);
    assert!(to_truth <= within, "{to_truth}");
}

/// PF3140: under `Proofs::Defer` a fit span holding many knot spans of the edge curve is also
/// sampled inside each of them, as the pin's `sampled_trim_gap` samples each knot span of a
/// B-spline edge curve. The edge lies on the plane `z = 0` along `x`, but its parameter runs
/// `10 t + a sin(32 pi t)`: 16 swings, each zero at the 16 even samples of a one-span fit. On
/// main the one-span cubic `x = 10 t` was seen at the rounding, stated deferred, and stood `a`
/// off its edge between the samples (the shell of SolidCraft's moved form, whose crease met at
/// stations, 26 knot spans under one cubic pcurve, was stated `2.0e-4` and stood `7.5e-4` off).
/// Truth: each span's stated bound is at least the same-parameter gap it reaches at 2000
/// points, and the fit's gap is within the aim.
#[test]
fn a_deferred_fit_samples_inside_each_knot_span_of_its_edge() {
    let plane = Surface::Plane(Plane::new(world()));
    let a = 1e-3;
    let wavy = |t: f64| {
        [
            10.0 * t + a * fmath::sin(32.0 * core::f64::consts::PI * t),
            0.0,
            0.0,
        ]
    };
    let edge = through(wavy, 0.0, 1.0, 256);
    let over = span(0.0, 1.0);
    let within = 2e-3;
    let mut budget = Budget::unlimited();
    let aim = PcurveAim::within(within).with_proofs(Proofs::Defer);
    let fit = spline_pcurve(
        &edge,
        &plane,
        over,
        aim,
        res(1e-9),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    let pc = fit.curve();
    for s in &fit.spans {
        let (seen, _) = sampled(&plane, &pc, &edge, |t| point(wavy(t)), s.span, 2000);
        assert!(seen <= s.bound, "{:?} {seen} {}", s.span, s.bound);
    }
    let (to_edge, _) = sampled(&plane, &pc, &edge, |t| point(wavy(t)), over, 2000);
    assert!(
        fit.bound <= within && to_edge <= within,
        "{} {to_edge}",
        fit.bound
    );
}

/// PF4445: under `Proofs::Sample` a span is taken on its samples, as the pin's fit takes a
/// span (`test_span_accuracy`), and its trim with "Certify geometry" off states twice the
/// largest distance seen (`sampled_trim_raise_distance`). The helix fitted under Sample
/// charges the budget no more than under Defer (which also looks inside the curve's spans),
/// is marked deferred, and states twice the largest of what its spans saw and of what the
/// pin's samples of the whole trim see ([`pcurve_trim_seen_gap`]), at most twice the aim.
/// Truth: the fit's distance from its edge and from the closed-form helix at 2000 points is
/// within that stated value. The wavy edge of PF3140 is seen at the trim's samples inside each
/// of its knot spans: its one-span fit states at least what it reaches.
///
/// [`pcurve_trim_seen_gap`]: crate::pcurve_trim_seen_gap
#[test]
fn a_fit_under_sample_takes_spans_on_their_samples_and_states_twice_what_it_saw() {
    let (r, pitch) = (2.0, 0.3);
    let cyl = Surface::Cylinder(Cylinder::new(world(), mm(r), Sense::Forward).unwrap());
    let helix = |t: f64| [r * fmath::cos(t), r * fmath::sin(t), pitch * t];
    let edge = through(helix, 0.5, 5.0, 240);
    let over = span(0.5, 5.0);
    let within = 1e-6;
    let fit = |proofs| {
        let mut budget = Budget::unlimited();
        let aim = PcurveAim::within(within).with_proofs(proofs);
        let f = spline_pcurve(&edge, &cyl, over, aim, res(1e-9), &mut budget, &Stop::new());
        (f.unwrap(), budget.used())
    };
    let ((deferred, defer_work), (sampled_fit, sample_work)) =
        (fit(Proofs::Defer), fit(Proofs::Sample));
    assert!(deferred.bound <= within, "{deferred:?}");
    assert!(sample_work <= defer_work, "{sample_work} {defer_work}");
    assert!(
        sampled_fit.deferred && sampled_fit.bound <= 2.0 * within,
        "{:?}",
        sampled_fit.spans
    );
    let pc = sampled_fit.curve();
    let trim = crate::pcurve_trim_seen_gap(&cyl, &pc, &edge, &over)
        .unwrap()
        .mm();
    assert!(
        sampled_fit.bound >= 2.0 * trim,
        "{} {trim}",
        sampled_fit.bound
    );
    let (to_edge, to_truth) = sampled(&cyl, &pc, &edge, |t| point(helix(t)), over, 2000);
    assert!(
        to_edge <= sampled_fit.bound && to_truth <= sampled_fit.bound,
        "{to_edge} {to_truth} {}",
        sampled_fit.bound
    );

    let plane = Surface::Plane(Plane::new(world()));
    let a = 1e-3;
    let wavy = |t: f64| {
        [
            10.0 * t + a * fmath::sin(32.0 * core::f64::consts::PI * t),
            0.0,
            0.0,
        ]
    };
    let edge = through(wavy, 0.0, 1.0, 256);
    let over = span(0.0, 1.0);
    let aim = PcurveAim::within(2e-3).with_proofs(Proofs::Sample);
    let fit = spline_pcurve(
        &edge,
        &plane,
        over,
        aim,
        res(1e-9),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let (to_edge, _) = sampled(&plane, &fit.curve(), &edge, |t| point(wavy(t)), over, 2000);
    assert!(
        fit.deferred && to_edge <= fit.bound,
        "{} {to_edge}",
        fit.bound
    );
}

/// PF5119: under `Proofs::Sample` a span seen within the aim whose distance, twice over,
/// passes it is proved as under Prove, so the fit states its certified gap and raises no
/// edge's accuracy past the aim. An edge lifted a constant `g` off a plane, fitted to an aim
/// between `g` and `2 g`: the pin's trim would state `2 g` (and raise the edge to it); the
/// fit under Sample states what Prove proves, at least `g`, within the aim, and is not
/// deferred. (The #17595 imported corner's spline edge, 3.0e-3 seen against an aim of
/// 4.34e-3, was refused by the Boolean for the raise under Sample alone.)
#[test]
fn a_fit_under_sample_proves_a_span_whose_twice_seen_gap_passes_the_aim() {
    let plane = Surface::Plane(Plane::new(world()));
    let (g, within) = (3e-3, 4.3e-3);
    let lifted = |t: f64| [10.0 * t, fmath::sin(t), g];
    let edge = through(lifted, 0.0, 1.0, 64);
    let over = span(0.0, 1.0);
    let fit = |proofs| {
        let aim = PcurveAim::within(within).with_proofs(proofs);
        spline_pcurve(
            &edge,
            &plane,
            over,
            aim,
            res(1e-9),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let (proved, sampled_fit) = (fit(Proofs::Prove), fit(Proofs::Sample));
    assert!(proved.bound <= within, "{proved:?}");
    assert!(
        !sampled_fit.deferred && sampled_fit.bound <= within && sampled_fit.bound >= g * 0.999,
        "{:?} {}",
        sampled_fit.spans,
        sampled_fit.bound
    );
    let (to_edge, _) = sampled(
        &plane,
        &sampled_fit.curve(),
        &edge,
        |t| point(lifted(t)),
        over,
        2000,
    );
    assert!(
        to_edge <= sampled_fit.bound,
        "{to_edge} {}",
        sampled_fit.bound
    );
}

/// PF5147: under `Proofs::Sample` a curve seen off its surface by more than half the aim is
/// fitted as under Prove, decided before the fit from the curve's samples: no image is nearer
/// the curve than the surface is, so the pin's sampled trim (`sampled_trim_raise_distance`,
/// twice the largest distance seen) would state past the aim and raise the edge, which a
/// Boolean refuses. An edge lifted off a plane by a bump `g (1 - cos 2 pi t) / 2`, fitted to an
/// aim between `g` and `2 g`: the spans far from the bump see little and were taken on their
/// samples, so the fit was deferred and stated twice the bump's height, past the aim. It now
/// states a certified gap within the aim, at least `g` (the lift at `t = 1/2`, closed form),
/// as Prove does. (The D6 curve-warnings part's spline edge on its R60 cylinder, seen 2.18e-4
/// off against an aim of 2.26e-4, refused three of its six slab cuts under Sample alone.)
#[test]
fn a_fit_under_sample_of_a_curve_seen_off_its_surface_past_half_the_aim_is_proved() {
    let plane = Surface::Plane(Plane::new(world()));
    let (g, within) = (3e-3, 4.3e-3);
    let lifted = |t: f64| {
        [
            10.0 * t,
            fmath::sin(t),
            g * (1.0 - fmath::cos(TAU * t)) / 2.0,
        ]
    };
    let edge = through(lifted, 0.0, 1.0, 64);
    let over = span(0.0, 1.0);
    let fit = |proofs| {
        let aim = PcurveAim::within(within).with_proofs(proofs);
        spline_pcurve(
            &edge,
            &plane,
            over,
            aim,
            res(1e-9),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let (proved, sampled_fit) = (fit(Proofs::Prove), fit(Proofs::Sample));
    assert!(proved.bound <= within, "{proved:?}");
    assert!(
        !sampled_fit.deferred && sampled_fit.bound <= within && sampled_fit.bound >= g * 0.999,
        "{:?} {}",
        sampled_fit.spans,
        sampled_fit.bound
    );
    let (to_edge, _) = sampled(
        &plane,
        &sampled_fit.curve(),
        &edge,
        |t| point(lifted(t)),
        over,
        2000,
    );
    assert!(
        to_edge <= sampled_fit.bound,
        "{to_edge} {}",
        sampled_fit.bound
    );
}

/// PF1762: the uv a fit follows visits a spline's knots as `on_chart` does (PF1732). A lead
/// screw's crest of 220 and 281 turns (pitch 1.5875, radius 8.5), over the 64 samples alone,
/// has steps of 7/8 of a turn that read as 1/8 back, and the lift's band was refused. The
/// source's uv, on the cylinder, is the helix. (The fit itself of so many turns stops at its
/// control-point cap, so the source is tested on its own; the exact pcurve takes these in
/// `pcurve::tests::a_helix_of_many_turns_lifts_onto_its_cylinder`.)
#[test]
fn the_uv_of_a_helix_of_many_turns_follows_it_round_its_cylinder() {
    let resolution = Resolution::default();
    let cyl = Surface::Cylinder(Cylinder::new(world(), mm(8.5), Sense::Forward).unwrap());
    let chart = cyl.chart().unwrap();
    for turns in [220.0, 281.0] {
        let over = span(0.0, turns * TAU);
        let screw =
            crate::Screw::new(Point3::ORIGIN, Vec3::Z, 1.5875, over, None, resolution).unwrap();
        let row = Curve::Nurbs(Arc::new(screw.path(Point3::new(8.5, 0.0, 0.0)).unwrap()));
        let source = UvSource::new(
            &row,
            &cyl,
            chart,
            over,
            (
                resolution.approx().mm(),
                resolution.zone().mm(),
                resolution.approx().mm(),
            ),
        )
        .unwrap_or_else(|e| panic!("{turns} turns: {e}"));
        let period = 8.5 * TAU;
        let u0 = source.eval(0.0)[0];
        let mut last = u0;
        for i in 0..=2000 {
            let t = over.max() * f64::from(i) / 2000.0;
            let [u, v] = source.eval(t);
            let miss = (cyl.point(Point2::new(u, v)) - row.point(t)).length();
            assert!(
                miss <= resolution.approx().mm(),
                "{turns} turns, t {t}: {miss}"
            );
            // The cylinder repeats every turn, so the image alone cannot tell a lost turn:
            // the angle (an arc length, round the radius) runs on, under half a turn a step, to all the turns the helix makes.
            assert!(
                (u - last).abs() < 0.5 * period,
                "{turns} turns, t {t}: u {u} after {last}"
            );
            last = u;
        }
        assert!(
            ((last - u0).abs() - turns * period).abs() <= 1e-3,
            "{turns} turns: the angle turned {}",
            last - u0
        );
    }
}

/// 77 §2: a small circle of a sphere through its pole. Over an interval across the pole
/// it is refused where it crosses (the caller splits there); each part, ending on the
/// pole, is fitted within the aim, its `u` at the pole held from where the circle stands
/// three aims off the axis (its pole stretch, PF3997): the azimuth of the circle's tangent
/// there (`y`, a quarter turn, on the part before; the opposite after) within the turn of
/// the chord over that stretch, at most its length over the circle's radius.
#[test]
fn a_circle_through_a_sphere_pole_fits_each_side() {
    let sphere = Surface::Sphere(Sphere::new(world(), mm(1.0), Sense::Forward).unwrap());
    let beta: f64 = 0.6;
    let n = Vec3::new(fmath::sin(beta), 0.0, fmath::cos(beta));
    // The circle's frame: centre `n cos beta`, x toward the pole, so `t = 0` is the pole
    // and the tangent there is the frame's y, `n` cross x.
    let centre = Point3::new(0.0, 0.0, 0.0) + n * fmath::cos(beta);
    let to_pole = Point3::new(0.0, 0.0, 1.0) - centre;
    let frame = Frame::new(centre, n, to_pole).unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(fmath::sin(beta)), Sense::Forward).unwrap());
    assert!((circle.point(0.0) - Point3::new(0.0, 0.0, 1.0)).length() < 1e-15);
    let stop = Stop::new();
    let aim = PcurveAim::within(1e-6);
    let mut budget = Budget::unlimited();
    let e = fit_pcurve(
        &circle,
        &sphere,
        span(-1.0, 1.0),
        aim,
        res(1e-9),
        &mut budget,
        &stop,
    )
    .unwrap_err();
    let PcurveFitError::CrossesPole { at } = e else {
        panic!("{e:?}");
    };
    assert!(at.abs() < 1e-6, "{at}");
    assert_eq!(
        (e.kind(), e.name()),
        (ErrorKind::Refused, "fit_pcurve_crosses_pole")
    );
    let tangent = *frame.y();
    for (over, sign) in [(span(-1.0, 0.0), -1.0), (span(0.0, 1.0), 1.0)] {
        let got = fit_pcurve(&circle, &sphere, over, aim, res(1e-9), &mut budget, &stop).unwrap();
        let PcurveFit::Fitted(fit) = &got else {
            panic!("{got:?}");
        };
        assert!(fit.bound <= 1e-6, "{}", fit.bound);
        let pc = fit.curve();
        let (to_edge, _) = sampled(&sphere, &pc, &circle, |t| circle.point(t), over, 2000);
        assert!(to_edge <= 1e-6, "{to_edge}");
        // The azimuth the circle leaves the pole along, into the part.
        let d = tangent * sign;
        let want = (fmath::atan2(d.y, d.x) / TAU).rem_euclid(1.0);
        let u = pc.point(0.0).x.rem_euclid(1.0);
        let turn = (u - want).rem_euclid(1.0);
        let chord = 3.0 * 1e-6 / fmath::sin(beta) / TAU;
        assert!(turn.min(1.0 - turn) < chord, "{u} against {want}");
    }
}

/// A circle of the unit ball that starts on one pole and ends beside the other, or runs on past
/// it: fitted within the aim, and its image's radius proved by [`certify_image`] no less than the
/// body's check asks of it (the circle's own is 1). Two things can stand in the way. Beside the
/// far pole the aim is a large part of the distance left, so a fit within it can turn on the
/// spot, at a radius of tens of micrometres. And a piece held on the near pole's meridian can meet
/// the rest at a corner, where no radius can be proved.
///
/// The offsets are the plane's distance from the far pole, the ends how far short of the point
/// nearest that pole the circle stops (past it where negative).
#[test]
fn a_circle_from_one_pole_to_beside_the_other_is_fitted_without_a_sharp_turn() {
    let ball = Surface::Sphere(Sphere::new(world(), mm(1.0), Sense::Forward).unwrap());
    let within = 5e-6;
    for (offset, short) in [
        (1.6e-5, 1.2e-5),
        (1.2e-5, 1.6e-5),
        (3e-5, 1e-5),
        (2e-5, -3e-5),
        (1e-4, 0.0),
        (1e-2, 0.0),
    ] {
        // The plane through the lower pole and (offset, 0, 1), its normal `n`; the circle runs
        // from the lower pole up the side of +y.
        let w = fmath::hypot(2.0, offset);
        let n = Vec3::new(2.0 / w, 0.0, -offset / w);
        let centre = Point3::ORIGIN + n * (offset / w);
        let down = Point3::new(0.0, 0.0, -1.0) - centre;
        let r = down.length();
        let frame = Frame::new(centre, n, down).unwrap();
        let circle = Curve::Circle(Circle::new(frame, mm(r), Sense::Forward).unwrap());
        let over = span(0.0, core::f64::consts::PI - fmath::asin(short / r));
        for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
            let fit = spline_pcurve(
                &circle,
                &ball,
                over,
                PcurveAim::within(within).with_proofs(proofs),
                res(5e-7),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{offset:e} {short:e} {proofs:?}: {e}"));
            let point = |t| circle.point(t);
            let (gap, _) = sampled(&ball, &fit.curve(), &circle, point, over, 4000);
            assert!(gap <= within, "{offset:e} {short:e} {proofs:?}: gap {gap}");
            // The check's tolerance is under 1.2e-4 for these (its box is at most 3.6 wide).
            let clears = certify_image(
                &fit.pcurve,
                &ball,
                over.min(),
                over.max(),
                ImageBound::Radius(1.2e-4),
            );
            assert_eq!(clears, Ok(()), "{offset:e} {short:e} {proofs:?}");
        }
    }
}

/// The refusals: a NURBS face (the seam for the NURBS gap), a curve farther than the aim
/// from the surface, an empty interval, a bad aim.
#[test]
fn refusals_are_typed() {
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let aim = PcurveAim::within(1e-6);
    let line =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    // A line through a unit sphere's centre leaves it by up to 1.
    let sphere = Surface::Sphere(Sphere::new(world(), mm(1.0), Sense::Forward).unwrap());
    let e = fit_pcurve(
        &line,
        &sphere,
        span(-0.5, 0.5),
        aim,
        res(1e-9),
        &mut budget,
        &stop,
    )
    .unwrap_err();
    let PcurveFitError::OffSurface { bracket } = e else {
        panic!("{e:?}");
    };
    assert!(bracket.lower() > 1e-6, "{bracket:?}");
    let e = spline_pcurve(
        &line,
        &sphere,
        span(1.0, 1.0),
        aim,
        res(1e-9),
        &mut budget,
        &stop,
    )
    .unwrap_err();
    assert_eq!(e, PcurveFitError::EmptyInterval { at: 1.0 });
    let bad = PcurveAim::within(-1.0);
    let e = spline_pcurve(
        &line,
        &sphere,
        span(0.0, 1.0),
        bad,
        res(1e-9),
        &mut budget,
        &stop,
    )
    .unwrap_err();
    assert_eq!(e, PcurveFitError::Aim { within: -1.0 });
}

/// PF740: a line off a cylinder by the aim, to a few units either side of it, is refused before
/// the search, as one past it is; nearer by a part of the aim, down to 1e-5, it is fitted. A turned
/// cylinder, so that the distance has rounding of its own along the line.
#[test]
fn a_line_off_a_cylinder_by_the_aim_is_not_searched_to_the_cap() {
    let stop = Stop::new();
    let frame = Frame::new(
        Point3::new(3.0, -2.0, 7.0),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    )
    .unwrap();
    let (r, aim) = (2.0, 5e-6);
    let wall = Surface::Cylinder(Cylinder::new(frame, mm(r), Sense::Forward).unwrap());
    let out = (Vec3::new(0.8, -0.6, 0.0) + Vec3::new(0.48, 0.64, -0.6)) * 0.5_f64.sqrt();
    let fit = |off: f64| {
        let line =
            Curve::Line(Line::new(frame.origin() + out * (r + off), frame.z().as_vec()).unwrap());
        let mut budget = Budget::unlimited();
        spline_pcurve(
            &line,
            &wall,
            span(-3.0, 5.0),
            PcurveAim::within(aim),
            res(1e-9),
            &mut budget,
            &stop,
        )
    };
    for side in [1.0, -1.0] {
        for off in [1.0 - 1e-9, 1.0 - 1e-12, 1.0, 1.0 + 1e-12, 1.0 + 1e-9, 1.1] {
            let e = fit(side * off * aim).unwrap_err();
            let PcurveFitError::OffSurface { bracket } = e else {
                panic!("{off}: {e:?}");
            };
            assert!(
                (bracket.upper() - off * aim).abs() < 1e-11,
                "{off}: {bracket:?}"
            );
        }
        for room in [0.1, 1e-3, 1e-5] {
            let fit = fit(side * (1.0 - room) * aim).unwrap();
            assert!(fit.bound <= aim && fit.spans.len() <= 2, "{room}: {fit:?}");
        }
    }
}

/// PF8341: a line off a net cylinder's wall by the aim itself, with no budget limit: a net's
/// points are read more coarsely than the fit asks, so whether the line is off is left undecided,
/// never called off the surface: the bracket holds the fit's cutoff, a millionth of the aim under
/// it, and the distance. A thousandth past the aim it is off, by a lower end past it; a thousandth
/// under it, it is fitted.
#[test]
fn a_line_off_a_net_by_the_aim_is_undecided_not_off_the_surface() {
    let (r, h, aim) = (5.0, 60.0, 5e-6);
    let wall = Cylinder::new(world(), mm(r), Sense::Forward).unwrap();
    let whole = Extent2d::from_bounds(0.0, 0.0, wall.arcs().length(), h).unwrap();
    let net = Surface::Nurbs(Arc::new(wall.to_nurbs(&whole).unwrap()));
    let fit = |off: f64| {
        let at = Point3::new(off - r, 0.0, 0.0);
        spline_pcurve(
            &Curve::Line(Line::new(at, Vec3::new(0.0, 0.0, h)).unwrap()),
            &net,
            span(0.0, 1.0),
            PcurveAim::within(aim),
            res(1e-5),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    let e = fit(aim).unwrap_err();
    let PcurveFitError::AtAim { bracket } = e else {
        panic!("{e:?}");
    };
    let cutoff = aim * (1.0 - AT_AIM);
    assert!(
        bracket.lower() <= cutoff && cutoff < bracket.upper(),
        "{bracket:?}"
    );
    assert!(
        aim <= bracket.upper() + 1e-14 && bracket.width() < 1e-9,
        "{bracket:?}"
    );
    let e = fit(1.001 * aim).unwrap_err();
    let PcurveFitError::OffSurface { bracket } = e else {
        panic!("{e:?}");
    };
    assert!(bracket.lower() > aim, "{bracket:?}");
    let on = fit(0.999 * aim).unwrap();
    assert!(on.bound <= aim, "{}", on.bound);
}

/// A fit on a net ends where its caller's payer has no more ([`Budget::within`]), also in the feet it
/// looks for on a balance of its own: with little to pay from, little is done, whatever the limit.
#[test]
fn a_fit_on_a_net_ends_where_its_payer_has_no_more() {
    let analytic = Cylinder::new(world(), mm(2.0), Sense::Forward).unwrap();
    let net = analytic
        .to_nurbs(&Extent2d::from_bounds(0.0, -1.0, TAU * 2.0, 1.0).unwrap())
        .unwrap();
    let face = Surface::Nurbs(Arc::new(net));
    let circle = Curve::Circle(Circle::new(world(), mm(2.0), Sense::Forward).unwrap());
    let (over, aim) = (span(0.0, TAU), PcurveAim::within(1e-5));
    let ask = |mut budget: Budget| {
        let got = fit_pcurve(
            &circle,
            &face,
            over,
            aim,
            res(1e-9),
            &mut budget,
            &Stop::new(),
        );
        (got, budget.charged())
    };
    let (free, work) = ask(Budget::unlimited());
    assert!(free.is_ok() && work > 1_000, "{work}");
    for payer in [0, 1, 10, work / 4, work / 2, work - 1] {
        let (got, charged) = ask(Budget::within(1 << 30, payer));
        assert!(
            matches!(got, Err(PcurveFitError::Exhausted(_))),
            "{payer} of {work}: {got:?}"
        );
        // the feet and the fit are each given what is left, and both are charged
        assert!(
            payer < charged && charged <= 2 * payer + 64,
            "{payer} of {work}: {charged}"
        );
    }
    let (got, charged) = ask(Budget::within(1 << 30, work));
    assert_eq!((got.is_ok(), charged), (true, work));
    // the walk of the feet by itself: with one unit less than it takes, it isn't made
    let Surface::Nurbs(net) = &face else {
        panic!("a net")
    };
    let stop = Stop::new();
    let walk = |mut budget: Budget| {
        let tol = (1e-6, 1e-6);
        let source = InverseSource::new(&circle, &face, net, (over, None), tol, &mut budget, &stop);
        source.map_or_else(|e| (Some(e), budget.charged()), |s| s.finish())
    };
    let (fault, feet) = walk(Budget::unlimited());
    assert!(fault.is_none() && feet > 100, "{feet}: {fault:?}");
    for payer in [0, 1, feet / 2, feet - 1] {
        let (fault, charged) = walk(Budget::within(1 << 30, payer));
        assert!(
            matches!(fault, Some(PcurveFitError::Exhausted(_))),
            "{payer} of {feet}: {fault:?}"
        );
        assert!(
            payer < charged && charged <= feet,
            "{payer} of {feet}: {charged}"
        );
    }
    let (fault, charged) = walk(Budget::within(1 << 30, feet));
    assert!(fault.is_none() && charged == feet, "{charged} of {feet}");
}

/// 77 §8 FT5: a circle on a cylinder written as NURBS (its `to_nurbs`, in the analytic uv:
/// `u` arc length, `v` height). The face has no chart, so the uv is its certified nearest
/// point; the fit is within each aim, its image within the aim of the circle's closed form,
/// its `v` the height and its `u` rising from one copy of the seam to the other. Started
/// at the seam it fits whole, each end on its own copy of the seam; started past it, it is
/// refused where it crosses (the caller splits there) and each part fits.
#[test]
fn a_circle_on_a_nurbs_cylinder_fits_within_each_aim() {
    let (r, h) = (2.0, 0.3);
    let analytic = Cylinder::new(world(), mm(r), Sense::Forward).unwrap();
    let net = analytic
        .to_nurbs(&Extent2d::from_bounds(0.0, -1.0, TAU * r, 1.0).unwrap())
        .unwrap();
    let face = Surface::Nurbs(Arc::new(net));
    let frame = Frame::new(
        Point3::new(0.0, 0.0, h),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(r), Sense::Forward).unwrap());
    let truth = |t: f64| Point3::new(r * fmath::cos(t), r * fmath::sin(t), h);
    let stop = Stop::new();
    let over = span(0.0, TAU);
    for within in [1e-3, 1e-5] {
        let mut budget = Budget::unlimited();
        let aim = PcurveAim::within(within);
        let fit = fit_pcurve(&circle, &face, over, aim, res(1e-9), &mut budget, &stop).unwrap();
        let PcurveFit::Fitted(fit) = fit else {
            panic!("a NURBS face has no exact pcurve: {fit:?}");
        };
        assert!(fit.bound <= within, "{within}: {}", fit.bound);
        let pc = fit.curve();
        let (to_edge, to_truth) = sampled(&face, &pc, &circle, truth, over, 2000);
        assert!(
            to_edge <= within && to_truth <= within + 1e-12,
            "{within}: {to_edge} {to_truth}"
        );
        // Visit the same cells in both orders. Keeping their nets must
        // change neither the bounds nor where a small budget runs out.
        let aim = Aim::Against(within);
        let mut read = span_gaps(&face, &pc, &circle, aim);
        for s in fit.spans.iter().chain(fit.spans.iter().rev()) {
            for limit in [1, u64::MAX] {
                let mut fresh = Budget::new(limit);
                let mut kept = fresh;
                let want =
                    crate::pcurve_edge_gap(&face, &pc, &circle, &s.span, aim, &mut fresh, &stop);
                assert_eq!(read(&s.span, &mut kept, &stop), want);
                assert_eq!(kept, fresh);
            }
        }
        // The net's `u` is its rational arcs' parameter, not the angle: the image is checked
        // above; here `v` is the height, `u` rises, and each end is its own copy of the seam.
        let mut last = f64::NEG_INFINITY;
        for i in 0..=200 {
            let t = TAU * f64::from(i) / 200.0;
            let p = pc.point(t);
            assert!(
                (p.y - h).abs() <= 2.0 * within && p.x > last,
                "{within}: {t} {p:?}"
            );
            last = p.x;
        }
        let (a, b) = (pc.point(0.0).x, pc.point(TAU).x);
        assert!(
            a.abs() <= within && (b - TAU * r).abs() <= within,
            "{a} {b}"
        );
        // The circle crosses the net's quarter lines, where `u` is only C1: the fit is cut
        // there, each crossing a knot of multiplicity the degree (a C2 fit across it would
        // need ever shorter spans).
        let kv = fit.pcurve.knot_vector();
        for k in 1..4 {
            let at = FRAC_PI_2 * f64::from(k);
            let knot = fit
                .pcurve
                .knots()
                .iter()
                .copied()
                .find(|&x| (x - at).abs() <= 1e-6);
            assert!(
                knot.is_some_and(|x| kv.multiplicity(x) == fit.pcurve.degree()),
                "{within}: {at} {:?}",
                fit.pcurve.knots()
            );
        }
    }
    // Past the seam: refused where it crosses, at `t = 2 pi`.
    let mut budget = Budget::unlimited();
    let aim = PcurveAim::within(1e-5);
    let e = fit_pcurve(
        &circle,
        &face,
        span(1.0, 1.0 + TAU),
        aim,
        res(1e-9),
        &mut budget,
        &stop,
    )
    .unwrap_err();
    let PcurveFitError::Jumps { at } = e else {
        panic!("{e:?}");
    };
    assert!((at - TAU).abs() < 1e-6, "{at}");
    assert_eq!(
        (e.kind(), e.name()),
        (ErrorKind::Refused, "fit_pcurve_jumps")
    );
    for part in [span(1.0, TAU), span(TAU, 1.0 + TAU)] {
        let fit = spline_pcurve(&circle, &face, part, aim, res(1e-9), &mut budget, &stop).unwrap();
        let (to_edge, _) = sampled(&face, &fit.curve(), &circle, truth, part, 1000);
        assert!(
            fit.bound <= 1e-5 && to_edge <= 1e-5,
            "{part:?}: {} {to_edge}",
            fit.bound
        );
    }
}

/// Row `PF7972`: three quarters of a unit cylinder as rational arcs, each end arc run on by a
/// whole span, go 57.4 degrees past each end, 384.7 in all, so the places from -57.4 to -32.7
/// degrees are on the net twice. A quarter arc run on reaches 45 degrees past its end at the span
/// `sqrt(1/2)`. An arc there is fitted on the sheet its known uv is on, whichever that is.
#[test]
fn a_curve_where_the_net_passes_twice_is_fitted_on_the_sheet_it_is_known_on() {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let ring = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
    ];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for (i, [x, y]) in ring.into_iter().enumerate() {
        for z in [0.0, 1.0] {
            points.push([x, y, z]);
            weights.push(if i % 2 == 1 { half } else { 1.0 });
        }
    }
    let arcs = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
    let n = NurbsSurface::new(
        KnotVector::new(2, arcs).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(7, 2, points).unwrap(),
        Some(Net::new(7, 2, weights).unwrap()),
    )
    .unwrap();
    let to = Extent2d::from_bounds(-1.0, 0.0, 4.0, 1.0).unwrap();
    let face = Surface::Nurbs(Arc::new(n.extended(to).unwrap()));
    let at = Point3::new(0.0, 0.0, 0.5);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let frame = Frame::new(at, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(1.0), Sense::Forward).unwrap());
    let deg = |x: f64| x * TAU / 360.0;
    let over = span(deg(-50.0), deg(-40.0));
    for (u, on) in [(-half, span(-1.0, 0.0)), (3.0 + half, span(3.0, 4.0))] {
        let known = Point2::new(u, 0.5);
        assert!((face.point(known) - circle.point(deg(-45.0))).length() < 1e-14);
        let aim = PcurveAim::within(1e-7).from_known(deg(-45.0), known);
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let fit = spline_pcurve(&circle, &face, over, aim, res(1e-9), budget, stop).unwrap();
        assert!(fit.bound <= 1e-7, "{}", fit.bound);
        for x in [-50.0, -47.0, -43.0, -40.0] {
            let (p, q) = (fit.curve().point(deg(x)), circle.point(deg(x)));
            assert!(on.contains_value(p.x, 0.0), "{u}: {p:?} at {x}");
            assert!((face.point(p) - q).length() <= 1e-7, "{u}: {p:?} at {x}");
        }
    }
}

/// A meridian of a sphere written as NURBS, from the equator to the pole, where the net's
/// `u` edge is degenerate: the pole end takes the meridian's own `u`, the fit is within the
/// aim, and its uv is the analytic sphere's (the same uv) along it.
#[test]
fn a_meridian_to_a_nurbs_sphere_pole_fits() {
    let analytic = Sphere::new(world(), mm(1.0), Sense::Forward).unwrap();
    let net = analytic
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap())
        .unwrap();
    let face = Surface::Nurbs(Arc::new(net));
    let (s, c) = fmath::sin_cos(1.0_f64);
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(s, -c, 0.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    let meridian = Curve::Circle(Circle::new(frame, mm(1.0), Sense::Forward).unwrap());
    let over = span(0.0, FRAC_PI_2);
    let mut budget = Budget::unlimited();
    let aim = PcurveAim::within(1e-6);
    let fit = spline_pcurve(
        &meridian,
        &face,
        over,
        aim,
        res(1e-9),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(fit.bound <= 1e-6, "{}", fit.bound);
    let pc = fit.curve();
    let sphere = Surface::Sphere(analytic);
    let u = sphere
        .invert(meridian.point(0.5), None, None, &mut budget, &Stop::new())
        .unwrap()
        .into_foot()
        .at
        .x;
    for t in [0.0, 0.5, 1.0, 1.5, FRAC_PI_2] {
        assert!(
            (pc.point(t).x - u).abs() < 1e-4,
            "{t} {:?} {u}",
            pc.point(t)
        );
    }
    let (to_edge, _) = sampled(&face, &pc, &meridian, |t| meridian.point(t), over, 1000);
    assert!(to_edge <= 1e-6, "{to_edge}");
}

/// A line on a plane written as NURBS fits within the aim, its uv the line's own.
#[test]
fn a_line_on_a_nurbs_plane_fits() {
    let face = Surface::Nurbs(Arc::new(
        Plane::new(world())
            .to_nurbs(&Extent2d::from_bounds(-2.0, -2.0, 2.0, 2.0).unwrap())
            .unwrap(),
    ));
    let line =
        Curve::Line(Line::new(Point3::new(0.0, 0.5, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let mut budget = Budget::unlimited();
    let aim = PcurveAim::within(1e-6);
    let fit = fit_pcurve(
        &line,
        &face,
        span(-1.0, 1.0),
        aim,
        res(1e-9),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    let pc = fit.curve();
    for t in [-1.0, 0.0, 1.0] {
        let p = pc.point(t);
        assert!(
            (p.x - t).abs() < 1e-6 && (p.y - 0.5).abs() < 1e-6,
            "{t} {p:?}"
        );
    }
}

/// A circle run down from the seam of a NURBS cylinder: its start's foot is found a rounding
/// off the seam's low copy, and the curve leaves from the high one. Each fits whole, from one
/// copy of the seam to the other. The centre's height and the radius vary the rounding.
#[test]
fn a_circle_run_down_from_a_seam_starts_on_the_high_copy() {
    let mut off_the_seam = 0;
    for (r, h) in [(18.0, 100.0), (2.0, 0.3), (7.3, 41.7), (24.0, -63.1)] {
        for lean in [0.0, 1e-16] {
            let net = Cylinder::new(world(), mm(r), Sense::Forward)
                .unwrap()
                .to_nurbs(&Extent2d::from_bounds(0.0, h - 1.0, TAU * r, h + 1.0).unwrap())
                .unwrap();
            let face = Surface::Nurbs(Arc::new(net));
            let frame = Frame::new(
                Point3::new(0.0, 0.0, h),
                Vec3::new(0.0, 0.0, -1.0),
                Vec3::new(1.0, lean, 0.0),
            )
            .unwrap();
            let circle = Curve::Circle(Circle::new(frame, mm(r), Sense::Forward).unwrap());
            let truth = |t: f64| Point3::new(r * fmath::cos(t), -r * fmath::sin(t), h);
            let over = span(0.0, TAU);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let Surface::Nurbs(n) = &face else {
                panic!("a net");
            };
            let start = invert(n, circle.point(0.0), None, None, &mut budget, &stop).unwrap();
            let u = start.into_foot().at.x;
            off_the_seam += usize::from(u != 0.0 && u != TAU * r);
            let aim = PcurveAim::within(1e-5);
            let fit = spline_pcurve(&circle, &face, over, aim, res(1e-9), &mut budget, &stop)
                .unwrap_or_else(|e| panic!("{r} {h} {lean} {u}: {e}"));
            assert!(fit.bound <= 1e-5, "{}", fit.bound);
            let pc = fit.curve();
            let (to_edge, to_truth) = sampled(&face, &pc, &circle, truth, over, 1000);
            assert!(to_edge <= 1e-5 && to_truth <= 1e-5 + 1e-12);
            let (a, b) = (pc.point(0.0).x, pc.point(TAU).x);
            assert!((a - TAU * r).abs() <= 1e-5 && b.abs() <= 1e-5, "{a} {b}");
        }
    }
    assert!(off_the_seam > 0, "no start's foot stands off the seam");
}

/// A line along the seam of a closed net keeps to one copy of it, both ways and whichever
/// direction closes (the pin's motion along a seam). The tube is a triangle's, straight up.
#[test]
fn a_line_along_a_seam_keeps_to_one_copy() {
    let ring = [(1.0, 0.0), (-0.5, 1.0), (-0.5, -1.0), (1.0, 0.0)];
    let open = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let closed = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
    for closes_in_u in [false, true] {
        let (ku, kv) = if closes_in_u {
            (closed.clone(), open.clone())
        } else {
            (open.clone(), closed.clone())
        };
        let at = |i: usize, j: usize| {
            let (along, round) = if closes_in_u { (j, i) } else { (i, j) };
            [ring[round].0, ring[round].1, along as f64]
        };
        let (rows, cols) = if closes_in_u { (4, 2) } else { (2, 4) };
        let net: Vec<[f64; 3]> = (0..rows)
            .flat_map(|i| (0..cols).map(move |j| (i, j)))
            .map(|(i, j)| at(i, j))
            .collect();
        let face = Surface::Nurbs(Arc::new(
            NurbsSurface::new(ku, kv, Net::new(rows, cols, net).unwrap(), None).unwrap(),
        ));
        for (from, way) in [(0.2, 1.0), (0.8, -1.0)] {
            let line = Curve::Line(
                Line::new(Point3::new(1.0, 0.0, from), Vec3::new(0.0, 0.0, way)).unwrap(),
            );
            let fit = spline_pcurve(
                &line,
                &face,
                span(0.0, 0.6),
                PcurveAim::within(1e-6),
                res(1e-9),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let pc = fit.curve();
            let round = |t: f64| {
                let p = pc.point(t);
                if closes_in_u { p.x } else { p.y }
            };
            let side = round(0.0);
            assert!(side.abs() <= 1e-6 || (side - 3.0).abs() <= 1e-6, "{side}");
            for i in 0..=60 {
                let x = round(0.6 * f64::from(i) / 60.0);
                assert!(
                    (x - side).abs() <= 1e-6,
                    "{closes_in_u} {way}: {x} from {side}"
                );
            }
        }
    }
}

/// A curve that swings round a cylinder and back, `theta = a sin t` at height `cos t`: its
/// angles span a band half a turn wide or more about any one line where `a` is a quarter turn
/// or more, so its lift is made in pieces along the walk. Each is fitted on one
/// copy of the angle throughout, and ends where it starts. Swings of under a quarter turn (one piece), most of a turn
/// (the curve stays short of itself at the back) and over a turn and a half each way.
#[test]
fn a_curve_swinging_round_a_cylinder_and_back_fits_on_one_copy() {
    let r = 2.0;
    let wall = Surface::Cylinder(Cylinder::new(world(), mm(r), Sense::Forward).unwrap());
    let (over, aim, stop) = (span(0.0, TAU), PcurveAim::within(1e-6), Stop::new());
    for swing in [1.0, FRAC_PI_2, 2.5, 3.1, 10.0] {
        let f = |t: f64| {
            let (s, c) = fmath::sin_cos(swing * fmath::sin(t));
            [r * c, r * s, fmath::cos(t)]
        };
        let edge = through(f, 0.0, TAU, 2400);
        let got = spline_pcurve(
            &edge,
            &wall,
            over,
            aim,
            res(1e-9),
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap_or_else(|e| panic!("swing {swing}: {e:?}"));
        assert!(got.bound <= 1e-6, "swing {swing}: {}", got.bound);
        let pc = got.curve();
        let (to_edge, _) = sampled(&wall, &pc, &edge, |t| edge.point(t), over, 4000);
        assert!(to_edge <= got.bound, "swing {swing}: {to_edge}");
        // The image is the edge whatever whole turns `u` is off by; that it is one copy
        // throughout shows in `u` itself, which is the angle's arc but for the chart's own
        // pace inside each quarter (a few hundredths of a turn).
        let period = match wall.domain().u {
            ParamDomain::Periodic { period, .. } => period,
            d => panic!("{d:?}"),
        };
        for i in 0..=4000 {
            let t = TAU * f64::from(i) / 4000.0;
            let turns = (pc.point(t).x - pc.point(0.0).x) / period;
            let want = swing * fmath::sin(t) / TAU;
            assert!(
                (turns - want).abs() <= 0.05,
                "swing {swing} at {t}: {turns} turns against {want}"
            );
        }
        let (p, q) = (pc.point(0.0), pc.point(TAU));
        assert!((p.x - q.x).abs() <= 1e-6, "swing {swing}: {p:?} {q:?}");
    }
}

/// The hyperboloid of one sheet that a line revolves into: a procedural surface (its net is
/// built by rule and certified within its bound), not a NURBS one.
fn hyperboloid() -> (Surface, f64) {
    use crate::{NetProof, Procedural, Revolution};
    let g =
        Curve::Line(Line::through(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.5, 1.0)).unwrap());
    let r = Revolution::new(&g, span(0.0, 1.0), Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let p = Procedural::new(r).unwrap();
    let NetProof::Certified { bound } = p.proof() else {
        panic!("a revolution's net is certified: {:?}", p.proof());
    };
    (Surface::Procedural(Arc::new(p)), bound)
}

/// PF1217 (non-blend procedurals, rig 23057): a circle of a procedural revolution, part of a
/// turn and a whole turn from its seam round to it, is fitted on the revolution's own uv (its net's feet)
/// and certified on the surface itself, its net's gap widened by the bound.
#[test]
fn a_circle_on_a_procedural_revolution_fits_within_each_aim() {
    let (face, bound) = hyperboloid();
    // At height h the hyperboloid's radius is |(1 + h, h / 2)|.
    let h = 0.5;
    let r = fmath::hypot(1.0 + h, 0.5 * h);
    let frame = Frame::new(
        Point3::new(0.0, 0.0, h),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(r), Sense::Forward).unwrap());
    let truth = |t: f64| Point3::new(r * fmath::cos(t), r * fmath::sin(t), h);
    let stop = Stop::new();
    // The seam (the generator, `u = 0`) is at the angle of `(1 + h, h / 2)`: a whole turn from
    // it keeps to one copy of `u` (one from elsewhere crosses it, `Jumps`, and is split).
    let seam = fmath::atan2(0.5 * h, 1.0 + h);
    for over in [span(0.5, 3.5), span(seam, seam + TAU)] {
        for within in [1e-3, 1e-6] {
            let mut budget = Budget::unlimited();
            let aim = PcurveAim::within(within);
            // `fit_pcurve` finds this circle's exact pcurve (an iso line): the spline is
            // asked for directly.
            let fit = spline_pcurve(&circle, &face, over, aim, res(1e-9), &mut budget, &stop);
            let fit = fit.unwrap_or_else(|e| panic!("{over:?} {within}: {e:?}"));
            assert!(fit.bound <= within, "{within}: {}", fit.bound);
            let (to_edge, to_truth) = sampled(&face, &fit.curve(), &circle, truth, over, 2000);
            assert!(
                to_edge <= within && to_truth <= within + 1e-12,
                "{over:?} {within}: {to_edge} {to_truth} (bound {bound})"
            );
        }
    }
}

/// PF3016: the same circle walked the other way round, from the seam down through the
/// angle's lower copies (a coil cut by a plane through its axis meets its tube in a circle run
/// so). The feet moved by whole periods to the walk's copy stand below the net's box, where
/// the net with its period is the same; taking them back to the box's edge held the walk on
/// the seam until it jumped by half a turn (`Jumps`). A whole turn, and a part turn across
/// the seam.
#[test]
fn a_circle_run_down_from_a_procedural_revolution_s_seam_fits_within_each_aim() {
    let (face, bound) = hyperboloid();
    let h = 0.5;
    let r = fmath::hypot(1.0 + h, 0.5 * h);
    // Clockwise seen from +z: the angle at `t` is `-t`.
    let frame = Frame::new(
        Point3::new(0.0, 0.0, h),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(r), Sense::Forward).unwrap());
    let truth = |t: f64| Point3::new(r * fmath::cos(t), -r * fmath::sin(t), h);
    let stop = Stop::new();
    let seam = -fmath::atan2(0.5 * h, 1.0 + h);
    for over in [span(seam, seam + TAU), span(seam - 1.0, seam + 1.0)] {
        for within in [1e-3, 1e-6] {
            let mut budget = Budget::unlimited();
            let aim = PcurveAim::within(within);
            let fit = spline_pcurve(&circle, &face, over, aim, res(1e-9), &mut budget, &stop);
            let fit = fit.unwrap_or_else(|e| panic!("{over:?} {within}: {e:?}"));
            assert!(fit.bound <= within, "{within}: {}", fit.bound);
            let (to_edge, to_truth) = sampled(&face, &fit.curve(), &circle, truth, over, 2000);
            assert!(
                to_edge <= within && to_truth <= within + 1e-12,
                "{over:?} {within}: {to_edge} {to_truth} (bound {bound})"
            );
        }
    }
}

/// A procedural face whose net's bound leaves no room under the aim is refused up front.
#[test]
fn a_procedural_net_no_nearer_than_the_aim_is_refused() {
    let (face, bound) = hyperboloid();
    let (h, r) = (0.5, fmath::hypot(1.5, 0.25));
    let frame = Frame::new(
        Point3::new(0.0, 0.0, h),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(r), Sense::Forward).unwrap());
    let mut budget = Budget::unlimited();
    let within = if bound > 0.0 {
        bound
    } else {
        f64::MIN_POSITIVE
    };
    // An aim at or under the bound (0 is no aim at all, refused as such).
    let aim = PcurveAim::within(within);
    let e = spline_pcurve(
        &circle,
        &face,
        span(0.5, 3.5),
        aim,
        res(1e-9),
        &mut budget,
        &Stop::new(),
    );
    assert_eq!(e, Err(PcurveFitError::ProceduralFace));
    assert_eq!(budget.used(), 0);
}

/// A curve along a procedural revolution's start (its generator at `u = 0`), turned a
/// rounding-sized angle either way off it (rig 23057 tilted by 1e-9): its feet past the net's
/// box are taken on the box's edge, where the net's bound holds, and the fit is certified.
#[test]
fn a_generator_turned_off_a_procedural_revolution_fits_on_its_edge() {
    let (face, _) = hyperboloid();
    let stop = Stop::new();
    for turn in [-1e-9, 1e-9] {
        let (s, c) = (fmath::sin(turn), fmath::cos(turn));
        let at = |p: Point3| Point3::new(c * p.x - s * p.y, s * p.x + c * p.y, p.z);
        let g = Curve::Line(
            Line::through(
                at(Point3::new(1.0, 0.0, 0.0)),
                at(Point3::new(2.0, 0.5, 1.0)),
            )
            .unwrap(),
        );
        let over = span(0.0, 1.0);
        let mut budget = Budget::unlimited();
        let aim = PcurveAim::within(1e-6);
        let fit = spline_pcurve(&g, &face, over, aim, res(1e-9), &mut budget, &stop);
        let fit = fit.unwrap_or_else(|e| panic!("{turn}: {e:?}"));
        assert!(fit.bound <= 1e-6, "{turn}: {}", fit.bound);
        let (to_edge, _) = sampled(&face, &fit.curve(), &g, |t| g.point(t), over, 500);
        assert!(to_edge <= 1e-6, "{turn}: {to_edge}");
    }
}

/// A curve leaving the corner of a NURBS torus (`u = v = 0`, the point `(R + r, 0, 0)`), where
/// both seams meet, in each of the four ways round it: the pin's `check_seam_jump` closes one
/// direction at a time, so a start whose foot is a rounding off both seams at once must pick
/// each coordinate's own copy. The curve is the torus knot `theta = a t, phi = b t` with `a`
/// and `b` of either sign over a 1.2 rad run (`through`'s interpolation), the net's uv the
/// turn's fractions. Its pcurve starts on the copy of the corner the curve leaves toward
/// (`0` for a rising coordinate, `1` for a falling one), ends about `1.2 / (2 pi)` away on each
/// coordinate (the net's `u` is its arcs' parameter, not the angle: within 0.01), and its image is within the aim of the curve and of the torus's closed form.
#[test]
fn a_curve_leaving_the_corner_of_a_nurbs_torus_starts_on_each_coordinates_own_copy() {
    let (major, minor) = (3.0, 1.0);
    let analytic = Torus::new(world(), mm(major), mm(minor), Sense::Forward).unwrap();
    let net = analytic
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap())
        .unwrap();
    let face = Surface::Nurbs(Arc::new(net));
    let run = 1.2;
    let (stop, over) = (Stop::new(), span(0.0, 1.0));
    for (a, b) in [
        (1.0, 1.0),
        (-1.0, -1.0),
        (-1.0, 1.0),
        (1.0, -1.0),
        (2.0, -1.0),
    ] {
        let f = move |t: f64| {
            let (th, ph) = (a * run * t, b * run * t);
            let rho = major + minor * fmath::cos(ph);
            [
                rho * fmath::cos(th),
                rho * fmath::sin(th),
                minor * fmath::sin(ph),
            ]
        };
        let edge = through(f, 0.0, 1.0, 240);
        let mut budget = Budget::unlimited();
        let aim = PcurveAim::within(1e-5);
        let fit = spline_pcurve(&edge, &face, over, aim, res(1e-9), &mut budget, &stop)
            .unwrap_or_else(|e| panic!("{a} {b}: {e}"));
        assert!(fit.bound <= 1e-5, "{a} {b}: {}", fit.bound);
        let pc = fit.curve();
        let (to_edge, to_truth) = sampled(&face, &pc, &edge, |t| point(f(t)), over, 1000);
        assert!(
            to_edge <= 1e-5 && to_truth <= 1e-5 + 1e-7,
            "{a} {b}: {to_edge} {to_truth}"
        );
        let (s, e) = (pc.point(0.0), pc.point(1.0));
        let from = [
            if a < 0.0 { 1.0 } else { 0.0 },
            if b < 0.0 { 1.0 } else { 0.0 },
        ];
        let moved = [a * run / TAU, b * run / TAU];
        assert!(
            (s.x - from[0]).abs() <= 1e-5 && (s.y - from[1]).abs() <= 1e-5,
            "{a} {b}: starts at {s:?}, not the corner {from:?}"
        );
        assert!(
            (e.x - s.x - moved[0]).abs() <= 0.01 && (e.y - s.y - moved[1]).abs() <= 0.01,
            "{a} {b}: {s:?} to {e:?}, moved {moved:?}"
        );
    }
}

/// The pin's nearly collapsed side (#26401, `surface_drop_lib` p3's
/// `a_near_pole_span_is_kept_only_where_its_whole_polygon_is_proved`): the sheet
/// `S(u, v) = (u, (eps + u) v, 0)` over `[0, 1]^2`, whose side `u = 0` is within `eps`
/// (2e-12) of one point but is not one, and the curve `S(t, v(t))` with `v` the cubic of
/// Bézier controls `[0.5, -0.05, 0.4, 0.5]` (inside: `B0 + B3 >= 1/4`, `B1 <= 4/9`), its
/// exact image a quartic. The pin's Hermite drop sends a control of the span starting on
/// that side out of the domain, and its straightened pole polygon is not proved there. Here
/// the uv is the certified nearest point and every span's gap is certified in 3-D, so no
/// pole polygon is made: the fit is within each aim, and its image within it of the
/// quartic's closed form.
#[test]
fn a_curve_leaving_a_nearly_collapsed_side_fits_within_each_aim() {
    let eps = 2e-12;
    let k2 = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for u in [0.0, 0.5, 1.0] {
        for v in [0.0, 0.5, 1.0] {
            pts.push([u, (eps + u) * v, 0.0]);
        }
    }
    let sheet = Surface::Nurbs(Arc::new(
        NurbsSurface::new(k2(), k2(), Net::new(3, 3, pts).unwrap(), None).unwrap(),
    ));
    // (eps + t) v(t) in Bernstein form: the product of [eps, 1 + eps] and v's controls.
    let v = [0.5, -0.05, 0.4, 0.5];
    let points: Vec<[f64; 3]> = [0.0, 0.25, 0.5, 0.75, 1.0]
        .iter()
        .enumerate()
        .map(|(i, &t)| {
            let left = v.get(i).map_or(0.0, |&c| c * (1.0 - t) * eps);
            let right = i
                .checked_sub(1)
                .and_then(|j| v.get(j))
                .map_or(0.0, |&c| c * t * (1.0 + eps));
            [t, left + right, 0.0]
        })
        .collect();
    let k4 = KnotVector::new(4, vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(k4, points, None).unwrap()));
    let cubic = |t: f64| {
        let s = 1.0 - t;
        v[0] * s * s * s + 3.0 * v[1] * s * s * t + 3.0 * v[2] * s * t * t + v[3] * t * t * t
    };
    let truth = |t: f64| Point3::new(t, (eps + t) * cubic(t), 0.0);
    let stop = Stop::new();
    let over = span(0.0, 1.0);
    for within in [1e-6, 1e-8] {
        let mut budget = Budget::unlimited();
        let fit = spline_pcurve(
            &curve,
            &sheet,
            over,
            PcurveAim::within(within),
            res(1e-9),
            &mut budget,
            &stop,
        )
        .unwrap_or_else(|e| panic!("{within}: {e:?}"));
        assert!(fit.bound <= within, "{within}: {}", fit.bound);
        let pc = fit.curve();
        let (to_edge, to_truth) = sampled(&sheet, &pc, &curve, truth, over, 2000);
        assert!(
            to_edge <= within && to_truth <= within + 1e-12,
            "{within}: {to_edge} {to_truth}"
        );
    }
}

/// A cubic along `x` over `[0, 1]` (`x = t`, the Greville abscissae as its `x`) lifted off
/// the plane `z = 0` to `lift` over `[a, b]` (its control points there), on 1000 even spans:
/// `z` is `lift` wherever four of them are, and 0 a few spans outside.
fn plateau(lift: f64, a: f64, b: f64) -> Curve {
    let n = 1000_u32;
    let mut knots = vec![0.0; 4];
    knots.extend((1..n).map(|i| f64::from(i) / f64::from(n)));
    knots.extend([1.0; 4]);
    let points = (0..knots.len() - 4)
        .map(|j| {
            let g = (knots[j + 1] + knots[j + 2] + knots[j + 3]) / 3.0;
            [g, 0.0, if (a..=b).contains(&g) { lift } else { 0.0 }]
        })
        .collect();
    let k = KnotVector::new(3, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, None).unwrap()))
}

/// PF2028 (SD208): an edge off its face past the aim only between the points it is first
/// looked at ([`SEEN_OFF`]), on a plateau a hundredth (and a thousandth) of the aim past it,
/// is refused `OffSurface` once a round of the search gains nothing on it, not after halving
/// about it to its end. The budgets hold that and are under what the search took before
/// (44,430 units on the plane, 215,085 on the NURBS plane, against 12,157 and 44,394 now). On
/// a plane and on the same plane written as NURBS. The plateau lowered under the aim is fitted.
#[test]
fn an_edge_off_its_face_between_the_first_looks_is_refused_when_the_search_stalls() {
    let aim = 1e-3;
    let plane = Surface::Plane(Plane::new(world()));
    let nurbs = Surface::Nurbs(Arc::new(
        Plane::new(world())
            .to_nurbs(&Extent2d::from_bounds(-2.0, -2.0, 2.0, 2.0).unwrap())
            .unwrap(),
    ));
    // Between the first looks at 32/64 and 33/64, clear of each by three spans and more.
    let (a, b) = (0.505, 0.510);
    for (face, most) in [(&plane, 30_000), (&nurbs, 100_000)] {
        let fit = |lift: f64, mut budget: Budget| {
            spline_pcurve(
                &plateau(lift, a, b),
                face,
                span(0.0, 1.0),
                PcurveAim::within(aim),
                res(1e-9),
                &mut budget,
                &Stop::new(),
            )
        };
        for past in [1.01, 1.001] {
            let e = fit(past * aim, Budget::new(most)).unwrap_err();
            let PcurveFitError::OffSurface { bracket } = e else {
                panic!("{face:?} {past}: {e:?}");
            };
            assert!(
                bracket.lower() > aim && bracket.lower() <= past * aim * (1.0 + 1e-9),
                "{past}: {bracket:?}"
            );
        }
        let fitted = fit(0.5 * aim, Budget::unlimited()).unwrap();
        assert!(fitted.bound <= aim, "{}", fitted.bound);
    }
}

/// PF2868 (a STEP corner patch whose side `v = 1` is one point over the first part of its
/// `u` range only): a degree-1 sheet whose side `v = 1` is the point `(0, 2, 0)` for `u` in
/// `[0, 0.5]` (six rows, five knot lines) and runs straight to `(4, 2, 0)` over `[0.5, 1]`.
/// A line along that side from the point starts its pcurve where the side leaves the point
/// (`u = 0.5`), not wherever the search found the point's foot in the part (the far end
/// `u = 0` put every knot line of the part into the walk's first step, and the fit was
/// split at each, to the parameter's rounding).
#[test]
fn a_line_leaving_a_partly_collapsed_side_starts_where_the_side_leaves_its_point() {
    let ku = KnotVector::new(1, vec![0.0, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.75, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let us = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.75, 1.0];
    let mut pts = Vec::new();
    for u in us {
        pts.push([4.0 * u, 0.0, 0.0]);
        pts.push(if u <= 0.5 {
            [0.0, 2.0, 0.0]
        } else {
            [8.0 * (u - 0.5), 2.0, 0.0]
        });
    }
    let sheet = Surface::Nurbs(Arc::new(
        NurbsSurface::new(ku, kv, Net::new(8, 2, pts).unwrap(), None).unwrap(),
    ));
    let curve =
        Curve::Line(Line::new(Point3::new(0.0, 2.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let over = span(0.0, 3.0);
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let within = 1e-6;
    let fit = spline_pcurve(
        &curve,
        &sheet,
        over,
        PcurveAim::within(within),
        res(1e-9),
        &mut budget,
        &stop,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    assert!(fit.bound <= within, "{}", fit.bound);
    let pc = fit.curve();
    let start = pc.point(0.0);
    assert!(
        (start.x - 0.5).abs() <= 1e-12 && (start.y - 1.0).abs() <= 1e-12,
        "{start:?}"
    );
    // The side beyond the point has one knot line (u = 0.75): no other cut.
    assert!(fit.spans.len() <= 4, "{}", fit.spans.len());
}

/// Row `PF6493`: a line of unit speed on a flat strip whose parameter along it runs out at
/// `x = 1`: `x = t / (1 + t)`, so its pcurve is `s / (1 - s)`, a spike of 9999 at 0.9999 of the
/// way. The search from one span swings past `t = -1`, where the net's weights vanish, and runs
/// to the rounding about it at 0.999 and 0.9999; from spans chosen by how the net's weight
/// changes ([`CurveFn::weight`]) it ends within the aim. Truth: the fit's image is the line.
#[test]
fn a_pcurve_up_to_where_the_parameter_runs_out_is_fitted() {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let w = 1e5 + 1.0;
    let far = 1e5 / w;
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 4.0, 0.0],
        [far, 0.0, 0.0],
        [far, 4.0, 0.0],
    ];
    let net = NurbsSurface::new(
        k(),
        k(),
        Net::new(2, 2, pts).unwrap(),
        Some(Net::new(2, 2, vec![1.0, 1.0, w, w]).unwrap()),
    )
    .unwrap();
    let s = Surface::Nurbs(Arc::new(net));
    let line =
        Curve::Line(Line::new(Point3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    for d in [0.4, 0.9, 0.99, 0.999, 0.9999] {
        let within = 5e-6;
        let fit = spline_pcurve(
            &line,
            &s,
            span(0.0, d),
            PcurveAim::within(within),
            res(1e-6),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|err| panic!("{d}: {err}"));
        assert!(fit.bound <= within, "{d}: {}", fit.bound);
        let image = Curve2::Nurbs(Arc::clone(&fit.pcurve));
        for i in 0..=1000 {
            let x = d * f64::from(i) / 1000.0;
            let off = (s.point(image.point(x)) - Point3::new(x, 1.0, 0.0)).length();
            assert!(off <= within, "{d} at {x}: {off:e}");
        }
    }
}

/// Row PF7719: a pcurve that stands within the aim of its edge all along, but passes a net ball's
/// pole at another distance than the edge does: `1.46e-5` for `9.75e-6`. The ordinary gap is
/// proved within the aim. The pole's rule turns the round down, and says so by its priorities
/// alone: no span states a distance it does not reach.
#[test]
fn a_swing_beside_a_pole_is_ranked_and_never_stated_as_a_distance() {
    let r = 0.975;
    let ball = Sphere::new(world(), mm(r), Sense::Forward).unwrap();
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let face = Surface::Nurbs(Arc::new(ball.to_nurbs(&whole).unwrap()));
    // The great circle whose plane is `tilt` off the ball's axis.
    let section = |tilt: f64| {
        let (s, c) = fmath::sin_cos(tilt);
        let normal = Vec3::new(0.0, c, s);
        let frame = Frame::new(Point3::ORIGIN, normal, Vec3::new(0.0, -s, c)).unwrap();
        Curve::Circle(Circle::new(frame, mm(r), Sense::Forward).unwrap())
    };
    let (edge, other) = (section(1e-5), section(1.5e-5));
    let (over, within, stop) = (span(-0.4, 0.4), 7.6e-6, Stop::new());
    let fit = spline_pcurve(
        &other,
        &face,
        over,
        PcurveAim::within(1e-6),
        res(1e-9),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    // Each point of one circle is within `5e-6 r` of the other's at the same parameter.
    let apart = 5e-6 * r + 1e-6;
    let Surface::Nurbs(net) = &face else {
        panic!("a net")
    };
    let poles = PastPole::of(&face, net.domain(), &edge, over, within);
    assert_eq!(poles.len(), 1, "{poles:?}");
    let spans: Vec<Extent1d> = fit.spans.iter().map(|s| s.span).collect();
    let round = |poles: Vec<PastPole>| {
        let mut gap = EdgeGap {
            surface: &face,
            curve: &edge,
            width: straddle(Some(0.0), within),
            over,
            asked: false,
            last: f64::INFINITY,
            previous: None,
            poles,
            priorities: None,
            proving: Proving::Every,
            deferred: false,
            bend: None,
        };
        let budget = &mut Budget::unlimited();
        let out = gap
            .certify(&fit.pcurve, &spans, within, budget, &stop)
            .unwrap();
        (out, gap.priorities())
    };
    let (plain, none) = round(Vec::new());
    assert!(plain.iter().all(|c| c.bound <= within), "{plain:?}");
    assert_eq!(none, None);
    let (held, ranks) = round(poles);
    let ranks = ranks.unwrap();
    assert!(ranks.iter().any(|&x| x > within), "{ranks:?}");
    for c in &held {
        assert!(c.bound == f64::INFINITY && c.lower <= apart, "{c:?}");
    }
}

/// A cubic of `n` control points over `[0, 100]` on the face `z = 10 + 0.003 x^2`, `x = 100 u`,
/// `y = 50 v`: `y` follows `25 + 10 sin(4 pi x / 100)`, every other control point `ripple`
/// further along `y`. The face is linear in `x` and `y`, so the curve's own uv is
/// `(x / 100, y / 50)`.
fn rippled_on_a_parabola(n: usize, ripple: f64) -> (Curve, Surface) {
    let spans = n - 3;
    let knot = |i: usize| 100.0 * (i.saturating_sub(3).min(spans)) as f64 / spans as f64;
    let points = (0..n)
        .map(|i| {
            let (a, b, c) = (knot(i + 1), knot(i + 2), knot(i + 3));
            let x = (a + b + c) / 3.0;
            let side = if i % 2 == 0 { 0.0 } else { ripple };
            [
                x,
                25.0 + 10.0 * fmath::sin(2.0 * TAU * x / 100.0) + side,
                10.0 + 0.003 * (a * b + a * c + b * c) / 3.0,
            ]
        })
        .collect();
    let knots = KnotVector::new(3, (0..n + 4).map(knot).collect()).unwrap();
    let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    let net = [(0.0, 10.0), (50.0, 10.0), (100.0, 40.0)]
        .iter()
        .flat_map(|&(x, z)| [[x, 0.0, z], [x, 50.0, z]])
        .collect();
    let face = Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, net).unwrap(),
            None,
        )
        .unwrap(),
    ));
    (curve, face)
}

/// Row PF8096: an edge that needs its knots is fitted on them, past the search's own cap too,
/// in a few rounds; the same edge without the ripple is spanned many knots at a time.
#[test]
fn a_curve_that_needs_its_knots_is_fitted_on_them() {
    let within = 5e-6;
    let fit = |n: usize, ripple: f64, proofs: Proofs| {
        let (curve, face) = rippled_on_a_parabola(n, ripple);
        let fit = spline_pcurve(
            &curve,
            &face,
            Extent1d::new(0.0, 100.0).unwrap(),
            PcurveAim::within(within).with_proofs(proofs),
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{n} {ripple} {proofs:?}: {e:?}"));
        // Under Sample the fit states twice the largest distance seen, each span seen within half
        // the aim and the trim's own samples within it.
        let stated = if proofs == Proofs::Sample {
            2.0 * within
        } else {
            within
        };
        assert!(
            fit.bound <= stated,
            "{n} {ripple} {proofs:?}: {}",
            fit.bound
        );
        for i in 0..=997 {
            let t = 100.0 * f64::from(i) / 997.0;
            let (p, q) = (curve.point(t), fit.curve().point(t));
            // The face stretches u by 100 to 117, v by 50.
            let miss = fmath::hypot(100.0 * q.x - p.x, 50.0 * q.y - p.y);
            assert!(miss <= within, "{n} {ripple} at {t}: {miss}");
        }
        fit
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for n in [40, 700, 5_000, 20_000] {
            let own = fit(n, 1e-3, proofs);
            assert!(own.fits <= 64 + 40, "{n}: {} fits", own.fits);
            assert!(own.pcurve.points().len() >= n / 2);
        }
        let smooth = fit(5_000, 0.0, proofs);
        assert!(smooth.pcurve.points().len() < 200);
    }
}

/// The same as [`rippled_on_a_parabola`], the net of the face rippled instead of the edge: the
/// face `z = 10 + r(u)`, a cubic of `lines` even spans in `u` whose `x` is rippled by `ripple` at
/// every other row, crossed by the straight line `y = 5 + 0.4 x`. The uv of the line jumps in its
/// third derivative at every line of the face it crosses.
fn line_over_rippled_lines(lines: usize, ripple: f64) -> (Curve, Surface) {
    let n = lines + 3;
    let knot = |i: usize| (i.saturating_sub(3).min(lines)) as f64 / lines as f64;
    let net = (0..n)
        .flat_map(|i| {
            let x = 100.0 * (knot(i + 1) + knot(i + 2) + knot(i + 3)) / 3.0;
            let inner = i % 2 == 1 && i > 1 && i + 2 < n;
            let x = if inner { x + ripple } else { x };
            [[x, 0.0, 10.0], [x, 50.0, 10.0]]
        })
        .collect();
    let face = Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(3, (0..n + 4).map(knot).collect()).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(n, 2, net).unwrap(),
            None,
        )
        .unwrap(),
    ));
    let line = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 5.0, 10.0], [100.0, 45.0, 10.0]],
        None,
    )
    .unwrap();
    (Curve::Nurbs(Arc::new(line)), face)
}

/// A changed control moves just its two linear pieces. The rest keep their
/// samples, including the charge and the chance to stop.
#[test]
fn a_refit_reuses_only_the_unchanged_pieces() {
    let (curve, surface) = line_over_rippled_lines(64, 0.0);
    let ts: Vec<_> = (0..=64).map(|i| f64::from(i) / 64.0).collect();
    let spans: Vec<_> = ts.windows(2).map(|w| span(w[0], w[1])).collect();
    let mut knots = vec![0.0];
    knots.extend(&ts);
    knots.push(1.0);
    let knots = KnotVector::new(1, knots).unwrap();
    let fit = |y| {
        let mut points: Vec<_> = ts.iter().map(|&t| [t, 0.5]).collect();
        points[32][1] = y;
        NurbsCurve::new(knots.clone(), points, None).unwrap()
    };
    let fresh = || EdgeGap {
        surface: &surface,
        curve: &curve,
        width: 1e-7,
        over: span(0.0, 1.0),
        asked: false,
        last: f64::INFINITY,
        previous: None,
        poles: Vec::new(),
        priorities: None,
        proving: Proving::Every,
        deferred: false,
        bend: None,
    };
    let stop = Stop::new();
    let mut gap = fresh();
    let round = |g: &mut EdgeGap<'_>, y, limit| {
        let mut budget = Budget::new(limit);
        let result = g.certify(&fit(y), &spans, 1e-6, &mut budget, &stop);
        (result, budget.used())
    };
    let work = 64 * u64::from(SEEN);
    let first = round(&mut gap, 0.5, work);
    let previous = gap.previous.as_ref().unwrap();
    assert!(previous.get(&fit(0.8), spans[30]).is_some());
    assert!(previous.get(&fit(0.8), spans[31]).is_none());
    let next = round(&mut gap, 0.8, work);
    assert_ne!(first.0.unwrap(), *next.0.as_ref().unwrap());
    assert_eq!(next, round(&mut fresh(), 0.8, work));
    assert_eq!(next.1, work);
    let short = round(&mut gap, 0.8, work - 1);
    assert_eq!(short, round(&mut fresh(), 0.8, work - 1));
    assert!(matches!(short.0, Err(PcurveFitError::Exhausted(_))));
    assert_eq!(short.1, work);
    stop.set();
    assert_eq!(
        round(&mut gap, 0.8, work),
        (Err(PcurveFitError::Stopped), 0)
    );
}

/// A sample rounded up to a knot reads the piece on its other side.
#[test]
fn samples_rounded_onto_the_next_piece_are_read_again() {
    let a = 1.0_f64;
    let b = a.next_up();
    let over = span(a, b);
    let knots = KnotVector::new(1, vec![a, a, b, 2.0, 2.0]).unwrap();
    let fit = NurbsCurve::new(knots, vec![[0.0; 2], [1.0; 2], [2.0; 2]], None).unwrap();
    let seen = Seen {
        reach: 0.0,
        at: a,
        rank: 0.0,
    };
    let previous = PreviousSamples {
        fit: Arc::new(fit.clone()),
        spans: vec![(over, seen)],
    };
    assert!(sample_parameters(over).any(|t| t == b));
    assert!(previous.get(&fit, over).is_none());
}

/// A piece reads `p` knots on each side of it. One of those moved gives it other samples though its
/// ends and its controls stand; a knot or a control past them does not.
#[test]
fn a_moved_knot_beside_a_piece_has_it_read_again() {
    let fit = |k: f64, l: f64, y: f64| {
        let knots = vec![0.0, 0.0, 0.0, 0.25, k, l, 1.0, 1.0, 1.0];
        let points = vec![
            [0.0, 0.0],
            [0.1, 1.0],
            [0.3, 0.0],
            [0.5, 1.0],
            [0.8, 0.0],
            [1.0, y],
        ];
        NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap()
    };
    let over = span(0.0, 0.25);
    let seen = Seen {
        reach: 0.0,
        at: 0.0,
        rank: 0.0,
    };
    let previous = PreviousSamples {
        fit: Arc::new(fit(0.5, 0.75, 1.0)),
        spans: vec![(over, seen)],
    };
    let at = |c: &NurbsCurve<2>| c.point(0.2, Approach::Above).unwrap();
    for (k, l, y, same) in [
        (0.5, 0.75, 1.0, true),
        (0.5, 0.7, 2.0, true),
        (0.6, 0.75, 1.0, false),
    ] {
        let next = fit(k, l, y);
        assert_eq!(at(&next) == at(&previous.fit), same, "{k} {l} {y}");
        assert_eq!(previous.get(&next, over).is_some(), same, "{k} {l} {y}");
    }
}

/// Row PF8096: a face's own knot lines are met the same way as the edge's knots. The line's image
/// is held to the line itself at every parameter (a straight line, `(100 t, 5 + 40 t, 10)`).
#[test]
fn a_curve_crossing_many_lines_of_its_face_is_fitted_on_them() {
    let within = 5e-6;
    for lines in [30, 400, 2_000] {
        let (curve, face) = line_over_rippled_lines(lines, 1e-3);
        let fit = spline_pcurve(
            &curve,
            &face,
            Extent1d::new(0.0, 1.0).unwrap(),
            PcurveAim::within(within),
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{lines}: {e:?}"));
        assert!(fit.bound <= within);
        for i in 0..=997 {
            let t = f64::from(i) / 997.0;
            let p = face.point(fit.curve().point(t));
            let off = p.distance(Point3::new(100.0 * t, 5.0 + 40.0 * t, 10.0));
            assert!(off <= within, "{lines} at {t}: {off}");
        }
    }
}

/// A cubic edge on the plane-like face `x = 100 u, y = 50 v` (a flat net) with the given knots
/// between 0 and 100 and control point `i` moved `ripple(i)` along `y`, all of it scaled by
/// `size` and then moved; and that face.
fn rippled_on(
    inner: &[f64],
    ripple: impl Fn(usize) -> f64,
    size: f64,
    moved: [f64; 3],
) -> (Curve, Surface) {
    let knots: Vec<f64> = [0.0; 4]
        .into_iter()
        .chain(inner.iter().copied())
        .chain([100.0; 4])
        .collect();
    let place = |p: [f64; 3]| core::array::from_fn(|k| p[k] * size + moved[k]);
    let points = knots
        .windows(5)
        .enumerate()
        .map(|(i, w)| place([(w[1] + w[2] + w[3]) / 3.0, 25.0 + ripple(i), 10.0]))
        .collect();
    let curve = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
    let net = [[0.0, 0.0], [0.0, 50.0], [100.0, 0.0], [100.0, 50.0]]
        .map(|[x, y]| place([x, y, 10.0]))
        .to_vec();
    let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let face = NurbsSurface::new(line(), line(), Net::new(2, 2, net).unwrap(), None).unwrap();
    (
        Curve::Nurbs(Arc::new(curve)),
        Surface::Nurbs(Arc::new(face)),
    )
}

/// Row PF8096: an edge of 5,000 uneven spans moved at random by up to 1, 0.2, 0.05 or 0.02 um is
/// met in tens of rounds, not one a knot, however many of its knots the fit needs; and so is one
/// of 2,500 double knots, more than are fitted in pieces, where it is only C1.
#[test]
fn a_fit_takes_few_rounds_however_many_knots_it_needs() {
    let inner: Vec<f64> = (1..5_000)
        .map(|i| 0.02 * (f64::from(i) + if i % 2 == 1 { 0.8 } else { 0.0 }))
        .collect();
    // Knuth's MMIX generator from a fixed seed, its top bits over their range.
    let mut seed = 12_345_u64;
    let shares: Vec<f64> = (0..5_010)
        .map(|_| {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (seed >> 40) as f64 / 16_777_216.0
        })
        .collect();
    let double: Vec<f64> = (2..5_000).map(|i| 0.04 * f64::from(i / 2)).collect();
    let cases = [1e-3, 2e-4, 5e-5, 2e-5].map(|ripple| (&inner, ripple));
    for (inner, ripple) in cases.into_iter().chain([(&double, 2e-4), (&double, 2e-5)]) {
        let (curve, face) = rippled_on(inner, |i| ripple * shares[i], 1.0, [0.0; 3]);
        let within = 5e-6;
        let fit = spline_pcurve(
            &curve,
            &face,
            span(0.0, 100.0),
            PcurveAim::within(within),
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{ripple}: {e:?}"));
        assert!(fit.bound <= within, "{ripple}: {}", fit.bound);
        assert!(fit.fits <= 64 + 100, "{ripple}: {} fits", fit.fits);
    }
}

/// Row PF8096: where a fit is cut is a matter of lengths: the same for a part scaled
/// with its aim, or moved, for even and uneven spans and repeated knots.
#[test]
fn the_knots_a_fit_is_cut_at_follow_the_part() {
    let even: Vec<f64> = (1..200).map(|i| 0.5 * f64::from(i)).collect();
    // Spans of 0.9 and 0.1 by turns.
    let uneven: Vec<f64> = (1..200)
        .map(|i| f64::from(i / 2) + if i % 2 == 1 { 0.9 } else { 0.0 })
        .collect();
    // Every tenth knot twice (C1) or three times (C0).
    let repeated = |times: usize| -> Vec<f64> {
        (1..200)
            .flat_map(|i| vec![0.5 * f64::from(i); if i % 10 == 0 { times } else { 1 }])
            .collect()
    };
    // Cut at its 19 repeated knots, a fit is of 20 pieces, each with rounds of its own.
    for (what, inner, most) in [
        ("even", even, 64 + 60),
        ("uneven", uneven, 64 + 60),
        ("twice", repeated(2), 20 * 64),
        ("three times", repeated(3), 20 * 64),
    ] {
        let knots = |size: f64, moved: [f64; 3]| {
            let (curve, face) = rippled_on(&inner, |i| 1e-3 * (i % 2) as f64, size, moved);
            let within = 5e-6 * size;
            let fit = spline_pcurve(
                &curve,
                &face,
                span(0.0, 100.0),
                PcurveAim::within(within),
                Resolution::DEFAULT,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{what} x{size}: {e:?}"));
            assert!(fit.bound <= within, "{what} x{size}: {}", fit.bound);
            assert!(fit.fits <= most, "{what} x{size}: {} fits", fit.fits);
            let mut breaks = fit.pcurve.knots().to_vec();
            breaks.dedup();
            breaks
        };
        let own = knots(1.0, [0.0; 3]);
        assert_eq!(own, knots(16.0, [0.0; 3]), "{what}, scaled");
        assert_eq!(own, knots(1.0, [1024.0, -512.0, 256.0]), "{what}, moved");
    }
}

/// Row PF8096: an edge whose knots lie on its face's knot lines and whose uv runs straight there
/// has no joint in uv: the jumps of the two cancel, and one span holds it.
#[test]
fn knots_that_cancel_on_the_face_are_no_joints() {
    let (_, face) = line_over_rippled_lines(400, 1e-3);
    let Surface::Nurbs(net) = &face else {
        panic!("a net")
    };
    let knots = net.knot_vector(ParamAxis::U).clone();
    let points = (0..knots.point_count())
        .map(|i| {
            let k = &knots.knots()[i + 1..=i + 3];
            let [x, _, z] = *net.points().get(i, 0).unwrap();
            [x, 5.0 + 40.0 * (k[0] + k[1] + k[2]) / 3.0, z]
        })
        .collect();
    let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    let fit = spline_pcurve(
        &curve,
        &face,
        span(0.0, 1.0),
        PcurveAim::within(5e-6),
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(fit.pcurve.points().len(), 4);
}

/// Row PF8299: a pcurve along a ball's equator with one bump of `5e-6`, within the aim but bent at
/// a radius of about `0.1` where the circle's own is 1. The round is turned down for the bend, its
/// spans stating only distances they reach and ranked apart from them; once the rounds that may
/// be are used up, the same fit is proved on its distance alone.
#[test]
fn a_bend_is_ranked_and_never_stated_as_a_distance_and_ends_by_its_rounds() {
    let sphere = Sphere::new(world(), mm(1.0), Sense::Forward).unwrap();
    let ball = Surface::Sphere(sphere);
    let equator = Curve::Circle(Circle::new(world(), mm(1.0), Sense::Forward).unwrap());
    let (h, n, bump, within) = (1e-3, 16_u32, 5e-6, 1e-5);
    let at = |i: u32| h * f64::from(i);
    let over = span(0.0, at(n));
    let mut knots = vec![0.0; 3];
    knots.extend((0..=n).map(at));
    knots.extend([at(n); 3]);
    // The equator's own `u` at each Greville point, `v` at one of them lifted: `v` runs at
    // `2 sqrt(2)` there, the start of a quarter arc over half the domain.
    let lift = bump / (2.0 * 2.0_f64.sqrt());
    let points: Vec<[f64; 2]> = knots
        .windows(5)
        .enumerate()
        .map(|(k, w)| {
            let &[_, a, b, c, _] = w else {
                panic!("five knots")
            };
            let at = equator.point((a + b + c) / 3.0);
            let foot = ball
                .invert(at, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .into_foot()
                .at;
            [foot.x, if k == 9 { 0.5 + lift } else { 0.5 }]
        })
        .collect();
    let knots = KnotVector::new(3, knots).unwrap();
    let fit = NurbsCurve::new(knots, points, None).unwrap();
    let spans: Vec<Extent1d> = (0..n).map(|i| span(at(i), at(i + 1))).collect();
    let stop = Stop::new();
    let mut gap = EdgeGap {
        surface: &ball,
        curve: &equator,
        width: straddle(Some(0.0), within),
        over,
        asked: false,
        last: f64::INFINITY,
        previous: None,
        poles: Vec::new(),
        priorities: None,
        proving: Proving::Every,
        deferred: false,
        bend: Some(Bend {
            radius: 0.15,
            rounds: 1,
        }),
    };
    let budget = &mut Budget::unlimited();
    let bent = gap.certify(&fit, &spans, within, budget, &stop).unwrap();
    for c in &bent {
        assert!(c.bound == f64::INFINITY && c.lower <= bump, "{c:?}");
    }
    let ranks = gap.priorities().unwrap();
    assert!(ranks.iter().any(|&x| x > within), "{ranks:?}");
    let last = gap.certify(&fit, &spans, within, budget, &stop).unwrap();
    assert!(last.iter().all(|c| c.bound <= within), "{last:?}");
    assert_eq!(gap.priorities(), None);
}

/// The flat face `(x(u), y(v))` over `[-1, 1]^2`, each coordinate straight either side of zero, at
/// the speeds `x` and `y` (before, after).
fn creased_plane(x: [f64; 2], y: [f64; 2]) -> NurbsSurface<3> {
    creased_plane_at(x, y, |p| p)
}

/// [`creased_plane`] moved by `to`.
fn creased_plane_at(x: [f64; 2], y: [f64; 2], to: impl Fn(Point3) -> Point3) -> NurbsSurface<3> {
    let knots = || KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
    let along = |s: [f64; 2]| [-s[0], 0.0, s[1]];
    let mut points = Vec::new();
    for x in along(x) {
        for y in along(y) {
            let p = to(Point3::new(x, y, 0.0));
            points.push([p.x, p.y, p.z]);
        }
    }
    NurbsSurface::new(knots(), knots(), Net::new(3, 3, points).unwrap(), None).unwrap()
}

/// The direction [`InverseSource::along`] holds a trim of `curve` on `net` to at `t`.
fn held_direction(
    curve: &Curve,
    net: &NurbsSurface<3>,
    over: Extent1d,
    t: f64,
) -> Option<[f64; 2]> {
    let face = Surface::Nurbs(Arc::new(net.clone()));
    let stop = Stop::new();
    let source = InverseSource::new(
        curve,
        &face,
        net,
        (over, None),
        (1e-9, 1e-9),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    source.along(t).unwrap()
}

/// An edge that crosses both creases of a flat face at once, `u` up while `v` goes down, is read in
/// the two quadrants it runs through: held where its uv is straight there, and not where only the
/// quadrants it does not enter would make it so.
#[test]
fn a_reversed_crossing_is_read_in_the_quadrants_the_edge_runs_through() {
    let line =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, -1.0, 0.0)).unwrap());
    let over = span(-0.5, 0.5);
    // Before the crossing (u below, v above) both speeds are 1, after it both are 2.
    let straight = held_direction(&line, &creased_plane([1.0, 2.0], [2.0, 1.0]), over, 0.0);
    let [u, v] = straight.expect("the uv runs straight on");
    let h = core::f64::consts::FRAC_1_SQRT_2;
    assert!((u - h).abs() < 1e-12 && (v + h).abs() < 1e-12, "{u} {v}");
    // Speeds 1 and 2 before it, 2 and 1 after it: the uv turns by 0.64.
    let turned = held_direction(&line, &creased_plane([1.0, 2.0], [1.0, 2.0]), over, 0.0);
    assert_eq!(turned, None);
}

/// The edge `(99.5, 0)`, `(100, 0)` and on from there turned by `turn`, its middle knot at 0.5 and
/// one more `leg` on.
fn turned_at_a_knot(turn: f64, leg: f64) -> Curve {
    let to = |r: f64| [100.0 + r * fmath::cos(turn), r * fmath::sin(turn), 0.0];
    let points = vec![[99.5, 0.0, 0.0], [100.0, 0.0, 0.0], to(leg), to(0.5)];
    let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 0.5 + leg, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// A real corner of an edge beside a knot `1e-12` on, a hundred from the origin: that leg's own
/// direction is had to 1.4 rad only, which would let the corner of 1 rad pass for a straight run. It
/// is no direction to hold, asked at the corner or at a line of the face crossed `1e-12` beside it.
/// An edge that runs straight on over the same knots is held to its direction in all three.
#[test]
fn a_corner_beside_a_close_knot_is_not_held_to_one_direction() {
    let plane = Plane::new(world())
        .to_nurbs(&Extent2d::from_bounds(-200.0, -200.0, 200.0, 200.0).unwrap())
        .unwrap();
    for leg in [1e-12, 0.25] {
        for t in [0.5 - 1e-12, 0.5, 0.5 + 2e-12] {
            let held = |turn: f64| {
                let edge = turned_at_a_knot(turn, leg);
                held_direction(&edge, &plane, span(0.0, 1.0), t)
            };
            assert_eq!(held(1.0), None, "leg {leg} at {t}");
            let [u, v] = held(0.0).unwrap_or_else(|| panic!("straight on, leg {leg} at {t}"));
            assert!((u - 1.0).abs() < 1e-12 && v.abs() < 1e-12, "{u} {v}");
        }
    }
}

/// An edge 48 long that crosses the crease `y = 0` at (3, 0) `d` before its end, or `d` after its
/// start, moved by `to`, and where it crosses.
fn edge_over_the_crease(d: f64, turned: bool, to: impl Fn(Point3) -> Point3) -> (Curve, f64) {
    let way = Vec3::new(0.8, 0.6, 0.0);
    let (from, end) = (
        Point3::new(3.0, 0.0, 0.0) + way * (d - 48.0),
        Point3::new(3.0, 0.0, 0.0) + way * d,
    );
    let (a, b) = if turned { (end, from) } else { (from, end) };
    let (a, b) = (to(a), to(b));
    let line = Line::new(a, (b - a) / (b - a).length()).unwrap();
    (Curve::Line(line), if turned { d } else { 48.0 - d })
}

/// Off the axes and far from the origin.
fn tilted(p: Point3) -> Point3 {
    let x = Vec3::new(2.0, 1.0, 2.0) / 3.0;
    let y = Vec3::new(-2.0, 2.0, 1.0) / 3.0;
    Point3::new(310.7, -205.3, 97.1) + x * p.x + y * p.y + x.cross(y) * p.z
}

/// An edge 48 long that crosses a crease of a flat face `d` before its end (PF9122), the least of
/// them under a millionth of its length: its uv turns a corner there, the speed across the crease
/// ten times higher past it. The trim is cut there into two straight pieces, each image straight as
/// the edge is; or it is one straight line, where that is within the aim. Rounding the corner off
/// over spans as short bent its image at a radius of 5e-5.
#[test]
fn a_corner_just_before_a_long_edges_end_is_cut_and_not_rounded() {
    let stop = Stop::new();
    let speeds = [
        ([60.0, 60.0], [30.0, 300.0]),
        ([60.0, 120.0], [30.0, 300.0]),
    ];
    let places: [fn(Point3) -> Point3; 2] = [|p| p, tilted];
    let ds = [
        1e-10, 1.2e-9, 1.3e-9, 3e-9, 1e-6, 3e-6, 1e-5, 4e-5, 1e-4, 1e-2,
    ];
    for ((x, y), to, d, turned) in speeds.into_iter().flat_map(|(x, y)| {
        places.into_iter().flat_map(move |to| {
            ds.into_iter()
                .flat_map(move |d| [false, true].map(|turned| ((x, y), to, d, turned)))
        })
    }) {
        let at = format!("{x:?} {:?} {d:e} {turned}", to(Point3::new(0.0, 0.0, 0.0)));
        let face = Surface::Nurbs(Arc::new(creased_plane_at(x, y, to)));
        let (edge, corner) = edge_over_the_crease(d, turned, to);
        let fit = spline_pcurve(
            &edge,
            &face,
            span(0.0, 48.0),
            PcurveAim::within(5e-6),
            res(1e-9),
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap_or_else(|e| panic!("{at}: {e:?}"));
        assert!(fit.bound <= 5e-6, "{at}: {}", fit.bound);
        // each span is straight, and past the aim the spans part at the corner
        for s in &fit.spans {
            let p = |f: f64| {
                fit.curve()
                    .point(s.span.min() + f * (s.span.max() - s.span.min()))
            };
            let (a, m, b) = (p(0.0), p(0.5), p(1.0));
            let (whole, half) = (b - a, m - a);
            let off = (whole.x * half.y - whole.y * half.x).abs();
            assert!(off <= 1e-3 * whole.dot(whole), "{at}: {off:e}");
        }
        let cut = |s: &SpanBound| (s.span.max() - corner).abs() < 1e-9;
        assert!(
            d < 5e-6 || fit.spans.iter().any(cut),
            "{at}: {:?}",
            fit.spans
        );
    }
}

/// The same corner where the edge has a knot of its own on the crease, as a crossing traced up to it
/// has: a knot that near an end is no cut, so it does not stand for the corner (PF12647).
#[test]
fn a_corner_before_an_edges_end_is_cut_though_the_edge_has_a_knot_there() {
    let (stop, places) = (Stop::new(), [(|p| p) as fn(Point3) -> Point3, tilted]);
    for to in places {
        for (d, turned) in [1e-8, 7e-7, 3e-6, 1e-5, 4e-5, 1e-4, 1e-2]
            .into_iter()
            .flat_map(|d| [false, true].map(|turned| (d, turned)))
        {
            let at = format!("{:?} {d:e} {turned}", to(Point3::new(0.0, 0.0, 0.0)));
            let face = Surface::Nurbs(Arc::new(creased_plane_at([60.0, 60.0], [30.0, 300.0], to)));
            let (line, corner) = edge_over_the_crease(d, turned, to);
            let knots = KnotVector::new(1, vec![0.0, 0.0, corner, 48.0, 48.0]).unwrap();
            let points = [0.0, corner, 48.0].map(|t| {
                let p = line.point(t);
                [p.x, p.y, p.z]
            });
            let edge = Curve::Nurbs(Arc::new(
                NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
            ));
            let fit = spline_pcurve(
                &edge,
                &face,
                span(0.0, 48.0),
                PcurveAim::within(5e-6),
                res(1e-9),
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap_or_else(|e| panic!("{at}: {e:?}"));
            assert!(fit.bound <= 5e-6, "{at}: {}", fit.bound);
            for s in &fit.spans {
                let p = |f: f64| {
                    fit.curve()
                        .point(s.span.min() + f * (s.span.max() - s.span.min()))
                };
                let (a, m, b) = (p(0.0), p(0.5), p(1.0));
                let (whole, half) = (b - a, m - a);
                let off = (whole.x * half.y - whole.y * half.x).abs();
                assert!(off <= 1e-3 * whole.dot(whole), "{at}: {off:e}");
            }
            let cut = |s: &SpanBound| (s.span.max() - corner).abs() < 1e-9;
            assert!(
                d < 5e-6 || fit.spans.iter().any(cut),
                "{at}: {:?}",
                fit.spans
            );
        }
    }
}

/// The turn at a crease by an edge's end is read inside the edge (PF9122), however near the end is,
/// and only there: none is read where no end stands apart from the crease. Read near the least
/// distance, off the axes and far from the origin, a turn is told from a crease the uv runs
/// straight on over.
#[test]
fn a_turn_by_an_edges_end_is_read_inside_the_edge() {
    let (over, within, stop) = (span(0.0, 48.0), 5e-6, Stop::new());
    let places: [fn(Point3) -> Point3; 2] = [|p| p, tilted];
    for to in places {
        for (x, y, turns) in [
            ([60.0, 60.0], [30.0, 300.0], true),
            ([60.0, 120.0], [30.0, 300.0], true),
            ([60.0, 60.0], [30.0, 30.0], false),
        ] {
            let net = creased_plane_at(x, y, to);
            let face = Surface::Nurbs(Arc::new(net.clone()));
            for d in [1e-15, 1e-13, 1e-10, 1.2e-9, 1.3e-9, 2e-9, 1e-8, 1e-6, 1e-3] {
                for turned in [false, true] {
                    let at = format!(
                        "{:?} {x:?} {y:?} {d:e} {turned}",
                        to(Point3::new(0.0, 0.0, 0.0))
                    );
                    let (edge, t) = edge_over_the_crease(d, turned, to);
                    let mut budget = Budget::unlimited();
                    let source = InverseSource::new(
                        &edge,
                        &face,
                        &net,
                        (over, None),
                        (1e-9, 1e-9),
                        &mut budget,
                        &stop,
                    )
                    .unwrap();
                    // a stop far off on the other side of the crease, as another crease of the face
                    let far = if turned { 4.0 } else { 44.0 };
                    let mut stops = Stops::of([0.0, t, far, 48.0].into_iter());
                    let h = source.beside(&mut stops, t, f64::INFINITY, within).unwrap();
                    assert_eq!(h.is_some(), d > 1.25e-9, "{at}: {h:?}");
                    let Some(h) = h else { continue };
                    assert!(
                        0.0 <= t - h && t - h < t && t < t + h && t + h <= 48.0,
                        "{at}: {h:e}"
                    );
                    assert_eq!(source.turned(t, h).unwrap(), turns, "{at}: {h:e}");
                }
            }
        }
    }
}
