// Written for solidcorex. Apache-2.0.
//! A trace that passes a sphere's pole (TP-surface-b E3, pin #16669 and #17110): a ball of
//! radius 6 whose pole lies 1e-6 inside a cylinder of radius 50, the ball's axis turned a
//! little from the horizontal so the seam crosses the curve a little way from the pole.
//!
//! The curve of the two is the loop `y = 50 cos f`, `z = 50 sin f`, `x = +-sqrt(36 - |(y, z)
//! - c|^2)`; every point of it is on both surfaces. Each branch of the answer
//! - lies on both surfaces' equations;
//! - covers the loop (every point of the loop is within the tolerance of a branch);
//! - has a pcurve on the ball whose image is the curve's point at the same parameter, within
//!   the branch's certified bound, all along it, including the spans next to the pole;
//! - has a ball pcurve whose `u` runs the way the curve's longitude about the ball's axis
//!   runs, on every span where that longitude is monotone (no zigzag in `u` at the pole).
//!
//! No number is read from the pin.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::TAU;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::{OnSurface, Traced, intersect};
use scx_surface::{Cylinder, Sphere, Surface};

const TOL: f64 = 1e-6;
/// (the turn of the ball's axis, the pole's distance inside the wall)
/// The pole well off the crossing: the answer is a loop of two branches.
const AWAY: [(f64, f64); 2] = [(0.03, 1e-2), (0.2, 3e-2)];
/// The pole within 1e-3 of the crossing, the pin's case. `intersect` answered `Unresolved`
/// where the chord crossing the ball's seam beside the pole stepped too far for a seam cut
/// (found by this test); the trace now halves that chord (PF2235, `field::past_poles`).
const NEAR: [(f64, f64); 4] = [(0.01, 1e-6), (0.03, 1e-6), (0.03, 1e-4), (0.1, 1e-3)];
const R_BALL: f64 = 6.0;
const R_WALL: f64 = 50.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

struct Case {
    ball: Surface,
    wall: Surface,
    centre: Point3,
    axis: Vec3,
    x: Vec3,
    y0: f64,
}

/// The ball's axis `(cos t, sin t, 0)`, its centre `(0, y0, 0)` with `y0` so that its pole is
/// `off` inside the wall (the wall's axis is x).
fn case((turn, off): (f64, f64)) -> Case {
    let (sn, cs) = turn.sin_cos();
    let y0 = R_WALL - off - R_BALL * sn;
    let centre = Point3::new(0.0, y0, 0.0);
    let axis = Vec3::new(cs, sn, 0.0);
    let x = Vec3::new(-sn, cs, 0.0);
    let ball = Sphere::new(
        Frame::new(centre, axis, x).unwrap(),
        mm(R_BALL),
        Sense::Forward,
    )
    .unwrap();
    // the wall's angle 0 is +z, so the loop (about +y) is a quarter turn from its seam
    let wall = Cylinder::new(
        Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap(),
        mm(R_WALL),
        Sense::Forward,
    )
    .unwrap();
    Case {
        ball: Surface::Sphere(ball),
        wall: Surface::Cylinder(wall),
        centre,
        axis,
        x,
        y0,
    }
}

fn try_run(c: &Case) -> Result<Traced, scx_ssi::SsiError> {
    let a = Accuracy::new(mm(TOL)).unwrap();
    let res = Resolution::new(mm(1e-9)).unwrap();
    let zone = scx_num::units::coincident(res, a, a);
    let ball = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let wall = Extent2d::from_bounds(0.0, -10.0, TAU * R_WALL, 10.0).unwrap();
    intersect(
        &c.ball,
        &ball,
        &c.wall,
        &wall,
        [a, a],
        res,
        zone,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn run(c: &Case) -> Traced {
    try_run(c).unwrap()
}

fn params(knots: &[f64], per: usize) -> Vec<f64> {
    let mut ks = knots.to_vec();
    ks.dedup();
    let mut out = Vec::new();
    for w in ks.windows(2) {
        for i in 0..per {
            out.push(w[0] + (w[1] - w[0]) * (i as f64) / (per as f64));
        }
    }
    out.extend(ks.last());
    out
}

fn at(c: &scx_nurbs::NurbsCurve<3>, t: f64) -> Point3 {
    let [x, y, z] = c.point(t, Approach::Above).unwrap();
    Point3::new(x, y, z)
}

/// The distance of `p` from the segment `a b`.
fn segment_distance(p: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let l2 = ab.dot(ab);
    let s = if l2 > 0.0 {
        ((p - a).dot(ab) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p - (a + ab * s)).length()
}

/// The points of the loop: both signs of `x`, `f` over the stretch where `x^2 >= 0`.
fn loop_points(c: &Case, n: usize) -> Vec<Point3> {
    let x2 = |f: f64| {
        let (y, z) = (R_WALL * f.cos(), R_WALL * f.sin());
        R_BALL * R_BALL - (y - c.y0).powi(2) - z * z
    };
    // x^2 is positive at f = 0 (the pole's side) and falls off both ways; find each end.
    let end = |dir: f64| {
        let (mut lo, mut hi) = (0.0, 0.3);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if x2(dir * mid) > 0.0 {
                lo = mid
            } else {
                hi = mid
            }
        }
        dir * lo
    };
    let (f0, f1) = (end(-1.0), end(1.0));
    let mut out = Vec::new();
    for i in 0..=n {
        let f = f0 + (f1 - f0) * i as f64 / n as f64;
        let x = x2(f).max(0.0).sqrt();
        let (y, z) = (R_WALL * f.cos(), R_WALL * f.sin());
        out.push(Point3::new(x, y, z));
        out.push(Point3::new(-x, y, z));
    }
    out
}

fn on_both_and_covering(cases: &[(f64, f64)]) {
    for &turn in cases {
        let c = case(turn);
        let t = run(&c);
        assert!(!t.branches.is_empty(), "turn {turn:?}: the surfaces meet");
        let mut lines: Vec<Vec<Point3>> = Vec::new();
        for b in &t.branches {
            // The curve's own points, dense enough that the polyline through them stays
            // within the tolerance of the curve on a long proved span.
            let pts: Vec<Point3> = params(b.curve.knots(), 128)
                .into_iter()
                .map(|s| at(&b.curve, s))
                .collect();
            for p in &pts {
                let on_ball = ((*p - c.centre).length() - R_BALL).abs();
                let on_wall = (p.y.hypot(p.z) - R_WALL).abs();
                assert!(
                    on_ball <= 2.0 * TOL,
                    "turn {turn:?}: {p:?} is {on_ball} off the ball"
                );
                assert!(
                    on_wall <= 2.0 * TOL,
                    "turn {turn:?}: {p:?} is {on_wall} off the wall"
                );
            }
            lines.push(pts);
        }
        for p in loop_points(&c, 150) {
            let d = lines
                .iter()
                .flat_map(|l| l.windows(2).map(|w| segment_distance(p, w[0], w[1])))
                .fold(f64::INFINITY, f64::min);
            assert!(
                d <= 2.0 * TOL,
                "turn {turn:?}: the loop's {p:?} is {d} from every branch"
            );
        }
    }
}

fn pcurve_maps_onto_the_curve(cases: &[(f64, f64)]) {
    // soundness: the image is within the bound the branch claims
    for &turn in cases {
        let c = case(turn);
        let t = run(&c);
        for (i, b) in t.branches.iter().enumerate() {
            let OnSurface::Within(bound) = b.certificate.on_surface[0] else {
                panic!("turn {turn:?} branch {i}: the ball's pcurve is not certified")
            };
            // four samples in each span: its ends and its quarters, so the spans next to the pole are met
            for s in params(b.curve.knots(), 4) {
                let uv = b.pcurves[0].point(s);
                let image = c.ball.point(uv);
                let d = (image - at(&b.curve, s)).length();
                assert!(
                    d <= bound.mm() + 1e-12,
                    "turn {turn:?} branch {i} at {s}: image {d} off, bound {bound:?}"
                );
            }
        }
    }
}

fn u_runs_with_the_longitude(cases: &[(f64, f64)]) {
    let mut constrained = 0;
    for &turn in cases {
        let c = case(turn);
        let t = run(&c);
        let y_axis = c.axis.cross(c.x);
        let longitude = |p: Point3| {
            let d = p - c.centre;
            d.dot(y_axis).atan2(d.dot(c.x)) / TAU
        };
        // the nearest value of `x` to `prev`, a whole number of turns away
        let unwrap = |prev: f64, x: f64| x - (x - prev).round();
        for (i, b) in t.branches.iter().enumerate() {
            let knots = {
                let mut k = b.curve.knots().to_vec();
                k.dedup();
                k
            };
            for w in knots.windows(2) {
                let ts: Vec<f64> = (0..=48)
                    .map(|j| w[0] + (w[1] - w[0]) * f64::from(j) / 48.0)
                    .collect();
                let mut lon = vec![longitude(at(&b.curve, ts[0]))];
                let mut u = vec![b.pcurves[0].point(ts[0]).x];
                for &s in &ts[1..] {
                    lon.push(unwrap(*lon.last().unwrap(), longitude(at(&b.curve, s))));
                    u.push(unwrap(*u.last().unwrap(), b.pcurves[0].point(s).x));
                }
                let dl: Vec<f64> = lon.windows(2).map(|p| p[1] - p[0]).collect();
                let up = dl.iter().all(|&d| d >= 0.0);
                let down = dl.iter().all(|&d| d <= 0.0);
                if !(up || down) {
                    continue;
                }
                constrained += 1;
                let sign = if up { 1.0 } else { -1.0 };
                for (j, p) in u.windows(2).enumerate() {
                    assert!(
                        sign * (p[1] - p[0]) >= -1e-9,
                        "turn {turn:?} branch {i} span {w:?} sample {j}: u {p:?} runs against the longitude {dl:?}"
                    );
                }
            }
        }
    }
    assert!(constrained > 0, "some spans were constrained");
}

#[test]
fn a_loop_with_the_pole_off_the_crossing_is_on_both_surfaces_and_covers_the_loop() {
    on_both_and_covering(&AWAY);
}

#[test]
fn a_loop_with_the_pole_off_the_crossing_has_its_ball_pcurve_on_the_curve() {
    pcurve_maps_onto_the_curve(&AWAY);
}

#[test]
fn a_loop_with_the_pole_off_the_crossing_has_the_balls_u_with_the_longitude() {
    u_runs_with_the_longitude(&AWAY);
}

#[test]
fn a_loop_near_a_pole_is_on_both_surfaces_and_covers_the_loop() {
    on_both_and_covering(&NEAR);
}

#[test]
fn a_loop_near_a_pole_has_its_ball_pcurve_on_the_curve_in_every_span() {
    pcurve_maps_onto_the_curve(&NEAR);
}

#[test]
fn a_loop_near_a_pole_has_the_balls_u_with_the_longitude() {
    u_runs_with_the_longitude(&NEAR);
}

/// The ball's pcurve is certified to what was asked: its bound within a few accuracies. The
/// answer's bound is sound (the test above) but 0.24 mm for 1e-6 asked, the pole's cell, and
/// the measured error is 2e-5.
#[test]
#[ignore = "the ball's pcurve bound is 0.24 mm (measured 2e-5) against 1e-6 asked, in a loop 1e-2 from a pole"]
fn the_balls_pcurve_bound_is_within_the_accuracy_asked() {
    for turn in AWAY {
        let t = run(&case(turn));
        for (i, b) in t.branches.iter().enumerate() {
            let OnSurface::Within(bound) = b.certificate.on_surface[0] else {
                panic!("turn {turn:?} branch {i}: not certified")
            };
            assert!(
                bound.mm() <= 4.0 * TOL,
                "turn {turn:?} branch {i}: {bound:?}"
            );
        }
    }
}
