// Written for solidcorex. Apache-2.0.
//! A plane cuts a sphere in a small circle whatever its place against the sphere's seam
//! (TP-surface-c, research 81 §21; 83 §5): across the seam twice, starting on it, or nowhere
//! near it. In every case the pieces together are one turn of a circle of the closed-form
//! radius, on the sphere and on the plane; the pcurve is continuous (a crossing of the seam is
//! not a jump), lifts back to the curve, and its `u` (a period is 1) comes back to where it
//! started when the circle crosses the seam and returns, runs exactly one period when the
//! circle encloses the axis, and stays between the seam and the opposite meridian (`0 < u <
//! 1/2`) when the circle is wholly on one side. Closed forms only; no pin number is read.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

mod common;

use core::f64::consts::{PI, TAU};

use common::*;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{Surface, pcurve_of};

const R: f64 = 5.0;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-8)).unwrap()
}

/// The circle the plane with unit `normal` at `offset` from the sphere's centre cuts: its
/// pieces, with `(turn, lo, hi, net)` the parameter turn, the least and greatest `u` of its
/// pcurve and the net change of `u` along it (steps of one sign, checked).
fn circle_of(normal: [f64; 3], x: [f64; 3], offset: f64) -> (f64, f64, f64, f64) {
    let s = sphere(world(), R, Sense::Forward, TURN, [-PI / 2.0, PI / 2.0]);
    let n = v(normal[0], normal[1], normal[2]);
    let pl = plane_side(
        frame(p(0.0, 0.0, 0.0) + n * offset, n, v(x[0], x[1], x[2])),
        [-50.0, 50.0],
        [-50.0, 50.0],
    );
    let Surface::Plane(plane) = &pl.surface else {
        unreachable!()
    };
    let got = analytic::section_by_plane(&s.surface, &s.extent, plane, &pl.extent, res());
    let Some(Intersection::Pieces { curves, points }) = got.as_solved() else {
        panic!("not pieces: {got:?}")
    };
    assert!(points.is_empty(), "{points:?}");
    let radius = (R * R - offset * offset).sqrt();
    let mut turn = 0.0;
    let mut net = 0.0;
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for piece in curves {
        turn += piece.span.length();
        let pc = pcurve_of(&piece.curve, &s.surface, piece.span, res()).unwrap();
        let mut last = pc.point(piece.span.min());
        let first = last.x;
        for i in 0..=400 {
            let t = piece.span.min() + piece.span.length() * f64::from(i) / 400.0;
            let q = piece.curve.point(t);
            assert!(
                ((q - p(0.0, 0.0, 0.0)).length() - R).abs() < 1e-9,
                "on the sphere"
            );
            assert!(
                ((q - p(0.0, 0.0, 0.0)).dot(n) - offset).abs() < 1e-9,
                "on the plane"
            );
            let centre = p(0.0, 0.0, 0.0) + n * offset;
            assert!(
                ((q - centre).length() - radius).abs() < 1e-9,
                "radius {radius}"
            );
            let uv = pc.point(t);
            assert!(
                (uv.x - last.x).abs() < 0.2,
                "no jump of u at {t}: {last:?} {uv:?}"
            );
            assert!((s.surface.point(uv) - q).length() < 1e-8, "lifts at {t}");
            lo = lo.min(uv.x);
            hi = hi.max(uv.x);
            last = uv;
        }
        net += last.x - first;
    }
    (turn, lo, hi, net)
}

/// The plane `x = 1` cuts the sphere in a circle that crosses the seam (the half plane
/// `y = 0, x > 0`) twice, at `z = +-sqrt(R^2 - 1)`, and does not enclose the axis: `u` goes
/// either side of 0 and comes back, with no net turn.
#[test]
fn a_small_circle_across_the_seam_twice_is_one_turn_and_u_comes_back() {
    let (turn, lo, hi, net) = circle_of([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0);
    assert!((turn - TAU).abs() < 1e-9, "{turn}");
    assert!(lo < -0.1 && hi > 0.1, "u crosses 0 both ways: {lo} to {hi}");
    assert!(net.abs() < 1e-9, "net {net}");
}

/// The plane `z = 2` cuts the sphere in a circle about the axis that starts on the seam (at
/// `x = sqrt(21)`): it is one turn, given once, and `u` changes by exactly one period.
#[test]
fn a_small_circle_starting_on_the_seam_is_one_turn_given_once() {
    let (turn, _, _, net) = circle_of([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 2.0);
    assert!((turn - TAU).abs() < 1e-9, "{turn}");
    assert!((net.abs() - 1.0).abs() < 1e-9, "net {net}");
}

/// The plane `y = 1` cuts the sphere in a circle on the side away from the seam: one turn, and
/// the whole circle lies between the seam and the opposite meridian, `0 < u < 1/2`.
#[test]
fn a_small_circle_away_from_the_seam_is_one_turn_between_the_meridians() {
    let (turn, lo, hi, net) = circle_of([0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 1.0);
    assert!((turn - TAU).abs() < 1e-9, "{turn}");
    assert!(lo > 0.0 && hi < 0.5, "u stays in (0, 1/2): {lo} to {hi}");
    assert!(net.abs() < 1e-9, "net {net}");
}

/// PF7694: a cap is one touch only where it is proved thinner than the document's zone. At the zone,
/// and where its enclosed depth straddles it, the plane cuts the ball in a circle; a gap within the
/// tolerance and a true touch are one point. Moving the pair changes nothing.
#[test]
fn a_cap_is_a_touch_only_where_it_is_proved_thinner_than_the_zone() {
    use scx_num::vector3d::Vec3;
    use scx_ssi::analytic::{BallAtPlane, ball_at_plane};
    use scx_surface::{Plane, Sphere};
    let zone = 1e-5;
    for far in [0.0_f64, 1e5, -1e7] {
        // the tolerance a body out there is read at
        let tol = zone + 1e-15 * (10.0 + far.abs());
        // the depth as the stored numbers hold it, beside how the pair is read
        let told = |deep: f64, z: Vec3| {
            let o = p(far, far, far);
            let at = p(far, far, far - (R - deep));
            let ball = Sphere::new(
                frame(o, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
                Length::from_mm(R),
                Sense::Forward,
            );
            let plane = Plane::new(frame(at, z, v(1.0, 0.0, 0.0)));
            (
                R - (o.z - at.z),
                ball_at_plane(&ball.unwrap(), &plane, tol, zone),
            )
        };
        for z in [v(0.0, 0.0, 1.0), v(0.0, 0.0, -1.0)] {
            for deep in [1e-9, 9e-6, zone - 1e-7, zone - 5e-9] {
                let (stored, told) = told(deep, z);
                let BallAtPlane::Touch { depth } = told else {
                    panic!("{far:e} {deep:e}: {told:?}");
                };
                assert!(depth.lo <= stored && stored <= depth.hi && depth.hi < zone);
            }
            for deep in [zone + 5e-9, 1.1e-5, 1.0, R] {
                let BallAtPlane::Crosses { along, radius } = told(deep, z).1 else {
                    panic!("{far:e} {deep:e}");
                };
                // the circle is the stored depth's own, not a rounded one's
                let deep = told(deep, z).0;
                let half = (deep * (2.0 * R - deep)).sqrt();
                assert!(
                    (radius.mid() - half).abs() <= 1e-12 * half,
                    "{far:e} {deep:e}"
                );
                assert!((along.mid().abs() - (R - deep)).abs() <= 1e-14);
            }
            for deep in [0.0, -9e-6] {
                assert!(
                    matches!(told(deep, z).1, BallAtPlane::Touch { .. }),
                    "{far:e} {deep:e}"
                );
            }
            assert_eq!(told(-1.1e-5, z).1, BallAtPlane::Apart, "{far:e}");
        }
    }
    // stored 3.8e-16 under the zone: the enclosure straddles it
    let ball = Sphere::new(
        frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        Length::from_mm(R),
        Sense::Forward,
    );
    let plane = Plane::new(frame(
        p(0.0, 0.0, R - zone),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
    ));
    assert!(matches!(
        ball_at_plane(&ball.unwrap(), &plane, zone, zone),
        BallAtPlane::Crosses { .. }
    ));
}

/// PF7694: one plane, `x + y + z = Y`, whose stored origin is moved along it as far as 2^40: the ball's
/// section is the same circle, gap or cap wherever the origin is.
#[test]
fn a_balls_section_does_not_depend_on_where_in_the_plane_its_origin_is() {
    use scx_curve::Curve;
    use scx_num::extent2d::Extent2d;
    use scx_ssi::analytic::section_by_plane;
    use scx_surface::{Closed, Plane};
    let mut off = Vec::new();
    for (h, r, y) in [
        (1.0, 5.0, 8.660_236_700_015_803),
        (8_589_934_592.0, 5.0, 8.660_236_700_015_803),
        (17_179_869_184.0, 5.0, 8.660_236_700_015_803),
        (1_099_511_627_776.0, 5.0, 8.660_236_700_015_803),
        (1_099_511_627_776.0, 5.000_03, 8.660_340_640_384_764),
        (1_099_511_627_776.0, 4.999_97, 8.660_167_435_304_007),
    ] {
        let ball = sphere(world(), r, Sense::Forward, TURN, [-PI / 2.0, PI / 2.0]);
        let (o, z) = (p(h, y, -h), v(1.0, 1.0, 1.0));
        let plane = Plane::new(frame(o, z, v(1.0, 0.0, -1.0)));
        let u = -core::f64::consts::SQRT_2 * h;
        let pe = Extent2d::from_bounds(u - 50.0, -50.0, u + 50.0, 50.0).unwrap();
        let tol = Resolution::new(Length::from_mm(1e-5)).unwrap();
        let met = section_by_plane(&ball.surface, &ball.extent, &plane, &pe, tol);
        let deep = r - y / 3_f64.sqrt();
        let right = match &met {
            Closed::Solved(Intersection::Empty) => deep < 0.0,
            Closed::Solved(Intersection::Pieces { curves, points, .. }) => {
                let half = (deep * (2.0 * r - deep)).sqrt();
                points.is_empty()
                    && !curves.is_empty()
                    && curves.iter().all(|c| match &c.curve {
                        Curve::Circle(c) => (c.radius().mm() - half).abs() <= 1e-9,
                        _ => false,
                    })
            }
            _ => false,
        };
        if !right {
            off.push(format!("{h:e} {r} {y}, {deep:e} deep: {met:?}"));
        }
    }
    assert!(off.is_empty(), "{}", off.join("\n"));
}
