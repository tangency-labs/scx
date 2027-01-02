// Written for solidcorex. Apache-2.0.
//! PF5322: the work `march::through` may spend follows what its rules do with the points.
//! Thinning solves each kept point and its span's two thirds (three units a point, every
//! point may be kept), and what it leaves goes to the proof, which may also refine each kept
//! span to the certifier's `NODE_DEPTH` (`certify::refine_work`), however densely another
//! trace sampled the curve. At two units a traced point the share ran out where every point
//! was kept (here) and where a run of dense points kept few vertices whose spans all split
//! six times beside a graze (the viviani R10000 g=1e-4 check: 51,381 points, 1,302 kept,
//! out one unit short).

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Sphere, Surface};

use super::super::CurveBound;
use super::super::march::{Rule, through};
use super::mm;

/// The ball of radius 10 at the origin and the cylinder of radius 5 whose
/// axis is the `z` line through `(5.5, 0)`: the upper arc of their intersection, the
/// viviani-like curve `(5.5 + 5 cos t, 5 sin t, sqrt(44.75 - 55 cos t))` for `t` in
/// `[1, 5]`, at `n` points evenly spaced in `t`, each with its uv on both surfaces.
fn arc(n: usize) -> ([Surface; 2], Vec<([Point2; 2], Point3)>) {
    let ball = Surface::Sphere(
        Sphere::new(
            Frame::from_axes(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(-1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
            mm(10.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let rod = Surface::Cylinder(
        Cylinder::new(
            Frame::from_axes(
                Point3::new(5.5, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
            mm(5.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let pts = (0..n)
        .map(|i| {
            let t = 1.0 + 4.0 * i as f64 / (n - 1) as f64;
            let (s, c) = scx_num::fmath::sin_cos(t);
            let p = Point3::new(5.5 + 5.0 * c, 5.0 * s, (44.75 - 55.0 * c).sqrt());
            let uv = [&ball, &rod].map(|f| {
                f.invert(p, None, None, &mut budget, &stop)
                    .unwrap()
                    .foot()
                    .at
            });
            (uv, p)
        })
        .collect();
    ([ball, rod], pts)
}

/// The extents holding the points' uv on each side, with a little room.
fn extents(pts: &[([Point2; 2], Point3)]) -> [Extent2d; 2] {
    [0, 1].map(|k| {
        let (lo, hi) = pts.iter().fold(
            (
                Point2::new(f64::INFINITY, f64::INFINITY),
                Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
            ),
            |(lo, hi), (uv, _)| {
                let q = uv[k];
                (
                    Point2::new(lo.x.min(q.x), lo.y.min(q.y)),
                    Point2::new(hi.x.max(q.x), hi.y.max(q.y)),
                )
            },
        );
        let (du, dv) = (0.01 * (hi.x - lo.x), 0.01 * (hi.y - lo.y));
        Extent2d::from_bounds(lo.x - du, lo.y - dv, hi.x + du, hi.y + dv).unwrap()
    })
}

/// Points spaced so that each is kept (two of them pass the march's step at a coincidence
/// of `1.25e-6`, an eighth of the field path's `1e-5` bar): the thinning alone costs three
/// units a point, past the old share of two. The run is proved, within the certifier's
/// distance of the intersection, and its curve lies on the ball and on the cylinder.
#[test]
fn a_run_whose_every_point_is_kept_is_proved_within_its_share() {
    let tol = 1.25e-6;
    let n = 134;
    let ([ball, rod], pts) = arc(n);
    let [eb, er] = extents(&pts);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (b, _) = through(
        [&ball, &rod],
        [&eb, &er],
        &pts,
        false,
        tol,
        1e-8,
        Some(1e-5),
        Rule::CERTIFIED,
        &mut budget,
        &stop,
    )
    .unwrap();
    let b = b.expect("the run is proved within its share");
    // More than the old share of two units a point: every point was kept.
    assert!(budget.used() > 2 * n as u64 + 64, "used {}", budget.used());
    let CurveBound::ToIntersection(l) = b.certificate.curve else {
        panic!("a crossing: {:?}", b.certificate.curve);
    };
    assert!(l.mm() <= 4.0 * tol, "bound {l:?}");
    // On both surfaces: the ball's radius and the cylinder's distance from its axis.
    let (t0, t1) = (b.curve.knots()[0], *b.curve.knots().last().unwrap());
    for i in 0..=64 {
        let t = t0 + (t1 - t0) * f64::from(i) / 64.0;
        let [x, y, z] = b.curve.point(t, Approach::Above).unwrap();
        let on_ball = Vec3::new(x, y, z).length() - 10.0;
        let on_rod = scx_num::fmath::hypot(x - 5.5, y) - 5.0;
        assert!(
            on_ball.abs() <= l.mm() + 1e-12,
            "{i}: {on_ball:e} off the ball"
        );
        assert!(
            on_rod.abs() <= l.mm() + 1e-12,
            "{i}: {on_rod:e} off the rod"
        );
    }
}
