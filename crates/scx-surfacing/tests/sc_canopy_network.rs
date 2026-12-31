// Written for solidcorex. Apache-2.0.
//! SolidCraft's canopy network (engine `a_canopy_split_by_a_closed_3d_spline_computes_each_polar_box_once`,
//! row PF5278) on `scx_surfacing::bridge::boundary_surface`: five u-curves and four v-curves,
//! 3D sketch splines through points of the surface
//! `(550 s (1 - 0.05 t), 1780 t, 1200 - 70 s^2 - 20 t - 390 t^5)`, the u-curves at
//! `t_i = 1 - (1 - i/4)^1.6` through `s_j = -1 + 2j/3`, the v-curves at `s_j` through `t_i`.
//! SolidCraft passes a drawn 3D spline as the samples of its centripetal Catmull-Rom spline
//! (24 a span between fit points, [`catmull_rom`]), which the boundary surface follows by a cubic
//! through them: a curve of about 90 spans whose third derivative jumps at each, which the
//! refit only follows within the zone where its mesh is split finer near the fit points (the
//! pin's `fit_direction`; equal spans refused it past 64 points a span).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::EndOrder;
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surfacing::bridge::{BoundaryCurve, CurveSource, boundary_surface};

/// The canopy's surface at `(s, t)`.
fn canopy(s: f64, t: f64) -> Point3 {
    Point3::new(
        550.0 * s * (1.0 - 0.05 * t),
        1780.0 * t,
        1200.0 - 70.0 * s * s - 20.0 * t - 390.0 * t.powi(5),
    )
}

/// `a wa + b wb`.
fn mix(a: Point3, b: Point3, wa: f64, wb: f64) -> Point3 {
    Point3::new(
        a.x * wa + b.x * wb,
        a.y * wa + b.y * wb,
        a.z * wa + b.z * wb,
    )
}

/// The samples of the centripetal Catmull-Rom spline through `fit` as SolidCraft takes them
/// (its `catmull_rom::samples`): the first point, then 24 a span, each span's end its fit
/// point; past an open end the phantom point is the end reflected through its neighbour.
fn catmull_rom(fit: &[Point3]) -> Vec<Point3> {
    let n = fit.len();
    let at = |i: isize| -> Point3 {
        match usize::try_from(i) {
            Ok(i) if i < n => fit[i],
            Ok(_) => mix(fit[n - 1], fit[n - 2], 2.0, -1.0),
            Err(_) => mix(fit[0], fit[1], 2.0, -1.0),
        }
    };
    let tj = |a: Point3, b: Point3| a.distance(b).sqrt().max(1e-9);
    let mut out = vec![fit[0]];
    for k in 0..n as isize - 1 {
        let (p0, p1, p2, p3) = (at(k - 1), at(k), at(k + 1), at(k + 2));
        let t1 = tj(p0, p1);
        let t2 = t1 + tj(p1, p2);
        let t3 = t2 + tj(p2, p3);
        for s in 1..=24 {
            let t = t1 + (t2 - t1) * f64::from(s) / 24.0;
            let a1 = mix(p0, p1, (t1 - t) / t1, t / t1);
            let a2 = mix(p1, p2, (t2 - t) / (t2 - t1), (t - t1) / (t2 - t1));
            let a3 = mix(p2, p3, (t3 - t) / (t3 - t2), (t - t2) / (t3 - t2));
            let b1 = mix(a1, a2, (t2 - t) / t2, t / t2);
            let b2 = mix(a2, a3, (t3 - t) / (t3 - t1), (t - t1) / (t3 - t1));
            out.push(mix(b1, b2, (t2 - t) / (t2 - t1), (t - t1) / (t2 - t1)));
        }
    }
    out
}

fn g0(points: Vec<Point3>) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Points(points),
        order: EndOrder::G0,
        strength: None,
    }
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The network's curves, each through its fit points as `follow` passes them.
fn network(follow: impl Fn(Vec<Point3>) -> Vec<Point3>) -> [Vec<BoundaryCurve>; 2] {
    let ts: Vec<f64> = (0..5)
        .map(|i| 1.0 - (1.0 - f64::from(i) / 4.0).powf(1.6))
        .collect();
    let ss: Vec<f64> = (0..4).map(|j| -1.0 + 2.0 * f64::from(j) / 3.0).collect();
    let us = ts
        .iter()
        .map(|&t| g0(follow(ss.iter().map(|&s| canopy(s, t)).collect())))
        .collect();
    let vs = ss
        .iter()
        .map(|&s| g0(follow(ts.iter().map(|&t| canopy(s, t)).collect())))
        .collect();
    [us, vs]
}

/// The network SolidCraft passes builds one face with every curve proved within the zone
/// (`basis` `None`), its corners the four corner fit points, and its area the pin's:
/// 2 042 237.620 mm², the sum of the two faces SolidCraft's test splits it into, 234 388.724
/// and 1 807 848.896, measured on solidcore at 1e-2 each. The same fit points followed by one
/// cubic each (no samples) still build.
#[test]
fn a_canopy_network_of_sampled_3d_splines_builds_within_the_zone() {
    let zone = Document::default().resolution().zone().mm();
    let [us, vs] = network(|p| catmull_rom(&p));
    let made = boundary_surface(&us, &vs, &mut PlainCx::new().cx(&Document::default())).unwrap();
    assert_eq!(made.faces.basis, None, "every curve proved on the face");
    let a = area_of(&made.body);
    assert!((a - 2_042_237.620).abs() < 2e-2, "{a}");
    let face = made.body.face(made.faces.face).unwrap();
    let Surface::Nurbs(s) = face.surface() else {
        panic!("not a NURBS face")
    };
    let corners: Vec<Point3> = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]]
        .iter()
        .map(|&uv| Point3::from_array(s.point(uv, [Approach::Above; 2]).unwrap()))
        .collect();
    for p in [
        canopy(-1.0, 0.0),
        canopy(1.0, 0.0),
        canopy(-1.0, 1.0),
        canopy(1.0, 1.0),
    ] {
        let near = corners
            .iter()
            .map(|c| c.distance(p))
            .fold(f64::INFINITY, f64::min);
        assert!(near <= zone, "{p:?}: {near}");
    }

    let [us, vs] = network(|p| p);
    let made = boundary_surface(&us, &vs, &mut PlainCx::new().cx(&Document::default())).unwrap();
    assert_eq!(made.faces.basis, None);
}
