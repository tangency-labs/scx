// Written for solidcorex. Apache-2.0.
//! Truth for the rulings near a plane: the wall `y = x^2 + gap + climb z`'s lowest ruling is
//! `gap + climb z` over `y = 0`, so the stretch within the tolerance ends at
//! `z = (tol - gap) / climb`; and a rod's lowest generator likewise.

#![allow(clippy::unwrap_used)]

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Cone, Cylinder, Extrusion, Plane, Procedural, Surface};

use crate::analytic::{NearRuling, near_rulings};

const TOL: f64 = 1e-5;

/// The plane `y = 0`.
fn floor() -> Plane {
    Plane::new(Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap())
}

/// The wall `y = x^2 + gap + climb z`, `|x| <= 1`, `z` in `[0, 1000]`: the extrusion and its net.
fn bowl(gap: f64, climb: f64) -> [(Surface, Extent2d); 2] {
    let points = vec![
        [-1.0, 1.0 + gap, 0.0],
        [0.0, gap - 1.0, 0.0],
        [1.0, 1.0 + gap, 0.0],
    ];
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    let (u, v) = (
        Extent1d::new(0.0, 1.0).unwrap(),
        Extent1d::new(0.0, 1000.0).unwrap(),
    );
    let e = Extrusion::new(&c, u, Vec3::new(0.0, climb, 1.0), v).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(e).unwrap()));
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1000.0).unwrap();
    let net = Surface::Nurbs(Arc::new(s.to_nurbs(&over).unwrap()));
    [(s, over), (net, over)]
}

/// The rod of radius `r` whose lowest generator is `gap + climb z` over the floor, `z` in
/// `[0, 1000]`.
fn rod(r: f64, gap: f64, climb: f64) -> (Surface, Extent2d) {
    let axis = Vec3::new(0.0, climb, 1.0);
    let f = Frame::new(
        Point3::new(0.0, gap + r * axis.length(), 0.0),
        axis,
        Vec3::X,
    )
    .unwrap();
    let k = Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    let over = Extent2d::from_bounds(0.0, 0.0, TAU * r, 1000.0 * axis.length()).unwrap();
    (Surface::Cylinder(k), over)
}

/// The one stretch of `s`, its `z` from `z0` to `z1`, its lowest ruling at `x = 0`.
fn one(s: &Surface, over: &Extent2d, [z0, z1]: [f64; 2], what: &str) -> NearRuling {
    let got = near_rulings(s, over, &floor(), TOL);
    assert_eq!(got.len(), 1, "{what}: {got:?}");
    let r = got[0];
    let ends = r.along.map(|v| s.point(r.uv(r.across[1], v)));
    let z = [ends[0].z.min(ends[1].z), ends[0].z.max(ends[1].z)];
    assert!(
        (z[0] - z0).abs() < 1e-3 && (z[1] - z1).abs() < 1e-3,
        "{what}: {z:?}"
    );
    assert!(ends.iter().all(|p| p.x.abs() < 1e-6), "{what}: {ends:?}");
    r
}

/// PF7300: the stretch of a leaning wall within the tolerance ends where its lowest ruling is the
/// tolerance off, and the wall reaches `sqrt(tol - gap)` to either side of it.
#[test]
fn a_leaning_wall_is_near_a_plane_over_a_part_of_its_length() {
    for (gap, climb, want) in [
        (0.0, 3e-8, [0.0, 1000.0 / 3.0]),
        (5e-6, 3e-8, [0.0, 500.0 / 3.0]),
        (9e-6, 1e-8, [0.0, 100.0]),
        (3e-5, -3e-8, [2000.0 / 3.0, 1000.0]),
        // from 5e-6 inside the plane to 1e-5 outside it
        (-5e-6, 3e-8, [0.0, 500.0]),
    ] {
        for (s, over) in bowl(gap, climb) {
            let r = one(&s, &over, want, &format!("bowl {gap} {climb}"));
            let least = if climb < 0.0 { 0.0 } else { gap.max(0.0) };
            let width = (TOL - least).sqrt();
            assert!((r.width - width).abs() < 1e-6, "{gap} {climb}: {}", r.width);
            // the rulings to either side are within the tolerance and apart from the lowest
            for across in [r.across[0], r.across[2]] {
                let x = s.point(r.uv(across, r.along[0])).x.abs();
                assert!(x > 0.1 * width && x < 0.9 * width, "{gap} {climb}: {x}");
            }
        }
        let (s, over) = rod(2.0, gap, climb);
        let r = one(&s, &over, want, &format!("rod {gap} {climb}"));
        assert!(
            r.width > 1e-3 && r.width < 1.5e-2,
            "{gap} {climb}: {}",
            r.width
        );
    }
}

/// None for a wall clear of the plane, one near it only over a spot (a lean of 1e-2: 1 um of
/// length), a rod whose extent leaves its lowest generator out, or a plane square to the rulings.
#[test]
fn a_wall_clear_of_the_plane_or_near_it_at_a_spot_has_no_stretch() {
    for (gap, climb) in [(1.1e-5, 3e-8), (1e-3, 0.0), (0.0, 1e-2)] {
        for (s, over) in bowl(gap, climb).into_iter().chain([rod(2.0, gap, climb)]) {
            let got = near_rulings(&s, &over, &floor(), TOL);
            assert!(got.is_empty(), "{gap} {climb}: {got:?}");
        }
    }
    let (s, whole) = rod(2.0, 0.0, 3e-8);
    let low = one(&s, &whole, [0.0, 1000.0 / 3.0], "whole").across[1];
    let turn = 2.0 * PI;
    let far = low + if low > turn { -turn } else { turn };
    let half = Extent2d::from_bounds(far - 1.0, 0.0, far + 1.0, 1000.0).unwrap();
    assert!(near_rulings(&s, &half, &floor(), TOL).is_empty());
    let end = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
    assert!(near_rulings(&s, &whole, &end, TOL).is_empty());
}

/// None for a cone standing on the plane, read on its net: its rulings are no translates of one
/// another, so the net is no extrusion, though it is of degree one along them (a loft between two
/// circles; the survey of PF7300 found contacts said at such rims).
#[test]
fn a_cones_net_is_no_sweep() {
    let f = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    let k = Cone::new(f, Length::from_mm(25.0), 0.98, Sense::Forward).unwrap();
    let s = Surface::Cone(k);
    let turn = s.domain().u.period().unwrap();
    let over = Extent2d::from_bounds(0.0, 0.0, turn, 10.0).unwrap();
    let net = Surface::Nurbs(Arc::new(s.to_nurbs(&over).unwrap()));
    assert!(near_rulings(&net, &over, &floor(), TOL).is_empty());
}

/// None for an oblique wall standing on the plane by its rim, a whole circle: it is within the
/// tolerance of the plane 2e-5 up from the rim and all 40 across.
#[test]
fn a_slanted_wall_standing_on_its_rim_has_no_stretch() {
    let f = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    let c = Circle::new(f, Length::from_mm(20.0), Sense::Forward).unwrap();
    let c = Curve::Circle(c);
    let u = Extent1d::new(0.0, TAU).unwrap();
    let v = Extent1d::new(0.0, 1.0).unwrap();
    let e = Extrusion::new(&c, u, Vec3::new(40.0, 32.0, 0.0), v).unwrap();
    let u = e.range();
    let s = Surface::Procedural(Arc::new(Procedural::new(e).unwrap()));
    let over = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()).unwrap();
    let net = Surface::Nurbs(Arc::new(s.to_nurbs(&over).unwrap()));
    for s in [s, net] {
        let got = near_rulings(&s, &over, &floor(), TOL);
        assert!(got.is_empty(), "{got:?}");
    }
}
