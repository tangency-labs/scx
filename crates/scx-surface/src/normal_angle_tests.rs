// Written for solidcorex. Apache-2.0.
//! [`Surface::normal_angle_over`] against closed forms: the pin's net cases (#23138 review:
//! a paraboloid, a rational half cylinder, an extruded parabola, a net's pole) and the
//! analytic kinds.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI};
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

use crate::{Cylinder, Plane, Sphere, Surface};

fn uv(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

fn at(s: &Surface, r: Extent2d, d: Vec3) -> Option<[f64; 2]> {
    s.normal_angle_over(r, d, &mut |_| false, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

/// `got` holds `exact` and is within `slack` of it at both ends.
fn holds(got: Option<[f64; 2]>, exact: [f64; 2], slack: f64) {
    let [lo, hi] = got.unwrap_or_else(|| panic!("no interval for {exact:?}"));
    assert!(
        (exact[0] - slack..=exact[0]).contains(&lo) && (exact[1]..=exact[1] + slack).contains(&hi),
        "{lo} {hi} against {exact:?}"
    );
}

/// `2^-e`, exactly.
fn two_to_minus(e: u64) -> f64 {
    f64::from_bits((1023 - e) << 52)
}

/// The surface of the homogeneous net `rows` (`[x w, y w, z w, w]`, `i` along `u`),
/// rational unless every weight is 1.
fn net(rows: &[Vec<[f64; 4]>], p: usize, q: usize, uk: &[f64], vk: &[f64]) -> Surface {
    let (nu, nv) = (rows.len(), rows[0].len());
    let all: Vec<[f64; 4]> = rows.iter().flatten().copied().collect();
    let u = KnotVector::new(p, uk.to_vec()).unwrap();
    let v = KnotVector::new(q, vk.to_vec()).unwrap();
    let weights: Vec<f64> = all.iter().map(|c| c[3]).collect();
    let n = if weights.iter().all(|&w| w == 1.0) {
        let pts = all.iter().map(|c| [c[0], c[1], c[2]]).collect();
        NurbsSurface::new(u, v, Net::new(nu, nv, pts).unwrap(), None)
    } else {
        let wp = all.iter().map(|c| [c[0], c[1], c[2]]).collect();
        NurbsSurface::from_homogeneous(
            u,
            v,
            Net::new(nu, nv, wp).unwrap(),
            Net::new(nu, nv, weights).unwrap(),
        )
    };
    Surface::Nurbs(Arc::new(n.unwrap()))
}

/// Every homogeneous coordinate of `rows` times `s`, the weights kept at 1 for a
/// polynomial net (its points scaled about the origin) and scaled with the rest for a
/// rational one (the same surface).
fn scaled(rows: &[Vec<[f64; 4]>], s: f64) -> Vec<Vec<[f64; 4]>> {
    rows.iter()
        .map(|row| {
            row.iter()
                .map(|c| {
                    let w = if c[3] == 1.0 { 1.0 } else { c[3] * s };
                    [c[0] * s, c[1] * s, c[2] * s, w]
                })
                .collect()
        })
        .collect()
}

/// The paraboloid `z = x^2 + y^2` over `[-a, a]^2`, an exact biquadratic Bezier net
/// (normal `S_u x S_v` along `(-2 x, -2 y, 1)`).
fn paraboloid(a: f64) -> Vec<Vec<[f64; 4]>> {
    let xs = [-a, 0.0, a];
    let zs = [a * a, -a * a, a * a];
    xs.iter()
        .zip(zs)
        .map(|(&x, zx)| {
            xs.iter()
                .zip(zs)
                .map(|(&y, zy)| [x, y, zx + zy, 1.0])
                .collect()
        })
        .collect()
}

/// The pin's paraboloid: from `+z` its normals turn `0` to `atan(2 a sqrt 2)` (at the
/// corners), from `-z` the same from `pi`, from `+x` a quarter turn less to more
/// `atan(2 a)`; each interval holds its closed form within `0.05`. Scaled to `2^-1000` (its
/// normals near `2^-2000` were it not rescaled) the intervals are the same.
#[test]
fn a_paraboloid_s_interval_holds_its_closed_form() {
    let a = 0.25;
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let s = net(&paraboloid(a), 2, 2, &knots, &knots);
    let tiny = net(
        &scaled(&paraboloid(a), two_to_minus(1000)),
        2,
        2,
        &knots,
        &knots,
    );
    let whole = uv(0.0, 0.0, 1.0, 1.0);
    let corner = fmath::atan(2.0 * a * 2.0_f64.sqrt());
    let side = fmath::atan(2.0 * a);
    for (d, exact) in [
        (Vec3::new(0.0, 0.0, 1.0), [0.0, corner]),
        (Vec3::new(0.0, 0.0, -1.0), [PI - corner, PI]),
        (
            Vec3::new(1.0, 0.0, 0.0),
            [FRAC_PI_2 - side, FRAC_PI_2 + side],
        ),
    ] {
        let got = at(&s, whole, d);
        holds(got, exact, 0.05);
        assert_eq!(at(&tiny, whole, d), got, "{d:?}");
    }
}

/// The half cylinder of radius 1 about z: two rational quadratic quarter arcs from `(1, 0)`
/// to `(-1, 0)`, extruded 1 along z (normal radial, outward).
fn half_cylinder() -> Vec<Vec<[f64; 4]>> {
    let row = |x: f64, y: f64, w: f64| vec![[x * w, y * w, 0.0, w], [x * w, y * w, w, w]];
    vec![
        row(1.0, 0.0, 1.0),
        row(1.0, 1.0, FRAC_1_SQRT_2),
        row(0.0, 1.0, 1.0),
        row(-1.0, 1.0, FRAC_1_SQRT_2),
        row(-1.0, 0.0, 1.0),
    ]
}

/// The pin's rational case: over `u` in `[0.25, 0.5]` (45 to 90 degrees) the half
/// cylinder's normals are `0` to 45 degrees from `+y`; over the whole half they are `0` to
/// `pi` from `+x`, exactly that. Its homogeneous net times `2^-600` (the same surface, its
/// weights tiny) gives the same intervals, times `1e-200` (rounded) intervals that still
/// hold the closed form.
#[test]
fn a_rational_cylinder_s_interval_holds_its_closed_form() {
    let uk = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    let vk = [0.0, 0.0, 1.0, 1.0];
    let eighth = uv(0.25, 0.0, 0.5, 1.0);
    let half = uv(0.0, 0.0, 1.0, 1.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let s = net(&half_cylinder(), 2, 1, &uk, &vk);
    let got = at(&s, eighth, y);
    let [lo, hi] = got.unwrap();
    assert!(
        lo == 0.0 && (FRAC_PI_4..=FRAC_PI_4 + 0.05).contains(&hi),
        "{got:?}"
    );
    assert_eq!(at(&s, half, x), Some([0.0, PI]));
    // the weights scaled too: `scaled` keeps a weight of 1, so scale every one here
    let homogeneous = |k: f64| -> Vec<Vec<[f64; 4]>> {
        half_cylinder()
            .iter()
            .map(|row| row.iter().map(|c| c.map(|t| t * k)).collect())
            .collect()
    };
    let exact_scale = net(&homogeneous(two_to_minus(600)), 2, 1, &uk, &vk);
    assert_eq!(at(&exact_scale, eighth, y), got);
    let rounded = net(&homogeneous(1e-200), 2, 1, &uk, &vk);
    let [lo, hi] = at(&rounded, eighth, y).unwrap();
    assert!(
        lo == 0.0 && (FRAC_PI_4..=FRAC_PI_4 + 0.05).contains(&hi),
        "{lo} {hi}"
    );
    assert_eq!(at(&rounded, half, x), Some([0.0, PI]));
}

/// The parabola `y = x^2` over `[-a, a]` extruded 1 along z, the profile along `u` or (swapped)
/// along `v`: from `+y` the normals of the one sense turn `0` to `atan(2 a)`, of the other
/// `pi - atan(2 a)` to `pi` (the pin's extrusion case, as a net).
#[test]
fn an_extruded_parabola_s_interval_holds_its_closed_form_swapped_or_not() {
    let a = 0.5;
    let profile = [[-a, a * a], [0.0, -a * a], [a, a * a]];
    let quad = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let line = [0.0, 0.0, 1.0, 1.0];
    let along_u: Vec<Vec<[f64; 4]>> = profile
        .iter()
        .map(|p| vec![[p[0], p[1], 0.0, 1.0], [p[0], p[1], 1.0, 1.0]])
        .collect();
    let along_v: Vec<Vec<[f64; 4]>> = [0.0, 1.0]
        .iter()
        .map(|&z| profile.iter().map(|p| [p[0], p[1], z, 1.0]).collect())
        .collect();
    let y = Vec3::new(0.0, 1.0, 0.0);
    let turn = fmath::atan(2.0 * a);
    let whole = uv(0.0, 0.0, 1.0, 1.0);
    // u along the profile: S_u x z points down the parabola's axis
    holds(
        at(&net(&along_u, 2, 1, &quad, &line), whole, y),
        [PI - turn, PI],
        0.05,
    );
    holds(
        at(&net(&along_v, 1, 2, &line, &quad), whole, y),
        [0.0, turn],
        0.05,
    );
}

/// A sphere's polar cap as a net has no cone at its pole (its normal vanishes there, the
/// pin's `None`); the sphere itself has one, the radial cone of the piece's box, so the cap
/// from `v = 0.9` to the pole is `0` to its edge's angle from `+z`.
#[test]
fn a_polar_cap_is_bounded_on_the_sphere_and_not_on_its_net() {
    let sphere = Sphere::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward).unwrap();
    let cap = uv(0.0, 0.9, 0.25, 1.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    // the latitude's arcs are rational, so the cap's edge is read from the surface
    let edge = fmath::acos(sphere.normal(Point2::new(0.0, 0.9)).as_vec().z);
    holds(at(&Surface::Sphere(sphere), cap, z), [0.0, edge], 0.05);
    let as_net = Surface::Nurbs(Arc::new(sphere.to_nurbs(&cap).unwrap()));
    assert_eq!(at(&as_net, cap, z), None);
}

/// The analytic kinds in closed form: a plane's one normal; a whole cylinder's normals
/// every way square to its axis (`[0, pi]` across it, a quarter turn along it), which the
/// pin's one cone refuses; a reversed sense through the negated direction.
#[test]
fn the_analytic_kinds_hold_their_closed_forms() {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let z = Vec3::new(0.0, 0.0, 2.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let [lo, hi] = at(&plane, uv(-1.0, -1.0, 1.0, 1.0), z).unwrap();
    assert!(lo == 0.0 && hi <= 1e-9, "{lo} {hi}");
    let [lo, hi] = at(&plane, uv(-1.0, -1.0, 1.0, 1.0), -z).unwrap();
    assert!(lo >= PI - 1e-9 && hi == PI, "{lo} {hi}");
    let tube_of = Cylinder::new(Frame::WORLD, Length::from_mm(40.0), Sense::Forward).unwrap();
    let tube = uv(0.0, 0.0, 2.0 * PI * 40.0, 2.0);
    let cyl = Surface::Cylinder(tube_of);
    assert_eq!(at(&cyl, tube, x), Some([0.0, PI]));
    // a piece stops splitting once its cone is within FINE_ANGLE
    holds(at(&cyl, tube, z), [FRAC_PI_2, FRAC_PI_2], 0.03);
    // a strip of the tube about +x; its arcs are rational, so the edge is read from the
    // surface (about asin(10 / 40) from +x)
    let end = 40.0 * fmath::asin(0.25);
    let strip = uv(-end, 0.0, end, 2.0);
    let turn = fmath::acos(tube_of.normal(Point2::new(end, 1.0)).as_vec().x);
    holds(at(&cyl, strip, x), [0.0, turn], 0.03);
    holds(at(&cyl, strip, -x), [PI - turn, PI], 0.03);
}

/// A cone's normal keeps its direction along `v` (its length grows with the radius): the
/// interval over a whole wall is its one angle, within the fine angle, where the box over a
/// tall piece once widened it by half a radian at every split.
#[test]
fn a_cone_wall_s_interval_is_its_one_angle() {
    for sense in [Sense::Forward, Sense::Reversed] {
        let of = crate::Cone::new(Frame::WORLD, Length::from_mm(10.0), 0.4, sense).unwrap();
        let cone = Surface::Cone(of);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let n = of.normal(Point2::new(0.3, 5.0)).unwrap().as_vec();
        let exact = fmath::acos(n.dot(z));
        holds(at(&cone, uv(0.0, 0.0, 1.0, 10.0), z), [exact, exact], 0.05);
    }
}

/// No interval for a direction of no length or not finite, or a box not finite; a budget
/// that runs out is an error.
#[test]
fn a_degenerate_ask_has_no_interval() {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let r = uv(0.0, 0.0, 1.0, 1.0);
    assert_eq!(at(&plane, r, Vec3::new(0.0, 0.0, 0.0)), None);
    assert_eq!(at(&plane, r, Vec3::new(f64::NAN, 0.0, 1.0)), None);
    // a subnormal direction is scaled up, not refused
    let tiny = Vec3::new(0.0, 0.0, f64::MIN_POSITIVE / 8.0);
    assert_eq!(at(&plane, r, tiny), at(&plane, r, Vec3::new(0.0, 0.0, 1.0)));
    let cyl = Surface::Cylinder(
        Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap(),
    );
    let out = cyl.normal_angle_over(
        uv(0.0, 0.0, 2.0 * PI, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        &mut |_| false,
        &mut Budget::new(2),
        &Stop::new(),
    );
    assert!(
        matches!(out, Err(crate::SurfaceError::Exhausted(_))),
        "{out:?}"
    );
}

/// A sphere's pole lines have one proved normal each, along its axis; a cone's apex (steep
/// or shallow, either sense) has none: its normals turn all round it.
#[test]
fn a_pole_line_has_a_proved_normal_on_a_sphere_and_none_at_a_cones_apex() {
    let line = |s: &Surface, k: usize| {
        let pole = s.pole_lines()[k].unwrap();
        let u = s.domain().u.working(scx_num::domain::Clamp::Sample);
        Extent2d::from_intervals(u, scx_num::extent1d::Extent1d::point(pole.v).unwrap())
    };
    for sense in [Sense::Forward, Sense::Reversed] {
        let sphere =
            Surface::Sphere(Sphere::new(Frame::WORLD, Length::from_mm(5.0), sense).unwrap());
        for k in 0..2 {
            let pole = sphere.pole_lines()[k].unwrap();
            let (axis, half) = sphere.normal_cone_over(line(&sphere, k)).unwrap();
            let want = pole.point.to_vec() * sense.sign();
            let off = fmath::atan2(axis.cross(want).length(), axis.dot(want));
            assert!(off <= half && half < 1e-9, "{off} {half}");
        }
        for angle in [0.2, FRAC_PI_4, 1.4] {
            let cone = Surface::Cone(
                crate::Cone::new(Frame::WORLD, Length::from_mm(2.0), angle, sense).unwrap(),
            );
            assert!(cone.pole_lines()[1].is_none());
            assert!(cone.normal_cone_over(line(&cone, 0)).is_none());
        }
    }
    let flat = Surface::Plane(Plane::new(Frame::WORLD));
    assert_eq!(flat.pole_lines(), [None, None]);
}

/// [`Surface::normal_proved_over`] (row PF2933): a ruled cusp `(t^2, t^3, z)`, `t` in
/// `[-1, 1.5]` over `u` in `[0, 1]` (the cusp at `u = 0.4`), has a proved normal over
/// `u <= 0.3` and none over a box holding the cusp, unless the pieces there are left out.
#[test]
fn a_normal_is_proved_off_a_cusp_and_not_over_it() {
    let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for [x, y] in [
        [1.0, -1.0],
        [-2.0 / 3.0, 1.5],
        [-0.25, -2.25],
        [2.25, 3.375],
    ] {
        for z in [0.0, 1.0] {
            pts.push([x, y, z]);
        }
    }
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::new(ku, kv, Net::new(4, 2, pts).unwrap(), None).unwrap(),
    ));
    let proved = |r: Extent2d, outside: &mut dyn FnMut(Extent2d) -> bool| {
        s.normal_proved_over(r, outside, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    };
    assert!(proved(uv(0.0, 0.0, 0.3, 1.0), &mut |_| false));
    assert!(!proved(uv(0.0, 0.0, 1.0, 1.0), &mut |_| false));
    assert!(proved(uv(0.0, 0.0, 1.0, 1.0), &mut |r| r.min().x >= 0.3));
}
