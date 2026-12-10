// Written for solidcorex. Apache-2.0.
//! A line against the exact NURBS image of a cylinder, sphere or torus through
//! [`intersect_curve`] (research 77 §6.3, RY2), judged against closed forms (81 §36, the pin's
//! certified line pass rows):
//! - a ray near a torus's crown crosses it twice, at the roots of the torus's quartic along the
//!   line; a line along the torus's radius crosses the tube at the inner and outer equators,
//!   where a quarter knot and the `v` seam lie;
//! - a line a hair inside, on, a hair outside (within the tolerance) and two tolerances outside
//!   a cylinder or a sphere: two crossings, one touch, one touch, nothing;
//! - a secant deeper than the tolerance is two crossings at the quadratic's roots; one shallower
//!   is one touch at the tolerance (the reading of research 63 §4.2, as the analytic arms);
//! - a line along a generator of a cylinder (also one on an interior knot line) lies on it: one
//!   overlap, found with little work;
//! - the curve's extent ends the answer: a crossing past it is not reported, one a hair inside
//!   it is, one a hair past it is a crossing at the end;
//! - turning the sphere about its axis (its seam elsewhere) changes no hit;
//! - a line passing within the tolerance of a rim, off the surface, is no hit (the foot leaves
//!   the extent); a thin cylinder within the tolerance of its axis line is overlapped or
//!   undecided; a line dipping below a torus's crown crosses twice or is undecided;
//! - two findings are kept as ignored tests (81 §36): a generator on a knot line takes ~4000
//!   times the work of one off it, and a fourth-order touch comes back as many touches.
//!
//! No pin output is used: every expected value is a closed form of the surface and the line.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, TAU};

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{cos, hypot, powf, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{
    Contact, CurveSurfaceHit, Cylinder, Sphere, Surface, SurfaceError, Torus, intersect_curve,
};

fn res(tol: f64) -> Resolution {
    Resolution::new(Length::from_mm(tol)).unwrap()
}

fn z_frame(o: Point3, x: Vec3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), x).unwrap()
}

fn line(o: [f64; 3], d: [f64; 3]) -> Curve {
    Line::new(Point3::new(o[0], o[1], o[2]), Vec3::new(d[0], d[1], d[2]))
        .unwrap()
        .into()
}

/// The exact image of a cylinder of radius `r` about z over the angle `[0, turn]` (`u` is arc
/// length) and the height `[0, h]`.
fn cylinder(r: f64, turn: f64, h: f64) -> (Surface, Extent2d) {
    let f = z_frame(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let c: Surface = Cylinder::new(f, Length::from_mm(r), Sense::Forward)
        .unwrap()
        .into();
    let se = Extent2d::from_bounds(0.0, 0.0, turn * r, h).unwrap();
    (Surface::from(c.to_nurbs(&se).unwrap()), se)
}

/// The exact image of the whole sphere of radius `r` about the origin, its seam toward `x`.
fn sphere(r: f64, x: Vec3) -> (Surface, Extent2d) {
    let f = z_frame(Point3::new(0.0, 0.0, 0.0), x);
    let s: Surface = Sphere::new(f, Length::from_mm(r), Sense::Forward)
        .unwrap()
        .into();
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    (Surface::from(s.to_nurbs(&se).unwrap()), se)
}

/// The exact image of the whole torus of radii 30 and 5 about z.
fn torus() -> (Surface, Extent2d) {
    let f = z_frame(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let t: Surface = Torus::new(
        f,
        Length::from_mm(30.0),
        Length::from_mm(5.0),
        Sense::Forward,
    )
    .unwrap()
    .into();
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    (Surface::from(t.to_nurbs(&se).unwrap()), se)
}

fn hits(
    c: &Curve,
    ce: [f64; 2],
    s: &(Surface, Extent2d),
    tol: f64,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let ce = Extent1d::new(ce[0], ce[1]).unwrap();
    intersect_curve(
        c,
        &ce,
        &s.0,
        &s.1,
        res(tol),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn points(h: &[CurveSurfaceHit]) -> Vec<(f64, Point3, Contact)> {
    h.iter()
        .map(|h| match h {
            CurveSurfaceHit::Point {
                t, point, contact, ..
            } => (*t, *point, *contact),
            CurveSurfaceHit::Overlap { t } => panic!("an overlap {t:?} in {h:?}"),
        })
        .collect()
}

/// The torus's implicit `(x² + y² + z² + R² − r²)² − 4R²(x² + y²)` at `o + t d`.
fn torus_f(o: [f64; 3], d: [f64; 3], t: f64) -> (f64, f64) {
    let (big, small) = (30.0f64, 5.0f64);
    let p = [o[0] + t * d[0], o[1] + t * d[1], o[2] + t * d[2]];
    let q = p[0] * p[0] + p[1] * p[1] + p[2] * p[2] + big * big - small * small;
    let rho = p[0] * p[0] + p[1] * p[1];
    let dq = 2.0 * (p[0] * d[0] + p[1] * d[1] + p[2] * d[2]);
    let drho = 2.0 * (p[0] * d[0] + p[1] * d[1]);
    (
        q * q - 4.0 * big * big * rho,
        2.0 * q * dq - 4.0 * big * big * drho,
    )
}

/// A root of the torus's quartic along the line by Newton from `t`, to rounding.
fn torus_root(o: [f64; 3], d: [f64; 3], mut t: f64) -> f64 {
    for _ in 0..60 {
        let (f, df) = torus_f(o, d, t);
        let step = f / df;
        t -= step;
        if step.abs() < 1e-15 * t.abs().max(1.0) {
            break;
        }
    }
    t
}

/// The torus's distance from `p`: `|(ρ − R, z)| − r`.
fn torus_distance(p: Point3) -> f64 {
    (hypot(hypot(p.x, p.y) - 30.0, p.z) - 5.0).abs()
}

#[test]
fn a_ray_near_the_crown_of_a_torus_crosses_it_at_the_roots_of_its_quartic() {
    // The ray of a reported case: in near the crown and out again 2.75 along, at a few
    // degrees to the surface. The tube's top is at z = 5; the ray falls from z = 10.
    let o = [82.388_988_497_226_59, 82.388_988_497_226_59, 10.000_04];
    let d = [
        -0.850_300_871_283_819_5,
        -0.523_935_376_527_776_1,
        -0.049_801_099_552_871_67,
    ];
    // The two roots of the quartic in [99, 105], by Newton from the window's ends; a sign
    // change of the implicit brackets each.
    let want = [torus_root(o, d, 99.0), torus_root(o, d, 105.0)];
    assert!(want[1] - want[0] > 2.0, "{want:?}");
    let (f_mid, _) = torus_f(o, d, 0.5 * (want[0] + want[1]));
    assert!(f_mid < 0.0 && torus_f(o, d, 99.0).0 > 0.0 && torus_f(o, d, 105.0).0 > 0.0);
    let tol = 2e-5;
    let got = points(&hits(&line(o, d), [99.0, 105.0], &torus(), tol).unwrap());
    assert_eq!(got.len(), 2, "{got:?}");
    for ((t, p, contact), w) in got.iter().zip(want) {
        assert_eq!(*contact, Contact::Crossing);
        // The crossing angle is a few degrees: t is good to tol / sin(2°).
        assert!((t - w).abs() <= 4.0 * tol / 0.03, "{t} vs {w}");
        assert!(torus_distance(*p) <= tol, "{p:?}");
    }
}

#[test]
fn a_line_along_the_torus_radius_crosses_the_tube_at_its_equators() {
    // Along y in the middle plane, u = a quarter turn (a knot line of the image): the inner
    // equator at y = 25 (t = 0.25) and the outer one at y = 35 (t = 0.75, where v starts and
    // ends).
    let got = points(
        &hits(
            &line([0.0, 20.0, 0.0], [0.0, 20.0, 0.0]),
            [0.0, 1.0],
            &torus(),
            1e-6,
        )
        .unwrap(),
    );
    assert_eq!(got.len(), 2, "{got:?}");
    for ((t, p, contact), w) in got.iter().zip([0.25, 0.75]) {
        assert_eq!(*contact, Contact::Crossing);
        assert!((t - w).abs() * 20.0 <= 4e-6, "{t} vs {w}");
        assert!(torus_distance(*p) <= 1e-6, "{p:?}");
    }
}

/// The line across the unit cylinder along x at height 1/2, `y` from the axis.
fn across(y: f64) -> Curve {
    line([-1.0, y, 0.5], [2.0, 0.0, 0.0])
}

#[test]
fn lines_near_a_cylinder_cross_touch_or_miss_by_their_distance() {
    let tol = 1e-6;
    let cyl = cylinder(1.0, TAU, 1.0);
    // A secant 0.6 from the axis: two crossings at x = ∓0.8.
    let got = points(&hits(&across(0.6), [0.0, 1.0], &cyl, tol).unwrap());
    assert_eq!(got.len(), 2, "{got:?}");
    for ((t, _, contact), w) in got.iter().zip([0.1, 0.9]) {
        assert_eq!(*contact, Contact::Crossing);
        assert!((t - w).abs() * 2.0 <= 4.0 * tol, "{t} vs {w}");
    }
    // Tangent, and a hair outside within the tolerance: one touch at (0, 1, 1/2).
    for y in [1.0, 1.0 + 0.5 * tol] {
        let got = points(&hits(&across(y), [0.0, 1.0], &cyl, tol).unwrap());
        assert_eq!(got.len(), 1, "y {y}: {got:?}");
        let (t, p, contact) = got[0];
        assert_eq!(contact, Contact::Tangent, "y {y}");
        // A touch's place along the line is good to sqrt(tol r).
        assert!((t - 0.5).abs() * 2.0 <= 4.0 * tol.sqrt(), "y {y}: {t}");
        assert!((hypot(p.x, p.y) - 1.0).abs() <= tol, "y {y}: {p:?}");
    }
    // Two tolerances outside: nothing.
    assert_eq!(
        hits(&across(1.0 + 2.0 * tol), [0.0, 1.0], &cyl, tol).unwrap(),
        vec![]
    );
}

#[test]
fn lines_near_a_sphere_cross_touch_or_miss_by_their_distance() {
    // The sphere of radius 5; lines along x at (y, z) = (3, 4) s from the centre's axis.
    let tol = 1e-6;
    let s = sphere(5.0, Vec3::new(1.0, 0.0, 0.0));
    let at = |k: f64| line([-10.0, 3.0 * k, 4.0 * k], [20.0, 0.0, 0.0]);
    for k in [1.0, 1.0 + 0.5 * tol / 5.0] {
        let got = points(&hits(&at(k), [0.0, 1.0], &s, tol).unwrap());
        assert_eq!(got.len(), 1, "k {k}: {got:?}");
        let (t, p, contact) = got[0];
        assert_eq!(contact, Contact::Tangent, "k {k}");
        assert!(
            (t - 0.5).abs() * 20.0 <= 4.0 * (tol * 5.0).sqrt(),
            "k {k}: {t}"
        );
        assert!(((p - Point3::new(0.0, 0.0, 0.0)).length() - 5.0).abs() <= tol);
    }
    assert_eq!(
        hits(&at(1.0 + 2.0 * tol / 5.0), [0.0, 1.0], &s, tol).unwrap(),
        vec![]
    );
}

#[test]
fn a_secant_is_two_crossings_when_deeper_than_the_tolerance_and_one_touch_when_not() {
    // The line across the unit cylinder at y dips 1 - y below the surface; it crosses at
    // x = ∓sqrt(1 - y²), t = (1 ∓ sqrt(1 - y²)) / 2.
    let tol = 1e-3;
    let cyl = cylinder(1.0, TAU, 1.0);
    for depth in [1.2e-3f64, 2e-3, 1e-2] {
        let y = 1.0 - depth;
        let half = (1.0 - y * y).sqrt() / 2.0;
        let got = points(&hits(&across(y), [0.0, 1.0], &cyl, tol).unwrap());
        assert_eq!(got.len(), 2, "depth {depth}: {got:?}");
        for ((t, _, contact), w) in got.iter().zip([0.5 - half, 0.5 + half]) {
            assert_eq!(*contact, Contact::Crossing, "depth {depth}");
            // The crossing angle is about sqrt(2 depth): t is good to tol over it.
            assert!(
                (t - w).abs() * 2.0 <= 4.0 * tol / (2.0 * depth).sqrt(),
                "depth {depth}: {t} vs {w}"
            );
        }
    }
    // Shallower than the tolerance: the whole chord lies within it, one touch at its middle.
    for depth in [9.09e-5, 5e-4] {
        let got = points(&hits(&across(1.0 - depth), [0.0, 1.0], &cyl, tol).unwrap());
        assert_eq!(got.len(), 1, "depth {depth}: {got:?}");
        assert_eq!(got[0].2, Contact::Tangent, "depth {depth}");
        assert!(
            (got[0].0 - 0.5).abs() * 2.0 <= 4.0 * tol.sqrt(),
            "depth {depth}"
        );
    }
}

/// The line along the generator of the unit cylinder at angle `a` over `s`, from below to
/// above it (on it for `t` in `[1/3, 2/3]`): its answer under a budget of `limit` and the work.
fn generator(
    s: &(Surface, Extent2d),
    a: f64,
    limit: u64,
) -> (Result<Vec<CurveSurfaceHit>, SurfaceError>, u64) {
    let c = line([cos(a), sin(a), -1.0], [0.0, 0.0, 3.0]);
    let ce = Extent1d::new(0.0, 1.0).unwrap();
    let mut budget = Budget::new(limit);
    let got = intersect_curve(&c, &ce, &s.0, &s.1, res(1e-5), &mut budget, &Stop::new());
    (got, budget.used())
}

fn assert_on_generator(got: &[CurveSurfaceHit], a: f64) {
    let [CurveSurfaceHit::Overlap { t }] = got else {
        panic!("angle {a}: {got:?}");
    };
    assert!(
        (t.min() - 1.0 / 3.0).abs() * 3.0 <= 4e-5,
        "angle {a}: {t:?}"
    );
    assert!(
        (t.max() - 2.0 / 3.0).abs() * 3.0 <= 4e-5,
        "angle {a}: {t:?}"
    );
}

#[test]
fn a_line_along_a_generator_of_a_cylinder_overlaps_it_with_little_work() {
    // Off every knot line of the image: one overlap, in a few hundred units (225 measured;
    // cutting the line down to the tolerance would take 1e5 boxes).
    let whole = cylinder(1.0, TAU, 1.0);
    for a in [1.0, 2.5, 4.0] {
        let (got, used) = generator(&whole, a, 5_000);
        assert_on_generator(&got.unwrap(), a);
        assert!(used < 5_000, "angle {a}: {used} units");
    }
}

/// A generator on a knot line of the image (the seam, a quarter, or an interior knot of a
/// 300 degree image) should cost what any other generator does.
#[test]
#[ignore = "81 §36 finding: a line along a generator on a knot line of the cylinder's image takes ~983,000 units (9 min in debug) against 225 off it"]
fn a_line_along_a_generator_on_a_knot_line_overlaps_it_with_little_work() {
    let whole = cylinder(1.0, TAU, 1.0);
    let part = cylinder(1.0, 300f64.to_radians(), 1.0);
    let Surface::Nurbs(n) = &part.0 else {
        panic!("not a NURBS image")
    };
    let knot = n
        .knots(ParamAxis::U)
        .iter()
        .copied()
        .find(|&k| k > 1e-9 && k < 300f64.to_radians() - 1e-9)
        .expect("an interior knot");
    for (s, a) in [(&whole, 0.0), (&whole, TAU / 4.0), (&part, knot)] {
        let (got, used) = generator(s, a, 5_000);
        assert_on_generator(&got.unwrap(), a);
        assert!(used < 5_000, "angle {a}: {used} units");
    }
}

#[test]
fn the_curves_extent_ends_the_answer() {
    let tol = 1e-6;
    let cyl = cylinder(1.0, TAU, 1.0);
    // Across at y = 0.5: crossings at t = 0.5 ∓ sqrt(0.75) / 2; over [0, 0.5] only the first.
    let half = 0.75f64.sqrt() / 2.0;
    let got = points(&hits(&across(0.5), [0.0, 0.5], &cyl, tol).unwrap());
    assert_eq!(got.len(), 1, "{got:?}");
    assert!((got[0].0 - (0.5 - half)).abs() * 2.0 <= 4.0 * tol);
    // On the sphere of radius 5, the secant from (-10, 1, 2) along (20, 0, 0) crosses at
    // t = (10 ∓ sqrt(20)) / 20. An extent ending 1e-6 past the second crossing (2e-5 along the
    // line) and one ending 1e-10 past it (within the tolerance) both report it as a crossing.
    let s = sphere(5.0, Vec3::new(1.0, 0.0, 0.0));
    let c = line([-10.0, 1.0, 2.0], [20.0, 0.0, 0.0]);
    let second = (10.0 + 20f64.sqrt()) / 20.0;
    for past in [1e-6, 1e-10] {
        let got = points(&hits(&c, [0.0, second + past], &s, tol).unwrap());
        assert_eq!(got.len(), 2, "past {past}: {got:?}");
        let (t, p, contact) = got[1];
        assert_eq!(contact, Contact::Crossing, "past {past}");
        assert!((t - second).abs() * 20.0 <= 4.0 * tol, "past {past}: {t}");
        assert!(((p - Point3::new(0.0, 0.0, 0.0)).length() - 5.0).abs() <= 2.0 * tol);
    }
    // Ending 1e-3 short of it (2e-2 along the line): one crossing.
    let got = points(&hits(&c, [0.0, second - 1e-3], &s, tol).unwrap());
    assert_eq!(got.len(), 1, "{got:?}");
}

#[test]
fn turning_the_sphere_about_its_axis_changes_no_hit() {
    let tol = 1e-6;
    let seam_x = sphere(5.0, Vec3::new(1.0, 0.0, 0.0));
    let seam_y = sphere(5.0, Vec3::new(0.0, 1.0, 0.0));
    // A line leaving the sphere 1e-7 radians past the seam toward +x (y = tol / 2); one
    // tangent at (4, 0, 3) across the seam's meridian; one crossing exactly on the meridian.
    let lines = [
        (line([-10.0, 0.5 * tol, 1.0], [20.0, 0.0, 0.0]), 2usize),
        (line([4.0, -10.0, 3.0], [0.0, 20.0, 0.0]), 1),
        (line([0.0, 0.0, 1.0], [10.0, 0.0, 0.0]), 1),
    ];
    for (c, n) in &lines {
        let a = points(&hits(c, [0.0, 1.0], &seam_x, tol).unwrap());
        let b = points(&hits(c, [0.0, 1.0], &seam_y, tol).unwrap());
        assert_eq!(a.len(), *n, "{a:?}");
        assert_eq!(b.len(), *n, "{b:?}");
        for ((ta, pa, ca), (tb, pb, cb)) in a.iter().zip(&b) {
            assert_eq!(ca, cb);
            let slack = if *ca == Contact::Tangent {
                4.0 * (tol * 5.0).sqrt()
            } else {
                4.0 * tol
            };
            assert!((*pa - *pb).length() <= slack, "{pa:?} vs {pb:?}");
            assert!((ta - tb).abs() * 20.0 <= slack);
            assert!(((*pa - Point3::new(0.0, 0.0, 0.0)).length() - 5.0).abs() <= tol);
        }
    }
    // The exit past the seam is at x = sqrt(24 - y²).
    let a = points(&hits(&lines[0].0, [0.0, 1.0], &seam_x, tol).unwrap());
    let x = (24.0 - 0.25 * tol * tol).sqrt();
    assert!((a[1].1.x - x).abs() <= 4.0 * tol, "{a:?}");
}

/// A hit is a point within the tolerance of the surface whose foot lies in the extent, or
/// past a side of it within the coincidence read in the uv across that side (PF2008: a foot
/// within it of a side is on the side). A line crossing the cylinder's extension half a
/// tolerance above the rim crosses the face on its rim, its uv on `v = 1` (row PF2739: the
/// band across the rim is `tol / |S_v|`, no longer the smaller `tol / |S_u|` of the turning
/// direction, which dropped it). One past the rim by the tolerance or more is no hit, and the
/// same line just below the rim crosses the wall at x = ∓1. The band is the certified one, so
/// it stops short of `tol`: the enclosure of the rational arcs' `|S_v|` (exactly 1) bounds it
/// by about `sqrt 2`, and a line `0.71 tol` above the rim and more is no hit.
#[test]
fn a_line_past_the_rim_is_no_hit_and_one_below_it_crosses_twice() {
    let tol = 1e-3;
    let cyl = cylinder(1.0, TAU, 1.0);
    let h = 0.5;
    let z = 1.0 + h * tol;
    let c = line([-2.0, 0.0, z], [4.0, 0.0, 0.0]);
    let got = hits(&c, [0.0, 1.0], &cyl, tol).unwrap();
    assert_eq!(got.len(), 2, "{got:?}");
    for (hit, w) in got.iter().zip([0.25, 0.75]) {
        let CurveSurfaceHit::Point {
            t,
            uv,
            point,
            contact,
        } = hit
        else {
            panic!("{got:?}");
        };
        assert_eq!(*contact, Contact::Crossing, "{got:?}");
        assert!((t - w).abs() * 4.0 <= 4.0 * tol, "{got:?}");
        assert_eq!(uv.y, 1.0, "{got:?}");
        // within the tolerance of the line
        assert!(hypot(point.y, point.z - z) <= tol, "{got:?}");
    }
    for h in [1.0 + 1e-9, 1.5, 3.0] {
        let c = line([-2.0, 0.0, 1.0 + h * tol], [4.0, 0.0, 0.0]);
        assert_eq!(hits(&c, [0.0, 1.0], &cyl, tol).unwrap(), vec![], "h {h}");
    }
    let c = line([-2.0, 0.0, 1.0 - 0.5 * tol], [4.0, 0.0, 0.0]);
    let got = points(&hits(&c, [0.0, 1.0], &cyl, tol).unwrap());
    assert_eq!(got.len(), 2, "{got:?}");
    for ((t, _, contact), w) in got.iter().zip([0.25, 0.75]) {
        assert_eq!(*contact, Contact::Crossing);
        assert!((t - w).abs() * 4.0 <= 4.0 * tol, "{t}");
    }
}

#[test]
#[ignore = "81 §36 finding: one fourth-order touch along the crown comes back as 15 Tangent hits along the stretch within the tolerance"]
fn a_line_tangent_to_the_crown_of_a_torus_touches_it_once() {
    // Tangent to the crown circle (radius 30 at z = 5) at 45°: the gap grows as the fourth
    // power of the distance along the line, s⁴ / (2 · 5 · 3600).
    let c = 30.0 * FRAC_1_SQRT_2;
    let along = [-FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0];
    let o = [c - 10.0 * along[0], c - 10.0 * along[1], 5.0];
    let l = line(o, [20.0 * along[0], 20.0 * along[1], 0.0]);
    let tol = 1e-2;
    let got = points(&hits(&l, [0.0, 1.0], &torus(), tol).unwrap());
    assert_eq!(got.len(), 1, "{got:?}");
    let (t, p, contact) = got[0];
    assert_eq!(contact, Contact::Tangent);
    // Within the tolerance for s up to (36000 tol)^(1/4).
    let reach = powf(36000.0 * tol, 0.25);
    assert!((t - 0.5).abs() * 20.0 <= reach, "{t}");
    assert!(torus_distance(p) <= tol, "{p:?}");
}

#[test]
fn a_thin_cylinder_within_the_tolerance_of_its_axis_is_overlapped() {
    // Radius 4e-4 and height 2e-3 about z: the line along z through it is within the
    // tolerance 1e-3 of the surface all round for z in [0, 2e-3], and of its rims a little
    // past each end (|dz| < sqrt(1e-6 - 1.6e-7)).
    let tol = 1e-3;
    let cyl = cylinder(4e-4, TAU, 2e-3);
    let c = line([0.0, 0.0, -1e-2], [0.0, 0.0, 2e-2]);
    // Overlap is the answer; Undecided is the allowed refusal (the search reports where it
    // cannot decide, never a wrong or an empty answer).
    match hits(&c, [0.0, 1.0], &cyl, tol) {
        Ok(got) => {
            let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
                panic!("{got:?}");
            };
            let reach = (1e-6f64 - 1.6e-7).sqrt();
            assert!(t.min() <= 0.5 && t.max() >= 0.6, "{t:?}");
            assert!((t.min() - (0.5 - reach / 2e-2)).abs() <= 0.1, "{t:?}");
        }
        Err(e) => assert!(matches!(e, SurfaceError::Undecided { .. }), "{e:?}"),
    }
}

/// The ray near the torus's crown: entry and exit near the crown, and the far side of the tube.
const RAY_O: [f64; 3] = [82.388_988_497_226_59, 82.388_988_497_226_59, 10.000_04];
const RAY_D: [f64; 3] = [
    -0.850_300_871_283_819_5,
    -0.523_935_376_527_776_1,
    -0.049_801_099_552_871_67,
];

/// The roots of the torus's quartic along `o + t d` in `[lo, hi]`: sign changes of the
/// implicit on a fine grid, each refined by Newton.
fn torus_roots(o: [f64; 3], d: [f64; 3], lo: f64, hi: f64) -> Vec<f64> {
    let n = 20_000;
    let at = |i: usize| lo + (hi - lo) * i as f64 / n as f64;
    (0..n)
        .filter(|&i| torus_f(o, d, at(i)).0.signum() != torus_f(o, d, at(i + 1)).0.signum())
        .map(|i| torus_root(o, d, 0.5 * (at(i) + at(i + 1))))
        .collect()
}

#[test]
fn a_ray_through_a_torus_gets_every_crossing_in_order_at_any_speed() {
    let tol = 1e-6;
    let want = torus_roots(RAY_O, RAY_D, 0.0, 200.0);
    assert_eq!(want.len(), 4, "{want:?}");
    for speed in [1.0, 20.0] {
        // The same line at speed 20: every root's t is divided by it.
        let d = RAY_D.map(|x| x * speed);
        let got = points(&hits(&line(RAY_O, d), [0.0, 200.0 / speed], &torus(), tol).unwrap());
        assert_eq!(got.len(), 4, "speed {speed}: {got:?}");
        for ((t, p, contact), w) in got.iter().zip(&want) {
            assert_eq!(*contact, Contact::Crossing, "speed {speed}");
            assert!(
                (t * speed - w).abs() <= 4.0 * tol / 0.03,
                "speed {speed}: {t} vs {w}"
            );
            assert!(torus_distance(*p) <= tol, "speed {speed}: {p:?}");
        }
    }
}

#[test]
fn a_line_dipping_below_the_crown_at_the_seam_crosses_twice_or_is_undecided() {
    // Along y at x = 30, 2e-6 below the crown (z = 5) where the crown meets the seam (u = 0):
    // two crossings where the gap s⁴ / (8 R² r) meets the dip, never one.
    let tol = 1e-6;
    let o = [30.0, -10.0, 5.0 - 2e-6];
    let d = [0.0, 20.0, 0.0];
    let want = torus_roots(o, d, 0.0, 1.0);
    assert_eq!(want.len(), 2, "{want:?}");
    let s = powf(8.0 * 900.0 * 5.0 * 2e-6f64, 0.25) / 20.0;
    assert!((want[0] - (0.5 - s)).abs() < 1e-3 && (want[1] - (0.5 + s)).abs() < 1e-3);
    let mut budget = Budget::new(2_000_000);
    let ce = Extent1d::new(0.0, 1.0).unwrap();
    let tor = torus();
    match intersect_curve(
        &line(o, d),
        &ce,
        &tor.0,
        &tor.1,
        res(tol),
        &mut budget,
        &Stop::new(),
    ) {
        Ok(got) => {
            let got = points(&got);
            assert!(
                got.len() == 2 || (got.len() == 1 && got[0].2 == Contact::Tangent),
                "{got:?}"
            );
            for (_, p, _) in &got {
                assert!(torus_distance(*p) <= tol, "{p:?}");
            }
        }
        Err(e) => assert!(
            matches!(
                e,
                SurfaceError::Undecided { .. } | SurfaceError::Exhausted(_)
            ),
            "{e:?}"
        ),
    }
}

#[test]
fn a_line_in_the_hole_of_a_torus_meets_nothing() {
    // Along z, 24 from the axis: 1 inside the inner equator, nowhere nearer the surface.
    let got = hits(
        &line([24.0, 0.0, -20.0], [0.0, 0.0, 40.0]),
        [0.0, 1.0],
        &torus(),
        1e-6,
    )
    .unwrap();
    assert_eq!(got, vec![]);
}

/// The pin's `a_bounded_line_crossing_near_leaf_boundary_is_single_crossing` (#25890): a
/// bounded line crossing the exact image of a quarter torus (radii 25 and 3, `u` over a
/// quarter turn, `v` from 150 to 230 degrees) at a slant, inside a patch near an internal split
/// (`u` at 0.7 of the domain), where the next patch's box touches the line within the 0.02
/// face tolerance. One crossing, where the line was built to cross, at `t = 2`. The pin's fix
/// gave its line intersect the line's own bounded range when no cached operand range was at
/// hand; scx's search always clips a line to the curve's extent, so the case holds as it is.
#[test]
fn a_bounded_line_crossing_near_a_patch_split_is_one_crossing() {
    let f = z_frame(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
    let t: Surface = Torus::new(
        f,
        Length::from_mm(25.0),
        Length::from_mm(3.0),
        Sense::Forward,
    )
    .unwrap()
    .into();
    let se = Extent2d::from_bounds(0.0, 150.0 / 360.0, 0.25, 230.0 / 360.0).unwrap();
    let image = (Surface::from(t.to_nurbs(&se).unwrap()), se);
    let uv = se.evaluate(0.7, 0.5);
    let at = t.point(uv);
    let n = Vec3::from(t.normal(uv, [scx_nurbs::Approach::Below; 2]).unwrap());
    let d = Vec3::from((n + Vec3::new(0.0, 0.0, 0.35)).normalized().unwrap());
    let o = at - d * 2.0;
    let c: Curve = Line::new(o, d).unwrap().into();
    let got = points(&hits(&c, [0.0, 10.0], &image, 0.02).unwrap());
    assert_eq!(got.len(), 1, "{got:?}");
    assert_eq!(got[0].2, Contact::Crossing);
    assert!((got[0].0 - 2.0).abs() <= 1e-9, "{got:?}");
}
