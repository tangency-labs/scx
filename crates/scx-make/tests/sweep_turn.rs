// Written for solidcorex. Apache-2.0.
//! `MK8r`: `sweep_solid` by a turn. Each swept body's volume is checked against truth
//! (research 75, the `MK8r` write-up), the result checked as a solid, and the typed
//! refusals.
//!
//! - Pappus: the box `[r1, r2] x [0, b] x [0, h]` turned by `theta < 2 pi - atan(b / r1)`
//!   about `z` fills `b (r2 - r1) h + theta h (R^2 - r1^2) / 2` with `R^2 = r2^2 + b^2`: every
//!   circle about the axis meets its section in one arc, which the turn lengthens by
//!   `theta`.
//! - A cylinder of radius `r` parallel to the axis at distance `d > r` fills
//!   `h (pi r^2 + 2 theta d r)` by the same argument.
//! - Otherwise, the swept area is `int m(rho) rho d rho`, where `m(rho)` is the measure of
//!   the angles of the section on the circle of radius `rho`, each arc lengthened by
//!   `theta`, as a union on the circle. The arcs come from the circle's exact crossings with
//!   the polygon's edges, and the integral is adaptive Gauss-Legendre between the radii
//!   where `m` has kinks (vertices, feet of edges), with a substitution that smooths the
//!   square-root ends at the feet.
//! - A whole turn fills the revolve of the section's radial span.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{
    Motion, Route, Span, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept, Turn,
    block, cylinder, extrude, revolve, sphere, sweep_solid,
};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_planar::{Region, RegionBooleanError, Segment};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn turn_about(
    body: &Brep,
    origin: Point3,
    axis: Vec3,
    angle: f64,
) -> Result<Swept, SweepSolidError> {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    sweep_solid(
        body,
        &Motion::Turn {
            origin,
            axis,
            angle,
        },
        &mut cx,
    )
}

fn turn(body: &Brep, angle: f64) -> Result<Swept, SweepSolidError> {
    turn_about(body, Point3::new(0.0, 0.0, 0.0), Vec3::Z, angle)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn is_solid(body: &Brep) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(body, &mut cx, Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
}

#[track_caller]
fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs(),
        "volume {got}, truth {want}, off by {:e}",
        (got - want) / want
    );
}

/// The box `[x0, x1] x [y0, y1] x [z0, z1]` in the world.
fn boxed(x: [f64; 2], y: [f64; 2], z: [f64; 2]) -> Brep {
    let at = Frame::new(Point3::new(x[0], y[0], z[0]), Vec3::Z, Vec3::X).unwrap();
    block(
        &at,
        [mm(x[1] - x[0]), mm(y[1] - y[0]), mm(z[1] - z[0])],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The polygon's corners, counter-clockwise.
fn rect(x: [f64; 2], y: [f64; 2]) -> Vec<[f64; 2]> {
    vec![[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]]
}

/// The polygon's edges, each corner with the next.
fn edges(poly: &[[f64; 2]]) -> impl Iterator<Item = ([f64; 2], [f64; 2])> + '_ {
    poly.iter()
        .copied()
        .zip(poly.iter().copied().cycle().skip(1))
}

/// Whether `p` is inside the polygon (even-odd).
fn inside(poly: &[[f64; 2]], p: [f64; 2]) -> bool {
    let mut odd = false;
    for (a, b) in edges(poly) {
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x = a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
            if x > p[0] {
                odd = !odd;
            }
        }
    }
    odd
}

/// The measure of the angles on the circle of radius `rho` within `theta` after a point
/// of the polygons (each arc of the section lengthened by `theta`), as a union on the
/// circle.
fn swept_measure(polys: &[Vec<[f64; 2]>], rho: f64, theta: f64) -> f64 {
    let mut arcs: Vec<(f64, f64)> = Vec::new();
    for poly in polys {
        let mut cuts: Vec<f64> = Vec::new();
        for (a, b) in edges(poly) {
            let d = [b[0] - a[0], b[1] - a[1]];
            // |a + t d|^2 = rho^2.
            let qa = d[0] * d[0] + d[1] * d[1];
            let qb = 2.0 * (a[0] * d[0] + a[1] * d[1]);
            let qc = a[0] * a[0] + a[1] * a[1] - rho * rho;
            let disc = qb * qb - 4.0 * qa * qc;
            if disc < 0.0 {
                continue;
            }
            for t in [
                (-qb - sqrt(disc)) / (2.0 * qa),
                (-qb + sqrt(disc)) / (2.0 * qa),
            ] {
                if (0.0..=1.0).contains(&t) {
                    let p = [a[0] + t * d[0], a[1] + t * d[1]];
                    cuts.push(fmath::atan2(p[1], p[0]).rem_euclid(TAU));
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        if cuts.is_empty() {
            if inside(poly, [rho, 0.0]) {
                return TAU;
            }
            continue;
        }
        for (&s, &e) in cuts.iter().zip(cuts.iter().cycle().skip(1)) {
            let mut e = e;
            if e <= s {
                e += TAU;
            }
            let m = 0.5 * (s + e);
            let (sin, cos) = fmath::sin_cos(m);
            if inside(poly, [rho * cos, rho * sin]) {
                arcs.push((s, e + theta));
            }
        }
    }
    // The union on the circle: each arc and its copies a turn either side, cut to [0, 2 pi).
    let mut lin: Vec<(f64, f64)> = Vec::new();
    for &(s, e) in &arcs {
        for k in [-2.0, -1.0, 0.0, 1.0] {
            let (a, b) = ((s + k * TAU).max(0.0), (e + k * TAU).min(TAU));
            if b > a {
                lin.push((a, b));
            }
        }
    }
    lin.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (mut total, mut reach) = (0.0, 0.0_f64);
    for (a, b) in lin {
        let a = a.max(reach);
        if b > a {
            total += b - a;
            reach = b;
        }
    }
    total.min(TAU)
}

/// Adaptive 5-point Gauss-Legendre.
///
/// Every interval is split at least `split` times before the error estimate may stop it,
/// so that a kink between knots (where the lengthened arcs close up, a narrow band for a
/// turn near a whole one) cannot hide between the nodes of a coarse rule.
pub(crate) fn integrate(
    f: &dyn Fn(f64) -> f64,
    a: f64,
    b: f64,
    tol: f64,
    depth: u32,
    split: u32,
) -> f64 {
    const X: [f64; 5] = [
        0.0,
        -0.538_469_310_105_683_1,
        0.538_469_310_105_683_1,
        -0.906_179_845_938_664,
        0.906_179_845_938_664,
    ];
    const W: [f64; 5] = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
        0.236_926_885_056_189_1,
    ];
    let gl = |a: f64, b: f64| {
        let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
        h * X.iter().zip(W).map(|(x, w)| w * f(m + h * x)).sum::<f64>()
    };
    let m = 0.5 * (a + b);
    let (whole, halves) = (gl(a, b), gl(a, m) + gl(m, b));
    if depth == 0 || (split == 0 && (whole - halves).abs() <= tol) {
        halves
    } else {
        // The forced splits keep the tolerance per piece; past them it halves.
        let (tol, split) = if split > 0 {
            (tol, split - 1)
        } else {
            (0.5 * tol, 0)
        };
        integrate(f, a, m, tol, depth - 1, split) + integrate(f, m, b, tol, depth - 1, split)
    }
}

/// The area the polygons sweep turning by `theta` about the origin.
pub(crate) fn swept_area(polys: &[Vec<[f64; 2]>], theta: f64) -> f64 {
    let mut knots = vec![0.0];
    for poly in polys {
        for (a, b) in edges(poly) {
            knots.push(fmath::hypot(a[0], a[1]));
            let d = [b[0] - a[0], b[1] - a[1]];
            let t = -(a[0] * d[0] + a[1] * d[1]) / (d[0] * d[0] + d[1] * d[1]);
            if (0.0..=1.0).contains(&t) {
                knots.push(fmath::hypot(a[0] + t * d[0], a[1] + t * d[1]));
            }
        }
    }
    knots.sort_by(f64::total_cmp);
    knots.dedup();
    // Between knots, rho = lo + (hi - lo)(3s^2 - 2s^3): m has square-root ends at the
    // feet of edges, which the substitution makes smooth.
    knots
        .iter()
        .zip(knots.iter().skip(1))
        .map(|(&lo, &hi)| {
            let f = |s: f64| {
                let rho = lo + (hi - lo) * s * s * (3.0 - 2.0 * s);
                swept_measure(polys, rho, theta) * rho * 6.0 * s * (1.0 - s) * (hi - lo)
            };
            integrate(&f, 0.0, 1.0, 1e-14, 40, 10)
        })
        .sum()
}

fn pappus(r1: f64, r2: f64, b: f64, h: f64, theta: f64) -> f64 {
    let big = r2 * r2 + b * b;
    b * (r2 - r1) * h + theta * h * (big - r1 * r1) / 2.0
}

#[test]
fn the_truth_integral_agrees_with_pappus() {
    let (r1, r2, b, h) = (2.0, 5.0, 3.0, 4.0);
    for theta in [0.3, 1.0, 2.5, 4.0] {
        close(
            h * swept_area(&[rect([r1, r2], [0.0, b])], theta),
            pappus(r1, r2, b, h, theta),
        );
    }
}

#[test]
fn box_turned_about_z_is_pappus() {
    let (r1, r2, b, h) = (2.0, 5.0, 3.0, 4.0);
    let body = boxed([r1, r2], [0.0, b], [0.0, h]);
    for theta in [0.3, 1.0, 2.5, 4.0] {
        let s = turn(&body, theta).unwrap();
        assert_eq!(s.route, Route::Turn { whole: false });
        assert_eq!(s.pieces, 1);
        is_solid(&s.body);
        close(volume(&s.body), pappus(r1, r2, b, h, theta));
    }
}

#[test]
fn a_negative_turn_is_the_mirror_turn() {
    let (r1, r2, b, h) = (2.0, 5.0, 3.0, 4.0);
    let body = boxed([r1, r2], [-b, 0.0], [0.0, h]);
    let s = turn(&body, -1.25).unwrap();
    is_solid(&s.body);
    close(volume(&s.body), pappus(r1, r2, b, h, 1.25));
}

#[test]
fn box_about_a_tilted_axis_is_pappus() {
    let (r1, r2, b, h) = (2.0, 5.0, 3.0, 4.0);
    let t = Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(0.3, -0.2, 1.0),
        Vec3::new(1.0, 0.4, 0.0),
    )
    .unwrap();
    let corner = t.origin() + *t.x() * r1;
    let at = Frame::new(corner, t.z().as_vec(), t.x().as_vec()).unwrap();
    let body = block(
        &at,
        [mm(r2 - r1), mm(b), mm(h)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let s = turn_about(&body, t.origin(), t.z().as_vec() * 3.0, 1.1).unwrap();
    is_solid(&s.body);
    close(volume(&s.body), pappus(r1, r2, b, h, 1.1));
}

#[test]
fn a_thin_off_axis_slab_is_swept_exactly() {
    // Circles just past its outer face meet it twice, so no finite set of planar sections
    // covers the turn (74 §47 open question 1).
    let (x, y, h) = ([5.0, 5.2], [-3.0, 3.0], 1.0);
    let body = boxed(x, y, [0.0, h]);
    for theta in [0.05, 0.3, 1.5, 3.0] {
        let s = turn(&body, theta).unwrap();
        is_solid(&s.body);
        close(volume(&s.body), h * swept_area(&[rect(x, y)], theta));
    }
}

#[test]
fn a_box_straddling_the_axis() {
    let h = 2.0;
    for (x, y) in [([-1.0, 3.0], [-2.0, 1.5]), ([-1.0, 3.0], [0.0, 2.0])] {
        let body = boxed(x, y, [0.0, h]);
        for theta in [0.7, 2.0] {
            let s = turn(&body, theta).unwrap();
            is_solid(&s.body);
            close(volume(&s.body), h * swept_area(&[rect(x, y)], theta));
        }
    }
}

#[test]
fn a_turn_near_a_whole_one() {
    let (x, y, h) = ([2.0, 5.0], [0.0, 3.0], 4.0);
    let body = boxed(x, y, [0.0, h]);
    for theta in [TAU - 0.05, TAU - 0.01] {
        let s = turn(&body, theta).unwrap();
        assert_eq!(s.route, Route::Turn { whole: false });
        is_solid(&s.body);
        close(volume(&s.body), h * swept_area(&[rect(x, y)], theta));
    }
    // Short of a whole turn by 1e-3, the gap left at the corner nearest the axis (2 mm out)
    // is 2 (1 - cos 1e-3) = 1e-6 mm wide: finer than the resolution, so refused.
    let gap = 1e-3;
    assert!(2.0 * (1.0 - fmath::cos(gap)) <= doc().resolution().zone().mm());
    match turn(&body, TAU - gap) {
        Err(SweepSolidError::Refused(SweepSolidRefusal::Pinch { at, .. })) => {
            assert!((at - 2.0).abs() < 1e-12, "{at}");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_whole_turn_is_the_revolve() {
    let (r1, r2, b, h) = (2.0, 5.0, 3.0, 4.0);
    let body = boxed([r1, r2], [0.0, b], [0.0, h]);
    let big = sqrt(r2 * r2 + b * b);
    // The revolve of the radial span [r1, R] x [0, h] about z: its frame's y is z.
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let corners = [p(r1, 0.0), p(big, 0.0), p(big, h), p(r1, h)];
    let segs = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    let rev = revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let want = PI * (big * big - r1 * r1) * h;
    close(volume(&rev), want);
    for theta in [TAU, 3.0 * PI, -TAU] {
        let s = turn(&body, theta).unwrap();
        assert_eq!(s.route, Route::Turn { whole: true });
        is_solid(&s.body);
        close(volume(&s.body), want);
    }
    // Holding the axis, a whole turn fills a disc.
    let body = boxed([-1.0, 3.0], [-2.0, 1.5], [0.0, h]);
    let s = turn(&body, TAU).unwrap();
    is_solid(&s.body);
    close(volume(&s.body), PI * (9.0 + 4.0) * h);
}

#[test]
fn a_cylinder_beside_the_axis() {
    let (r, d, h) = (1.0, 4.0, 2.0);
    let at = Frame::new(Point3::new(d, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let body = cylinder(&at, mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    for theta in [0.4, 1.5] {
        let s = turn(&body, theta).unwrap();
        is_solid(&s.body);
        close(volume(&s.body), h * (PI * r * r + 2.0 * theta * d * r));
    }
    let s = turn(&body, TAU).unwrap();
    is_solid(&s.body);
    close(volume(&s.body), PI * 4.0 * d * r * h);
    // About its own axis it slides along itself.
    let body = cylinder(&Frame::WORLD, mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let s = turn(&body, 1.0).unwrap();
    is_solid(&s.body);
    close(volume(&s.body), PI * r * r * h);
}

#[test]
fn a_u_block_is_not_convex() {
    let h = 1.25;
    let pts = [
        [3.0, 0.0],
        [6.0, 0.0],
        [6.0, 3.0],
        [5.0, 3.0],
        [5.0, 1.0],
        [4.0, 1.0],
        [4.0, 3.0],
        [3.0, 3.0],
    ];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts.get(i).unwrap(), pts.get((i + 1) % pts.len()).unwrap());
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    let body = extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    for theta in [0.1, 0.8] {
        let s = turn(&body, theta).unwrap();
        is_solid(&s.body);
        close(volume(&s.body), h * swept_area(&[pts.to_vec()], theta));
    }
}

#[test]
fn a_stepped_body_sweeps_each_slab() {
    let doc = doc();
    let low = boxed([2.0, 5.0], [0.0, 3.0], [0.0, 2.0]);
    let high = boxed([2.0, 4.0], [0.0, 2.0], [2.0, 4.0]);
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean_all(&low, &[&high], BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let theta = 0.9;
    let s = turn(&body, theta).unwrap();
    assert_eq!(s.pieces, 2);
    is_solid(&s.body);
    close(
        volume(&s.body),
        pappus(2.0, 5.0, 3.0, 2.0, theta) + pappus(2.0, 4.0, 2.0, 2.0, theta),
    );
}

/// The box `[3, 10] x [0, 4]` turned until its corner (3, 4), 5 from the axis, comes down on the side
/// `y = 0` it started from, at (5, 0). The swept section has a hole that touches its outline there
/// and nowhere else, so the solid would touch itself along a line: not supported, and no defect.
#[test]
fn a_box_turned_until_its_corner_touches_its_own_side_is_not_supported() {
    let body = boxed([3.0, 10.0], [0.0, 4.0], [0.0, 2.0]);
    let e = turn(&body, TAU - fmath::atan2(4.0, 3.0)).unwrap_err();
    assert!(
        matches!(e, SweepSolidError::Planar(RegionBooleanError::Pinched)),
        "{e:?}"
    );
    assert_eq!(e.kind(), ErrorKind::Unsupported);
}

#[test]
fn what_is_not_swept_yet_is_refused() {
    let tilted = Frame::new(
        Point3::new(3.0, 0.0, 0.0),
        Vec3::new(0.2, 0.0, 1.0),
        Vec3::X,
    )
    .unwrap();
    let body = block(&tilted, [mm(1.0); 3], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    // A tilted block is turned face by face (`sweep_turn_planes`), short of a whole turn:
    // a whole one is refused there, as the pin refuses it (`WholeTurn`).
    assert!(matches!(
        turn(&body, TAU),
        Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::Turned { .. }
        ))
    ));
    // A ball about an axis through it: the revolved route (CO25) refuses it by name.
    let ball = sphere(&Frame::WORLD, mm(1.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    assert!(matches!(
        turn(&ball, 1.0),
        Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::AcrossAxis
        ))
    ));
    let body = boxed([2.0, 3.0], [0.0, 1.0], [0.0, 1.0]);
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let screw = Motion::Screw {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: 1.0,
        pitch: 2.0,
    };
    // Every face of the box leads or trails as a whole: the pin's prism route takes it.
    let s = sweep_solid(&body, &screw, &mut cx).unwrap();
    assert!(matches!(s.route, Route::ScrewFaces));
}

#[test]
fn a_still_or_unbounded_turn_is_refused() {
    let body = boxed([2.0, 3.0], [0.0, 1.0], [0.0, 1.0]);
    let o = Point3::new(0.0, 0.0, 0.0);
    for (axis, angle) in [
        (Vec3::Z, 0.0),
        (Vec3::Z, 1e-12),
        (Vec3::Z, f64::NAN),
        (Vec3::Z, f64::INFINITY),
        (Vec3::new(0.0, 0.0, 0.0), 1.0),
        (Vec3::new(f64::NAN, 0.0, 1.0), 1.0),
    ] {
        let e = turn_about(&body, o, axis, angle).unwrap_err();
        assert!(
            matches!(e, SweepSolidError::Refused(SweepSolidRefusal::Turn { .. })),
            "{e:?}"
        );
    }
}
