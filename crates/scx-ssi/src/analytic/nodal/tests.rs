// Written for solidcorex. Apache-2.0.
//! The nodal closed form against the research-73 truths: Viviani's curve at two scales and
//! the tangent tee (square cylinders), the class's exact tests, clipping and direction. And a
//! ring torus against the planes at and near its inner equator's touch (`PF895`), where the
//! near ones' distance from the true section is measured against what the curves state.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cylinder, Plane, Sphere, Surface, Torus};
use scx_testkit::ssi_truth::{Truth, cylinders_perpendicular, torus_plane_parallel, viviani};

use crate::analytic::{Intersection, IntersectionCurve, intersect, near_node, tangent_tee};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let [ox, oy, oz] = o;
    let [zx, zy, zz] = z;
    let [xx, xy, xz] = x;
    Frame::new(
        Point3::new(ox, oy, oz),
        Vec3::new(zx, zy, zz),
        Vec3::new(xx, xy, xz),
    )
    .unwrap()
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(1e-6)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap()
}

fn sphere(c: [f64; 3], r: f64) -> (Surface, Extent2d) {
    let s = Sphere::new(
        frame(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let h = core::f64::consts::FRAC_PI_2;
    let (lo, hi) = (
        s.from_step(Point2::new(0.0, -h)),
        s.from_step(Point2::new(TAU, h)),
    );
    (
        Surface::Sphere(s),
        Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap(),
    )
}

fn cylinder(o: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64, h: [f64; 2]) -> (Surface, Extent2d) {
    let c = Cylinder::new(frame(o, z, x), Length::from_mm(r), Sense::Forward).unwrap();
    let (lo, hi) = (
        c.from_step(Point2::new(0.0, h[0])),
        c.from_step(Point2::new(TAU, h[1])),
    );
    (
        Surface::Cylinder(c),
        Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap(),
    )
}

fn solve(a: &(Surface, Extent2d), b: &(Surface, Extent2d)) -> Closed<Intersection> {
    intersect(&a.0, &a.1, &b.0, &b.1, acc(), res())
}

fn pieces(r: &Closed<Intersection>) -> (&[IntersectionCurve], Vec<Point3>) {
    match r.as_solved() {
        Some(Intersection::Pieces { curves, points }) => {
            (curves, points.iter().map(|p| p.point).collect())
        }
        other => panic!("{other:?}"),
    }
}

fn v3(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

fn p3(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// Each curve is a NURBS on both surfaces (by the truth's exact distances), every sample
/// lies on the truth's curve, the truth's curve is covered, each curve runs along
/// `n_a x n_b` and the node is the one answer point.
fn check(r: &Closed<Intersection>, t: &Truth, scale: f64, lobes: usize) {
    let (curves, points) = pieces(r);
    assert_eq!(curves.len(), lobes, "{}", t.name);
    let mut polylines = Vec::new();
    for c in curves {
        assert!(matches!(c.curve, Curve::Nurbs(_)), "{:?}", c.curve);
        let (t0, t1) = (c.span.min(), c.span.max());
        let n = 4000;
        let mut line = Vec::with_capacity(n + 1);
        for i in 0..=n {
            let s = t0 + (t1 - t0) * i as f64 / n as f64;
            let p = c.curve.point(s);
            assert!(
                t.residual(p3(p)) <= 1e-12 * scale,
                "{}: off the surfaces by {}",
                t.name,
                t.residual(p3(p))
            );
            line.push(p3(p));
            if i % 50 == 25 {
                let h = 1e-6 * (t1 - t0);
                let d = c.curve.point(s + h) - c.curve.point(s - h);
                let (na, nb) = (t.a.normal(p3(p)).unwrap(), t.b.normal(p3(p)).unwrap());
                let n = Vec3::new(na[0], na[1], na[2]).cross(Vec3::new(nb[0], nb[1], nb[2]));
                assert!(d.dot(n) > 0.0, "{}: against n_a x n_b at {s}", t.name);
            }
        }
        polylines.push(line);
    }
    let to = t.to_truth(&polylines);
    assert!(to <= 1e-9 * scale, "{}: {to} from the truth", t.name);
    let from = t.from_truth(&polylines, 400);
    assert!(
        from <= 1e-5 * scale,
        "{}: the truth {from} from the curves",
        t.name
    );
    let node = t.nodes[0].point;
    assert_eq!(points.len(), 1, "{}: {points:?}", t.name);
    let d = Point3::new(node[0], node[1], node[2]).distance(points[0]);
    assert!(d <= 1e-12 * scale, "{}: node off by {d}", t.name);
    // Both lobes start and end at the node.
    for c in curves {
        for s in [c.span.min(), c.span.max()] {
            assert!(c.curve.point(s).distance(points[0]) <= 1e-12 * scale);
        }
        // A whole lobe is closed to the bit (the Boolean reads it as a loop).
        let [lo, hi] = [c.span.min(), c.span.max()].map(|s| c.curve.point(s));
        assert_eq!(lo, hi, "{}: a lobe's ends", t.name);
    }
}

/// Viviani's curve of `a`: the sphere of `2a` and the cylinder of `a` through its centre.
fn viviani_pair(a: f64, h: f64) -> [(Surface, Extent2d); 2] {
    [
        sphere([0.0; 3], 2.0 * a),
        cylinder([a, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], a, [-h, h]),
    ]
}

#[test]
fn viviani_at_two_scales_both_orders() {
    for a in [5.0, 5000.0] {
        let t = viviani(a).unwrap();
        let [s, c] = viviani_pair(a, 3.0 * a);
        check(&solve(&s, &c), &t, a, 2);
        let mut swapped = t.clone();
        core::mem::swap(&mut swapped.a, &mut swapped.b);
        check(&solve(&c, &s), &swapped, a, 2);
    }
}

/// The tangent tee: radii 3 (axis z) and 5 (axis x, 2 off in y), as the truth places them.
#[test]
fn square_cylinders_internally_tangent() {
    for k in [1.0, 1000.0] {
        let t = cylinders_perpendicular(3.0 * k, 5.0 * k, 2.0 * k).unwrap();
        let small = cylinder(
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            3.0 * k,
            [-10.0 * k, 10.0 * k],
        );
        let big = cylinder(
            [-10.0 * k, 2.0 * k, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            5.0 * k,
            [0.0, 20.0 * k],
        );
        check(&solve(&small, &big), &t, k, 2);
        let mut swapped = t.clone();
        core::mem::swap(&mut swapped.a, &mut swapped.b);
        check(&solve(&big, &small), &swapped, k, 2);
    }
}

/// The oblique tee (row `PF1966`): radii 5 (axis z) and 3 (axis at 50 degrees to it in the
/// `xz` plane, 2 off in y), as two rounds of unequal radii on one wall meet where their lines of
/// contact cross. The truth is the smaller cylinder's own form: at angle `psi` about its axis
/// the point `(0, 2, 0) + 3 cos(psi) y + 3 sin(psi) c + L b` is on the larger where a quadratic
/// in `L` has its roots. Every sample of the two lobes is on both cylinders, every truth point
/// is on a lobe, and the node is the one answer point; both orders, at two scales. (At 1000
/// times, against a tolerance of `1e-6`, the rounding bound of the far control points is past
/// a sixteenth of it, and the pair is the general path's.)
#[test]
fn oblique_cylinders_internally_tangent() {
    let (sn, cs) = fmath::sin_cos(50.0_f64.to_radians());
    for k in [1.0, 100.0] {
        let (big, r) = (5.0 * k, 3.0 * k);
        let a = cylinder(
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            big,
            [-40.0 * k, 40.0 * k],
        );
        let b = cylinder(
            [0.0, 2.0 * k, 0.0],
            [sn, 0.0, cs],
            [0.0, 1.0, 0.0],
            r,
            [-40.0 * k, 40.0 * k],
        );
        let (ob, bv, cv) = (
            Point3::new(0.0, 2.0 * k, 0.0),
            Vec3::new(sn, 0.0, cs),
            Vec3::new(cs, 0.0, -sn),
        );
        let off = |p: Point3| {
            let on_a = (fmath::hypot(p.x, p.y) - big).abs();
            let w = p - ob;
            let on_b = ((w - bv * w.dot(bv)).length() - r).abs();
            on_a.max(on_b)
        };
        let mut truth = Vec::new();
        for i in 0..2000 {
            let psi = TAU * f64::from(i) / 2000.0;
            let (s, c) = fmath::sin_cos(psi);
            let q = ob + Vec3::new(0.0, 1.0, 0.0) * (r * c) + cv * (r * s);
            // |(q + L b)_xy|^2 = big^2: (1 - b_z^2) L^2 + 2 (q_xy . b_xy) L + |q_xy|^2 - big^2.
            let (qa, qb) = (q.x * bv.x + q.y * bv.y, q.x * q.x + q.y * q.y - big * big);
            let (aa, disc) = (1.0 - bv.z * bv.z, qa * qa - (1.0 - bv.z * bv.z) * qb);
            if disc < 0.0 {
                continue;
            }
            for sign in [-1.0, 1.0] {
                let l = (-qa + sign * disc.sqrt()) / aa;
                truth.push(q + bv * l);
            }
        }
        assert!(truth.len() > 1000);
        let node = Point3::new(0.0, 5.0 * k, 0.0);
        for (p, q) in [(&a, &b), (&b, &a)] {
            let got = solve(p, q);
            let (curves, points) = pieces(&got);
            assert_eq!((curves.len(), points.len()), (2, 1), "{k}");
            assert!(points[0].distance(node) <= 1e-12 * k, "{:?}", points[0]);
            let mut lines = Vec::new();
            for c in curves {
                let mut samples = Vec::new();
                let (t0, t1) = (c.span.min(), c.span.max());
                assert_eq!(c.near.mm(), 0.0);
                assert_eq!(c.curve.point(t0), c.curve.point(t1), "a lobe's ends");
                for i in 0..=4000 {
                    let pt = c.curve.point(t0 + (t1 - t0) * f64::from(i) / 4000.0);
                    assert!(off(pt) <= 1e-12 * k, "{pt:?} off by {}", off(pt));
                    samples.push(pt);
                }
                lines.push(samples);
            }
            for t in &truth {
                let d = lines
                    .iter()
                    .flat_map(|l| l.windows(2))
                    .map(|w| {
                        let (p0, d) = (w[0], w[1] - w[0]);
                        let f =
                            ((*t - p0).dot(d) / d.dot(d).max(f64::MIN_POSITIVE)).clamp(0.0, 1.0);
                        (p0 + d * f).distance(*t)
                    })
                    .fold(f64::INFINITY, f64::min);
                assert!(d <= 1e-5 * k, "{t:?}: {d} from the lobes");
            }
        }
    }
}

/// Two rounds on one wall (row `PF1966`, the crease Boolean of an unequal mitre on the cube
/// `[-20, 20]^3` cut by the cube turned `Ry(23.72 deg) Rx(25.13 deg)`): radius 2 on the edge
/// `x = 20, y = -20`, radius 1.5 on the edge of `y = -20` with the turned cube's top, its axis
/// where the two walls moved in by 1.5 meet, in doubles. The axes cross `R - r` apart up to
/// that rounding, so the pair is the oblique tee or near it: two lobes through the node where the
/// lines of contact cross on the wall, each stating how far it stands and every sample within
/// that of both cylinders. Before, the general path refused it (`Unresolved`, size `7e-6`).
#[test]
fn two_rounds_on_one_wall_meet_in_the_near_oblique_tee() {
    let (a, b) = (25.13_f64.to_radians(), 23.72_f64.to_radians());
    let ((sa, ca), (sb, cb)) = (fmath::sin_cos(a), fmath::sin_cos(b));
    // The turned cube's top, `n . p <= 20`, and the wall `y = -20`.
    let n = Vec3::new(sb * ca, -sa, cb * ca);
    let (big, r) = (2.0, 1.5);
    let y = -20.0 + r;
    let x0 = (20.0 - r - n.y * y) / n.x;
    let d = Vec3::new(0.0, -1.0, 0.0).cross(n);
    let d = d / d.length();
    let o = Point3::new(x0, y, 0.0);
    let round = cylinder(
        [18.0, -18.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        big,
        [-20.0, 20.0],
    );
    let side = Vec3::new(0.0, 1.0, 0.0).cross(d);
    let other = cylinder(
        [o.x, o.y, o.z],
        [d.x, d.y, d.z],
        [side.x, side.y, side.z],
        r,
        [-30.0, 30.0],
    );
    let off = |p: Point3| {
        let on_a = (fmath::hypot(p.x - 18.0, p.y + 18.0) - big).abs();
        let w = p - o;
        let on_b = ((w - d * w.dot(d)).length() - r).abs();
        on_a.max(on_b)
    };
    // Where the lines of contact `x = 18` and the other's cross on the wall.
    let t = (18.0 - o.x) / d.x;
    let node = Point3::new(18.0, -20.0, o.z + d.z * t);
    for (p, q) in [(&round, &other), (&other, &round)] {
        let got = solve(p, q);
        let (curves, points) = pieces(&got);
        assert!(curves.len() >= 2, "{}", curves.len());
        assert_eq!(points.len(), 1);
        assert!(points[0].distance(node) <= 1e-6, "{:?} {node:?}", points[0]);
        for c in curves {
            let stated = c.near.mm();
            assert!(stated <= 1e-6, "{stated}");
            let (t0, t1) = (c.span.min(), c.span.max());
            for i in 0..=2000 {
                let pt = c.curve.point(t0 + (t1 - t0) * f64::from(i) / 2000.0);
                let bar = stated.max(1e-12 * 20.0);
                assert!(off(pt) <= bar, "{pt:?} off by {} past {bar}", off(pt));
            }
        }
    }
}

/// [`tangent_tee`] decides the tee on the input doubles, in either order, as
/// [`intersect`] does (row `PF1004`): the pair it holds for is answered by the nodal
/// quartic; off the class by one rounding of the offset, one of the axis, or with equal
/// radii, it does not hold.
#[test]
fn the_tee_is_decided_before_asking() {
    let cyl = |s: &(Surface, Extent2d)| match s.0 {
        Surface::Cylinder(c) => c,
        _ => unreachable!(),
    };
    let small = cylinder([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 3.0, [-9.0, 9.0]);
    let at = |o: [f64; 3], z: [f64; 3], r: f64| cylinder(o, z, [0.0, 1.0, 0.0], r, [0.0, 20.0]);
    let big = at([-10.0, 2.0, 0.0], [1.0, 0.0, 0.0], 5.0);
    assert!(tangent_tee(&cyl(&small), &cyl(&big)));
    assert!(tangent_tee(&cyl(&big), &cyl(&small)));
    assert!(matches!(
        solve(&small, &big).as_solved(),
        Some(Intersection::Pieces { .. })
    ));
    let off = at([-10.0, 2.0 + f64::EPSILON * 2.0, 0.0], [1.0, 0.0, 0.0], 5.0);
    let tilted = at([-10.0, 2.0, 0.0], [1.0, 0.0, 1e-12], 5.0);
    let equal = at([-10.0, 0.0, 0.0], [1.0, 0.0, 0.0], 3.0);
    for other in [&off, &tilted, &equal] {
        assert!(!tangent_tee(&cyl(&small), &cyl(other)));
        assert!(!tangent_tee(&cyl(other), &cyl(&small)));
    }
}

/// A ball and a post off the class by a rounding are answered by the class's curve, which states how
/// far the section may stand: the opening `sqrt(2 R gap)` of the two branches at the node (row
/// PF9843; before, the general path was asked, and refused a crossing it could not tell from two
/// branches). Truth: where the walls meet at the angle `psi` about the post, `y = r sin psi` and
/// `z^2 = R^2 - y^2 - (d + r cos psi)^2`, `d` the axis's distance. Every point of it stands within
/// what is stated of a sample of the curves, but for the samples' spacing. A gap past
/// the rounding of the ball's radius, or an opening past half the tolerance, is not this closed form's.
#[test]
fn a_ball_and_a_post_near_the_class_state_how_far() {
    let r = 5.0;
    let big = 2.0 * r;
    let s = sphere([0.0; 3], big);
    for (gap, taken) in [
        (1e-15 * r, true),
        (1e-14, true),
        (-1e-14, true),
        // Within the radius' rounding, but opening by more than half the tolerance of 1e-6 here.
        (3e-14, false),
        (1e-12, false),
        (-1e-12, false),
        (1e-9, false),
    ] {
        let d = r + gap;
        let c = cylinder(
            [d, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            r,
            [-3.0 * r, 3.0 * r],
        );
        let got = solve(&s, &c);
        if !taken {
            assert!(matches!(got, Closed::General), "{gap}: {got:?}");
            continue;
        }
        let (curves, points) = pieces(&got);
        assert_eq!((curves.len(), points.len()), (2, 1), "{gap}");
        let n = 100_000;
        let mut line = Vec::new();
        for k in curves {
            let near = k.near.mm();
            let opening = (2.0 * big * (d - r).abs()).sqrt();
            assert!(
                opening <= near && near <= 1e-6,
                "{gap}: {near} for {opening}"
            );
            let (t0, t1) = (k.span.min(), k.span.max());
            line.extend(
                (0..=n).map(|i| k.curve.point(t0 + (t1 - t0) * f64::from(i) / f64::from(n))),
            );
        }
        let near = curves[0].near.mm();
        // Beside the node, where the branches open, and a few places round the post.
        for psi in [1e-8, 1e-7, 1e-6, 1e-5, 1e-3, 0.3, 1.0, 2.0, 3.0] {
            let (sin, cos) = fmath::sin_cos(psi);
            let x = d + r * cos;
            let z2 = big * big - r * r * sin * sin - x * x;
            if z2 < 0.0 {
                continue;
            }
            let p = Point3::new(x, r * sin, z2.sqrt());
            let off = line
                .windows(2)
                .map(|w| to_chord(p, w[0], w[1]))
                .fold(f64::INFINITY, f64::min);
            // The chords are under 2e-3 long, on a radius of 5 at least: they sag by 1e-7 at most.
            assert!(off <= near + 1e-7, "{gap}: {off} past {near} at {psi}");
        }
    }
}

/// How far `p` stands from the chord from `a` to `b`.
fn to_chord(p: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let t = ((p - a).dot(ab) / ab.dot(ab)).clamp(0.0, 1.0);
    p.distance(a + ab * if t.is_finite() { t } else { 0.0 })
}

/// Cylinders near the tee (row `PF1542`): the radius-5 axis off `R - r` by a gap whose
/// opening `sqrt(2 R gap)` is a part of the tolerance. The two lobes and the node are
/// answered, the lobes stating how far they stand, and every sample of them lies within that
/// of both cylinders. Past the tolerance the pair is not this closed form's. An axis turned off
/// square (by `1e-12`, or past the tolerance's share, or by half a radian) at `R - r` exactly is
/// the oblique tee, exact (row `PF1966`; before, a tilt past `tol / R` went to the general
/// path); with a gap too it states how far, the gap's opening over the angle's sine.
#[test]
fn cylinders_near_the_tee_state_how_far() {
    let res = Resolution::new(Length::from_mm(1e-4)).unwrap();
    let none = [Accuracy::ZERO; 2];
    let tol = coincident(res, none[0], none[1]).mm();
    let (big, r) = (5.0, 3.0);
    let small = cylinder([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r, [-9.0, 9.0]);
    let gap = |part: f64| part.signum() * (part * tol) * (part * tol) / (2.0 * big);
    for (gap_part, tilt, built) in [
        (0.3, 0.0, true),
        (-0.3, 0.0, true),
        (0.0, 0.3 * tol / big, true),
        (0.0, 1e-12, true),
        (0.2, 0.2 * tol / big, true),
        (1.5, 0.0, false),
        (0.0, 1.5 * tol / big, true),
        (0.0, 0.5, true),
        (0.3, 0.5, true),
        (-0.3, 0.5, true),
        (0.8, 0.0, false),
        (-0.8, 0.0, false),
        (1.5, 0.5, false),
    ] {
        let axis = Vec3::new(1.0, 0.0, tilt);
        let other = cylinder(
            [-10.0, 2.0 + gap(gap_part), 0.0],
            [1.0, 0.0, tilt],
            [0.0, 1.0, 0.0],
            big,
            [0.0, 20.0],
        );
        let o = Point3::new(-10.0, 2.0 + gap(gap_part), 0.0);
        let off_big = |p: Point3| {
            let w = p - o;
            let along = w.dot(axis) / axis.dot(axis);
            ((w - axis * along).length() - big).abs()
        };
        let off_small = |p: Point3| (fmath::hypot(p.x, p.y) - r).abs();
        let what = format!("{gap_part} {tilt}");
        for (a, b) in [(&small, &other), (&other, &small)] {
            let got = intersect(&a.0, &a.1, &b.0, &b.1, none, res);
            if !built {
                assert!(matches!(got, Closed::General), "{what}: {got:?}");
                continue;
            }
            let (curves, points) = pieces(&got);
            // Turned by half a radian one lobe runs out of the larger's extent: cut there.
            let lobes = if tilt < 0.4 { 2 } else { 3 };
            assert_eq!((curves.len(), points.len()), (lobes, 1), "{what}");
            for c in curves {
                let stated = c.near.mm();
                let exact = gap_part == 0.0;
                if exact {
                    assert_eq!(stated, 0.0, "{what}");
                } else {
                    // Even obliquely the gap opens by at most half the tolerance here.
                    // Charging the full opening and the missing arc together exceeds it.
                    assert!(stated > 0.0 && stated <= 0.5 * tol, "{what}: {stated}");
                }
                if tilt == 0.0 {
                    // At height h = y + r the true section has x² = h (2r - h)
                    // and z² = (h - g) (2R + g - h). Squared distance from
                    // (0, g - r, 0) is h (2r - h) + 2R (h - g), increasing on
                    // [max(g, 0), 2r] since R > r. Read g from the input axes.
                    let g = o.y - (big - r);
                    let h = g.max(0.0);
                    let d = (h * (2.0 * r - h) + 2.0 * big * (h - g)).sqrt();
                    let node = Point3::new(0.0, g - r, 0.0);
                    assert!(points[0].distance(node) <= 1e-12 * big);
                    assert!(d <= stated, "{what}: node distance {d} past {stated}");
                }
                let bar = if exact { 1e-12 * big } else { stated };
                let (t0, t1) = (c.span.min(), c.span.max());
                for i in 0..=2000 {
                    let p = c.curve.point(t0 + (t1 - t0) * f64::from(i) / 2000.0);
                    let off = off_big(p).max(off_small(p));
                    assert!(off <= bar, "{what}: {p:?} off by {off} past {bar}");
                }
            }
        }
    }
}

/// A cylinder shorter than the curve's height: each lobe is cut at the cylinder's ends, the
/// pieces inside its extent only; the node stays.
#[test]
fn clipped_to_the_extents() {
    let a = 5.0;
    let t = viviani(a).unwrap();
    let [s, c] = viviani_pair(a, a);
    let r = solve(&s, &c);
    let (curves, points) = pieces(&r);
    assert_eq!(points.len(), 1);
    // Each lobe's middle (z = -+2a) is cut away: two pieces per lobe, from the node to
    // the height `+-a`.
    assert_eq!(curves.len(), 4);
    for c in curves {
        let (t0, t1) = (c.span.min(), c.span.max());
        for i in 0..=100 {
            let p = c.curve.point(t0 + (t1 - t0) * f64::from(i) / 100.0);
            assert!(p.z.abs() <= a + 1e-9, "{p:?}");
            assert!(t.residual(p3(p)) <= 1e-12 * a);
        }
        let ends = [c.curve.point(t0), c.curve.point(t1)];
        let at_node = ends
            .iter()
            .filter(|e| e.distance(points[0]) <= 1e-9)
            .count();
        let at_rim = ends
            .iter()
            .filter(|e| (e.z.abs() - a).abs() <= 1e-9)
            .count();
        assert_eq!((at_node, at_rim), (1, 1), "{ends:?}");
    }
}

/// The ring torus of radii `[big, small]` at `f`, whole, or its tube between the angles `tube`.
fn ring(f: Frame, [big, small]: [f64; 2], tube: [f64; 2]) -> (Surface, Extent2d) {
    let [big, small] = [big, small].map(Length::from_mm);
    let t = Torus::new(f, big, small, Sense::Forward).unwrap();
    let (lo, hi) = (
        t.from_step(Point2::new(0.0, tube[0])),
        t.from_step(Point2::new(TAU, tube[1])),
    );
    (
        Surface::Torus(t),
        Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap(),
    )
}

const WHOLE: [f64; 2] = [0.0, TAU];

fn flat(f: Frame, half: f64) -> (Surface, Extent2d) {
    (
        Surface::Plane(Plane::new(f)),
        Extent2d::from_bounds(-half, -half, half, half).unwrap(),
    )
}

/// The plane `y = d` of the world, its normal along `+y`.
fn upright(d: f64, half: f64) -> (Surface, Extent2d) {
    flat(frame([0.0, d, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]), half)
}

/// A plane touching the inner equator to the bit, on both sides of the axis, both operand
/// orders, for a lemniscate (`R = 2r`), a slim and a fat tube: the figure of eight, exact.
#[test]
fn a_plane_touching_a_ring_toruss_inner_equator() {
    for k in [1.0, 1000.0] {
        for radii in [[10.0, 5.0], [23.0, 2.0], [10.0, 7.5]] {
            let [big, small] = radii.map(|r| r * k);
            let torus = ring(
                frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                [big, small],
                WHOLE,
            );
            for d in [big - small, small - big] {
                let plane = upright(d, 4.0 * big);
                let t = torus_plane_parallel(big, small, d).unwrap();
                let mut swapped = t.clone();
                core::mem::swap(&mut swapped.a, &mut swapped.b);
                for (r, t) in [
                    (solve(&torus, &plane), &t),
                    (solve(&plane, &torus), &swapped),
                ] {
                    check(&r, t, big, 2);
                    let (curves, _) = pieces(&r);
                    assert!(curves.iter().all(|c| c.near == Length::ZERO));
                }
            }
        }
    }
}

/// A tube of which only a part is the face's: the eight is cut at the tube's two circles,
/// wherever they cross it, and what is left runs from the node to them.
#[test]
fn a_part_of_the_tube_cuts_the_eight() {
    let (big, small) = (10.0, 4.0);
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let plane = upright(big - small, 40.0);
    let pi = 0.5 * TAU;
    // The half turns of tube above the node's height and to either side of it.
    for (tube, lobes) in [
        ([pi, pi + 1.2], 2),
        ([pi, pi + 2.6], 2),
        ([pi - 0.4, pi + 2.0], 4),
    ] {
        let r = solve(&ring(f, [big, small], tube), &plane);
        let (curves, points) = pieces(&r);
        assert_eq!((curves.len(), points.len()), (lobes, 1), "{tube:?}");
        for c in curves {
            let (t0, t1) = (c.span.min(), c.span.max());
            let mut far = 0.0_f64;
            for i in 0..=200 {
                let p = c.curve.point(t0 + (t1 - t0) * f64::from(i) / 200.0);
                let out = fmath::hypot(p.x, p.y) - big;
                let turn = fmath::atan2(p.z, out).rem_euclid(TAU);
                // At the node the angle is read from rounding.
                if p.distance(points[0]) > 1e-6 {
                    assert!((tube[0] - 1e-7..=tube[1] + 1e-7).contains(&turn), "{turn}");
                }
                far = far.max((turn - pi).abs());
            }
            let side = [pi - tube[0], tube[1] - pi];
            assert!(
                side.iter().any(|s| (s - far).abs() <= 1e-6),
                "{tube:?}: a piece reaches {far}"
            );
        }
    }
}

/// A plane off a torus at the origin about `z` and the true section, in closed form: at the
/// tube angle `psi` the meridian circle's point at `theta` from the plane's side is on it where
/// `(R + r cos psi) s cos theta + r sin psi nz = at`.
struct Section {
    radii: [f64; 2],
    at: f64,
    nz: f64,
}

impl Section {
    fn normal(&self) -> Vec3 {
        Vec3::new(0.0, (1.0 - self.nz * self.nz).sqrt(), self.nz)
    }

    fn point(&self, psi: f64, side: f64) -> Option<Point3> {
        let [big, small] = self.radii;
        let (sn, cs) = fmath::sin_cos(psi);
        let (rho, z) = (big + small * cs, small * sn);
        let y = (self.at - z * self.nz) / self.normal().y;
        let x2 = (rho - y) * (rho + y);
        (x2 >= 0.0).then(|| Point3::new(side * x2.sqrt(), y, z))
    }

    /// The section's point near the node at `x` from it across the axis, above or below.
    fn beside(&self, x: f64, side: f64) -> Option<Point3> {
        let [big, small] = self.radii;
        let mut z = 0.0;
        for _ in 0..4 {
            let y = (self.at - z * self.nz) / self.normal().y;
            let out = fmath::hypot(x, y) - (big - small);
            z = side * (out * (2.0 * small - out)).max(0.0).sqrt();
            if out < 0.0 {
                return None;
            }
        }
        let y = (self.at - z * self.nz) / self.normal().y;
        Some(Point3::new(x, y, z))
    }

    /// The distance of `p` from the section away from the node: steps onto the plane and the
    /// torus together, by their gradients.
    fn off(&self, p: Point3) -> f64 {
        let ([big, small], n) = (self.radii, self.normal());
        let mut q = p;
        for _ in 0..6 {
            let rho = fmath::hypot(q.x, q.y);
            let tube = fmath::hypot(rho - big, q.z);
            let g = Vec3::new(
                q.x / rho * (rho - big) / tube,
                q.y / rho * (rho - big) / tube,
                q.z / tube,
            );
            let (a, b) = (small - tube, self.at - n.dot(q.to_vec()));
            let c = g.dot(n);
            let det = 1.0 - c * c;
            q = q + g * ((a - c * b) / det) + n * ((b - c * a) / det);
        }
        p.distance(q)
    }
}

/// Planes about the touch by less than the tolerance allows: the eight, its stated distance
/// holding the measured one and no more than a few times it; by more: the general path's.
/// Either side of the touch, leaning or not, both operand orders, in place and turned and
/// moved.
#[test]
fn a_plane_near_the_inner_equator_states_how_far() {
    let res = Resolution::new(Length::from_mm(1e-4)).unwrap();
    let none = [Accuracy::ZERO; 2];
    let tol = coincident(res, none[0], none[1]).mm();
    let placed = [
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        frame([31.0, -17.0, 5.5], [2.0, -1.0, 3.0], [1.0, 5.0, 1.0]),
    ];
    for radii in [[23.0_f64, 2.0], [10.0, 5.0], [10.0, 7.5]] {
        let [big, small] = radii;
        let inner = big - small;
        // The plane's distance past the touch whose opening is `part` of the tolerance.
        let gap = |part: f64| (part * tol) * (part * tol) / (2.0 * inner.max(small));
        for (side, part, lean) in [
            (1.0, 0.95, 0.0),
            (-1.0, 0.95, 0.0),
            (1.0, 0.3, 0.0),
            (-1.0, 0.3, 0.0),
            (1.0, 0.5, 0.2),
            (-1.0, 0.5, 0.2),
            (1.0, 0.0, 0.9),
            (1.0, 1.05, 0.0),
            (-1.0, 1.05, 0.0),
            (1.0, 0.0, 1.1),
        ] {
            let nz = lean * tol / (2.0 * small);
            let s = Section {
                radii,
                at: (1.0 - nz * nz).sqrt() * big - small + side * gap(part),
                nz,
            };
            let n = s.normal();
            for f in placed {
                let out = |v: Vec3| *f.x() * v.x + *f.y() * v.y + *f.z() * v.z;
                let x = out(Vec3::new(1.0, 0.0, 0.0));
                let own = Frame::new(f.origin() + out(n) * s.at, out(n), x).unwrap();
                let (torus, plane) = (ring(f, radii, WHOLE), flat(own, 4.0 * big));
                let what = format!("{radii:?} {side} {part} {lean}");
                for (a, b) in [(&torus, &plane), (&plane, &torus)] {
                    let r = intersect(&a.0, &a.1, &b.0, &b.1, none, res);
                    if part + lean > 1.0 {
                        assert!(matches!(r, Closed::General), "{what}: {r:?}");
                        continue;
                    }
                    let (curves, points) = pieces(&r);
                    assert_eq!((curves.len(), points.len()), (2, 1), "{what}");
                    let stated = curves[0].near.mm();
                    assert!(stated > 0.0 && stated <= tol, "{what}: {stated}");
                    let back = |p: Point3| {
                        let w = p - f.origin();
                        Point3::new(w.dot(*f.x()), w.dot(*f.y()), w.dot(*f.z()))
                    };
                    let node = back(points[0]);
                    let far = measured(&s, curves, &back, node);
                    // The dense points stand for the section to a thousandth of the opening.
                    assert!(far <= 1.002 * stated, "{what}: {far} past {stated}");
                    // Past the touch the branches open along the axis, short of it across; the
                    // bound is the wider of the two.
                    if lean == 0.0 {
                        let reach = if side > 0.0 { small } else { inner };
                        let opening = (2.0 * reach * gap(part)).sqrt();
                        assert!(far >= 0.99 * opening, "{what}: {far} of {opening}");
                        assert!(stated <= 1.01 * part * tol, "{what}: {stated}");
                    }
                }
            }
        }
    }
}

/// The most the curves stand off the section: within `NEAR` of the node against dense points of
/// it, and these against dense points of the curves; elsewhere by [`Section::off`].
fn measured(
    s: &Section,
    curves: &[IntersectionCurve],
    back: &dyn Fn(Point3) -> Point3,
    node: Point3,
) -> f64 {
    const NEAR: f64 = 1e-3;
    let small = s.radii[1];
    let (mut far, mut close) = (0.0_f64, Vec::new());
    for c in curves {
        let (t0, t1) = (c.span.min(), c.span.max());
        for i in 0..=2000 {
            let p = back(c.curve.point(t0 + (t1 - t0) * f64::from(i) / 2000.0));
            if p.distance(node) > NEAR {
                far = far.max(s.off(p));
            }
        }
        // Each end of a lobe, graded towards the node; the speed there is below 100 a unit.
        for (end, towards) in [(t0, 1.0), (t1, -1.0)] {
            for i in 0..=1500 {
                let p = back(c.curve.point(end + towards * 2e-7 * f64::from(i)));
                close.push(p);
            }
            let mut h = 3e-4;
            while back(c.curve.point(end + towards * h)).distance(node) < NEAR {
                close.push(back(c.curve.point(end + towards * h)));
                h += 2e-7;
            }
        }
    }
    let mut truth = Vec::new();
    for side in [-1.0, 1.0] {
        for i in -1000..=1000 {
            let psi = 0.5 * TAU + 2.0 * NEAR / small * f64::from(i) / 1000.0;
            truth.extend(s.point(psi, side));
            truth.extend(s.beside(2.0 * NEAR * f64::from(i) / 1000.0, side));
        }
    }
    let off = |from: &[Point3], to: &[Point3]| {
        from.iter()
            .filter(|p| p.distance(node) <= NEAR)
            .step_by(37)
            .map(|p| {
                to.iter()
                    .map(|q| p.distance(*q))
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max)
    };
    far.max(off(&close, &truth)).max(off(&truth, &close))
}

/// The cylinders share an internal tangent, but the two radii are
/// close enough that cancelling the large cosine terms lost the
/// weight of each end control during conversion to Bernstein form.
#[test]
fn close_cylinder_radii_keep_the_two_lobes() {
    let d = 1. / 32768.;
    let small = cylinder([0.; 3], [0., 0., 1.], [1., 0., 0.], 4., [-10., 10.]);
    let big = cylinder([0., d, 0.], [1., 0., 0.], [0., 1., 0.], 4. + d, [-10., 10.]);
    for result in [solve(&small, &big), solve(&big, &small)] {
        let (curves, points) = pieces(&result);
        assert_eq!(curves.len(), 2);
        assert_eq!(points.len(), 1);
        for c in curves {
            assert!(matches!(c.curve, Curve::Nurbs(_)));
            assert_eq!(c.near, Length::ZERO);
            for i in 0..=4096 {
                let t = c.span.min() + (c.span.max() - c.span.min()) * f64::from(i) / 4096.;
                let p = c.curve.point(t);
                assert!((p.x * p.x + p.y * p.y - 16.).abs() < 1e-10);
                let y = p.y - d;
                assert!((y * y + p.z * p.z - (4. + d) * (4. + d)).abs() < 1e-10);
            }
        }
    }
}

/// A ring torus whose hole is small beside it keeps its two lobes: the weight at a lobe's
/// middle is the hole's radius `d`, which is not made as the difference of two radii.
#[test]
fn a_torus_with_a_small_hole_keeps_the_two_lobes() {
    for d in [1.0 / 1024.0, 1.0 / 1_048_576.0, 1.0 / 1_073_741_824.0] {
        let [big, small] = [4.0, 4.0 - d];
        let up = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let (torus, wall) = (ring(up, [big, small], WHOLE), upright(d, 20.0));
        for result in [solve(&torus, &wall), solve(&wall, &torus)] {
            let (curves, points) = pieces(&result);
            assert_eq!((curves.len(), points.len()), (2, 1), "{d}");
            for c in curves {
                assert_eq!(c.near, Length::ZERO);
                for i in 0..=4096 {
                    let t = c.span.min() + (c.span.max() - c.span.min()) * f64::from(i) / 4096.0;
                    let p = c.curve.point(t);
                    let rho = (p.x * p.x + p.y * p.y).sqrt() - big;
                    let off = (rho * rho + p.z * p.z).sqrt() - small;
                    assert!(
                        (p.y - d).abs() < 1e-14 && off.abs() < 1e-10,
                        "{d} {t} {off}"
                    );
                }
            }
        }
    }
}

/// What a curve beside the tee states covers the rounding of the lobe it is, not of the same lobe
/// run the other way: at slanted axes the two ends' weights differ and each way is made from its
/// own first end. Both orders, so that each lobe is returned both ways.
#[test]
fn a_near_tees_curves_state_their_own_rounding() {
    let (r, off_axis) = (3.0, 1.5e-5);
    let z = Vec3::new(fmath::cos(0.7), 0.0, fmath::sin(0.7));
    let axes = [
        (Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)),
        (Point3::new(0.0, off_axis, 0.0), z),
    ];
    let made = |(o, z): (Point3, Vec3), r: f64| {
        let (o, z) = ([o.x, o.y, o.z], [z.x, z.y, z.z]);
        cylinder(o, z, [0.0, 1.0, 0.0], r, [-10.0, 10.0])
    };
    let small = made(axes[0], r);
    let large = made(axes[1], r + off_axis);
    // the form is of the larger first
    let read = |(s, _): &(Surface, Extent2d)| {
        let Surface::Cylinder(c) = s else {
            panic!("{s:?}")
        };
        (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm())
    };
    let ((ob, zb, rb), (oa, za, ra)) = (read(&small), read(&large));
    let (tol, axes) = (1e-5, [(oa, za), (ob, zb)]);
    let (triple, near) = super::near_tee(axes, ra, rb, tol).unwrap();
    let (trig, _) = super::crossing_form(axes, ra, rb, &triple);
    let tol_of = Resolution::new(Length::from_mm(tol)).unwrap();
    let mut ways = [false; 2];
    for (x, y) in [(&small, &large), (&large, &small)] {
        let answer = intersect(&x.0, &x.1, &y.0, &y.1, [Accuracy::ZERO; 2], tol_of);
        let (curves, _) = pieces(&answer);
        assert_eq!(curves.len(), 2);
        for c in curves {
            let Curve::Nurbs(n) = &c.curve else {
                panic!("{c:?}")
            };
            let mut found = 0;
            for (second, flip) in [(false, false), (false, true), (true, false), (true, true)] {
                let (own, off, _) = super::lobe(&trig, second, flip, tol).unwrap();
                let (_, other, _) = super::lobe(&trig, second, !flip, tol).unwrap();
                if own.points() == n.points() && own.weights() == n.weights() {
                    found += 1;
                    ways[usize::from(flip)] = true;
                    assert!((off - other).abs() > 1e-13, "{off:e} {other:e}");
                    assert!(
                        c.near.mm() >= near + off,
                        "{:e} {near:e} {off:e}",
                        c.near.mm()
                    );
                }
            }
            assert_eq!(found, 1);
        }
    }
    assert_eq!(ways, [true; 2]);
}

/// A point of the section of a cylinder of radius `big` and one of radius `r` near their tee
/// (row `PF9643`), whose axes make an angle of cosine `k` and stand `big - r + gap` apart: at
/// `psi` round the smaller one, on the branch `side` (1 or -1), from the node along the common
/// perpendicular, across it and along the smaller one's axis. `None` where the smaller cylinder
/// stands outside the larger one at `psi`. `gap = 0` is the tee.
fn section_at([big, r, k, gap]: [f64; 4], psi: f64, side: f64) -> Option<Point3> {
    let half = fmath::sin(0.5 * psi);
    let (v, z) = (2.0 * r * half * half, r * fmath::sin(psi));
    let y2 = (v - gap) * (2.0 * big - v + gap);
    let along = (k * z + side * y2.max(0.0).sqrt()) / (1.0 - k * k).sqrt();
    (y2 >= 0.0).then_some(Point3::new(gap - v, z, along))
}

/// How far `p` is from the branch `side` of the section [`section_at`] gives, from a scan of the
/// angles `grid` and a narrowing beside the best of them.
fn off_section(of: [f64; 4], side: f64, p: Point3, grid: &[f64]) -> f64 {
    let far = |psi: f64| section_at(of, psi, side).map_or(f64::MAX, |q| q.distance(p));
    let at = (0..grid.len())
        .min_by(|&i, &j| far(grid[i]).total_cmp(&far(grid[j])))
        .unwrap();
    let mut lo = grid[at.saturating_sub(1)];
    let mut hi = grid[(at + 1).min(grid.len() - 1)];
    let best = far(grid[at]);
    for _ in 0..40 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if far(a) <= far(b) { hi = b } else { lo = a }
    }
    best.min(far(0.5 * (lo + hi)))
}

/// What the curves of two cylinders near the tee state holds both ways: no point of the true
/// section is farther than that from the tee's curve, nor the other way about. At square axes
/// it is `sqrt(R / r)` of the distance found, so no wider than the radii make it. Radii nearly
/// equal, middling and far apart, axes square and oblique to both sides, the gap to both sides,
/// the pair in both orders. Each branch is measured against itself, and the farther of the two
/// against every record, of either order and either curve.
#[test]
fn near_the_tee_no_point_stands_farther_than_stated() {
    let res = Resolution::new(Length::from_mm(1e-2)).unwrap();
    let none = [Accuracy::ZERO; 2];
    let tol = coincident(res, none[0], none[1]).mm();
    let big = 5.0_f64;
    for r in [4.0_f64, 3.0, 0.5] {
        for k in [0.0_f64, 0.5, -0.5, 0.9] {
            for sign in [1.0, -1.0] {
                let s = (1.0 - k * k).sqrt();
                let gap = sign * (0.2 * tol * s) * (0.2 * tol * s) / (2.0 * big);
                let what = format!("r {r} cosine {k} gap {gap:e}");
                let thin = cylinder([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r, [-60.0, 60.0]);
                let axis = Vec3::new(s, 0.0, k);
                let o = Point3::new(0.0, big - r + gap, 0.0) - axis * 60.0;
                let wide = cylinder(p3(o), [s, 0.0, k], [0.0, 1.0, 0.0], big, [0.0, 120.0]);
                let mut stated = Vec::new();
                for (a, b) in [(&thin, &wide), (&wide, &thin)] {
                    let got = intersect(&a.0, &a.1, &b.0, &b.1, none, res);
                    let (curves, points) = pieces(&got);
                    assert_eq!((curves.len(), points.len()), (2, 1), "{what}");
                    stated.extend(curves.iter().map(|c| c.near.mm()));
                }
                // the angles gather at the end of the missing arc
                let arc = 2.0 * fmath::asin((0.5 * gap.abs() / r).sqrt());
                let mut grid = vec![0.0];
                for i in 0..=150 {
                    let t = f64::from(i) / 150.0;
                    let out = arc * fmath::exp(t * fmath::ln(core::f64::consts::PI / arc));
                    for psi in [arc * t, arc * (1.0 + 1e-3 * t * t), out] {
                        grid.extend([psi, -psi]);
                    }
                }
                grid.sort_by(f64::total_cmp);
                let (near, tee) = ([big, r, k, gap], [big, r, k, 0.0]);
                let mut off = 0.0_f64;
                for &psi in grid.iter().step_by(7).chain([&0.0, &arc, &-arc]) {
                    for side in [1.0, -1.0] {
                        for (from, to) in [(near, tee), (tee, near)] {
                            if let Some(p) = section_at(from, psi, side) {
                                off = off.max(off_section(to, side, p, &grid));
                            }
                        }
                    }
                }
                for record in stated {
                    assert!(off <= record, "{what}: {off:e} past the stated {record:e}");
                    if k == 0.0 {
                        let widest = 1.01 * off * (big / r).sqrt();
                        assert!(record <= widest, "{what}: {record:e} for {off:e}");
                    }
                }
            }
        }
    }
}

/// A thin rod nearly along a thick one, the gap at 95 parts in a hundred of the largest whose
/// opening and way round the missing arc fit the tolerance together: the closed form takes it
/// and states less. (Both parts of the shift taken at the larger radius give 1.07 tolerances
/// here, and the pair was refused.)
#[test]
fn a_thin_rod_far_off_square_keeps_the_closed_form() {
    let res = Resolution::new(Length::from_mm(1e-4)).unwrap();
    let none = [Accuracy::ZERO; 2];
    let tol = coincident(res, none[0], none[1]).mm();
    let (big, r, k) = (5.0_f64, 0.1_f64, 0.99_f64);
    let s = (1.0 - k * k).sqrt();
    let per_root = (2.0 * big).sqrt() / s + (5.0 * r).sqrt() * (1.0 + k / s);
    let gap = (0.95 * tol / per_root) * (0.95 * tol / per_root);
    let thin = cylinder([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r, [-60.0, 60.0]);
    let o = Point3::new(0.0, big - r + gap, 0.0) - Vec3::new(s, 0.0, k) * 60.0;
    let wide = cylinder(p3(o), [s, 0.0, k], [0.0, 1.0, 0.0], big, [0.0, 120.0]);
    for (a, b) in [(&thin, &wide), (&wide, &thin)] {
        let got = intersect(&a.0, &a.1, &b.0, &b.1, none, res);
        let (curves, points) = pieces(&got);
        assert_eq!((curves.len(), points.len()), (2, 1));
        for c in curves {
            assert!(
                c.near.mm() > 0.0 && c.near.mm() <= 0.85 * tol,
                "{:?}",
                c.near
            );
        }
    }
}

/// `v` in the frame of the axes `x`, `y`, `z` about `o`.
fn placed(o: [f64; 3], [x, y, z]: [Vec3; 3], [a, b, c]: [f64; 3]) -> [f64; 3] {
    p3(Point3::new(o[0], o[1], o[2]) + x * a + y * b + z * c)
}

/// The world's axes, as they stand and turned (by the 3-4-5 and 7-24-25 triangles).
fn ways() -> [[Vec3; 3]; 2] {
    [
        [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ],
        [
            Vec3::new(0.6, 0.8, 0.0),
            Vec3::new(-0.224, 0.168, 0.96),
            Vec3::new(0.768, -0.576, 0.28),
        ],
    ]
}

/// The ball of `big` about `o` and the rod of `r` along the third axis of `way` whose axis stands
/// `big - r` from `o` along the first, moved by `by`.
fn near_touch(
    [big, r]: [f64; 2],
    o: [f64; 3],
    way: [Vec3; 3],
    by: [f64; 3],
) -> [(Surface, Extent2d); 2] {
    let at = placed(o, way, [big - r + by[0], by[1], by[2]]);
    let (mut s, se) = sphere(o, big);
    if let Surface::Sphere(x) = &mut s {
        *x = Sphere::new(frame(o, v3(way[2]), v3(way[0])), x.radius(), x.sense()).unwrap();
    }
    let h = 3.0 * big;
    let rod = cylinder(at, v3(way[2]), v3(way[0]), r, [-h, h]);
    [(s, se), rod]
}

/// A ball and a rod a rounding or more off touching inside it (row `PF10173`), both ways off, along
/// each of the pair's axes, as they stand, turned and far out. Where the pair is answered:
/// each point of a lobe is within what the lobe states of the section's point at its angle about the
/// rod, worked out in the pair's own frame; the lobes leave out only a ball about the node, and in
/// it the walls stand within the tolerance of each other. Where it is not, the closed forms
/// leave the pair to the general path as before.
#[test]
fn a_ball_and_a_rod_near_the_node_state_how_far() {
    let tol = coincident(res(), acc()[0], acc()[1]).mm();
    let (mut answered, mut left) = (0, 0);
    for [big, r] in [[10.0, 5.0], [10.0, 9.0], [10.0, 1.0], [10_000.0, 5000.0]] {
        for (o, way) in [
            ([0.0; 3], ways()[0]),
            ([0.0; 3], ways()[1]),
            ([1000.0, -2000.0, 500.0], ways()[1]),
        ] {
            for k in 0..=12 {
                for (axis, sign) in [(0, 1.0), (0, -1.0), (1, 1.0), (2, 1.0)] {
                    let mut by = [0.0; 3];
                    by[axis] = sign * 1e-12 * fmath::powf(10.0, 0.5 * f64::from(k));
                    let [s, c] = near_touch([big, r], o, way, by);
                    let near = near_node(&s.0, &s.1, &c.0, &c.1, acc(), res());
                    let (Surface::Sphere(ball), Surface::Cylinder(rod)) = (&s.0, &c.0) else {
                        panic!()
                    };
                    // The axis's place as stored, seen from the centre: exact differences.
                    let (centre, z) = (ball.frame().origin(), rod.frame().z().as_vec());
                    let w = rod.frame().origin() - centre;
                    let foot = w - z * w.dot(z);
                    let gap = foot.length() - (big - r);
                    let Some(near) = near else {
                        left += 1;
                        continue;
                    };
                    answered += 1;
                    let x = foot / foot.length();
                    let y = z.cross(x);
                    let (touch, within) = (near.touch, near.within.mm());
                    let near = Closed::Solved(near.answer);
                    let (curves, points) = pieces(&near);
                    assert_eq!((curves.len(), points.len()), (2, 1), "{big} {r} {by:?}");
                    // What the frame above is rounded by.
                    let slack = 1e-15 * (big + centre.to_vec().length()) * 16.0;
                    for l in curves {
                        let stated = l.near.mm();
                        let ends = [l.span.min(), l.span.max()].map(|t| l.curve.point(t));
                        assert!(stated > 0.0 && stated <= tol, "{stated}");
                        let (t0, t1) = (l.span.min(), l.span.max());
                        for i in 0..=400 {
                            // Closer together toward the node, where the two part.
                            let u = f64::from(i) / 200.0 - 1.0;
                            let u = u * u * u;
                            let t = 0.5 * ((t0 + t1) + (t1 - t0) * u);
                            let q = l.curve.point(t.clamp(t0, t1)) - centre;
                            let [a, b, h] = [q.dot(x), q.dot(y), q.dot(z)];
                            let psi = fmath::atan2(b, a - (big - r));
                            let half = fmath::sin(0.5 * psi);
                            let d = big - r;
                            // `Z^2`, the node's part taken out before anything is rounded.
                            let above = 4.0 * d * r * half * half
                                - gap * (2.0 * d + gap)
                                - 2.0 * gap * r * fmath::cos(psi);
                            assert!(above > 0.0, "{big} {r} {by:?}: none at {psi}");
                            let z_at = above.sqrt() * h.signum();
                            let (sn, cs) = (fmath::sin(psi), fmath::cos(psi));
                            let off = Vec3::new(d + gap + r * cs - a, r * sn - b, z_at - h);
                            assert!(
                                off.length() <= stated + slack,
                                "{big} {r} {by:?}: {} past the stated {stated}",
                                off.length()
                            );
                        }
                        // The section between the lobe's ends and the node stays in the ball
                        // the answer gives.
                        for i in 0..=200 {
                            let p = ends[0] - centre;
                            let end = fmath::atan2(p.dot(y), p.dot(x) - (big - r));
                            let psi = end * f64::from(i) / 200.0;
                            let (sn, cs) = (fmath::sin(0.5 * psi), fmath::cos(psi));
                            let d = big - r;
                            let above =
                                4.0 * d * r * sn * sn - gap * (2.0 * d + gap + 2.0 * r * cs);
                            if above >= 0.0 {
                                let q = centre
                                    + x * (d + gap + r * cs)
                                    + y * (r * fmath::sin(psi))
                                    + z * above.sqrt();
                                let from = q.distance(touch);
                                assert!(from <= within + slack, "{from} {within}");
                            }
                        }
                        // The ball left out, and the walls in it.
                        for p in ends {
                            let rho = p.distance(points[0]);
                            assert!(touch == points[0] && rho <= within, "{rho} {within}");
                            assert!(rho * 16.0 <= r.min(big - r) * 1.01, "{rho}");
                            let apart = gap.abs() + rho * rho / r;
                            assert!(apart <= tol, "{big} {r} {by:?}: {apart} apart at {rho}");
                        }
                    }
                }
            }
        }
    }
    assert!(answered > 100 && left > 100, "{answered} {left}");
}

/// The near reading is asked by name and leaves every other pair: the exact touch, an axis past
/// what the touch is proved for on either side, and a rod wider than the ball.
#[test]
fn only_a_ball_and_a_rod_near_the_node_are_read_so() {
    let ask = |[s, c]: [(Surface, Extent2d); 2]| {
        let there = near_node(&s.0, &s.1, &c.0, &c.1, acc(), res());
        let back = near_node(&c.0, &c.1, &s.0, &s.1, acc(), res());
        assert_eq!(there.is_some(), back.is_some());
        there.is_some()
    };
    let of = |g: f64| near_touch([10.0, 5.0], [0.0; 3], ways()[0], [g, 0.0, 0.0]);
    assert!(!ask(of(0.0)));
    assert!(matches!(
        intersect(
            &of(0.0)[0].0,
            &of(0.0)[0].1,
            &of(0.0)[1].0,
            &of(0.0)[1].1,
            acc(),
            res()
        ),
        Closed::Solved(_)
    ));
    for g in [1e-14, -1e-14, 1e-13, -1e-13] {
        assert!(ask(of(g)), "{g}");
    }
    for g in [1e-8, -1e-8, 1e-7, -1e-7, 1e-6, -1e-6, 1e-3, -1e-3] {
        assert!(!ask(of(g)), "{g}");
    }
    assert!(!ask(near_touch(
        [5.0, 10.0],
        [0.0; 3],
        ways()[0],
        [1e-14, 0.0, 0.0]
    )));
}

/// The upright cylinder stops at z = ±5. On each lobe the height goes
/// from zero to one extremum, through zero to the other, then back to
/// the node. Clipping therefore keeps three pieces per lobe.
#[test]
fn thin_tee_clips_both_sides_of_each_lobe() {
    let gap = 1.0 / 65536.0;
    let a = cylinder([0.; 3], [0., 0., 1.], [1., 0., 0.], 10., [-5., 5.]);
    let b = cylinder(
        [0., -gap, 0.],
        [1., 0., 0.],
        [0., 1., 0.],
        10. - gap,
        [-40., 40.],
    );
    for answer in [solve(&a, &b), solve(&b, &a)] {
        let (curves, points) = pieces(&answer);
        let [node] = points[..] else {
            panic!("{points:?}")
        };
        assert!(node.distance(Point3::new(0., -10., 0.)) < 1e-10);
        assert_eq!(curves.len(), 6);
        let mut ends = [0; 3];
        for c in curves {
            let (lo, hi) = (c.span.min(), c.span.max());
            for p in [c.curve.point(lo), c.curve.point(hi)] {
                if p.distance(node) < 1e-9 {
                    ends[0] += 1;
                } else {
                    assert!((p.z.abs() - 5.).abs() < 1e-9, "{p:?}");
                    ends[if p.z > 0. { 1 } else { 2 }] += 1;
                }
            }
            for i in 0..=32 {
                let p = c.curve.point(lo + (hi - lo) * f64::from(i) / 32.);
                assert!(p.z.abs() <= 5. + 1e-9, "{p:?}");
                assert!((p.x * p.x + p.y * p.y - 100.).abs() < 1e-9, "{p:?}");
                let r = 10. - gap;
                assert!(
                    ((p.y + gap) * (p.y + gap) + p.z * p.z - r * r).abs() < 1e-9,
                    "{p:?}"
                );
            }
        }
        assert_eq!(ends, [4, 4, 4]);
    }
}
