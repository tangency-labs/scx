// Written for solidcorex. Apache-2.0.
//! The curved pairs off one axis (research 73 §4.2): parallel cylinders, two cylinders of one
//! radius whose axes meet, the Miller-Goldman cylinder and cone pairs, and a torus's
//! Villarceau planes. Each is held to SM0's truth (`scx_testkit::ssi_truth`) where it has one
//! (curves, nodes, touches), under rigid motions, and every pair to the surfaces' implicit
//! forms: every answer's point lies on both, and every point where a generator of the first
//! meets the second inside both extents lies on an answer's piece. Each form is also pushed
//! across its critical values: a solved answer within the tolerance, `General` past it.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

mod common;

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use common::*;
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{self, Contact, Intersection, IntersectionCurve, IntersectionPoint};
use scx_surface::{Closed, Surface};
use scx_testkit::ssi_truth::{self as st, Rigid, Surf, Truth};

fn solve_at(a: &Side, b: &Side, tol: f64) -> Closed<Intersection> {
    let acc = Accuracy::new(Length::from_mm(tol)).unwrap();
    let res = Resolution::new(Length::from_mm(tol)).unwrap();
    analytic::intersect(
        &a.surface,
        &a.extent,
        &b.surface,
        &b.extent,
        [acc, acc],
        res,
    )
}

fn solve(a: &Side, b: &Side) -> Closed<Intersection> {
    solve_at(a, b, TOL)
}

/// The pieces of a solved answer (an empty one has none).
fn pieces(
    name: &str,
    ans: Closed<Intersection>,
) -> (Vec<IntersectionCurve>, Vec<IntersectionPoint>) {
    match ans {
        Closed::Solved(Intersection::Pieces { curves, points }) => (curves, points),
        Closed::Solved(Intersection::Empty) => (Vec::new(), Vec::new()),
        other => panic!("{name}: {other:?}"),
    }
}

fn pa(q: [f64; 3]) -> Point3 {
    p(q[0], q[1], q[2])
}

fn va(q: [f64; 3]) -> Vec3 {
    v(q[0], q[1], q[2])
}

/// A unit vector square to `z`, fixed for a given `z`.
fn square_to(z: Vec3) -> Vec3 {
    let k = if z.x.abs() <= z.y.abs() && z.x.abs() <= z.z.abs() {
        v(1.0, 0.0, 0.0)
    } else if z.y.abs() <= z.z.abs() {
        v(0.0, 1.0, 0.0)
    } else {
        v(0.0, 0.0, 1.0)
    };
    *z.cross(k).normalized().unwrap()
}

/// A truth's surface as a side over the heights (a cylinder), the tube angles (a torus) or
/// the square `[-half, half]^2` (a plane).
fn side_of(s: &Surf, extent: [f64; 2]) -> Side {
    match *s {
        Surf::Cylinder {
            point,
            axis,
            radius,
        } => {
            let z = va(axis);
            cylinder(
                frame(pa(point), z, square_to(z)),
                radius,
                Sense::Forward,
                TURN,
                extent,
            )
        }
        Surf::Torus {
            centre,
            axis,
            major,
            minor,
        } => {
            let z = va(axis);
            torus(
                frame(pa(centre), z, square_to(z)),
                major,
                minor,
                Sense::Forward,
                TURN,
                extent,
            )
        }
        Surf::Plane { point, normal } => {
            let z = va(normal);
            plane_side(frame(pa(point), z, square_to(z)), extent, extent)
        }
        Surf::Sphere { .. } => panic!("no sphere here"),
    }
}

/// Samples of a piece, ends included.
fn samples(c: &IntersectionCurve, n: usize) -> Vec<Point3> {
    let (t0, t1) = (c.span.min(), c.span.max());
    (0..=n)
        .map(|i| c.curve.point(t0 + (t1 - t0) * i as f64 / n as f64))
        .collect()
}

/// How far the answer's points may sit from the truth (its rounding at the sizes here).
const NEAR: f64 = 1e-8;

/// The answer against the truth: its curves on the truth's curves and the truth's on its,
/// each crossing piece along `n_a x n_b`, its points the truth's nodes and touches (each a
/// tangent point, at every node inside both extents), and no piece running through a node.
fn against_truth(name: &str, a: &Side, b: &Side, t: &Truth) {
    let (curves, points) = pieces(name, solve(a, b));
    let on = |q: Point3| {
        assert!(
            t.residual(arr(q)) <= NEAR,
            "{name}: {q:?} off the surfaces by {}",
            t.residual(arr(q))
        );
    };
    for c in &curves {
        for q in samples(c, 64) {
            on(q);
            let (_, _, d) = t.nearest(arr(q)).unwrap();
            assert!(d <= NEAR, "{name}: {q:?} {d} from the truth's curves");
        }
        if c.contact == Contact::Transversal {
            let m = 0.5 * (c.span.min() + c.span.max());
            let q = c.curve.point(m);
            let h = 1e-6;
            let along = c.curve.point(m + h) - c.curve.point(m - h);
            let want = normal_at(a, q).unwrap().cross(normal_at(b, q).unwrap());
            assert!(
                along.dot(want) > 0.0,
                "{name}: a piece runs against n_a x n_b"
            );
        }
    }
    for tc in &t.curves {
        for s in tc.samples(256) {
            let q = pa(s);
            if !(inside(a, q, -MARGIN) && inside(b, q, -MARGIN)) {
                continue;
            }
            let d = curves
                .iter()
                .map(|c| distance_to(&c.curve, c.span.min(), c.span.max(), q))
                .fold(f64::INFINITY, f64::min);
            assert!(d <= NEAR, "{name}: truth point {q:?} {d} from the answer");
        }
    }
    let marks: Vec<Point3> = t
        .nodes
        .iter()
        .map(|n| pa(n.point))
        .chain(t.touches.iter().map(|&q| pa(q)))
        .filter(|&q| inside(a, q, -MARGIN) && inside(b, q, -MARGIN))
        .collect();
    for &m in &marks {
        assert!(
            points
                .iter()
                .any(|x| x.point.distance(m) <= NEAR && x.contact == Contact::Tangent),
            "{name}: node or touch {m:?} not answered: {points:?}"
        );
    }
    for x in &points {
        assert!(
            marks.iter().any(|m| m.distance(x.point) <= NEAR),
            "{name}: point {:?} is no node or touch",
            x.point
        );
    }
    no_piece_through(name, &curves, &marks);
}

/// No piece passes through a branch point inside its span: it is cut there.
fn no_piece_through(name: &str, curves: &[IntersectionCurve], marks: &[Point3]) {
    for c in curves {
        let (t0, t1) = (c.span.min(), c.span.max());
        let (p0, p1) = (c.curve.point(t0), c.curve.point(t1));
        for &m in marks {
            let (d, at) = nearest_on(&c.curve, t0, t1, m);
            if d <= NEAR {
                assert!(
                    at.distance(p0).min(at.distance(p1)) <= 1e-6,
                    "{name}: a piece runs through the branch point {m:?}"
                );
            }
        }
    }
}

/// The rigid motions the truths are placed by.
fn motions() -> Vec<Rigid> {
    vec![
        Rigid::translation([0.0; 3]),
        Rigid::turn([1.0, 2.0, 3.0], 0.7, [0.3, -1.2, 2.5]),
        Rigid::turn([-0.4, 0.1, 1.0], 2.9, [-5.0, 0.25, 1.0]),
    ]
}

// ------------------------------------------------------------------ parallel cylinders

fn parallel_sides(t: &Truth, half: f64) -> (Side, Side) {
    (side_of(&t.a, [-half, half]), side_of(&t.b, [-half, half]))
}

#[test]
fn parallel_cylinders_match_the_truth() {
    let half = 3.0;
    for (r1, r2, e) in [
        (1.0, 1.0, 1.0),
        (1.0, 0.5, 1.2),
        (2.0, 0.7, 1.9),
        (1.0, 1.0, 2.0),
        (1.5, 0.5, 2.0),
        (1.5, 0.5, 1.0),
        (1.0, 1.0, 2.5),
        (1.0, 0.25, 0.5),
    ] {
        let t0 = st::cylinders_parallel(r1, r2, e, half).unwrap();
        for m in motions() {
            let t = t0.placed(&m);
            let (a, b) = parallel_sides(&t, half);
            let name = format!("parallel {r1} {r2} {e}");
            against_truth(&name, &a, &b, &t);
            against_truth(&name, &b, &a, &t);
            let (curves, _) = pieces(&name, solve(&a, &b));
            let want = if t.tangent {
                Contact::Tangent
            } else {
                Contact::Transversal
            };
            assert_eq!(curves.len(), t.curves.len(), "{name}");
            assert!(curves.iter().all(|c| c.contact == want), "{name}");
        }
    }
}

/// The lens between two parallel cylinders is `r1 + r2 - e` deep (or `e - |r1 - r2|` for one
/// inside the other): no deeper than the tolerance it is one tangent line, a miss within the
/// tolerance is the same touch, and past it the pair is empty.
#[test]
fn parallel_cylinders_across_their_tangencies() {
    let half = 2.0;
    for (r1, r2, base) in [(1.0, 0.5, 1.5), (1.0, 0.5, 0.5), (0.7, 0.7, 1.4)] {
        for (k, want) in [
            (-4.0, Some(2)),
            (-0.5, Some(1)),
            (0.0, Some(1)),
            (0.5, Some(1)),
            (4.0, Some(0)),
        ] {
            // Outer tangency: closer is deeper; inner: farther is deeper.
            let e = if base == r1 + r2 {
                base + k * TOL
            } else {
                base - k * TOL
            };
            let t = st::cylinders_parallel(r1, r2, e, half).unwrap();
            let (a, b) = parallel_sides(&t, half);
            let name = format!("parallel {r1} {r2} {base} {k}");
            // One inside the other the walls cross at about `sqrt(8 TOL / r)` rad, under the
            // small-angle bar, but the thinner crescent parts them by `4 TOL`, over twice the
            // tolerance: the exact route resolves it and the crossings stand (PF670).
            let (curves, points) = pieces(&name, solve(&a, &b));
            assert!(points.is_empty(), "{name}");
            assert_eq!(Some(curves.len()), want, "{name}: {curves:?}");
            if want == Some(1) {
                assert_eq!(curves[0].contact, Contact::Tangent, "{name}");
            } else if want == Some(2) {
                against_truth(&name, &a, &b, &t);
            }
        }
    }
}

/// Moved along their own axes two cylinders keep their cross-section. Two that touch, from outside or one inside the
/// other, or whose lens is far under the resolution, are one tangent line however far out they stand, though the rounding
/// of copies there passes the resolution; where the axes' own distance is not read as well as that, there is no
/// answer here (PF7777).
#[test]
fn cylinders_that_touch_are_one_line_however_far_along_their_axes() {
    let acc = Accuracy::new(Length::from_mm(1e-7)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let upright = |x: f64, z: f64, r: f64, from: f64| {
        cylinder(
            Frame::new(p(x, 0.0, z), Vec3::Z, Vec3::X).unwrap(),
            r,
            Sense::Forward,
            [0.0, TAU],
            [from, from + 4.0],
        )
    };
    let solve = |a: &Side, b: &Side| {
        analytic::intersect(&a.surface, &a.extent, &b.surface, &b.extent, [acc; 2], res)
    };
    let far = fmath::powi(2.0, 35);
    for z in [0.0, 1300.0, 1e6, far] {
        // the lens is `r1 + r2` less the distance, or the distance less `r1 - r2`
        for (r1, r2, touch, inward) in [(2.0, 2.0, 4.0, -1.0), (2.0, 1.0, 1.0, 1.0)] {
            for (depth, lines) in [
                (0.0, 1),
                (1e-9, 1),
                (1e-6, 1),
                // under the resolution by less than the rounding of copies at 1300
                (1e-5 - 1e-13, 2),
                (2e-5, 2),
            ] {
                if z == 0.0 && lines == 2 && depth < 1e-5 {
                    continue;
                }
                let (a, b) = (
                    upright(0.0, z, r1, 0.0),
                    upright(touch + inward * depth, z, r2, 0.0),
                );
                for (one, two) in [(&a, &b), (&b, &a)] {
                    let name = format!("{r1} {r2}, {depth} deep, {z} out");
                    let (curves, points) = match solve(one, two) {
                        // a crescent this thin may be answered by the band about each crossing, or one about
                        // both, each between two lines (PF670)
                        Closed::Solved(Intersection::Mixed { curves, .. })
                            if lines == 2 && inward > 0.0 =>
                        {
                            assert!(matches!(curves.len(), 2 | 4), "{name}: {curves:?}");
                            assert!(
                                curves.iter().all(|c| c.contact == Contact::Transversal),
                                "{name}"
                            );
                            continue;
                        }
                        other => pieces(&name, other),
                    };
                    assert!(points.is_empty(), "{name}");
                    assert_eq!(curves.len(), lines, "{name}: {curves:?}");
                    let want = [Contact::Tangent, Contact::Transversal][lines - 1];
                    assert!(curves.iter().all(|c| c.contact == want), "{name}");
                    if let [c, d] = &curves[..] {
                        let at = |c: &IntersectionCurve| c.curve.point(c.span.min());
                        // the chord of a lens of this depth, to the depth's share of the radius
                        let bend = if inward > 0.0 {
                            1.0 / r2 - 1.0 / r1
                        } else {
                            1.0 / r1 + 1.0 / r2
                        };
                        let chord = 2.0 * (2.0 * depth / bend).sqrt();
                        let apart = (at(c).y - at(d).y).abs();
                        assert!(
                            (apart - chord).abs() < 1e-4 * chord,
                            "{name}: {apart} for {chord}"
                        );
                    }
                }
            }
        }
    }
    // the same place on each axis, from origins 2^40 apart
    let off = fmath::powi(2.0, 40);
    let (a, b) = (upright(0.0, 0.0, 2.0, 0.0), upright(4.0, off, 2.0, -off));
    assert!(matches!(solve(&a, &b), Closed::General));
}

/// A banded answer (PF670): `n` bands, each a coincident piece (up to four, cut at the walls'
/// seams and turns) bounded by two lines along the axes, each line within half the tolerance (and its
/// rounding) of both walls.
fn banded(name: &str, ans: Closed<Intersection>, n: usize) {
    let Closed::Solved(Intersection::Mixed {
        overlaps,
        curves,
        points,
    }) = ans
    else {
        panic!("{name}: {ans:?}");
    };
    // a band is cut at each wall's seam that falls in it, and where it wraps a wall's turn:
    // up to four pieces
    assert!(
        (n..=4 * n).contains(&overlaps.len()),
        "{name}: {overlaps:?}"
    );
    assert_eq!(curves.len(), 2 * n, "{name}");
    assert!(points.is_empty(), "{name}");
    for c in &curves {
        assert!(c.near.mm() <= 0.5 * TOL * (1.0 + 1e-6), "{name}: {c:?}");
        assert_eq!(c.contact, Contact::Transversal, "{name}");
    }
}

/// Two parallel cylinders crossing at a right angle keep their two crossing lines: the band
/// within the tolerance about each is `2 TOL` wide, under the small-angle bar's `16 TOL`.
/// One inside the other at under 7 degrees (here about 6) but parting by far more than
/// `2 TOL` keeps its lines too: the exact route resolves it. One inside the other never
/// parting by more than `2 TOL`: each crossing is its band, bounded by the two lines where
/// the walls part by the tolerance (PF670, the 12-06 rulings); side by side at a small angle
/// the walls face apart and keep their crossing lines.
#[test]
fn steep_and_shallow_parallel_crossings_keep_their_lines_and_a_thin_one_is_banded() {
    let half = 2.0;
    let t = st::cylinders_parallel(1.0, 1.0, 2.0_f64.sqrt(), half).unwrap();
    let (a, b) = parallel_sides(&t, half);
    let (curves, points) = pieces("right angle", solve(&a, &b));
    assert_eq!(curves.len(), 2);
    assert!(points.is_empty());
    assert!(curves.iter().all(|c| c.near.mm() == 0.0));
    against_truth("right angle", &a, &b, &t);
    // Nested and shallow (about 6 degrees) but parting by far more than twice the tolerance:
    // the exact route resolves it, so it keeps its lines.
    let t = st::cylinders_parallel(1.0, 1.0, 0.1, half).unwrap();
    let (a, b) = parallel_sides(&t, half);
    let (curves, points) = pieces("shallow", solve(&a, &b));
    assert_eq!(curves.len(), 2);
    assert!(points.is_empty());
    against_truth("shallow", &a, &b, &t);
    // Nested and never parting by more than twice the tolerance: banded.
    let t = st::cylinders_parallel(1.0, 1.0, 1.5 * TOL, half).unwrap();
    let (a, b) = parallel_sides(&t, half);
    banded("thin", solve(&a, &b), 2);
    banded("thin, turned", solve(&b, &a), 2);
    let t = st::cylinders_parallel(1.0, 1.0, 2.0 - 1e-4, half).unwrap();
    let (a, b) = parallel_sides(&t, half);
    let (curves, points) = pieces("side by side", solve(&a, &b));
    assert_eq!(curves.len(), 2);
    assert!(points.is_empty());
    against_truth("side by side", &a, &b, &t);
}

/// A tilt of the second axis within the tolerance over its reach is parallel; past it the
/// pair is `General` (no other closed form has unequal radii off one axis).
#[test]
fn parallel_cylinders_tilted_past_the_tolerance_are_general() {
    let half = 2.0;
    let t = st::cylinders_parallel(1.0, 0.6, 1.1, half).unwrap();
    let reach = half + 0.6 + 1.1;
    for (k, solved) in [(0.3, true), (3.0, false)] {
        let tilted = t.placed(&Rigid::turn([1.0, 0.0, 0.0], 0.0, [0.0; 3]));
        let (a, _) = parallel_sides(&tilted, half);
        let angle = k * TOL / reach;
        let z = v(0.0, fmath::sin(angle), fmath::cos(angle));
        let b = cylinder(
            frame(p(1.1, 0.0, 0.0), z, v(1.0, 0.0, 0.0)),
            0.6,
            Sense::Forward,
            TURN,
            [-half, half],
        );
        let ans = solve(&a, &b);
        assert_eq!(
            matches!(ans, Closed::Solved(_)),
            solved,
            "tilt {k}: {ans:?}"
        );
    }
}

// ---------------------------------------------------------- equal cylinders, axes meeting

#[test]
fn steinmetz_matches_the_truth() {
    for r in [1.0, 0.3, 4.0] {
        let t0 = st::cylinders_perpendicular(r, r, 0.0).unwrap();
        assert_eq!(t0.nodes.len(), 2);
        for m in motions() {
            let t = t0.placed(&m);
            let a = side_of(&t.a, [-2.0 * r, 2.0 * r]);
            let b = side_of(&t.b, [-2.0 * r, 2.0 * r]);
            let name = format!("steinmetz {r}");
            against_truth(&name, &a, &b, &t);
            against_truth(&name, &b, &a, &t);
            let (curves, points) = pieces(&name, solve(&a, &b));
            // Two ellipses, each cut at both nodes.
            assert_eq!(curves.len(), 4, "{name}");
            assert_eq!(points.len(), 2, "{name}");
            assert!(curves.iter().all(|c| class(&c.curve) == Class::Ellipse));
        }
    }
}

/// A Steinmetz pair clipped so only one node is inside both extents: the pieces are cut at
/// that node and the other is no point of the answer.
#[test]
fn steinmetz_clipped_to_one_node() {
    let t = st::cylinders_perpendicular(1.0, 1.0, 0.0).unwrap();
    // The nodes are at y = +-1: the second cylinder's angles over the half y > 0.
    let a = side_of(&t.a, [-2.0, 2.0]);
    let Surf::Cylinder {
        point,
        axis,
        radius,
    } = t.b
    else {
        panic!()
    };
    let b = cylinder(
        frame(pa(point), va(axis), v(0.0, 1.0, 0.0)),
        radius,
        Sense::Forward,
        [-FRAC_PI_2, FRAC_PI_2],
        [-2.0, 2.0],
    );
    against_truth("steinmetz half", &a, &b, &t);
    let (_, points) = pieces("steinmetz half", solve(&a, &b));
    assert_eq!(points.len(), 1);
}

/// A sample of every point where a generator of `a` (a cylinder or cone) meets `b` (a
/// cylinder or cone) inside both extents by `MARGIN`, from the quadratic along the generator.
fn generator_points(a: &Side, b: &Side) -> Vec<Point3> {
    let (oa, xa, ya, za) = axes_of(&a.surface).unwrap();
    let (r, k) = match &a.surface {
        Surface::Cylinder(c) => (c.radius().mm(), 0.0),
        Surface::Cone(c) => (c.radius().mm(), fmath::tan(c.half_angle())),
        _ => panic!(),
    };
    let (ob, _, _, zb) = axes_of(&b.surface).unwrap();
    // b as |(x - c) x zb|^2 = (rb + kb (x - ob) . zb)^2.
    let (rb, kb) = match &b.surface {
        Surface::Cylinder(c) => (c.radius().mm(), 0.0),
        Surface::Cone(c) => (c.radius().mm(), fmath::tan(c.half_angle())),
        _ => panic!(),
    };
    let mut out = Vec::new();
    let n = 720;
    for i in 0..n {
        let th = TAU * i as f64 / n as f64;
        let radial = xa * fmath::cos(th) + ya * fmath::sin(th);
        // The generator: x(h) = oa + za h + radial (r + k h).
        let x0 = oa + radial * r;
        let dx = za + radial * k;
        // f(h) = |w x zb|^2 - (rb + kb w.zb)^2, w = x(h) - ob: a quadratic.
        let w0 = x0 - ob;
        let (c0, c1) = (w0.cross(zb), dx.cross(zb));
        let (s0, s1) = (rb + kb * w0.dot(zb), kb * dx.dot(zb));
        let qa = c1.dot(c1) - s1 * s1;
        let qb = 2.0 * (c0.dot(c1) - s0 * s1);
        let qc = c0.dot(c0) - s0 * s0;
        let disc = qb * qb - 4.0 * qa * qc;
        let roots = if qa.abs() < 1e-14 {
            // Parallel to a generator of b: one root, or none told on b's own such generator.
            if qb.abs() < 1e-9 {
                continue;
            }
            vec![-qc / qb]
        } else if disc < 0.0 {
            continue;
        } else {
            [1.0, -1.0]
                .map(|sg| (-qb + sg * disc.sqrt()) / (2.0 * qa))
                .to_vec()
        };
        for h in roots {
            let q = x0 + dx * h;
            // On b's own nappe.
            if rb + kb * (q - ob).dot(zb) < 0.0 {
                continue;
            }
            if inside(a, q, -MARGIN) && inside(b, q, -MARGIN) {
                out.push(q);
            }
        }
    }
    out
}

/// The implicit check: every answer point on both surfaces, every generator point on the
/// answer, each crossing piece along `n_a x n_b`, and every branch point a point of the
/// answer that no piece runs through. Returns the pieces.
fn against_surfaces(
    name: &str,
    a: &Side,
    b: &Side,
) -> (Vec<IntersectionCurve>, Vec<IntersectionPoint>) {
    against_generators(name, a, b, TOL, generator_points(a, b))
}

/// [`against_surfaces`] at the tolerance `tol`, over the places `owed` of `a`'s generators on `b`.
fn against_generators(
    name: &str,
    a: &Side,
    b: &Side,
    tol: f64,
    owed: Vec<Point3>,
) -> (Vec<IntersectionCurve>, Vec<IntersectionPoint>) {
    let (curves, points) = pieces(name, solve_at(a, b, tol));
    let off = |q: Point3| {
        scx_testkit::curve_surface::distance(&a.kind, arr(q))
            .unwrap()
            .abs()
            .max(
                scx_testkit::curve_surface::distance(&b.kind, arr(q))
                    .unwrap()
                    .abs(),
            )
    };
    // A fitted curve states how far it may stand from the section; an exact one nothing.
    let near = NEAR + curves.iter().map(|c| c.near.mm()).fold(0.0, f64::max);
    for c in &curves {
        for q in samples(c, 64) {
            assert!(off(q) <= near, "{name}: {q:?} off by {}", off(q));
            assert!(inside(a, q, 1e-7) && inside(b, q, 1e-7), "{name}: outside");
        }
        if c.contact == Contact::Transversal {
            let m = 0.5 * (c.span.min() + c.span.max());
            let q = c.curve.point(m);
            let along = c.curve.point(m + 1e-6) - c.curve.point(m - 1e-6);
            let want = normal_at(a, q).unwrap().cross(normal_at(b, q).unwrap());
            assert!(along.dot(want) > 0.0, "{name}: against n_a x n_b");
        }
    }
    assert!(
        owed.len() >= 100,
        "{name}: only {} generator points",
        owed.len()
    );
    for q in owed {
        let d = curves
            .iter()
            .map(|c| distance_to(&c.curve, c.span.min(), c.span.max(), q))
            .fold(f64::INFINITY, f64::min);
        // Near a branch point a generator's two roots are rounding-close and inexact.
        let near_branch = points.iter().any(|x| x.point.distance(q) <= 1e-4);
        assert!(
            d <= near || near_branch,
            "{name}: generator point {q:?} {d} from the answer"
        );
    }
    for x in &points {
        assert!(off(x.point) <= NEAR, "{name}: point off");
        assert_eq!(x.contact, Contact::Tangent, "{name}");
        let na = normal_at(a, x.point).unwrap();
        let nb = normal_at(b, x.point).unwrap();
        assert!(
            na.cross(nb).length() <= 1e-7,
            "{name}: the surfaces cross at a point"
        );
    }
    let marks: Vec<Point3> = points.iter().map(|x| x.point).collect();
    no_piece_through(name, &curves, &marks);
    (curves, points)
}

/// Two cylinders of radius `r` whose axes meet at `o` at angle `phi`, the first along `z`.
fn equal_cylinders(r: f64, phi: f64, o: Point3, h: f64) -> (Side, Side) {
    let a = cylinder(
        frame(o, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        r,
        Sense::Forward,
        TURN,
        [-h, h],
    );
    let b = cylinder(
        frame(
            o,
            v(fmath::sin(phi), 0.0, fmath::cos(phi)),
            v(0.0, 1.0, 0.0),
        ),
        r,
        Sense::Forward,
        TURN,
        [-h, h],
    );
    (a, b)
}

#[test]
fn equal_cylinders_at_any_angle() {
    for phi in [FRAC_PI_2, FRAC_PI_4, 1.2, 2.5, 0.3] {
        let (a, b) = equal_cylinders(1.0, phi, p(0.5, -0.25, 2.0), 12.0);
        let name = format!("equal cylinders at {phi}");
        let (curves, points) = against_surfaces(&name, &a, &b);
        against_surfaces(&name, &b, &a);
        assert_eq!(points.len(), 2, "{name}");
        assert_eq!(curves.len(), 4, "{name}");
        // The semi-axes of the ellipses: r / sin(phi / 2) and r / cos(phi / 2).
        let mut long: Vec<f64> = curves
            .iter()
            .map(|c| match &c.curve {
                Curve::Ellipse(e) => e.semi_x().mm().max(e.semi_y().mm()),
                other => panic!("{name}: {other:?}"),
            })
            .collect();
        long.sort_by(f64::total_cmp);
        let (s, c) = (fmath::sin(0.5 * phi), fmath::cos(0.5 * phi));
        let want = [
            1.0 / s.max(c),
            1.0 / s.max(c),
            1.0 / s.min(c),
            1.0 / s.min(c),
        ];
        for (got, w) in long.iter().zip(want) {
            assert!((got - w).abs() <= 1e-9, "{name}: {long:?} against {want:?}");
        }
    }
}

/// Equal, the pair crosses in two nodes. A radius apart or an axis off by 0.4 or 2 tolerances,
/// the branches pass each other several micrometres apart (`2 sqrt(2 dr / s)`, 6e-3 at a `dr` of
/// 4e-6): two curves and no node.
#[test]
fn equal_cylinders_pass_each_other_by_what_they_are_apart() {
    // The curves are read against both walls too.
    let nodes = |a: &Side, b: &Side| against_surfaces("equal cylinders", a, b).1.len();
    for k in [0.0, 0.4, 2.0] {
        let (a, _) = equal_cylinders(1.0, 1.1, p(0.0, 0.0, 0.0), 4.0);
        let b = cylinder(
            frame(
                p(0.0, 0.0, 0.0),
                v(fmath::sin(1.1_f64), 0.0, fmath::cos(1.1_f64)),
                v(0.0, 1.0, 0.0),
            ),
            1.0 + k * TOL,
            Sense::Forward,
            TURN,
            [-4.0, 4.0],
        );
        assert_eq!(nodes(&a, &b), if k == 0.0 { 2 } else { 0 }, "radius {k}");
        // The axis moved along their common perpendicular, y.
        let b = cylinder(
            frame(
                p(0.0, k * TOL, 0.0),
                v(fmath::sin(1.1_f64), 0.0, fmath::cos(1.1_f64)),
                v(0.0, 1.0, 0.0),
            ),
            1.0,
            Sense::Forward,
            TURN,
            [-4.0, 4.0],
        );
        assert_eq!(nodes(&a, &b), if k == 0.0 { 2 } else { 0 }, "offset {k}");
    }
}

// ----------------------------------------------------------------------- Miller-Goldman

/// A cone about the sphere of radius `rho` at `o`, its axis along `u`, its apex `dist` from
/// `o` against `u` (opening along `u`), over heights `h` from `o`.
fn cone_about(o: Point3, u: Vec3, rho: f64, dist: f64, h: [f64; 2]) -> Side {
    let al = fmath::asin(rho / dist);
    let r = dist * fmath::tan(al);
    cone(frame(o, u, square_to(u)), r, al, Sense::Forward, TURN, h)
}

#[test]
fn miller_goldman_cylinder_and_cone() {
    let o = p(0.25, 0.5, -1.0);
    let a = cylinder(
        frame(o, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        1.0,
        Sense::Forward,
        TURN,
        [-6.0, 6.0],
    );
    for (tilt, dist) in [(0.9, 2.5), (FRAC_PI_2, 1.6), (0.5, 4.0), (2.2, 3.0)] {
        let u = v(fmath::sin(tilt), 0.0, fmath::cos(tilt));
        let b = cone_about(o, u, 1.0, dist, [-dist + 1e-3, 5.0]);
        let name = format!("cylinder, cone {tilt} {dist}");
        let (curves, points) = against_surfaces(&name, &a, &b);
        against_surfaces(&name, &b, &a);
        assert!(!curves.is_empty(), "{name}");
        assert_eq!(points.len(), 2, "{name}");
    }
}

#[test]
fn miller_goldman_two_cones() {
    let o = p(-0.5, 0.0, 0.75);
    for (rho, da, db, tilt) in [
        (1.0, 2.0, 3.0, 1.0_f64),
        (0.5, 1.5, 0.8, 2.0),
        (1.0, 4.0, 4.0, 0.6),
    ] {
        let a = cone_about(o, v(0.0, 0.0, 1.0), rho, da, [-da + 1e-3, 6.0]);
        let u = v(
            fmath::sin(tilt),
            fmath::cos(tilt) * 0.6,
            fmath::cos(tilt) * 0.8,
        );
        let u = *u.normalized().unwrap();
        let b = cone_about(o, u, rho, db, [-db + 1e-3, 6.0]);
        let name = format!("two cones {rho} {da} {db} {tilt}");
        let (curves, points) = against_surfaces(&name, &a, &b);
        against_surfaces(&name, &b, &a);
        assert!(!curves.is_empty(), "{name}");
        assert_eq!(points.len(), 2, "{name}");
    }
}

/// The circles of contact cross (two branch points) or miss (none) as the cone's axis turns
/// past its half-angle from the cylinder's: the cone's circle on the unit sphere is
/// `pi/2 - alpha` about its axis, the cylinder's is the equator. Where they touch, a
/// generator of the cone runs along the cylinder, tangent to it, and the rest of the section is a
/// conic through it. The stored axes part from that by 9e-17, which leaves the section 7e-6 off the
/// two near the place they cross: `General` at 1.5e-8, and both curves, cut there, at 1e-5 (PF6725).
/// There every line of the cylinder but the generator itself, 719 of the 720, meets the cone once.
#[test]
fn miller_goldman_branch_points_merge_and_part() {
    let o = p(0.0, 0.0, 0.0);
    let a = cylinder(
        frame(o, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        1.0,
        Sense::Forward,
        TURN,
        [-6.0, 6.0],
    );
    let dist = 2.5_f64;
    let al = fmath::asin(1.0 / dist);
    let cone_at = |tilt: f64| {
        let u = v(fmath::sin(tilt), 0.0, fmath::cos(tilt));
        cone_about(o, u, 1.0, dist, [-dist + 1e-3, 5.0])
    };
    let touching = cone_at(al);
    assert_eq!(solve(&a, &touching), Closed::General);
    let owed = generator_points(&a, &touching);
    assert_eq!(owed.len(), 719);
    let (curves, points) = against_generators("one generator", &a, &touching, 1e-5, owed);
    // The generator either side of the place, and the whole ellipse from it round to it.
    assert_eq!((curves.len(), points.len()), (3, 1), "{points:?}");
    for (tilt, want) in [(al + 0.2, 2), (al - 0.2, 0)] {
        let b = cone_at(tilt);
        let name = format!("contact circles at {tilt}");
        let (curves, points) = against_surfaces(&name, &a, &b);
        assert!(!curves.is_empty(), "{name}");
        assert_eq!(points.len(), want, "{name}: {points:?}");
    }
}

/// A cone whose inscribed sphere is off the cylinder's by half the tolerance is the same
/// pair; by twice it, `General`.
#[test]
fn miller_goldman_across_the_tolerance() {
    let o = p(0.0, 0.0, 0.0);
    let a = cylinder(
        frame(o, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        1.0,
        Sense::Forward,
        TURN,
        [-6.0, 6.0],
    );
    let u = v(fmath::sin(0.8_f64), 0.0, fmath::cos(0.8_f64));
    for (k, solved) in [
        (0.0, true),
        (0.4, true),
        (-0.4, true),
        (2.0, false),
        (-2.0, false),
    ] {
        let b = cone_about(o, u, 1.0 + k * TOL, 2.5, [-2.4, 5.0]);
        let ans = solve(&a, &b);
        assert_eq!(matches!(ans, Closed::Solved(_)), solved, "rho {k}: {ans:?}");
    }
}

/// Two cylinders of one radius (12.5) whose axes meet far away: `b` leans `phi` from `a` in
/// the plane of the axes, overlapping it `depth` deep at its middle (PF4035). The bisecting
/// plane's normal is the difference of the axes; read as `z_a - z_b`, its part along the axes,
/// `1 - cos phi`, was all rounding at small leans, and the ellipse it cut from `a` (semi-axis
/// `r / sin(phi / 2)`) stood off `b` (at 1e-6, 3300 mm along its axis: one order solved
/// ellipses 0.2 mm off both walls, the other `Empty`). Every answer, in both orders, is on both
/// walls (a tangent line within its `near`: the lens no deeper than the tolerance over the
/// height is one touch) or `General`; and where solved, the two orders agree on how many
/// curves there are and how they meet.
#[test]
fn equal_cylinders_leaning_a_hair_meet_on_both_walls() {
    let r = 12.5_f64;
    for (phi, depth) in [
        (1e-6, 5e-6),
        (-1e-6, 5e-6),
        (3e-6, 2e-6),
        (1e-5, 1e-3),
        (1e-4, 1e-3),
        (-1e-4, 1e-3),
        (1e-3, 1e-2),
    ] {
        let za = v(0.0, 0.0, 1.0);
        let zb = v(fmath::sin(phi), 0.0, fmath::cos(phi));
        let a = cylinder(
            frame(p(0.0, 0.0, 0.0), za, v(1.0, 0.0, 0.0)),
            r,
            Sense::Forward,
            TURN,
            [0.0, 10.0],
        );
        let ob = p(2.0 * r - depth, 0.0, 5.0);
        let b = cylinder(
            frame(ob, zb, v(0.0, 1.0, 0.0)),
            r,
            Sense::Forward,
            TURN,
            [-3.0, 3.0],
        );
        let off = |q: Point3, o: Point3, z: Vec3| {
            let w = q - o;
            ((w - z * w.dot(z)).length() - r).abs()
        };
        let mut counts = Vec::new();
        for (x, y, what) in [(&a, &b, "a, b"), (&b, &a, "b, a")] {
            let name = format!("lean {phi:e} depth {depth:e} {what}");
            match solve_at(x, y, 1e-5) {
                Closed::General => counts.push(None),
                ans => {
                    let (curves, _) = pieces(&name, ans);
                    for c in &curves {
                        for q in samples(c, 64) {
                            let gap = off(q, p(0.0, 0.0, 0.0), za).max(off(q, ob, zb));
                            assert!(
                                gap <= c.near.mm() + 1e-8,
                                "{name}: {q:?} off a wall by {gap:e} (near {:e})",
                                c.near.mm()
                            );
                        }
                    }
                    let tangent = curves.iter().all(|c| c.contact == Contact::Tangent);
                    counts.push(Some((curves.len(), tangent)));
                }
            }
        }
        if let [Some(m), Some(n)] = counts[..] {
            assert_eq!(m, n, "lean {phi:e}: the orders disagree");
            assert!(m.0 > 0, "lean {phi:e}: no curve");
        }
    }
}

/// PF4035 review: radii 50 and 3 leaning across the line of centres, 3e-6 deep, read alike in
/// either order. Leaning a hair (1e-6 over a height of 6, the touch points turning 6e-6 round
/// the larger wall), both orders give one tangent line on both walls. Leaning 1e-3 (lean-lens-fix-2)
/// the touch points turn 6e-3 round the larger wall over the height, past the tolerance: the
/// line would run across both walls' rulings, so neither order reads one (the general
/// method's, which traces the lens's two edges); before, one order gave a tangent line whose
/// unions refused `NonManifold` and whose seam crossings refused `LoopSense`.
#[test]
fn unequal_cylinders_leaning_across_read_alike_in_either_order() {
    for (t, line) in [(1e-6_f64, true), (1e-3, false)] {
        for (r1, r2, depth) in [(50.0, 3.0, 3e-6), (50.0, 3.0, -3e-6), (12.5, 5.0, 3e-6)] {
            let za = v(0.0, 0.0, 1.0);
            let zb = v(0.0, fmath::sin(t), fmath::cos(t));
            let a = cylinder(
                frame(p(0.0, 0.0, 0.0), za, v(1.0, 0.0, 0.0)),
                r1,
                Sense::Forward,
                TURN,
                [0.0, 10.0],
            );
            let ob = p(r1 + r2 - depth, 0.0, 5.0);
            let b = cylinder(
                frame(ob, zb, v(1.0, 0.0, 0.0)),
                r2,
                Sense::Forward,
                TURN,
                [-3.0, 3.0],
            );
            let off = |q: Point3, o: Point3, z: Vec3, r: f64| {
                let w = q - o;
                ((w - z * w.dot(z)).length() - r).abs()
            };
            let mut read = Vec::new();
            for (x, y, what) in [(&a, &b, "a, b"), (&b, &a, "b, a")] {
                let name = format!("lean {t:e} r {r1}/{r2} depth {depth:e} {what}");
                let ans = solve_at(x, y, 1e-5);
                if !line {
                    let tangent = match &ans {
                        Closed::Solved(Intersection::Pieces { curves, .. }) => {
                            curves.iter().any(|c| c.contact == Contact::Tangent)
                        }
                        _ => false,
                    };
                    assert!(!tangent, "{name}: read as a touch line: {ans:?}");
                    read.push(None);
                    continue;
                }
                let (curves, _) = pieces(&name, ans);
                for c in &curves {
                    assert_eq!(c.contact, Contact::Tangent, "{name}");
                    for q in samples(c, 64) {
                        let gap = off(q, p(0.0, 0.0, 0.0), za, r1).max(off(q, ob, zb, r2));
                        assert!(
                            gap <= c.near.mm() + 1e-8,
                            "{name}: {q:?} off a wall by {gap:e} (near {:e})",
                            c.near.mm()
                        );
                    }
                }
                assert!(!curves.is_empty(), "{name}: no line");
                read.push(Some(curves.len()));
            }
            assert_eq!(
                read[0], read[1],
                "lean {t:e} r {r1}/{r2}: the orders disagree"
            );
        }
    }
}

/// PF4035 (lean-lens-fix-2): a union reads two cylinders leaning a hair with a lens under the
/// tolerance as their crossing ([`analytic::ThinLens::Cross`]), never as the touch line the
/// other selections read ([`analytic::ThinLens::Touch`], the default): removing the lens
/// would break the union into two solids at the line (the 12-14 ruling: a union keeps the
/// crossing as main builds it).
#[test]
fn a_union_reads_a_hair_leaning_lens_as_a_crossing() {
    let r = 12.5_f64;
    let za = v(0.0, 0.0, 1.0);
    let zb = v(fmath::sin(1e-6), 0.0, fmath::cos(1e-6));
    let a = cylinder(
        frame(p(0.0, 0.0, 0.0), za, v(1.0, 0.0, 0.0)),
        r,
        Sense::Forward,
        TURN,
        [0.0, 10.0],
    );
    let b = cylinder(
        frame(p(2.0 * r - 5e-6, 0.0, 5.0), zb, v(0.0, 1.0, 0.0)),
        r,
        Sense::Forward,
        TURN,
        [-3.0, 3.0],
    );
    let acc = Accuracy::new(Length::from_mm(1e-5)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    for (x, y, what) in [(&a, &b, "a, b"), (&b, &a, "b, a")] {
        let read = |lens| {
            analytic::intersect_lens(
                &x.surface,
                &x.extent,
                &y.surface,
                &y.extent,
                [acc, acc],
                res,
                analytic::Rims::default(),
                lens,
                analytic::Beyond::default(),
            )
        };
        let touch = |ans: &Closed<Intersection>| match ans {
            Closed::Solved(Intersection::Pieces { curves, .. }) => {
                curves.iter().any(|c| c.contact == Contact::Tangent)
            }
            _ => false,
        };
        let (t, c) = (
            read(analytic::ThinLens::Touch),
            read(analytic::ThinLens::Cross),
        );
        assert!(touch(&t), "{what}: touch read no line: {t:?}");
        assert!(!touch(&c), "{what}: a crossing read as a touch line: {c:?}");
    }
}

/// PF7021: a 45 degree chamfer past a rod's rim and the wall of a rod sunk by exactly the tolerance, which
/// runs on past it. Read alone the two touch at the rim, their lens no deeper than the tolerance; told that
/// the rods' walls cross ([`analytic::ThinLens::Closing`]) they are never a touch: they meet in a quartic,
/// the general method's.
#[test]
fn a_chamfer_past_a_rim_that_closes_a_lens_is_no_touch() {
    let up = |x: f64| frame(p(x, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let chamfer = cone(up(0.0), 5.0, -FRAC_PI_4, Sense::Forward, TURN, [0.0, 1.0]);
    let acc = Accuracy::new(Length::from_mm(1e-5)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    for depth in [5e-6, 1e-5] {
        let wall = cylinder(up(10.0 - depth), 5.0, Sense::Forward, TURN, [-30.0, 50.0]);
        for (x, y) in [(&chamfer, &wall), (&wall, &chamfer)] {
            let read = |lens| {
                analytic::intersect_lens(
                    &x.surface,
                    &x.extent,
                    &y.surface,
                    &y.extent,
                    [acc, acc],
                    res,
                    analytic::Rims::default(),
                    lens,
                    analytic::Beyond::default(),
                )
            };
            for alone in [analytic::ThinLens::Touch, analytic::ThinLens::Cross] {
                let got = read(alone);
                let touch = matches!(&got, Closed::Solved(Intersection::Pieces { curves, points })
                    if curves.is_empty() && !points.is_empty());
                assert!(touch, "{depth:e} {alone:?}: {got:?}");
            }
            let got = read(analytic::ThinLens::Closing);
            assert_eq!(got, Closed::General, "{depth:e}");
        }
    }
}

/// Two cylinders whose axes meet but whose radii differ, or whose axes miss: no closed form.
#[test]
fn other_crossed_cylinders_are_general() {
    let (a, _) = equal_cylinders(1.0, 1.0, p(0.0, 0.0, 0.0), 4.0);
    for (r, off) in [(1.5, 0.0), (1.0, 0.25), (0.5, 0.0)] {
        let b = cylinder(
            frame(
                p(0.0, off, 0.0),
                v(fmath::sin(1.0_f64), 0.0, fmath::cos(1.0_f64)),
                v(0.0, 1.0, 0.0),
            ),
            r,
            Sense::Forward,
            TURN,
            [-4.0, 4.0],
        );
        assert_eq!(solve(&a, &b), Closed::General, "{r} {off}");
    }
}

// ------------------------------------------------------------------------- Villarceau

fn villarceau_sides(t: &Truth, big: f64, small: f64) -> (Side, Side) {
    (
        side_of(&t.a, TURN),
        side_of(&t.b, [-2.0 * (big + small), 2.0 * (big + small)]),
    )
}

#[test]
fn villarceau_matches_the_truth() {
    for (big, small) in [(2.0, 1.0), (3.0, 0.5), (1.0, 0.9)] {
        let t0 = st::torus_villarceau(big, small).unwrap();
        for m in motions() {
            let t = t0.placed(&m);
            let (a, b) = villarceau_sides(&t, big, small);
            let name = format!("villarceau {big} {small}");
            against_truth(&name, &a, &b, &t);
            against_truth(&name, &b, &a, &t);
            let (curves, points) = pieces(&name, solve(&a, &b));
            assert_eq!(curves.len(), 4, "{name}");
            assert_eq!(points.len(), 2, "{name}");
            assert!(curves.iter().all(|c| class(&c.curve) == Class::Circle));
        }
    }
}

/// Planes through a torus's centre (the difftest's tori, its `bitangent` cases among them):
/// at the bitangent tilt the Villarceau circles, at the equator two circles, at any other
/// tilt `General`, and never `Empty` while the plane's square reaches the tube. Inside the
/// hole (a square closer to the centre than `big - small`) the section is empty, rightly.
#[test]
fn planes_through_the_torus_centre() {
    for (big, small) in [
        (2.239825293870964, 0.41452704416627156),
        (3.9845306506997993, 1.255209407596167),
        (4.182438453853573, 2.4112502391765753),
    ] {
        let torus = Surf::Torus {
            centre: [0.3, -0.2, 0.1],
            axis: varr(*v(-0.17, 0.01, 0.98).normalized().unwrap()),
            major: big,
            minor: small,
        };
        let a = side_of(&torus, TURN);
        let Surf::Torus { centre, axis, .. } = torus else {
            panic!()
        };
        let (z, o) = (va(axis), pa(centre));
        let x = square_to(z);
        let y = z.cross(x);
        let bitangent = fmath::asin(small / big);
        for turn in [0.0, 1.0, 2.5, 4.0] {
            let (st, ct) = (fmath::sin(turn), fmath::cos(turn));
            for tilt in [
                bitangent,
                0.0,
                bitangent + 0.05,
                bitangent - 0.05,
                1.0,
                FRAC_PI_2,
            ] {
                let n = (x * ct + y * st) * fmath::sin(tilt) + z * fmath::cos(tilt);
                let name = format!("torus {big} {small}, tilt {tilt}, turn {turn}");
                let plane = |h: f64| {
                    side_of(
                        &Surf::Plane {
                            point: arr(o),
                            normal: varr(n),
                        },
                        [-h, h],
                    )
                };
                let ans = solve(&a, &plane(2.0 * (big + small)));
                assert!(
                    !matches!(ans, Closed::Solved(Intersection::Empty)),
                    "{name}: {ans:?}"
                );
                let hole = solve(&a, &plane(0.6 * (big - small)));
                if tilt == bitangent {
                    let (curves, points) = pieces(&name, ans);
                    assert_eq!((curves.len(), points.len()), (4, 2), "{name}");
                    assert_eq!(hole, Closed::Solved(Intersection::Empty), "{name}");
                } else if tilt == 0.0 || tilt == FRAC_PI_2 {
                    assert!(matches!(ans, Closed::Solved(_)), "{name}: {ans:?}");
                } else {
                    assert_eq!(ans, Closed::General, "{name}");
                }
            }
        }
    }
}

/// The plane turned or moved off the bitangent one by half the tolerance over the torus's
/// reach is the same pair; by twice, `General` (a spiric section).
#[test]
fn villarceau_across_the_tolerance() {
    let (big, small) = (2.0, 0.75);
    let t = st::torus_villarceau(big, small).unwrap();
    let Surf::Plane { normal, .. } = t.b else {
        panic!()
    };
    let a = side_of(&t.a, TURN);
    let n = va(normal);
    for (k, solved) in [(0.0, true), (0.4, true), (2.0, false)] {
        // Turned about x, the line through the circles' centres.
        let turn = k * TOL / (big + small);
        let m = Rigid::turn([1.0, 0.0, 0.0], turn, [0.0; 3]);
        let b = side_of(
            &Surf::Plane {
                point: [0.0; 3],
                normal: m.vector(normal),
            },
            [-6.0, 6.0],
        );
        let ans = solve(&a, &b);
        assert_eq!(
            matches!(ans, Closed::Solved(_)),
            solved,
            "turn {k}: {ans:?}"
        );
        let b = side_of(
            &Surf::Plane {
                point: arr(Point3::ORIGIN + n * (k * TOL)),
                normal,
            },
            [-6.0, 6.0],
        );
        let ans = solve(&a, &b);
        assert_eq!(
            matches!(ans, Closed::Solved(_)),
            solved,
            "offset {k}: {ans:?}"
        );
    }
}

/// A torus cut to part of its tube angle: its sides are no linear functions on the circles,
/// so the pair is `General`.
#[test]
fn villarceau_on_part_of_the_tube_is_general() {
    let t = st::torus_villarceau(2.0, 1.0).unwrap();
    let (_, b) = villarceau_sides(&t, 2.0, 1.0);
    let a = side_of(&t.a, [0.0, PI]);
    assert_eq!(solve(&a, &b), Closed::General);
}

// ------------------------------------------------------------------ the depth rule

/// SM10's class-7 cases are the depth rule at the tolerance asked (73 §16.3): a plane into a
/// unit cylinder `5e-7` deep, its lines `2e-3` apart, and a plane `5e-9` into a sphere. At
/// the corpus's tolerance (1e-6) the strip and the cap are no deeper than it and answer one
/// tangent line and one touch; at a tolerance finer than the depth, the two lines and the
/// circle the truth has.
#[test]
fn the_depth_rule_resolves_at_a_finer_tolerance() {
    let cyl = cylinder(
        frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        1.0,
        Sense::Forward,
        TURN,
        [-1.0, 1.0],
    );
    let depth = 5e-7;
    let flat = plane_side(
        frame(p(1.0 - depth, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
        [-2.0, 2.0],
        [-2.0, 2.0],
    );
    let (coarse, _) = pieces("strip coarse", solve_at(&cyl, &flat, 1e-6));
    assert_eq!(coarse.len(), 1);
    assert_eq!(coarse[0].contact, Contact::Tangent);
    let (fine, _) = pieces("strip fine", solve_at(&cyl, &flat, 1e-8));
    assert_eq!(fine.len(), 2);
    assert!(fine.iter().all(|c| c.contact == Contact::Transversal));

    let ball = sphere(
        frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        1.0,
        Sense::Forward,
        TURN,
        [-FRAC_PI_2, FRAC_PI_2],
    );
    let cap = plane_side(
        frame(p(0.0, 0.0, 1.0 - 5e-9), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        [-2.0, 2.0],
        [-2.0, 2.0],
    );
    let (curves, points) = pieces("cap coarse", solve_at(&ball, &cap, 1e-6));
    assert!(curves.is_empty() && points.len() == 1);
    let (curves, points) = pieces("cap fine", solve_at(&ball, &cap, 1e-10));
    assert!(points.is_empty() && curves.len() == 1);
}

// ---------------------------------------------------------------- a sphere touching off axis

/// A sphere touching a cylinder or ring torus off its axis (BO22): the one touch point
/// where the centre stands the radii's sum from the spine (or their difference, the sphere
/// inside), within the tolerance either way; nothing past it; a crossing is `General`. The
/// same in either order, and under a rigid motion.
#[test]
fn a_sphere_touches_a_cylinder_or_torus_off_its_axis() {
    let cyl = cylinder(world(), 2.0, Sense::Forward, TURN, [-10.0, 10.0]);
    let ball = |c: [f64; 3], r: f64| {
        sphere(
            frame(pa(c), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
            r,
            Sense::Forward,
            TURN,
            [-FRAC_PI_2, FRAC_PI_2],
        )
    };
    let touch = |name: &str, a: &Side, b: &Side, at: [f64; 3]| {
        for (x, y) in [(a, b), (b, a)] {
            let (curves, points) = pieces(name, solve(x, y));
            assert!(curves.is_empty(), "{name}: {curves:?}");
            assert_eq!(points.len(), 1, "{name}");
            assert_eq!(points[0].contact, Contact::Tangent, "{name}");
            assert!(
                points[0].point.distance(pa(at)) < 1e-12,
                "{name}: {points:?}"
            );
        }
    };
    let empty = |name: &str, a: &Side, b: &Side| {
        for (x, y) in [(a, b), (b, a)] {
            assert_eq!(solve(x, y), Closed::Solved(Intersection::Empty), "{name}");
        }
    };
    // Outside, on the seam ruling's side and a quarter turn from it.
    touch(
        "outside",
        &cyl,
        &ball([5.0, 0.0, 3.0], 3.0),
        [2.0, 0.0, 3.0],
    );
    touch(
        "quarter",
        &cyl,
        &ball([0.0, 5.0, 3.0], 3.0),
        [0.0, 2.0, 3.0],
    );
    // Missed or pressed in by half the tolerance: the same touch.
    touch(
        "miss",
        &cyl,
        &ball([5.0 + 0.5 * TOL, 0.0, 3.0], 3.0),
        [2.0, 0.0, 3.0],
    );
    touch(
        "press",
        &cyl,
        &ball([5.0 - 0.5 * TOL, 0.0, 3.0], 3.0),
        [2.0, 0.0, 3.0],
    );
    // Inside, against the wall.
    touch("inside", &cyl, &ball([1.0, 0.0, 3.0], 1.0), [2.0, 0.0, 3.0]);
    // Apart by more than the tolerance, outside and inside.
    empty("apart", &cyl, &ball([5.0 + 4.0 * TOL, 0.0, 3.0], 3.0));
    empty("within", &cyl, &ball([0.5, 0.0, 3.0], 1.0));
    // Pressed in by more: a quartic, not a closed form here.
    assert!(solve(&cyl, &ball([4.5, 0.0, 3.0], 3.0)).is_general());
    // The touch outside the cylinder's extent: nothing within the extents.
    let short = cylinder(world(), 2.0, Sense::Forward, TURN, [-1.0, 1.0]);
    empty("past the rim", &short, &ball([5.0, 0.0, 3.0], 3.0));

    // A ring torus, R = 5, r = 1.5: outside the tube at 45 degrees round its outer
    // equator's meridian, and inside the tube.
    let ring = torus(world(), 5.0, 1.5, Sense::Forward, TURN, TURN);
    let a = FRAC_PI_4;
    let (c, s) = (fmath::cos(a), fmath::sin(a));
    touch(
        "tube outside",
        &ring,
        &ball([5.0 + 3.5 * c, 0.0, 3.5 * s], 2.0),
        [5.0 + 1.5 * c, 0.0, 1.5 * s],
    );
    touch(
        "tube inside",
        &ring,
        &ball([5.0 + 0.5 * c, 0.0, 0.5 * s], 1.0),
        [5.0 + 1.5 * c, 0.0, 1.5 * s],
    );
    // In the hole, touching the inner equator.
    touch("hole", &ring, &ball([0.0, 1.0, 0.0], 2.5), [0.0, 3.5, 0.0]);
    empty("tube apart", &ring, &ball([5.0, 0.0, 4.0], 2.0));
    assert!(solve(&ring, &ball([5.0, 0.0, 3.0], 2.0)).is_general());

    // A rigid motion carries the touch with it.
    let o = p(1.0, -2.0, 0.5);
    let (z, x) = (va([0.3, -0.4, 0.866]), va([0.8, 0.6, 0.0]));
    let tf = frame(o, z, x);
    let y = *tf.z().cross(*tf.x()).normalized().unwrap();
    let to = |l: [f64; 3]| o + *tf.x() * l[0] + y * l[1] + *tf.z() * l[2];
    let moved = cylinder(tf, 2.0, Sense::Forward, TURN, [-10.0, 10.0]);
    let mb = sphere(
        frame(to([0.0, 5.0, 3.0]), z, x),
        3.0,
        Sense::Forward,
        TURN,
        [-FRAC_PI_2, FRAC_PI_2],
    );
    touch("moved", &moved, &mb, arr(to([0.0, 2.0, 3.0])));
}

// ------------------------------------------- a sphere inscribed in a ring torus's tube (PF3446)

/// A sphere whose centre lies on a ring torus's centre circle, of the tube's radius (a
/// corner's ball against a round's tube at the ball's own centre, PF3446's disk notch): the
/// two are tangent along the meridian circle through the centre, the whole intersection. One
/// `Tangent` circle, on both surfaces, clipped to the extents; the same with the centre off
/// the circle and the radius off the tube's within the tolerance together (the depth rule),
/// in either order and under a rigid motion. Smaller by more than the tolerance it lies
/// inside the tube: `Empty`. Larger by more it crosses (two quartic loops): `General`. Off
/// the circle by more with the radius short by as much, it touches the tube inside at one
/// point (BO22's inside touch).
#[test]
fn a_sphere_inscribed_in_a_ring_torus_tube_touches_it_along_the_meridian() {
    let (big, r) = (0.6, 0.03);
    let ring = torus(world(), big, r, Sense::Forward, TURN, TURN);
    let at = 0.7f64;
    let (cu, su) = (fmath::cos(at), fmath::sin(at));
    // The centre circle's point at `at`, moved `off` out along the radius and `up` along z.
    let ball_at = |off: f64, up: f64, rs: f64| {
        sphere(
            frame(
                pa([(big + off) * cu, (big + off) * su, up]),
                v(0.0, 0.0, 1.0),
                v(1.0, 0.0, 0.0),
            ),
            rs,
            Sense::Forward,
            TURN,
            [-FRAC_PI_2, FRAC_PI_2],
        )
    };
    let q = p(big * cu, big * su, 0.0);
    let out = v(cu, su, 0.0);
    // One tangent circle (whole, or its piece where the extents cut it), every point on the
    // meridian about `q`.
    let meridian = |name: &str, a: &Side, b: &Side, whole: bool| {
        for (x, y) in [(a, b), (b, a)] {
            let (curves, points) = pieces(name, solve(x, y));
            assert!(points.is_empty(), "{name}: {points:?}");
            assert_eq!(curves.len(), 1, "{name}: {curves:?}");
            let c = &curves[0];
            assert_eq!(c.contact, Contact::Tangent, "{name}");
            let len = c.span.max() - c.span.min();
            if whole {
                assert!((len - TAU).abs() < 1e-12, "{name}: {len}");
            } else {
                assert!(len < TAU - 1e-3, "{name}: {len}");
            }
            for k in 0..=16 {
                let s = c.span.min() + len * f64::from(k) / 16.0;
                let pt = c.curve.point(s);
                let w = pt - q;
                assert!(w.dot(v(-su, cu, 0.0)).abs() < ON, "{name}: {pt:?}");
                assert!((w.length() - r).abs() < ON, "{name}: {pt:?}");
            }
        }
    };
    let empty = |name: &str, a: &Side, b: &Side| {
        for (x, y) in [(a, b), (b, a)] {
            assert_eq!(solve(x, y), Closed::Solved(Intersection::Empty), "{name}");
        }
    };
    let general = |name: &str, a: &Side, b: &Side| {
        for (x, y) in [(a, b), (b, a)] {
            assert!(solve(x, y).is_general(), "{name}");
        }
    };
    meridian("inscribed", &ring, &ball_at(0.0, 0.0, r), true);
    // Off the circle and off the radius, together within the tolerance.
    for (off, up, dr) in [
        (0.4 * TOL, 0.0, 0.5 * TOL),
        (-0.4 * TOL, 0.0, -0.5 * TOL),
        (0.0, 0.6 * TOL, -0.3 * TOL),
        (0.3 * TOL, -0.3 * TOL, 0.3 * TOL),
    ] {
        let name = format!("near {off:e} {up:e} {dr:e}");
        meridian(&name, &ring, &ball_at(off, up, r + dr), true);
    }
    // The torus's upper half of the tube (tube angles 0 to pi): the upper half circle.
    let upper = torus(world(), big, r, Sense::Forward, TURN, [0.0, PI]);
    meridian("upper half", &upper, &ball_at(0.0, 0.0, r), false);
    // The torus's extent about the axis short of the centre's angle: nothing.
    let short = torus(world(), big, r, Sense::Forward, [0.0, 0.5], TURN);
    empty("short of it", &short, &ball_at(0.0, 0.0, r));
    // Smaller by more than the tolerance: inside the tube; larger: crossing.
    empty("inside", &ring, &ball_at(0.0, 0.0, r - 4.0 * TOL));
    empty("inside off", &ring, &ball_at(TOL, 0.0, r - 4.0 * TOL));
    general("larger", &ring, &ball_at(0.0, 0.0, r + 4.0 * TOL));
    general("larger off", &ring, &ball_at(TOL, TOL, r + 2.0 * TOL));
    // Off the circle by more, the radius short by as much: the inside touch at one point.
    for (x, y) in [
        (&ring, &ball_at(4.0 * TOL, 0.0, r - 4.0 * TOL)),
        (&ball_at(4.0 * TOL, 0.0, r - 4.0 * TOL), &ring),
    ] {
        let (curves, points) = pieces("touch", solve(x, y));
        assert!(curves.is_empty(), "{curves:?}");
        assert_eq!(points.len(), 1, "{points:?}");
        assert!(points[0].point.distance(q + out * r) < ON, "{points:?}");
    }

    // A rigid motion carries the circle with it.
    let o = p(1.0, -2.0, 0.5);
    let (z, x) = (va([0.3, -0.4, 0.866]), va([0.8, 0.6, 0.0]));
    let tf = frame(o, z, x);
    let y = *tf.z().cross(*tf.x()).normalized().unwrap();
    let to = |l: [f64; 3]| o + *tf.x() * l[0] + y * l[1] + *tf.z() * l[2];
    let moved = torus(tf, big, r, Sense::Forward, TURN, TURN);
    let mb = sphere(
        frame(to([big * cu, big * su, 0.0]), z, x),
        r,
        Sense::Forward,
        TURN,
        [-FRAC_PI_2, FRAC_PI_2],
    );
    let qm = to([big * cu, big * su, 0.0]);
    for (a, b) in [(&moved, &mb), (&mb, &moved)] {
        let (curves, points) = pieces("moved", solve(a, b));
        assert!(
            points.is_empty() && curves.len() == 1,
            "{curves:?} {points:?}"
        );
        let c = &curves[0];
        assert_eq!(c.contact, Contact::Tangent);
        for k in 0..=8 {
            let s = c.span.min() + (c.span.max() - c.span.min()) * f64::from(k) / 8.0;
            assert!((c.curve.point(s).distance(qm) - r).abs() < ON);
        }
    }
}

// --------------------------------- a torus and a parallel cylinder on opposite sides (PF1586)

/// A ring torus and a cylinder whose axes are parallel, their extents on opposite sides of
/// the plane through both axes (PF1586, the pin's #22569 cusp at cut 2): they meet only on
/// that plane, where the cylinder's rulings meet the torus's meridians. R 56, r 30 about z,
/// over the angles `[-0.6, 0]` (below the plane y = 0) and the lower half of the tube's
/// outside; a cylinder of radius 18 along z over the angles `[0, w]` (above it). At 68 from
/// the axis its ruling at 86 touches the outer equator at a corner of both extents, as the
/// cusp's faces do: one `Tangent` point, within the tolerance either way, nothing past it,
/// the same in either order and under a rigid motion. At 60 both rulings cross the
/// meridian, each once below the plane: two `Transversal` points. Extents on one side cross
/// along a quartic: `General`.
#[test]
fn a_torus_and_a_parallel_cylinder_on_opposite_sides_meet_on_the_plane_of_their_axes() {
    let lower = [TAU - 0.6, TAU];
    let ring = |f| torus(f, 56.0, 30.0, Sense::Forward, lower, [PI, TAU]);
    let post = |f, w: f64, h: [f64; 2]| cylinder(f, 18.0, Sense::Forward, [0.0, w], h);
    let at = |x: f64| frame(p(x, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let got = |name: &str, a: &Side, b: &Side, want: &[([f64; 3], Contact)]| {
        for (x, y) in [(a, b), (b, a)] {
            let (curves, points) = pieces(name, solve(x, y));
            assert!(curves.is_empty(), "{name}: {curves:?}");
            assert_eq!(points.len(), want.len(), "{name}: {points:?}");
            for &(w, contact) in want {
                assert!(
                    points
                        .iter()
                        .any(|q| q.contact == contact && q.point.distance(pa(w)) <= TOL),
                    "{name}: {w:?} {contact:?} not in {points:?}"
                );
            }
        }
    };
    let touch = [([86.0, 0.0, 0.0], Contact::Tangent)];
    got(
        "cusp",
        &ring(world()),
        &post(at(68.0), 1.0, [0.0, 10.0]),
        &touch,
    );
    // Pressed in or missed by half the tolerance: the same touch.
    for e in [-0.5 * TOL, 0.5 * TOL] {
        let name = format!("off by {e}");
        got(
            &name,
            &ring(world()),
            &post(at(68.0 + e), 1.0, [0.0, 10.0]),
            &touch,
        );
    }
    // Apart by more than the tolerance.
    let (curves, points) = pieces(
        "apart",
        solve(
            &ring(world()),
            &post(at(68.0 + 4.0 * TOL), 1.0, [0.0, 10.0]),
        ),
    );
    assert!(curves.is_empty() && points.is_empty(), "{points:?}");
    // Both rulings crossing the meridian below the plane z = 0.
    let crossing = [
        (
            [78.0, 0.0, -(900.0_f64 - 22.0 * 22.0).sqrt()],
            Contact::Transversal,
        ),
        (
            [42.0, 0.0, -(900.0_f64 - 14.0 * 14.0).sqrt()],
            Contact::Transversal,
        ),
    ];
    got(
        "crossing",
        &ring(world()),
        &post(at(60.0), PI, [-30.0, 0.0]),
        &crossing,
    );
    // The cylinder's extent on the torus's side too: the quartic crosses inside both.
    let below = cylinder(
        at(68.0),
        18.0,
        Sense::Forward,
        [TAU - 1.0, TAU],
        [-10.0, 10.0],
    );
    assert!(solve(&ring(world()), &below).is_general());
    assert!(solve(&below, &ring(world())).is_general());
    // A rigid motion carries the touch with it.
    let o = p(1.0, -2.0, 0.5);
    let (z, x) = (va([0.3, -0.4, 0.866]), va([0.8, 0.6, 0.0]));
    let tf = frame(o, z, x);
    let y = *tf.z().cross(*tf.x()).normalized().unwrap();
    let to = |l: [f64; 3]| o + *tf.x() * l[0] + y * l[1] + *tf.z() * l[2];
    got(
        "moved",
        &ring(tf),
        &post(frame(to([68.0, 0.0, 0.0]), z, x), 1.0, [0.0, 10.0]),
        &[(arr(to([86.0, 0.0, 0.0])), Contact::Tangent)],
    );
}

// ------------------------------------------- ported from the pin (81 §9): unequal extents

/// Two radius-5 cylinders along z, the second's axis at `(e, 0)`, over the heights `ha` and
/// `hb` from frames at height `z0`.
fn upright(e: f64, z0: f64, ha: [f64; 2], hb: [f64; 2]) -> (Side, Side) {
    let at = |x: f64| frame(p(x, 0.0, z0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    (
        cylinder(at(0.0), 5.0, Sense::Forward, TURN, ha),
        cylinder(at(e), 5.0, Sense::Forward, TURN, hb),
    )
}

/// The answer is one line along z through each of `xy`, each running from `z[0]` to `z[1]`
/// (the overlap of both extents), and each `contact`.
fn axial_lines(name: &str, a: &Side, b: &Side, xy: &[(f64, f64)], z: [f64; 2], contact: Contact) {
    let (curves, points) = pieces(name, solve(a, b));
    assert!(points.is_empty(), "{name}: {points:?}");
    assert_eq!(curves.len(), xy.len(), "{name}: {curves:?}");
    for c in &curves {
        assert_eq!(c.contact, contact, "{name}");
        let qs = samples(c, 8);
        let line = xy
            .iter()
            .find(|&&(x, y)| fmath::hypot(qs[0].x - x, qs[0].y - y) <= NEAR)
            .unwrap_or_else(|| panic!("{name}: {:?} on no line", qs[0]));
        for q in &qs {
            assert!(
                fmath::hypot(q.x - line.0, q.y - line.1) <= NEAR,
                "{name}: {q:?}"
            );
        }
        let (lo, hi) = (qs[0].z.min(qs[8].z), qs[0].z.max(qs[8].z));
        assert!(
            (lo - z[0]).abs() <= NEAR && (hi - z[1]).abs() <= NEAR,
            "{name}: from {lo} to {hi}"
        );
    }
    for &(x, y) in xy {
        assert!(
            curves.iter().any(|c| fmath::hypot(
                c.curve.point(c.span.min()).x - x,
                c.curve.point(c.span.min()).y - y
            ) <= NEAR),
            "{name}: no line at ({x}, {y})"
        );
    }
}

/// Axes 6 apart cross in the lines at `(3, +-4)`; 10 apart touch along `(5, 0)`. Each line
/// runs over the overlap of the two extents, whichever face ends first, in either order.
#[test]
fn parallel_cylinders_end_their_lines_where_either_extent_ends() {
    let cross = [(3.0, 4.0), (3.0, -4.0)];
    for (ha, hb, z) in [
        ([1.0, 4.0], [2.0, 5.0], [2.0, 4.0]),
        ([0.0, 4.0], [-20.0, 20.0], [0.0, 4.0]),
        ([0.0, 4.0], [0.0, 12.0], [0.0, 4.0]),
        ([0.0, 12.0], [0.0, 4.0], [0.0, 4.0]),
    ] {
        let (a, b) = upright(6.0, 0.0, ha, hb);
        let name = format!("crossing {ha:?} {hb:?}");
        axial_lines(&name, &a, &b, &cross, z, Contact::Transversal);
        axial_lines(&name, &b, &a, &cross, z, Contact::Transversal);
        let (a, b) = upright(10.0, 0.0, ha, hb);
        let name = format!("touching {ha:?} {hb:?}");
        axial_lines(&name, &a, &b, &[(5.0, 0.0)], z, Contact::Tangent);
    }
    // Frames below the origin: heights [1, 11] and [0, 12] from z = -1 overlap on [0, 10].
    let (a, b) = upright(6.0, -1.0, [1.0, 11.0], [0.0, 12.0]);
    axial_lines("lowered", &a, &b, &cross, [0.0, 10.0], Contact::Transversal);
    axial_lines("lowered", &b, &a, &cross, [0.0, 10.0], Contact::Transversal);
}

/// Extents apart along the axis share nothing; extents that abut at z = 4 share only the two
/// points `(3, +-4, 4)` of the crossing lines.
#[test]
fn parallel_cylinders_apart_or_abutting_along_their_axes() {
    let (a, b) = upright(6.0, 0.0, [1.0, 4.0], [5.0, 9.0]);
    let (curves, points) = pieces("apart", solve(&a, &b));
    assert!(
        curves.is_empty() && points.is_empty(),
        "{curves:?} {points:?}"
    );
    let (a, b) = upright(6.0, 0.0, [1.0, 4.0], [4.0, 9.0]);
    let (curves, points) = pieces("abutting", solve(&a, &b));
    let mut at: Vec<Point3> = points.iter().map(|x| x.point).collect();
    for c in &curves {
        at.extend(samples(c, 4));
    }
    let want = [p(3.0, 4.0, 4.0), p(3.0, -4.0, 4.0)];
    assert!(!at.is_empty());
    for q in &at {
        assert!(
            want.iter().any(|w| w.distance(*q) <= NEAR),
            "abutting: {q:?}"
        );
    }
    for w in &want {
        assert!(
            at.iter().any(|q| w.distance(*q) <= NEAR),
            "abutting: {w:?} missing"
        );
    }
}

// ---------------------------------------------------------------- parallel walls (#23277)

/// How far `q` stands off the wall of radius `r + k h` about the vertical axis through
/// `(cx, cy)`, `h` the height above `z0`: along its normal, in closed form.
fn off_wall(q: Point3, [cx, cy, z0]: [f64; 3], r: f64, k: f64) -> f64 {
    let rho = fmath::hypot(q.x - cx, q.y - cy);
    ((rho - (r + k * (q.z - z0))) / fmath::hypot(1.0, k)).abs()
}

/// A frame at `o` whose z times `s` is up: either sense, the same wall over the same heights.
fn up(o: Point3, s: Sense) -> Frame {
    let z = if s == Sense::Forward { 1.0 } else { -1.0 };
    frame(o, v(0.0, 0.0, z), v(1.0, 0.0, 0.0))
}

/// Both orders and both senses of each side: the same answer (shape only).
fn each_order(
    a: &dyn Fn(Sense) -> Side,
    b: &dyn Fn(Sense) -> Side,
    tol: f64,
) -> Vec<Closed<Intersection>> {
    let mut out = Vec::new();
    for sa in [Sense::Forward, Sense::Reversed] {
        for sb in [Sense::Forward, Sense::Reversed] {
            let (x, y) = (a(sa), b(sb));
            out.push(solve_at(&x, &y, tol));
            out.push(solve_at(&y, &x, tol));
        }
    }
    out
}

/// Ported from the pin (#23277, case `19685-hole-pattern-in-a-hollow-cone-top`): a cone
/// `r 3` at `z 0` to `r 0.5` at `z 1000` (`k = 0.0025`), shelled 0.05 inward, its inner wall
/// `r_i(z) = 3 - k z - 0.05 sqrt(1 + k^2)` from the floor at `z 0.05` to the open top; a hole
/// `r 0.05` centred at `x -0.4`, 0.4 deep down from the top, reaches `r 0.45` at the rim
/// where `r_i(1000) = 0.44999984`. Its wall overlaps the cavity's by `1.56e-7` at the rim and
/// less below (none at `z 999.9999375`), under the tolerance `1e-5`: the walls touch at the
/// rim, at `x = -(0.45 + r_i(1000)) / 2`, and cross nowhere. The pin traced the thin lens
/// between the rim circles' crossings, a face the merge then found in no region; here the
/// closed form answered `General` and the general method found nothing.
#[test]
fn a_hole_grazing_a_hollow_cones_inner_wall_at_its_rim_touches_there() {
    let tol = 1e-5;
    let k = 0.0025f64;
    let ri = 3.0 - 0.05 * fmath::hypot(1.0, k);
    let rim = ri - k * 1000.0;
    let wall = |s: Sense| {
        cone(
            up(p(0.0, 0.0, 0.0), s),
            ri,
            -fmath::atan(k),
            s,
            TURN,
            [0.05, 1000.0],
        )
    };
    let hole_at = |x: f64, top: f64| {
        move |s: Sense| cylinder(up(p(x, 0.0, 999.6), s), 0.05, s, TURN, [0.0, top])
    };
    let want = p(-0.5 * (0.45 + rim), 0.0, 1000.0);
    // The hole to the rim, and through it past the open top: one touch at the rim.
    for top in [0.4, 0.8] {
        for got in each_order(&wall, &hole_at(-0.4, top), tol) {
            let (curves, points) = pieces("rim", got);
            assert!(curves.is_empty(), "{curves:?}");
            let [x] = points.as_slice() else {
                panic!("{points:?}");
            };
            assert_eq!(x.contact, Contact::Tangent);
            assert!(x.point.distance(want) <= 1e-9, "{x:?} against {want:?}");
            assert!(off_wall(x.point, [0.0, 0.0, 0.0], ri, -k) <= tol);
            assert!(off_wall(x.point, [-0.4, 0.0, 0.0], 0.05, 0.0) <= tol);
        }
    }
    // Moved 2e-5 deeper into the wall: the rim's lens is past the tolerance, a crossing.
    for got in each_order(&wall, &hole_at(-0.40002, 0.4), tol) {
        assert!(got.as_solved().is_none(), "{got:?}");
    }
    // Moved 1e-3 back from the wall: apart all along.
    for got in each_order(&wall, &hole_at(-0.399, 0.4), tol) {
        assert!(
            matches!(got.as_solved(), Some(Intersection::Empty)),
            "{got:?}"
        );
    }
}

/// A cylinder `r 1` inside a cone `r 1.5 + 1e-7 h` over heights 0 to 10, their axes
/// `0.5 + 5e-7` apart: the inner gap `d - (r1 - r2)` is `5e-7` at the bottom and `-5e-7` at
/// the top, both within the tolerance: one tangent line, the generator from the bottom's
/// touch point to the top's.
#[test]
fn parallel_walls_touching_at_both_ends_touch_along_the_generator() {
    let tol = 1e-5;
    let k = 1e-7_f64;
    let d = 0.5 + 5e-7;
    let a = |s: Sense| {
        cone(
            up(p(0.0, 0.0, 0.0), s),
            1.5,
            fmath::atan(k),
            s,
            TURN,
            [0.0, 10.0],
        )
    };
    let b = |s: Sense| cylinder(up(p(d, 0.0, 0.0), s), 1.0, s, TURN, [-1.0, 11.0]);
    for got in each_order(&a, &b, tol) {
        let (curves, points) = pieces("generator", got);
        assert!(points.is_empty(), "{points:?}");
        let [c] = curves.as_slice() else {
            panic!("{curves:?}");
        };
        assert_eq!(c.contact, Contact::Tangent);
        let (p0, p1) = (c.curve.point(c.span.min()), c.curve.point(c.span.max()));
        let (lo, hi) = (p0.z.min(p1.z), p0.z.max(p1.z));
        assert!(
            lo.abs() <= 1e-9 && (hi - 10.0).abs() <= 1e-9,
            "{p0:?} {p1:?}"
        );
        for q in samples(c, 16) {
            assert!(off_wall(q, [0.0, 0.0, 0.0], 1.5, k) <= tol, "{q:?}");
            assert!(off_wall(q, [d, 0.0, 0.0], 1.0, 0.0) <= tol, "{q:?}");
        }
    }
}

// ------------------------------------------------- parallel walls sloping alike (PF37)

/// The curves of every order and sense of `a` and `b`: each on both walls (`(axis, r, k)`
/// about the vertical axis through `axis`), their ends at the heights `ends`.
fn on_both_walls(
    name: &str,
    a: &dyn Fn(Sense) -> Side,
    b: &dyn Fn(Sense) -> Side,
    walls: [([f64; 3], f64, f64); 2],
    ends: [f64; 2],
) {
    let tol = 1e-6;
    for got in each_order(a, b, tol) {
        let (curves, points) = pieces(name, got);
        assert!(points.is_empty(), "{name}: {points:?}");
        assert!(!curves.is_empty(), "{name}: no curve");
        let mut zs = Vec::new();
        for c in &curves {
            assert_eq!(c.contact, Contact::Transversal, "{name}");
            for q in samples(c, 32) {
                for (axis, r, k) in walls {
                    let off = off_wall(q, axis, r, k);
                    assert!(off <= 1e-9, "{name}: {q:?} off {off}");
                }
                zs.push(q.z);
            }
        }
        let lo = zs.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = zs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        assert!(
            (lo - ends[0]).abs() <= 1e-6 && (hi - ends[1]).abs() <= 1e-6,
            "{name}: heights {lo} to {hi}"
        );
    }
}

/// The pin's #24197 (case `7770`, the disc-rim chamfer across a hole-rim chamfer): the hole's
/// chamfer cone `r 1 + z` about `(35, 0)` and the rim's `r 54 - z` about the z axis, both
/// over `z` 4 to 10, axes parallel and walls at 45 degrees either way. They meet in one
/// conic, `a`'s section by the plane their equations differ by: its foot at `(45, 0, 9)`,
/// where `35 + (z + 1) = 54 - z`, and its ends on the rim at `z = 10`. The closed form had
/// answered `General` and the general method found no crossing.
#[test]
fn cones_with_parallel_axes_sloping_alike_meet_in_a_conic() {
    let q = FRAC_PI_4;
    let hole = |s: Sense| cone(up(p(35.0, 0.0, 0.0), s), 1.0, q, s, TURN, [4.0, 10.0]);
    let rim = |s: Sense| cone(up(p(0.0, 0.0, 0.0), s), 54.0, -q, s, TURN, [4.0, 10.0]);
    on_both_walls(
        "crossed chamfers",
        &hole,
        &rim,
        [([35.0, 0.0, 0.0], 1.0, 1.0), ([0.0, 0.0, 0.0], 54.0, -1.0)],
        [9.0, 10.0],
    );
    // Sloping the same way: a cone `r 1 + z` about the z axis and one `r 1.5 + z` a unit
    // off it, over `z` 0 to 5; they meet where `2 x - 1 = (1 + z)^2 - (1.5 + z)^2`, the
    // plane `x = -(0.25 + z) / 2`, which cuts both walls at every height from 0 to 5.
    let a = |s: Sense| cone(up(p(0.0, 0.0, 0.0), s), 1.0, q, s, TURN, [0.0, 5.0]);
    let b = |s: Sense| cone(up(p(1.0, 0.0, 0.0), s), 1.5, q, s, TURN, [0.0, 5.0]);
    on_both_walls(
        "nested cones",
        &a,
        &b,
        [([0.0, 0.0, 0.0], 1.0, 1.0), ([1.0, 0.0, 0.0], 1.5, 1.0)],
        [0.0, 5.0],
    );
}

/// Tilted or resloped past the tolerance, the pair is no longer one conic: `General`.
#[test]
fn cones_sloping_alike_past_the_tolerance_are_general() {
    let q = FRAC_PI_4;
    let hole = |s: Sense| cone(up(p(35.0, 0.0, 0.0), s), 1.0, q, s, TURN, [4.0, 10.0]);
    let steeper = |s: Sense| {
        cone(
            up(p(0.0, 0.0, 0.0), s),
            54.0,
            -q - 1e-4,
            s,
            TURN,
            [4.0, 10.0],
        )
    };
    for got in each_order(&hole, &steeper, 1e-6) {
        assert!(got.as_solved().is_none(), "{got:?}");
    }
}

// ------------------------------------------------------- cones sharing an apex (PF1557)

/// The nappe of a cone of half-angle `half` about `z` from its apex at `apex` out to the
/// height `h` along `z`, in sense `s` (its frame's z is `z` times `s`, so either sense is
/// the same wall). The frame stands a unit up the axis, where the radius is `tan half`.
fn nappe(apex: Point3, z: Vec3, half: f64, h: f64, s: Sense) -> Side {
    let zs = if s == Sense::Forward { z } else { -z };
    cone(
        frame(apex + z, zs, square_to(z)),
        fmath::tan(half),
        half,
        s,
        TURN,
        [-1.0, h - 1.0],
    )
}

/// How far `q` lies from the double cone of half-angle `half` about `z` at `apex`.
fn off_nappe(q: Point3, apex: Point3, z: Vec3, half: f64) -> f64 {
    let t = q - apex;
    let along = t.dot(z).abs();
    let across = t.cross(z).length();
    (across * fmath::cos(half) - along * fmath::sin(half)).abs()
}

/// `z` turned by `deg` about `y`.
fn turned_about_y(deg: f64) -> Vec3 {
    let a = deg.to_radians();
    v(fmath::sin(a), 0.0, fmath::cos(a))
}

/// Every order and sense of the two nappes (apex at the origin, `a` about `z`, `b` about
/// `z` turned `deg` about `y`, both out to height `h`): the generators each answer gives,
/// each from the apex to an extent's end, on both cones within rounding (a tangent one within
/// the tolerance), with `contact`.
fn apex_lines(half: [f64; 2], deg: f64, h: f64, contact: Contact) -> Vec<Vec<Vec3>> {
    let o = p(0.0, 0.0, 0.0);
    let (za, zb) = (v(0.0, 0.0, 1.0), turned_about_y(deg));
    let a = |s: Sense| nappe(o, za, half[0], h, s);
    let b = |s: Sense| nappe(o, zb, half[1], h, s);
    let mut all = Vec::new();
    for got in each_order(&a, &b, TOL) {
        let (curves, points) = pieces("apex", got);
        assert!(points.is_empty(), "{points:?}");
        let mut dirs = Vec::new();
        for c in &curves {
            assert_eq!(c.contact, contact, "{c:?}");
            let (p0, p1) = (c.curve.point(c.span.min()), c.curve.point(c.span.max()));
            let (near, far) = if p0.distance(o) < p1.distance(o) {
                (p0, p1)
            } else {
                (p1, p0)
            };
            assert!(near.distance(o) <= 1e-9, "{near:?}");
            // A tangent generator lies within the tolerance of both (the depth rule).
            let on = if contact == Contact::Tangent {
                TOL
            } else {
                1e-9
            };
            for q in samples(c, 16) {
                assert!(off_nappe(q, o, za, half[0]) <= on, "{q:?}");
                assert!(off_nappe(q, o, zb, half[1]) <= on, "{q:?}");
            }
            // It runs out to the nearer extent's end: a height `h` up one axis.
            let up = far.to_vec().dot(za).max(far.to_vec().dot(zb));
            let top = far.to_vec().dot(za).min(far.to_vec().dot(zb));
            assert!(
                (up - h).abs() <= 1e-9 && top <= h + 1e-9,
                "{far:?} ends at {up}"
            );
            dirs.push(*far.to_vec().normalized().unwrap());
        }
        dirs.sort_by(|x, y| x.y.total_cmp(&y.y));
        all.push(dirs);
    }
    all
}

/// brep-bench's `singular/sectors-sharing-an-apex`: two 45 degree cones with a common apex,
/// axes 60 degrees apart, meet along the two generators `d` with `d . z_a = d . z_b =
/// cos 45`, `d = (1 / sqrt 6, +- 1 / sqrt 3, 1 / sqrt 2)`, `z_b` in the `x z` plane. The general method was left an undecided region at the apex
/// (Miller-Goldman has no sphere there). Both sizes, every order and sense.
#[test]
fn cones_sharing_an_apex_meet_along_two_generators() {
    let q = FRAC_PI_4;
    let want = [
        v(1.0 / 6f64.sqrt(), -1.0 / 3f64.sqrt(), 0.5f64.sqrt()),
        v(1.0 / 6f64.sqrt(), 1.0 / 3f64.sqrt(), 0.5f64.sqrt()),
    ];
    for h in [10.0 * fmath::cos(q), 100.0 * fmath::cos(q)] {
        for dirs in apex_lines([q, q], 60.0, h, Contact::Transversal) {
            assert_eq!(dirs.len(), 2, "{dirs:?}");
            for (d, w) in dirs.iter().zip(want) {
                assert!((*d - w).length() <= 1e-12, "{d:?} against {w:?}");
            }
        }
    }
}

/// Unequal half-angles, 30 and 50 degrees, axes 60 apart (`20 <= 60 <= 80`): two
/// generators; 30 and 50 degrees with axes 10 apart (inside `|30 - 50|`) and 30 and 30 with
/// axes 70 apart (past `30 + 30`): the apex alone, where both extents hold it.
#[test]
fn cones_sharing_an_apex_with_unequal_half_angles() {
    let (a, b) = (30f64.to_radians(), 50f64.to_radians());
    for dirs in apex_lines([a, b], 60.0, 5.0, Contact::Transversal) {
        assert_eq!(dirs.len(), 2, "{dirs:?}");
    }
    let o = p(0.0, 0.0, 0.0);
    for (half, deg) in [([a, b], 10.0), ([a, a], 70.0)] {
        let x = |s: Sense| nappe(o, v(0.0, 0.0, 1.0), half[0], 5.0, s);
        let y = |s: Sense| nappe(o, turned_about_y(deg), half[1], 5.0, s);
        for got in each_order(&x, &y, TOL) {
            let (curves, points) = pieces("apex alone", got);
            assert!(curves.is_empty(), "{curves:?}");
            let [x] = points.as_slice() else {
                panic!("{points:?}");
            };
            assert_eq!(x.contact, Contact::Tangent);
            assert!(x.point.distance(o) <= 1e-12, "{x:?}");
        }
    }
}

/// Two 30 degree cones whose axes are 60 degrees apart touch along the one generator
/// between the axes, `d` at 30 degrees from each; turned `1e-9` rad either way the lens
/// (or gap) is still within the tolerance over the extent: one tangent generator. Turned
/// 1e-6 rad closer, two generators; 1e-6 rad farther, the apex alone.
#[test]
fn cones_sharing_an_apex_tangent_along_a_generator() {
    let a = 30f64.to_radians();
    let want = turned_about_y(30.0);
    for turn in [0.0f64, 1e-9, -1e-9] {
        let deg = 60.0 + turn.to_degrees();
        for dirs in apex_lines([a, a], deg, 5.0, Contact::Tangent) {
            let [d] = dirs.as_slice() else {
                panic!("{dirs:?}");
            };
            assert!((*d - want).length() <= 1e-8, "{d:?}");
        }
    }
    let closer = 60.0 - 1e-6f64.to_degrees();
    for dirs in apex_lines([a, a], closer, 5.0, Contact::Transversal) {
        assert_eq!(dirs.len(), 2, "{dirs:?}");
    }
    let o = p(0.0, 0.0, 0.0);
    let farther = 60.0 + 1e-6f64.to_degrees();
    let x = |s: Sense| nappe(o, v(0.0, 0.0, 1.0), a, 5.0, s);
    let y = |s: Sense| nappe(o, turned_about_y(farther), a, 5.0, s);
    for got in each_order(&x, &y, TOL) {
        let (curves, points) = pieces("apart", got);
        assert!(curves.is_empty(), "{curves:?}");
        assert_eq!(points.len(), 1, "{points:?}");
    }
}

/// One axis: the same cone twice is one surface (`Coincident`); a steeper cone on the same
/// axis and apex meets it at the apex alone.
#[test]
fn cones_sharing_an_apex_and_an_axis() {
    let o = p(0.0, 0.0, 0.0);
    let z = v(0.0, 0.0, 1.0);
    let q = FRAC_PI_4;
    let x = |s: Sense| nappe(o, z, q, 5.0, s);
    for got in each_order(&x, &x, TOL) {
        assert!(
            matches!(got.as_solved(), Some(Intersection::Coincident(_))),
            "{got:?}"
        );
    }
    let y = |s: Sense| nappe(o, z, 1.0, 5.0, s);
    for got in each_order(&x, &y, TOL) {
        let (curves, points) = pieces("one axis", got);
        assert!(curves.is_empty(), "{curves:?}");
        let [x] = points.as_slice() else {
            panic!("{points:?}");
        };
        assert!(x.point.distance(o) <= 1e-12, "{x:?}");
    }
}

// ------------------------------------------------ a cone and a cylinder sharing a generator

/// The wedge's cone of `ledger-blend-54`'s probe (b) set upright: apex at the origin, axis
/// `z`, slope `1 / 2` (a generator through `(5, 0, 10)` and `(10, 0, 20)`), heights 10 to 20
/// above the apex, `+- 0.4` rad about the generator along `x`; and a cylinder of radius `r`
/// whose axis runs along that generator `r` from it towards `side y` (the cone's way round
/// there), over twice the generator's length. Every order and sense.
fn wedge_and_rod(r: f64, side: f64, around: [f64; 2]) -> Vec<Closed<Intersection>> {
    let k = 0.5;
    let half = fmath::atan(k);
    let span = [0.0, around[1] - around[0]];
    let d = *v(k, 0.0, 1.0).normalized().unwrap();
    // The frame's z is the axis times the sense, so its `y`, and the way `u` turns, flip
    // with it: the reversed cone starts its angles at the wedge's other end.
    let a = move |s: Sense| {
        let (z, at) = if s == Sense::Forward {
            (1.0, around[0])
        } else {
            (-1.0, around[1])
        };
        let x0 = v(fmath::cos(at), fmath::sin(at), 0.0);
        cone(
            frame(p(0.0, 0.0, 10.0), v(0.0, 0.0, z), x0),
            5.0,
            half,
            s,
            span,
            [0.0, 10.0],
        )
    };
    let b = move |s: Sense| {
        let z = if s == Sense::Forward { d } else { -d };
        cylinder(
            frame(p(0.0, side * r, 0.0), z, square_to(z)),
            r,
            s,
            TURN,
            [0.0, 50.0],
        )
    };
    each_order(&a, &b, TOL)
}

/// Row PF1996: a cone and a cylinder whose axis runs along one of its generators at its
/// radius from it share that generator; the rest of their quartic (a cubic) stays off the
/// wedge's angles for the probe's radii 20 and 60 (on the `+y` side the wedge's part past the
/// generator runs inside the rod, on the `-y` side outside it). The answer is the generator
/// itself, a `Line`, from height 10 to 20 (`(5, 0, 10)` to `(10, 0, 20)`), crossing. The
/// general path traced it as a cubic NURBS, which a blend on the edge cannot read as a ruling.
#[test]
fn a_cone_and_a_cylinder_sharing_a_generator_meet_along_it() {
    let (lo, hi) = (p(5.0, 0.0, 10.0), p(10.0, 0.0, 20.0));
    for r in [20.0, 60.0] {
        for side in [1.0, -1.0] {
            for got in wedge_and_rod(r, side, [-0.4, 0.4]) {
                let (curves, points) = pieces("generator", got);
                assert!(points.is_empty(), "{points:?}");
                let [c] = curves.as_slice() else {
                    panic!("r {r} side {side}: {curves:?}");
                };
                assert!(matches!(c.curve, Curve::Line(_)), "{c:?}");
                assert_eq!(c.contact, Contact::Transversal);
                let (p0, p1) = (c.curve.point(c.span.min()), c.curve.point(c.span.max()));
                let ends = [
                    p0.distance(lo) + p1.distance(hi),
                    p0.distance(hi) + p1.distance(lo),
                ];
                assert!(ends[0].min(ends[1]) <= 1e-12, "{p0:?} {p1:?}");
            }
        }
    }
}

/// The same pair where the rest of the quartic reaches both extents: a rod of radius 2 (the
/// wedge leaves it within its angles) and the whole turn of the cone (the rest meets it past
/// the wedge's angles): the closed form leaves the pair to the general path.
#[test]
fn a_cone_and_a_cylinder_sharing_a_generator_whose_rest_reaches_both_are_general() {
    for (r, around) in [(2.0, [-0.4, 0.4]), (20.0, [-PI, PI])] {
        for got in wedge_and_rod(r, 1.0, around) {
            assert!(matches!(got, Closed::General), "r {r}: {got:?}");
        }
    }
}

/// The distance of `q` from `s` in plain `f64`, as a writer reading the curve finds it: a
/// plane's, a cylinder's off its axis less its radius, a sphere's off its centre less its
/// radius.
fn miss(s: &Surface, q: Point3) -> f64 {
    match s {
        Surface::Plane(k) => (q - k.frame().origin()).dot(*k.frame().z()).abs(),
        Surface::Cylinder(k) => {
            let (o, z) = (k.frame().origin(), *k.frame().z());
            let w = q - o;
            (w - z * w.dot(z)).length() - k.radius().mm()
        }
        Surface::Sphere(k) => (q - k.frame().origin()).length() - k.radius().mm(),
        _ => panic!("no plain distance for {s:?}"),
    }
    .abs()
}

/// PF7630: a mouth's lines on a narrow plane face leaning well off the axis. The face clips them
/// by their feet, so they run on past the heights it spans; they still end within the zone of it.
#[test]
fn a_mouth_on_a_narrow_leaning_strip_stays_within_the_zone() {
    let zone = 1e-5;
    let acc = Accuracy::new(Length::from_mm(zone)).unwrap();
    let res = Resolution::new(Length::from_mm(zone)).unwrap();
    let pin = cylinder(world(), 2.0, Sense::Forward, [0.0, TAU], [-3.0, 3.0]);
    for slope in [-0.6, 0.6] {
        let strip = plane_side(
            frame(p(2.0, 0.0, 0.0), v(0.8, 0.0, slope), v(0.0, 1.0, 0.0)),
            [-2.5, 2.5],
            [-0.5 * zone, 0.5 * zone],
        );
        for (a, b) in [(&pin, &strip), (&strip, &pin)] {
            let ans = analytic::opened(
                &a.surface,
                &a.extent,
                &b.surface,
                &b.extent,
                [acc, acc],
                res,
            )
            .unwrap_or_else(|| panic!("{slope}: no mouth"));
            let (curves, _) = pieces("strip", ans);
            assert_eq!(curves.len(), 2, "{slope}: {curves:?}");
            for c in &curves {
                let far = [c.span.min(), c.span.max()]
                    .map(|t| miss(&strip.surface, c.curve.point(t)))
                    .into_iter()
                    .fold(0.0, f64::max);
                assert!(
                    (far - zone).abs() <= 1e-9 * zone && c.near.mm() <= zone * (1.0 + 1e-9),
                    "{slope}: {far} off, record {}",
                    c.near.mm()
                );
            }
        }
    }
}

/// PF7630: the near end of a mouth's lines on a plane leaning 0.96 along the axis. The lines stand
/// `0.52` zones off the plane at the shared heights' near end, so a plane face ending there ends
/// them `0.96 * 0.52 / 0.28^2 = 6.37` zones short, past all of the `0.5` zones shared: no mouth.
/// Where the cylinder ends them at both ends instead, over heights the tolerance tells from a
/// point, they fill the heights and the mouth stands.
#[test]
fn a_mouth_whose_lines_a_steep_plane_face_ends_short_is_none() {
    let zone = 1e-5;
    let acc = Accuracy::new(Length::from_mm(zone)).unwrap();
    let res = Resolution::new(Length::from_mm(zone)).unwrap();
    // Heights of the case as given, mirrored with the plane where `z` is -1.
    let heights = |z: f64, [a, b]: [f64; 2]| [(z * a).min(z * b), (z * a).max(z * b)];
    for (x, z) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
        let f = frame(p(2.0 * x, 0.0, 0.0), v(0.28 * x, 0.0, 0.96 * z), Vec3::Y);
        for (wall, plane, lines) in [
            ([-0.25 * zone, 3.0], [-3.0 * zone, 0.25 * zone], 0),
            ([-0.51 * zone, 0.51 * zone], [-3.0 * zone, 3.0 * zone], 2),
        ] {
            let pin = cylinder(world(), 2.0, Sense::Forward, [0.0, TAU], heights(z, wall));
            let rise = f.y().z;
            let strip = plane_side(
                f,
                [-2.5, 2.5],
                heights(rise.signum(), heights(z, plane).map(|h| h / rise.abs())),
            );
            for (a, b) in [(&pin, &strip), (&strip, &pin)] {
                let ans = analytic::opened(
                    &a.surface,
                    &a.extent,
                    &b.surface,
                    &b.extent,
                    [acc, acc],
                    res,
                );
                if lines == 0 {
                    assert!(ans.is_none(), "{x} {z}: {ans:?}");
                    continue;
                }
                let ans = ans.unwrap_or_else(|| panic!("{x} {z}: no mouth"));
                let (curves, _) = pieces("steep strip", ans);
                assert_eq!(curves.len(), lines, "{x} {z}: {curves:?}");
                for c in &curves {
                    let ends = [c.span.min(), c.span.max()].map(|t| c.curve.point(t));
                    let tall = (ends[1].z - ends[0].z).abs();
                    let far = ends
                        .map(|q| miss(&strip.surface, q))
                        .into_iter()
                        .fold(0.0, f64::max);
                    assert!(
                        (tall - 1.02 * zone).abs() <= 1e-9 * zone && far <= zone * (1.0 + 1e-9),
                        "{x} {z}: {tall} tall, {far} off"
                    );
                }
            }
        }
    }
}

/// PF2995: every curve of an opened mouth (two parallel cylinders touching, side by side or
/// one inside the other, a plane along a cylinder, a plane on a sphere) records a bound on
/// its distance from both surfaces that no point of it, evaluated in plain `f64`, passes
/// (a line placed exactly the zone off a pin evaluated a hair past a record of the zone),
/// and the bound is the zone within its rounding.
#[test]
fn an_opened_mouths_records_hold_every_point_of_its_curves() {
    let zone = 1e-5;
    let acc = Accuracy::new(Length::from_mm(zone)).unwrap();
    let res = Resolution::new(Length::from_mm(zone)).unwrap();
    let around = [0.0, TAU];
    let rod = |x: f64, y: f64, r: f64, h: [f64; 2]| {
        cylinder(
            frame(p(x, y, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
            r,
            Sense::Forward,
            around,
            h,
        )
    };
    let flat = plane_side(world(), [-20.0, 20.0], [-20.0, 20.0]);
    let pairs = [
        (
            "two pins side by side",
            rod(0.3, 0.7, 5.0, [0.0, 10.0]),
            rod(10.3, 0.7, 5.0, [-5.0, 15.0]),
        ),
        (
            "unequal pins at an angle",
            rod(-1.1, 2.9, 2.5, [0.0, 7.0]),
            rod(-1.1 + 6.0 * 0.6, 2.9 + 6.0 * 0.8, 3.5, [0.0, 7.0]),
        ),
        (
            "a pin inside a bore",
            rod(0.7, 0.0, 4.0, [0.0, 10.0]),
            rod(0.7 + 1.3, 0.0, 5.3, [0.0, 10.0]),
        ),
        (
            "a plane along a pin",
            cylinder(
                frame(p(0.0, 0.0, 3.7), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
                3.7,
                Sense::Forward,
                around,
                [-9.0, 9.0],
            ),
            plane_side(world(), [-20.0, 20.0], [-20.0, 20.0]),
        ),
        (
            "a ball on a plane",
            sphere(
                frame(p(0.3, -0.2, 2.9), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
                2.9,
                Sense::Forward,
                around,
                [-FRAC_PI_2, FRAC_PI_2],
            ),
            flat,
        ),
    ];
    for (name, a, b) in &pairs {
        let ans = analytic::opened(
            &a.surface,
            &a.extent,
            &b.surface,
            &b.extent,
            [acc, acc],
            res,
        )
        .unwrap_or_else(|| panic!("{name}: no mouth"));
        let (curves, _) = pieces(name, ans);
        assert!(!curves.is_empty(), "{name}: no curve");
        for c in &curves {
            let near = c.near.mm();
            assert!(
                near <= zone * (1.0 + 1e-9),
                "{name}: record {near} past the zone"
            );
            let (t0, t1) = (c.span.min(), c.span.max());
            for i in 0..=400 {
                let q = c.curve.point(t0 + (t1 - t0) * f64::from(i) / 400.0);
                for s in [&a.surface, &b.surface] {
                    let d = miss(s, q);
                    assert!(d <= near, "{name}: a point {d} off past the record {near}");
                }
            }
        }
    }
}

/// PF3853: a plane along a pin leaning half the zone over the plane face's half length from a
/// pivot at its end (the tangent ruling on the plane at one end of the face, the zone off at
/// the other: the knife edge between the mouth's lines and no mouth). The lines would stand
/// the zone off at the far end and on the plane at the near one, their width closed to
/// rounding; the wall under the zone is the conic region about the near end. The mouth is a
/// slot instead: two lines from the near end, standing the zone off the plane at the slot's
/// top, two thirds of the way along (`L = 2 zone / (3 g)`), and the pin's circle there between
/// them. Each curve's record holds every point of it and is the zone within its rounding;
/// the circle's arc ends at the lines' ends, which are the two corners the answer lists.
/// The pin's seam is beside the slot or on its touch line (PF4843: there the arc's distance
/// from the plane turns at the seam, its angle on `atan2`'s cut, and its record was the far
/// side's `2 r`).
#[test]
fn a_plane_along_a_pin_leaning_half_the_zone_opens_a_slot() {
    let zone = 1e-5;
    let acc = Accuracy::new(Length::from_mm(zone)).unwrap();
    let res = Resolution::new(Length::from_mm(zone)).unwrap();
    let r = 3.7;
    for (pivot, sign, down) in [
        (-9.0, 1.0, false),
        (9.0, -1.0, false),
        (-9.0, 1.0, true),
        (9.0, -1.0, true),
    ] {
        let name = format!("pivot {pivot} seam on the touch line {down}");
        // the axis along x leaning `t` toward +z; its gap over the plane z = 0 is 0 at `pivot`
        // and `18 t / sqrt(1 + t^2)` = the zone at the far end
        let t = sign * zone / (18.0 * 18.0 - zone * zone).sqrt();
        let c = 1.0 / (1.0 + t * t).sqrt();
        let oz = (r - pivot * t) * c;
        let pin = cylinder(
            frame(
                p(0.0, 0.0, oz),
                v(c, 0.0, t * c),
                if down {
                    v(t * c, 0.0, -c)
                } else {
                    v(0.0, 1.0, 0.0)
                },
            ),
            r,
            Sense::Forward,
            [0.0, TAU],
            [-9.0, 9.0],
        );
        let flat = plane_side(world(), [-9.0, 9.0], [-20.0, 20.0]);
        let ans = analytic::opened(
            &pin.surface,
            &pin.extent,
            &flat.surface,
            &flat.extent,
            [acc, acc],
            res,
        )
        .unwrap_or_else(|| panic!("{name}: no mouth"));
        let (curves, points) = pieces(&name, ans);
        let lines = curves
            .iter()
            .filter(|c| matches!(c.curve, Curve::Line(_)))
            .count();
        let arcs = curves
            .iter()
            .filter(|c| matches!(c.curve, Curve::Circle(_)))
            .count();
        assert_eq!((lines, arcs, curves.len()), (2, 1, 3), "{name}: {curves:?}");
        assert_eq!(points.len(), 2, "{name}: the corners {points:?}");
        for q in &points {
            let ends = curves
                .iter()
                .flat_map(|c| [c.span.min(), c.span.max()].map(|s| c.curve.point(s)))
                .filter(|e| e.distance(q.point) < 1e-9)
                .count();
            assert_eq!(ends, 2, "{name}: a line and the arc end at {q:?}");
        }
        // the slot's top, two thirds of the way from the pivot, on the axis
        let top = pivot + sign * 12.0;
        for c in &curves {
            let near = c.near.mm();
            assert!(near <= zone * (1.0 + 1e-9), "{name}: record {near}");
            let (t0, t1) = (c.span.min(), c.span.max());
            for i in 0..=400 {
                let q = c.curve.point(t0 + (t1 - t0) * f64::from(i) / 400.0);
                for s in [&pin.surface, &flat.surface] {
                    let d = miss(s, q);
                    assert!(d <= near, "{name}: a point {d} off past the record {near}");
                }
                // the circle lies across the leaning axis: `r t` along x either side of `top`
                assert!(
                    (q.x - pivot).abs() <= (top - pivot).abs() + r * t.abs() * (1.0 + 1e-6),
                    "{name}: {q:?} past the slot's top {top}"
                );
            }
        }
    }
}

#[test]
fn a_sphere_tangent_to_a_ring_torus_inner_equator_crosses_there_as_a_sampled_node() {
    // PF3963: the ring torus R 0.6 r 0.03 and a sphere of radius r + d whose centre lies d out
    // from the tube's centre circle, at angle 0.7: the sphere's innermost point is on the
    // torus's inner equator, tangent there. The relative form is indefinite but nearly singular
    // (about -d / r^2 in the meridian, +35 in the parallel): two branches cross at that point,
    // and the survey cannot isolate it at the resolution (a valley of order 2). Prove keeps the
    // refusal; the Sample arm takes the valley as a crossing node (`Owed::SampledNode`, where the
    // pin's traces pass through and are split) and marches its four arms. At d 1e-5 the
    // branches part by 0.036 rad and pass within a step of each other about the sphere's pole,
    // where a step solved on the sphere's seam once landed on the other branch, its tangent
    // turned back (row PF4347): such a step is rejected, as the pin's span test rejects it.
    fn crosses_as_a_sampled_node(d: f64) {
        use scx_num::budget::{Budget, Stop};
        use scx_ssi::general::{self, End, Ends, NodeKind};
        let (big, r, at) = (0.6, 0.03, 0.7f64);
        let ring = torus(world(), big, r, Sense::Forward, TURN, TURN);
        let (cu, su) = (fmath::cos(at), fmath::sin(at));
        let ball = sphere(
            frame(
                pa([(big + d) * cu, (big + d) * su, 0.0]),
                v(0.0, 0.0, 1.0),
                v(1.0, 0.0, 0.0),
            ),
            r + d,
            Sense::Forward,
            TURN,
            [-FRAC_PI_2, FRAC_PI_2],
        );
        let tol = 1e-5;
        let acc = Accuracy::new(Length::from_mm(tol)).unwrap();
        let res = Resolution::new(Length::from_mm(tol)).unwrap();
        let node = p((big - r) * cu, (big - r) * su, 0.0);
        let ask = |sampled: bool| {
            let (mut budget, stop) = (Budget::new(50_000_000), Stop::new());
            let (a, ae, b, be) = (&ring.surface, &ring.extent, &ball.surface, &ball.extent);
            if sampled {
                general::intersect_sampled(
                    a,
                    ae,
                    b,
                    be,
                    [acc, acc],
                    res,
                    res.approx(),
                    &mut budget,
                    &stop,
                )
            } else {
                general::intersect(
                    a,
                    ae,
                    b,
                    be,
                    [acc, acc],
                    res,
                    res.approx(),
                    &mut budget,
                    &stop,
                )
                .map(|t| (t, None))
            }
        };
        assert!(ask(false).is_err(), "Prove keeps the refusal");
        let (t, owed) = ask(true).expect("the Sample arm answers");
        assert!(owed.is_some(), "a sampled answer owes");
        let crossing: Vec<usize> = (0..t.nodes.len())
            .filter(|&n| t.nodes[n].kind == NodeKind::Crossing)
            .collect();
        assert_eq!(crossing.len(), 1, "{:?}", t.nodes);
        let n = crossing[0];
        assert!(
            (t.nodes[n].point - node).length() < 1e-6,
            "{:?}",
            t.nodes[n]
        );
        // Its arms are read, not shown, and the node says so (row PF6453).
        assert_eq!(t.nodes[n].owed, Some(scx_num::cert::Owed::NodeArmRead));
        // Four arm ends meet the node.
        let arms: usize = t
            .branches
            .iter()
            .map(|b| match b.ends {
                Ends::Open { start, end } => {
                    usize::from(start == End::Node(n)) + usize::from(end == End::Node(n))
                }
                Ends::Closed => 0,
            })
            .sum();
        assert_eq!(arms, 4, "{} branches", t.branches.len());
        // Every branch lies on both surfaces (their distances in closed form).
        let c = pa([(big + d) * cu, (big + d) * su, 0.0]);
        let off_ring = |q: Point3| (fmath::hypot(fmath::hypot(q.x, q.y) - big, q.z) - r).abs();
        let off_ball = |q: Point3| ((q - c).length() - (r + d)).abs();
        for b in &t.branches {
            let dom = b.curve.domain();
            for i in 0..=16 {
                let at = dom.min() + (dom.max() - dom.min()) * f64::from(i) / 16.0;
                let [x, y, z] = b.curve.point(at, scx_nurbs::Approach::Above).unwrap();
                let q = p(x, y, z);
                assert!(off_ring(q) < tol && off_ball(q) < tol, "{q:?}");
            }
        }
    }

    for d in [1e-4, 1e-5] {
        crosses_as_a_sampled_node(d);
    }
}

/// A rod that ends at the node, or as near it as makes no difference, is square to the ruling there and
/// tangent to the conic. Running up to it the rod holds the whole conic, and every place where the
/// stored walls cross inside it is on the ruling below or on the conic. Running up from it, it holds the
/// ruling alone, and the conic is not answered. A rod that ends where the cone does cuts the
/// ruling twice at one place, in no order the stored numbers prove, and goes the general way.
#[test]
fn a_rod_of_the_cones_bend_that_ends_at_the_node_holds_the_conic_whole_or_not_at_all() {
    let node = 4.0 / 3.0;
    let answer = |along: [f64; 2]| {
        let bent = Bent { along, ..BENT };
        let sides = bent.sides();
        let [a, b] = &sides;
        let one = solve_at(a, b, 1e-5);
        let general = one == Closed::General;
        assert_eq!(general, solve_at(b, a, 1e-5) == Closed::General);
        let places: Vec<Point3> = bent_crossings(&sides, &bent)
            .into_iter()
            .filter(|q| {
                let h = 0.6 * q.x + 0.8 * q.z;
                along[0] <= h && h <= along[1]
            })
            .collect();
        ((!general).then(|| pieces("ends", one).0), places)
    };
    let line = |c: &IntersectionCurve| matches!(c.curve, Curve::Line(_));
    for off in [0.0, 1e-15, -1e-15, 1e-9, -1e-9, 1e-6, -1e-6] {
        let (below, places) = answer([-4.0, node + off]);
        let below = below.unwrap_or_else(|| panic!("up to {off}"));
        assert!(below.iter().any(line) && !below.iter().all(line), "{off}");
        assert!(places.len() >= 50, "{off}: {}", places.len());
        let far = farthest(&below, &places);
        assert!(far <= 1e-5, "up to {off}: {far}");
        let (above, _) = answer([node + off, 4.0]);
        assert!(above.is_none_or(|c| c.iter().all(line)), "from {off}");
    }
    assert!(answer([-4.0, 5.0]).0.is_none());
    for along in [[-4.0, 4.5], [-4.0, 5.5], [0.4, 4.0]] {
        assert!(answer(along).0.is_some(), "{along:?}");
    }
}

/// A cone of slope 3/4 and a rod of radius 1 touching it along the ruling `(3, 0, 4) / 5` from the
/// inside, the rod's axis `off` further from the ruling and turned about it by `turn`, in the frame
/// `of` (the images of x, y and z, and of the origin). The cone's and the rod's own x axes are as long
/// as `wide` says, a unit to within what a frame takes; the rod runs over `along`.
#[derive(Clone, Copy)]
struct Bent {
    off: f64,
    turn: f64,
    of: ([Vec3; 3], Point3),
    wide: [f64; 2],
    along: [f64; 2],
}

/// [`Bent`] as the class has it, in the world's frame.
const BENT: Bent = Bent {
    off: 0.0,
    turn: 0.0,
    of: (
        [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ],
        Point3::new(0.0, 0.0, 0.0),
    ),
    wide: [1.0; 2],
    along: [-4.0, 4.0],
};

impl Bent {
    fn vec(&self, q: [f64; 3]) -> Vec3 {
        let [x, y, z] = self.of.0;
        x * q[0] + y * q[1] + z * q[2]
    }

    /// The cone between the heights 0.2 and 4, and the rod over `along` from the apex's foot on it.
    fn sides(&self) -> [Side; 2] {
        let put = |q: [f64; 3]| self.of.1 + self.vec(q);
        let (s, c) = fmath::sin_cos(self.turn);
        let r = 1.0 + self.off;
        let [wide_cone, wide_rod] = self.wide;
        let widened = |f: Frame, by: f64| {
            if by == 1.0 {
                f
            } else {
                Frame::from_axes(f.origin(), *f.x() * by, *f.z()).unwrap()
            }
        };
        let cone = cone(
            widened(
                frame(
                    put([0.0, 0.0, 1.0]),
                    self.vec([0.0, 0.0, 1.0]),
                    self.vec([1.0, 0.0, 0.0]),
                ),
                wide_cone,
            ),
            0.75,
            fmath::atan(0.75),
            Sense::Forward,
            TURN,
            [-0.8, 3.0],
        );
        let rod = cylinder(
            widened(
                frame(
                    put([-0.8 * c * r, s * r, 0.6 * c * r]),
                    self.vec([0.6, 0.0, 0.8]),
                    self.vec([0.0, 1.0, 0.0]),
                ),
                wide_rod,
            ),
            1.0,
            Sense::Forward,
            TURN,
            self.along,
        );
        [cone, rod]
    }
}

/// Places where the stored cone and rod of [`Bent`] cross near the node, in twice a double's
/// precision and by no formula of the kernel's: at the distance `x` off the ruling's tangent plane, on
/// either side of it, the place of the cone's wall where the rod's distance from its axis is
/// its radius, by halving along the ruling between 1.2 and 1.5 from the apex (the node is 4/3 from it).
fn bent_crossings([cone, rod]: &[Side; 2], bent: &Bent) -> Vec<Point3> {
    use scx_testkit::dd::{Dd, dot, lift};
    let (Surface::Cone(k), Surface::Cylinder(q)) = (&cone.surface, &rod.surface) else {
        unreachable!()
    };
    type V = [Dd; 3];
    let of = |v: Vec3| lift([v.x, v.y, v.z]);
    let add = |a: V, b: V, t: Dd| [0, 1, 2].map(|i| a[i] + b[i] * t);
    let less = |a: V, b: V| [0, 1, 2].map(|i| a[i] - b[i]);
    let unit = |v: V| v.map(|x| x / dot(&v, &v).sqrt());
    let (z, g) = (unit(of(*k.frame().z())), unit(of(*q.frame().z())));
    // The stored radii are as long as the x axis and the arcs' stored middle direction make them.
    let long = Dd::new(core::f64::consts::FRAC_1_SQRT_2) * Dd::new(2.0).sqrt();
    let [wide_cone, wide_rod] = bent.wide.map(|w| Dd::new(w) * long);
    let tan = Dd::new(k.slope()) * wide_cone;
    let c = Dd::new(1.0) / (Dd::new(1.0) + tan * tan).sqrt();
    let s = tan * c;
    let apex = add(
        of(k.frame().origin().to_vec()),
        z,
        -(Dd::new(k.radius().mm()) * wide_cone * c / s),
    );
    let axis = of(q.frame().origin().to_vec());
    let [along, up, y] =
        [[0.6, 0.0, 0.8], [-0.8, 0.0, 0.6], [0.0, 1.0, 0.0]].map(|v| of(bent.vec(v)));
    // The cone's place over `d` along the ruling and `x` off its plane, on the side `side`.
    let place = |d: Dd, x: Dd, side: f64| -> V {
        let p = add(add([Dd::new(0.0); 3], along, d), up, x);
        // `(q . z)^2 = c^2 q . q` for `q = p + t y`.
        let (pz, yz, cc) = (dot(&p, &z), dot(&y, &z), c * c);
        let two = yz * yz - cc * dot(&y, &y);
        let one = pz * yz - cc * dot(&p, &y);
        let none = pz * pz - cc * dot(&p, &p);
        let root = (one * one - two * none).sqrt();
        add(add(p, y, -(one / two)), y, root / two * Dd::new(side))
    };
    let gap = |p: V| {
        let w = less(add(apex, p, Dd::new(1.0)), axis);
        let h = dot(&w, &g);
        dot(&w, &w)
            - h * h
            - Dd::new(q.radius().mm()) * Dd::new(q.radius().mm()) * wide_rod * wide_rod
    };
    let mut found = Vec::new();
    for side in [1.0, -1.0] {
        for i in 0..=160 {
            let x = Dd::new(fmath::powf(10.0, -13.0 + f64::from(i) / 16.0));
            let at = |d: Dd| gap(place(d, x, side)).to_f64();
            let (mut lo, mut hi) = (Dd::new(1.2), Dd::new(1.5));
            let low = at(lo);
            if low * at(hi) >= 0.0 {
                continue;
            }
            for _ in 0..80 {
                let mid = (lo + hi) * 0.5;
                if at(mid) * low > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let [x, y, z] = add(apex, place(lo, x, side), Dd::new(1.0)).map(Dd::to_f64);
            found.push(p(x, y, z));
        }
    }
    found
}

fn farthest(curves: &[IntersectionCurve], places: &[Point3]) -> f64 {
    let off = |&q: &Point3| {
        curves
            .iter()
            .map(|c| distance_to(&c.curve, c.span.min(), c.span.max(), q))
            .fold(f64::INFINITY, f64::min)
    };
    places.iter().map(off).fold(0.0, f64::max)
}

/// PF6725, the reviewer's control: a rod of the cone's own bend across their ruling moved by 1e-14,
/// less than the rounding its class allows for, crosses the cone 6e-5 off the ruling and the conic
/// of the class together. The two curves are the answer only where the stored numbers prove the section within
/// the tolerance of them, and every crossing of the stored pair is then on them: both orders,
/// both signs of the move and of the turn, either side of what is let in, in five frames. The
/// frames of whole numbers keep the pair's own; the turned ones round it anew.
#[test]
fn a_rod_of_the_cones_bend_is_two_curves_only_where_its_section_is_on_them() {
    let (x, y, z) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    let o = p(0.0, 0.0, 0.0);
    // About (2, 3, 6) / 7 by the angle of cosine 3 / 5.
    let n = v(2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0);
    let turned = [x, y, z].map(|e| e * 0.6 + n.cross(e) * 0.8 + n * (n.dot(e) * 0.4));
    let whole = [([x, y, z], o), ([y, z, x], o), ([-x, y, -z], o)];
    let rounded = [(turned, o), (turned, p(117.0, -61.0, 43.0))];
    let ask = |bent: Bent| {
        let sides = bent.sides();
        let places = bent_crossings(&sides, &bent);
        assert!(places.len() >= 100, "{} places", places.len());
        let name = format!("{} {} {:?}", bent.off, bent.turn, bent.of);
        let [a, b] = &sides;
        let answers = [solve_at(a, b, 1e-5), solve_at(b, a, 1e-5)]
            .map(|answer| (answer != Closed::General).then(|| pieces(&name, answer).0));
        for curves in answers.iter().flatten() {
            let off = farthest(curves, &places);
            assert!(off <= 1e-5, "{name}: a crossing {off} from the answer");
        }
        let [one, other] = answers;
        assert_eq!(one.is_some(), other.is_some(), "{name}: the orders");
        (one, places)
    };
    for of in whole {
        let (own, _) = ask(Bent { of, ..BENT });
        let own = own.expect("the pair itself");
        // The ruling either side of the node, and the whole ellipse from it round to it.
        assert_eq!(own.len(), 3);
        // The answer that was given for the moved pair, against that pair's own crossings.
        for off in [1e-14, -1e-14, 1e-12, -1e-12] {
            let (answer, places) = ask(Bent { off, of, ..BENT });
            assert_eq!(answer, None, "{off}");
            assert!(farthest(&own, &places) > 1.9e-5, "{off}");
        }
        for (turn, within) in [(2e-11, true), (5e-11, false), (1e-9, false)] {
            for turn in [turn, -turn] {
                let (answer, _) = ask(Bent { turn, of, ..BENT });
                assert_eq!(answer.is_some(), within, "{turn}");
            }
        }
    }
    // An x axis a frame still takes for a unit makes its wall that much wider.
    let (own, _) = ask(BENT);
    let own = own.expect("the pair itself");
    for by in [1.0 + 4.0 * f64::EPSILON, 1.0 - 4.0 * f64::EPSILON] {
        for wide in [[by, 1.0], [1.0, by]] {
            let (answer, places) = ask(Bent { wide, ..BENT });
            assert_eq!(answer, None, "{wide:?}");
            let off = farthest(&own, &places);
            assert!(off > 1.05e-5, "{wide:?}: {off}");
        }
    }
    for of in rounded {
        for (off, turn) in [
            (0.0, 0.0),
            (1e-14, 0.0),
            (-1e-14, 0.0),
            (0.0, 2e-11),
            (0.0, -2e-11),
        ] {
            ask(Bent {
                off,
                turn,
                of,
                ..BENT
            });
        }
    }
}

/// PF6725, the reviewer's control as a pair: a cap that grazes the conic, 2^29 from the origin, where the doubles stand
/// 1.2e-7 apart. The conic's place and the cap's round apart by half of that and the clip would end the
/// conic 1.8e-5 off along itself, so the pair is not answered, in either order. At the origin the same
/// walls are, and end where `41/30 + 0.3 cos t` is the cap's height over the apex.
#[test]
fn a_cap_that_grazes_the_conic_far_from_the_origin_is_not_answered() {
    let top = 5_592_220.49 / 8_388_608.0;
    let ask = |base: f64| {
        let at = |x: f64, z: f64| p(x, 0.0, base + z);
        let a = cone(
            frame(at(0.0, 1.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
            0.75,
            fmath::atan(0.75),
            Sense::Forward,
            TURN,
            [-0.8, top],
        );
        let b = cylinder(
            frame(at(-1.25, 0.0), v(0.6, 0.0, 0.8), v(0.0, 1.0, 0.0)),
            1.0,
            Sense::Forward,
            TURN,
            [-4.0, 4.0],
        );
        [solve_at(&a, &b, 1e-5), solve_at(&b, &a, 1e-5)]
    };
    for answer in ask(fmath::powi(2.0, 29)) {
        assert_eq!(answer, Closed::General);
    }
    let d = (2.0 / 3.0 - top) / 0.3;
    let across = (2.0 * d - d * d).sqrt();
    for answer in ask(0.0) {
        let (curves, _) = pieces("at the origin", answer);
        let ends: Vec<Point3> = curves
            .iter()
            .filter(|c| !matches!(c.curve, Curve::Line(_)))
            .flat_map(|c| [c.span.min(), c.span.max()].map(|t| c.curve.point(t)))
            .filter(|q| (q.z - 1.0 - top).abs() < 1e-9)
            .collect();
        assert_eq!(ends.len(), 2, "{ends:?}");
        for q in ends {
            assert!((q.y.abs() - across).abs() < 1e-11, "{q:?}");
        }
    }
}
