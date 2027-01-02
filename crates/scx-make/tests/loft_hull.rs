// Written for solidcorex. Apache-2.0.
//! `loft_hull` (CO32): the convex hull of two convex sections on parallel planes. Its cross
//! section at height `t` is the Minkowski blend `(1 - t) A + t B`, so its area is quadratic in
//! `t` and the prismatoid rule `V = h (A + 4 M + B) / 6` is exact; the mid area `M` is
//! `(A + 2 W + B) / 4` with the mixed area `W` (for a polygon and a disk, half the polygon's
//! perimeter times the radius). Flat walls are triangles and trapezoids; a cone's area is the
//! integral of its fan of thin triangles, summed here by Simpson's rule on its own integrand.

#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Scope, Undecided, Why};
use scx_make::loft::{
    ApexFaces, HullFaces, Loft, LoftError, LoftRefusal, LoftRules, Section, loft, loft_hull,
    loft_hull_to_point,
};
use scx_make::{Made, MakeError};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

fn square(h: f64) -> Vec<Segment> {
    polygon(&[[-h, -h], [h, -h], [h, h], [-h, h]])
}

fn disk(cx: f64, cy: f64, r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(cx, cy), r, Sense::Forward)]
}

fn hull(a: Vec<Segment>, za: f64, b: Vec<Segment>, zb: f64) -> Result<Made<HullFaces>, MakeError> {
    loft_hull(
        &[Section::new(level(za), a), Section::new(level(zb), b)],
        &mut PlainCx::new().cx(&Document::default()),
    )
}

fn to_point(a: Vec<Segment>, apex: Point3) -> Result<Made<ApexFaces>, MakeError> {
    loft_hull_to_point(
        &Section::new(level(0.0), a),
        apex,
        &mut PlainCx::new().cx(&Document::default()),
    )
}

fn assert_valid(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn assert_near(got: f64, want: f64, tol: f64, what: &str) {
    assert!(
        (got - want).abs() <= tol * want.abs().max(1.0),
        "{what}: {got} vs {want} (relative {tol:e})"
    );
}

fn planes(b: &Brep, m: &Made<HullFaces>) -> usize {
    m.faces
        .walls
        .iter()
        .filter(|&&f| matches!(b.face(f).unwrap().surface(), Surface::Plane(_)))
        .count()
}

/// The area of the cone from `apex` over the circle about `c` of radius `r` from angle `t0`
/// to `t1`, at height `z`: the integral of `|(C(t) - apex) x C'(t)| / 2`.
fn cone_area(apex: [f64; 3], c: [f64; 3], r: f64, t0: f64, t1: f64) -> f64 {
    let f = |t: f64| {
        let (s, k) = t.sin_cos();
        let d = [
            c[0] + r * k - apex[0],
            c[1] + r * s - apex[1],
            c[2] - apex[2],
        ];
        let e = [-r * s, r * k, 0.0];
        let x = [
            d[1] * e[2] - d[2] * e[1],
            d[2] * e[0] - d[0] * e[2],
            d[0] * e[1] - d[1] * e[0],
        ];
        0.5 * (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()
    };
    let n = 20_000;
    let h = (t1 - t0) / f64::from(n);
    let mut sum = f(t0) + f(t1);
    for i in 1..n {
        sum += f(t0 + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

#[test]
fn square_to_octagon_is_four_trapezoids_and_four_triangles() {
    let oct = [
        [6.0, -14.0],
        [14.0, -6.0],
        [14.0, 6.0],
        [6.0, 14.0],
        [-6.0, 14.0],
        [-14.0, 6.0],
        [-14.0, -6.0],
        [-6.0, -14.0],
    ];
    let m = hull(square(20.0), 0.0, polygon(&oct), 30.0).unwrap();
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 8);
    assert_eq!(planes(&m.body, &m), 8);
    let got = measure(&m.body);
    // A = 1600, B = 28^2 - 4 * 32 = 656, the mid section the square of half 17 cut by the
    // octagon's blend: 34^2 - 4 * (4 * 4 / 2) = 1124. V = 30 (1600 + 4496 + 656) / 6.
    assert_near(got.volume, 33760.0, 1e-9, "volume");
    // Trapezoids: sides 40 and 12, apart sqrt(6^2 + 30^2) = 6 sqrt 26, so 4 * 26 * 6 sqrt 26.
    // Triangles: the cut side 8 sqrt 2 to the square's corner, which sits 20 sqrt 2 - 10 sqrt 2
    // out and 30 up: height sqrt(200 + 900) = 10 sqrt 11, so 4 * 40 sqrt 22.
    let area = 2256.0 + 624.0 * 26f64.sqrt() + 160.0 * 22f64.sqrt();
    assert_near(got.area, area, 1e-9, "area");
}

#[test]
fn square_to_round_is_four_triangles_and_four_oblique_cones() {
    for s in [1.0, 3.0] {
        let m = hull(square(20.0 * s), 0.0, disk(0.0, 0.0, 15.0 * s), 30.0 * s).unwrap();
        assert_valid(&m.body);
        assert_eq!(m.faces.walls.len(), 8);
        assert_eq!(planes(&m.body, &m), 4);
        let got = measure(&m.body);
        // A = 1600, B = 225 pi, W = 160 * 15 / 2; V = h (A + 4 M + B) / 6 with
        // M = (A + 2 W + B) / 4.
        let s3 = s * s * s;
        assert_near(got.volume, (28000.0 + 2250.0 * PI) * s3, 1e-9, "volume");
        let cone = cone_area([20.0, -20.0, 0.0], [0.0, 0.0, 30.0], 15.0, -FRAC_PI_2, 0.0);
        let flat = 1600.0 + 225.0 * PI + 400.0 * 37f64.sqrt();
        assert_near(got.area, (flat + 4.0 * cone) * s * s, 1e-9, "area");
    }
}

#[test]
fn circle_to_circle_is_one_cone_wall() {
    // Coaxial: a frustum, area pi (r1 + r2) slant.
    let m = hull(disk(0.0, 0.0, 10.0), 0.0, disk(0.0, 0.0, 4.0), 8.0).unwrap();
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 1);
    let got = measure(&m.body);
    let v = PI * 8.0 * (100.0 + 40.0 + 16.0) / 3.0;
    let slant = (36.0f64 + 64.0).sqrt();
    let a = PI * (100.0 + 16.0) + PI * 14.0 * slant;
    assert_near(got.volume, v, 1e-9, "frustum volume");
    assert_near(got.area, a, 1e-9, "frustum area");
    // Sheared: an oblique cylinder, volume pi r^2 h.
    let m = hull(disk(0.0, 0.0, 5.0), 0.0, disk(7.0, 3.0, 5.0), 12.0).unwrap();
    assert_valid(&m.body);
    assert_near(
        measure(&m.body).volume,
        PI * 25.0 * 12.0,
        1e-9,
        "cylinder volume",
    );
}

#[test]
fn the_sections_may_run_either_way_and_the_planes_face_down() {
    // Clockwise sections and the second below the first: the same solid as the octagon's
    // mirror, so the same volume.
    let mut cw = square(20.0);
    cw.reverse();
    let cw: Vec<Segment> = cw.iter().map(Segment::reversed).collect();
    let m = hull(disk(0.0, 0.0, 15.0), 30.0, cw, 0.0).unwrap();
    assert_valid(&m.body);
    assert_near(
        measure(&m.body).volume,
        28000.0 + 2250.0 * PI,
        1e-9,
        "volume",
    );
}

#[test]
fn collinear_sides_are_one_wall() {
    // A square with each side cut in two is the same square.
    let p = [
        [-10.0, -10.0],
        [0.0, -10.0],
        [10.0, -10.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [-10.0, 10.0],
        [-10.0, 0.0],
    ];
    let m = hull(polygon(&p), 0.0, square(5.0), 10.0).unwrap();
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 4);
    // A frustum of a square pyramid: h (A + sqrt(A B) + B) / 3.
    assert_near(
        measure(&m.body).volume,
        10.0 * (400.0 + 200.0 + 100.0) / 3.0,
        1e-9,
        "volume",
    );
}

#[test]
fn a_section_turning_right_is_refused_as_not_convex() {
    let l = polygon(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [10.0, 10.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ]);
    let e = hull(square(5.0), 0.0, l, 10.0).unwrap_err();
    assert_eq!(
        e,
        MakeError::Loft(LoftError::Refused(LoftRefusal::NotConvex { section: 1 }))
    );
    assert_eq!(e.name(), "loft_hull_not_convex");
}

#[test]
fn tilted_sections_are_refused_as_not_parallel() {
    let tilted = Frame::new(
        Point3::new(0.0, 0.0, 10.0),
        Vec3::new(0.0, 0.1, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let e = loft_hull(
        &[
            Section::new(level(0.0), square(10.0)),
            Section::new(tilted, square(5.0)),
        ],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap_err();
    assert_eq!(
        e,
        MakeError::Loft(LoftError::Refused(LoftRefusal::NotParallel))
    );
}

#[test]
fn sections_in_one_plane_are_refused() {
    let e = hull(square(10.0), 0.0, square(5.0), 0.0).unwrap_err();
    assert_eq!(
        e,
        MakeError::Loft(LoftError::Refused(LoftRefusal::StepInPlane))
    );
}

fn turned(p: &[[f64; 2]], by: f64) -> Vec<[f64; 2]> {
    let (s, c) = by.sin_cos();
    p.iter()
        .map(|[x, y]| [c * x - s * y, s * x + c * y])
        .collect()
}

fn corners(h: f64) -> Vec<[f64; 2]> {
    vec![[-h, -h], [h, -h], [h, h], [-h, h]]
}

/// The polygon's sides, each its start and its step.
fn sides(p: &[[f64; 2]]) -> impl Iterator<Item = ([f64; 2], [f64; 2])> + '_ {
    let next = p.iter().cycle().skip(1);
    p.iter()
        .zip(next)
        .map(|(a, b)| (*a, [b[0] - a[0], b[1] - a[1]]))
}

/// The mixed area of two convex polygons: how far `p` reaches out past each side of `q`, times half
/// that side. Of a polygon and itself it is the area.
fn mixed(p: &[[f64; 2]], q: &[[f64; 2]]) -> f64 {
    let out = |d: [f64; 2]| {
        p.iter()
            .map(|c| c[0] * d[1] - c[1] * d[0])
            .fold(f64::MIN, f64::max)
    };
    sides(q).map(|(_, d)| out(d)).sum::<f64>() / 2.0
}

fn perimeter(p: &[[f64; 2]]) -> f64 {
    sides(p).map(|(_, d)| d[0].hypot(d[1])).sum()
}

/// The hull of `p` and of `q` over it by `h`, each rounded by `r`: `h (A + B + W) / 3`, the
/// prismatoid rule with the mid section written out.
fn exact(p: &[[f64; 2]], q: &[[f64; 2]], r: f64, h: f64) -> f64 {
    let round = |a: f64, around: f64| a + around * r + PI * r * r;
    let (lp, lq) = (perimeter(p), perimeter(q));
    let (a, b) = (round(mixed(p, p), lp), round(mixed(q, q), lq));
    h * (a + b + round(mixed(p, q), (lp + lq) / 2.0)) / 3.0
}

/// The volume is `want` but for walls that stand off by half the resolution.
#[track_caller]
fn assert_volume(b: &Brep, want: f64, what: &str) {
    let got = measure(b);
    let off = 0.5e-5 * got.area + 1e-9 * want;
    assert!(
        (got.volume - want).abs() <= off,
        "{what}: {} vs {want}",
        got.volume
    );
}

#[track_caller]
fn assert_clean(b: &Brep, what: &str) {
    let found =
        scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
}

/// As [`assert_clean`], for a part of 10 m with its walls cut in two, but for two walls within 1e-7
/// rad of one plane that the check can't decide.
///
/// Their corners are rounded at 1e-12 there, so the line in which their planes meet can stand up to
/// 1e-4 off the edge they share, all along it, and the check's search for a crossing runs to its own
/// limit. That goes for the same corners given to `polyhedron` as well: about one in twenty.
#[track_caller]
fn assert_nothing_found(b: &Brep, what: &str) {
    let found =
        scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    let normal = |f| match b.face(f).unwrap().surface() {
        Surface::Plane(p) => p.frame().z().as_vec(),
        other => panic!("{what}: a wall on {other:?}"),
    };
    let known = |u: &Undecided| match *u {
        Undecided::FacesCross {
            a,
            b,
            why: Why::Ceiling,
            ..
        } => normal(a).cross(normal(b)).length() < 1e-7,
        _ => false,
    };
    assert!(
        found.list.is_empty() && found.undecided.iter().all(known),
        "{what}: {found:?}"
    );
}

/// The limit under which two normals are one: the resolution over how far the sections reach.
fn limit(reach: f64) -> f64 {
    Document::default().resolution().zone().mm() / reach.max(1.0)
}

/// How far the corners of the wall between two sides `side` long stand off its plane, where one is
/// turned by `by` from the other: by a quarter of what the side's end moves, two to one side and
/// two to the other.
fn stand_off(side: f64, by: f64) -> f64 {
    side * by.abs() / 4.0
}

/// Two equal squares, the upper one turned by next to nothing. Under the limit their sides were
/// taken for parallel, and the walls' planes missed a corner by up to 1.4 times the resolution,
/// where the writer takes half of it. Four walls where a plane takes the corners within the
/// resolution, and eight triangles past it: in several directions, both ways, and for parts of
/// 0.1 mm, 20 mm and 10 m.
#[test]
fn squares_turned_by_next_to_nothing_are_built() {
    for (half, h) in [(0.05, 0.05), (10.0, 10.0), (5000.0, 5000.0)] {
        let p = corners(half);
        let eps = limit(half * 2f64.sqrt());
        let mut cases: Vec<(f64, f64)> = Vec::new();
        for decade in [1e-9, 1e-8, 1e-7, 1e-6, 1e-5] {
            cases.extend([1.0, 3.0, 5.0].map(|m| (0.3, m * decade)));
        }
        cases.extend([(0.3, 1e-4), (0.3, 1e-3)]);
        for along in [0.0, 0.7, 2.9] {
            cases.extend([0.3, 0.7, 0.9, 1.0, 1.1, 2.0, 2.8, 2.9].map(|m| (along, m * eps)));
        }
        for (along, by) in cases {
            for by in [by, -by] {
                let what = format!("a square of {} at {along}, turned by {by:e}", 2.0 * half);
                let (a, b) = (turned(&p, along), turned(&p, along + by));
                let m = hull(polygon(&a), 0.0, polygon(&b), h);
                let m = m.unwrap_or_else(|e| panic!("{what}: {e}"));
                let want = if stand_off(2.0 * half, by) < 1e-5 {
                    4
                } else {
                    8
                };
                if half > 1000.0 && want == 8 {
                    assert_nothing_found(&m.body, &what);
                } else {
                    assert_clean(&m.body, &what);
                }
                assert_volume(&m.body, exact(&a, &b, 0.0, h), &what);
                assert_eq!(m.faces.walls.len(), want, "{what}");
            }
        }
    }
}

/// The wall between two sides is one face up to the resolution and two past it, to a thousandth,
/// for a square and for a long side over a short one. Each of its edges records how far it stands
/// off the plane: half the distance between the wall's two diagonals, which the plane is between.
#[test]
fn a_wall_is_one_face_up_to_the_resolution_and_records_its_gap() {
    let resolution = limit(1.0);
    let rectangle = |x: f64, y: f64| vec![[-x, -y], [x, -y], [x, y], [-x, y]];
    let cases = [
        // The longest side and the one over it, and the turn at which the wall between them is at
        // the resolution: for sides `l` and `m` it stands off by `l m turn / (2 (l + m))`.
        (corners(10.0), corners(10.0), 20.0, 20.0),
        (rectangle(50.0, 2.0), rectangle(50.0, 2.0), 100.0, 100.0),
        (rectangle(50.0, 2.0), rectangle(5.0, 2.0), 100.0, 10.0),
    ];
    for (p, q, l, m) in cases {
        let last = resolution * 2.0 * (l + m) / (l * m);
        for along in [0.0, 0.7] {
            for part in [0.0, 1e-3, 0.3, 0.6, 0.999, 1.001] {
                for by in [part * last, -part * last] {
                    let what = format!("{l} over {m} at {along}, {part} of the limit");
                    let (a, b) = (turned(&p, along), turned(&q, along + by));
                    let body = hull(polygon(&a), 0.0, polygon(&b), 10.0);
                    let made = body.unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert_clean(&made.body, &what);
                    // The two long walls; the short ones are in one plane for longer.
                    let long = if l == 20.0 { 4 } else { 2 };
                    let want = if part < 1.0 { 4 } else { 4 + long };
                    assert_eq!(made.faces.walls.len(), want, "{what}");
                    if part > 1.0 {
                        continue;
                    }
                    let low: Vec<Point3> = a.iter().map(|c| Point3::new(c[0], c[1], 0.0)).collect();
                    let high: Vec<Point3> =
                        b.iter().map(|c| Point3::new(c[0], c[1], 10.0)).collect();
                    for &f in &made.faces.walls {
                        let uses = || {
                            made.body
                                .face(f)
                                .unwrap()
                                .loops()
                                .flat_map(scx_brep::Loop::uses)
                        };
                        let on = |c: &Point3| {
                            uses().any(|u| [u.start(), u.end()].iter().any(|v| v.point() == *c))
                        };
                        let k = (0..4)
                            .find(|&k| on(&low[k]) && on(&low[(k + 1) % 4]))
                            .unwrap();
                        let next = (k + 1) % 4;
                        let (d, e) = (high[next] - low[k], high[k] - low[next]);
                        let apart = (low[next] - low[k]).dot(d.cross(e)) / d.cross(e).length();
                        let off = apart.abs() / 2.0;
                        for u in uses() {
                            let gap = u.bound().map_or(0.0, |b| b.acc.length().mm());
                            assert!((gap - off).abs() < 1e-12, "{what}: {gap:e}, not {off:e}");
                        }
                    }
                }
            }
        }
    }
}

/// The hull of two squares and the loft through them have the same walls: as many, on the same
/// planes.
#[test]
fn a_hull_has_the_walls_of_the_loft() {
    let p = corners(10.0);
    for along in [0.0, 0.7] {
        for by in [0.0, 1e-9, 3e-7, 7e-7, 1.5e-6, 1.99e-6] {
            for by in [by, -by] {
                let sections = [(0.0, along), (10.0, along + by)]
                    .map(|(z, to)| Section::new(level(z), polygon(&turned(&p, to))));
                let doc = Document::default();
                let hull = loft_hull(&sections, &mut PlainCx::new().cx(&doc)).unwrap();
                let loft = loft(
                    &sections,
                    &Loft::new(LoftRules::for_new_loft()),
                    &mut PlainCx::new().cx(&doc),
                )
                .unwrap();
                let walls = |b: &Brep, faces: &[FaceId]| -> Vec<(Point3, Vec3)> {
                    let plane = |f: &FaceId| match b.face(*f).unwrap().surface() {
                        Surface::Plane(p) => (p.frame().origin(), p.frame().z().as_vec()),
                        other => panic!("a wall on {other:?}"),
                    };
                    faces.iter().map(plane).collect()
                };
                let (ours, theirs) = (
                    walls(&hull.body, &hull.faces.walls),
                    walls(&loft.body, &loft.faces.walls),
                );
                assert_eq!(ours.len(), theirs.len(), "{along}, {by:e}");
                for (o, n) in ours {
                    let same = |(p, m): &(Point3, Vec3)| {
                        (n - *m).length() < 1e-14 && (*p - o).dot(n).abs() < 1e-13
                    };
                    assert!(theirs.iter().any(same), "{along}, {by:e}: {o:?} {n:?}");
                }
            }
        }
    }
}

/// A wall is cut in two along the fold that stands out, whichever way the square is turned. Along
/// the other one the body is hollow there by about the resolution, which its volume doesn't tell.
#[test]
fn a_wall_cut_in_two_folds_outward() {
    for (half, h) in [(10.0, 10.0), (5000.0, 5000.0)] {
        let p = corners(half);
        let eps = limit(half * 2f64.sqrt());
        for along in [0.0, 0.3, 0.7, 2.9] {
            for by in [2.9, 4.0, -2.9, -4.0].map(|m| m * eps) {
                let (a, b) = (turned(&p, along), turned(&p, along + by));
                let m = hull(polygon(&a), 0.0, polygon(&b), h);
                let m = m.unwrap_or_else(|e| panic!("{half} at {along}, {by:e}: {e}"));
                assert_eq!(m.faces.walls.len(), 8, "{half} at {along}, {by:e}");
                let low = a.iter().map(|c| Point3::new(c[0], c[1], 0.0));
                let high = b.iter().map(|c| Point3::new(c[0], c[1], h));
                let all: Vec<Point3> = low.chain(high).collect();
                for &f in &m.faces.walls {
                    let Surface::Plane(plane) = m.body.face(f).unwrap().surface() else {
                        panic!("a wall between two sides is flat");
                    };
                    let (o, n) = (plane.frame().origin(), plane.frame().z().as_vec());
                    let inward = (Point3::new(0.0, 0.0, h / 2.0) - o).dot(n).signum();
                    for &c in &all {
                        let depth = inward * (c - o).dot(n);
                        assert!(depth > -1e-7, "{half} at {along}, {by:e}: {depth:e}");
                    }
                }
            }
        }
    }
}

/// A square of 20 with its lower side bent by `bend` in the middle.
fn bent(bend: f64) -> Vec<[f64; 2]> {
    let (s, c) = bend.sin_cos();
    vec![
        [-10.0, -10.0],
        [0.0, -10.0],
        [10.0 * c, 10.0 * s - 10.0],
        [10.0, 10.0],
        [-10.0, 10.0],
    ]
}

/// A side whose normal is between those of a side bent by just more than the limit, and within the
/// limit of both. It is at one normal with one of them, and both halves are kept.
#[test]
fn a_square_under_a_side_bent_past_the_limit_is_built() {
    let eps = limit(200f64.sqrt());
    for along in [0.0, 0.3] {
        for part in [0.1, 0.5, 0.9] {
            let a = turned(&corners(10.0), along + part * eps);
            let b = turned(&bent(1.05 * eps), along);
            let what = format!("at {along}, turned by {part} of the limit");
            let m = hull(polygon(&a), 0.0, polygon(&b), 10.0);
            let m = m.unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_clean(&m.body, &what);
            assert_volume(&m.body, exact(&a, &b, 0.0, 10.0), &what);
        }
    }
}

/// At the limit itself, double by double: whether two sides are at one normal was asked again for
/// each wall, and answered both ways.
#[test]
fn squares_turned_by_the_limit_itself_are_built() {
    let p = corners(10.0);
    let eps = limit(200f64.sqrt());
    for k in 0..8 {
        let along = 0.157 * f64::from(k) + 0.01;
        for way in [-1.0, 1.0] {
            for j in -5..=5 {
                let by = way * (eps + f64::from(j) * 8e-17);
                let (a, b) = (turned(&p, along), turned(&turned(&p, by), along));
                let m = hull(polygon(&a), 0.0, polygon(&b), 10.0);
                let m = m.unwrap_or_else(|e| panic!("{along}, {by:e}: {e}"));
                assert_valid(&m.body);
                assert_eq!(m.faces.walls.len(), 4, "{along}, {by:e}");
            }
        }
    }
}

/// Other polygons over each other, turned and moved, one with a side bent by about the limit.
#[test]
fn other_polygons_turned_by_next_to_nothing_are_built() {
    let ring = |n: u32, r: f64| -> Vec<[f64; 2]> {
        (0..n)
            .map(|i| {
                let (s, c) = (2.0 * PI * f64::from(i) / f64::from(n)).sin_cos();
                [r * c, r * s]
            })
            .collect()
    };
    let sagging = |by: f64| {
        vec![
            [-10.0, -10.0],
            [0.0, -10.0 - 5.0 * by],
            [10.0, -10.0],
            [10.0, 10.0],
            [-10.0, 10.0],
        ]
    };
    let long = vec![[-50.0, -2.0], [50.0, -2.0], [50.0, 2.0], [-50.0, 2.0]];
    let pairs = [
        ("triangles", ring(3, 12.0), ring(3, 12.0)),
        ("hexagons", ring(6, 10.0), ring(6, 7.0)),
        ("a triangle and a hexagon", ring(3, 12.0), ring(6, 12.0)),
        ("a long side over a short one", corners(5.0), long.clone()),
        ("a short side over a long one", long, corners(5.0)),
        ("one side bent by 1e-6", sagging(1e-6), corners(10.0)),
        ("one side bent by 5e-7", corners(10.0), sagging(5e-7)),
    ];
    for (name, p, q) in pairs {
        for along in [0.0, 1.1] {
            for by in [1e-7, 2e-7, 4e-7, 6e-7, 8e-7, 1.5e-6] {
                for by in [by, -by] {
                    let what = format!("{name} at {along}, turned by {by:e}");
                    let a = turned(&p, along);
                    let b: Vec<[f64; 2]> = turned(&q, along + by)
                        .iter()
                        .map(|[x, y]| [x + 1.0, y - 0.5])
                        .collect();
                    let m = hull(polygon(&a), 0.0, polygon(&b), 10.0);
                    let m = m.unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert_clean(&m.body, &what);
                    assert_volume(&m.body, exact(&a, &b, 0.0, 10.0), &what);
                }
            }
        }
    }
}

/// The square `core` with its corners rounded by `r` about them, from its first side on, or from
/// the arc after it.
fn rounded(core: &[[f64; 2]], r: f64, arc_first: bool) -> Vec<Segment> {
    let mut out = Vec::new();
    let steps: Vec<_> = sides(core).collect();
    let n = steps.len();
    let point = |c: [f64; 2], d: [f64; 2]| {
        let l = d[0].hypot(d[1]);
        Point2::new(c[0] + r * d[1] / l, c[1] - r * d[0] / l)
    };
    for i in 0..n {
        let ((a, d), (b, e)) = (steps[i], steps[(i + 1) % n]);
        out.push(Segment::line(point(a, d), point(b, d)));
        let centre = Point2::new(b[0], b[1]);
        out.push(Segment::arc(
            centre,
            point(b, d),
            point(b, e),
            Sense::Forward,
        ));
    }
    if arc_first {
        out.rotate_left(1);
    }
    out
}

/// Arcs beside the sides. Turned by more than the limit, each arc was cut by the other section's
/// sides into a piece shorter than the resolution, which is no edge: for a radius of 0.1 up to a
/// turn of 1e-4. The walls are one a side, or two triangles past the limit, and one cone a
/// corner; where the piece is longer than that, it has a wall of its own.
#[test]
fn rounded_squares_turned_by_next_to_nothing_are_built() {
    for r in [0.1, 3.0] {
        let core = corners(10.0 - r);
        for (k, by) in [3e-7, 5e-7, 1e-6, 3e-6, 1e-5, 5e-5, 5e-4]
            .into_iter()
            .enumerate()
        {
            for along in [0.0, 0.4, 2.1] {
                for by in [by, -by] {
                    let what = format!("rounded by {r} at {along}, turned by {by:e}");
                    let (p, q) = (turned(&core, along), turned(&core, along + by));
                    let (a, b) = (rounded(&p, r, k % 2 == 1), rounded(&q, r, k % 3 == 1));
                    let m = hull(a, 0.0, b, 10.0).unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert_valid(&m.body);
                    assert_volume(&m.body, exact(&p, &q, r, 10.0), &what);
                    let reach = (10.0 - r) * 2f64.sqrt() + r;
                    let want = match (by.abs() < limit(reach), r * by.abs() < 1e-5) {
                        (true, _) => 8,
                        (_, true) => 12,
                        _ => 16,
                    };
                    assert_eq!(m.faces.walls.len(), want, "{what}");
                }
            }
        }
    }
}

/// Rounded squares of 20 mm and 10 m, turned by a little less than the limit and by a little more:
/// one wall a side and two triangles. One plane past the limit would meet the arc's wall beside it
/// again, at 10 m some 0.1 from their edge, and the full check can't decide that.
///
/// The volume is the one worked out from the sections, for the triangles. One plane is short of it
/// by what stands out of the plane: half the tetrahedron on the wall's four corners, a third of the
/// wall's area times how far they stand off. The tolerance is a fifth of that. It is for the arcs'
/// walls: one may be laid out over an angle that is the turn less than its quarter, and its middle
/// then stands in by `(sqrt(2) - 1) / 2` of radius times turn, 7e-7 here. The volume itself is
/// measured to 1e-12 of it, and 1e-11 is allowed for that.
#[test]
fn rounded_squares_are_right_on_both_sides_of_the_limit() {
    for half in [10.0, 5000.0] {
        let (core, r) = (corners(0.7 * half), 0.3 * half);
        let side = 1.4 * half;
        let eps = limit(0.7 * half * 2f64.sqrt() + r);
        for (part, walls) in [(0.9, 8), (1.5, 12)] {
            for by in [part * eps, -part * eps] {
                let what = format!("a square of {}, turned by {by:e}", 2.0 * half);
                let (p, q) = (turned(&core, 0.28), turned(&core, 0.28 + by));
                let m = hull(rounded(&p, r, false), 0.0, rounded(&q, r, false), half);
                let m = m.unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_eq!(m.faces.walls.len(), walls, "{what}");
                assert_clean(&m.body, &what);
                let short = if walls == 8 {
                    4.0 * side * half * stand_off(side, by) / 3.0
                } else {
                    0.0
                };
                let want = exact(&p, &q, r, half) - short;
                let arcs = 2.0 * PI * r * half * 0.2072 * r * by.abs();
                let got = measure(&m.body).volume;
                let off = (got - want).abs();
                assert!(off <= arcs + 1e-11 * want, "{what}: {got} vs {want}");
            }
        }
    }
}

/// A circle over a square, in any direction. The point of the circle at the walk's first normal was
/// read again a turn later, and the last wall didn't always end where the first one starts.
#[test]
fn a_turned_square_to_a_round_is_built() {
    for k in 0..24 {
        let along = 0.13 * f64::from(k) + 0.05;
        let p = turned(&corners(10.0), along);
        let m = hull(polygon(&p), 0.0, disk(0.0, 0.0, 6.0), 10.0);
        let m = m.unwrap_or_else(|e| panic!("{along}: {e}"));
        assert_valid(&m.body);
        assert_eq!(planes(&m.body, &m), 4, "{along}");
        let want = 10.0 * (400.0 + 36.0 * PI + 240.0) / 3.0;
        assert_near(measure(&m.body).volume, want, 1e-9, "volume");
    }
}

/// Two circles whose seams stand in different directions make the same frustum. Seams 2e-6 apart
/// are nearer than the resolution on the small circle and farther on the large one, and the way
/// round is the long one there.
#[test]
fn circles_with_their_seams_apart_are_built() {
    let apart = (0..24).map(|k| 0.26 * f64::from(k) + 0.05);
    for seam in apart.chain([2e-6, -2e-6]) {
        let (s, c) = seam.sin_cos();
        let (o, x) = (Point3::new(0.0, 0.0, 9.0), Vec3::new(c, s, 0.0));
        let top = Frame::new(o, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        let m = loft_hull(
            &[
                Section::new(level(0.0), disk(0.0, 0.0, 6.0)),
                Section::new(top, disk(0.0, 0.0, 4.0)),
            ],
            &mut PlainCx::new().cx(&Document::default()),
        );
        let m = m.unwrap_or_else(|e| panic!("{seam:e}: {e}"));
        assert_valid(&m.body);
        let want = PI * 3.0 * (36.0 + 24.0 + 16.0);
        assert_volume(&m.body, want, "volume");
    }
}

/// A slot drawn from the middle of a side is the slot drawn from its end. It has no corner to start
/// at, and the walls left out the half the drawing starts with.
#[test]
fn a_slot_drawn_from_the_middle_of_a_side_is_whole() {
    let at = Point2::new;
    let slot = |cut: bool| {
        let end = |x: f64, from: f64| {
            let (a, b) = (at(x, from), at(x, -from));
            Segment::arc(at(x, 0.0), a, b, Sense::Forward)
        };
        let (right, left) = (end(8.0, -4.0), end(-8.0, 4.0));
        let top = Segment::line(at(8.0, 4.0), at(-8.0, 4.0));
        if cut {
            let first = Segment::line(at(0.0, -4.0), at(8.0, -4.0));
            let last = Segment::line(at(-8.0, -4.0), at(0.0, -4.0));
            vec![first, right, top, left, last]
        } else {
            vec![
                Segment::line(at(-8.0, -4.0), at(8.0, -4.0)),
                right,
                top,
                left,
            ]
        }
    };
    let area = 128.0 + 16.0 * PI;
    // With a circle of 3, the mixed area is half the slot's perimeter times 3.
    let to_round = 10.0 * (area + 9.0 * PI + 1.5 * (32.0 + 8.0 * PI)) / 3.0;
    let apex = Point3::new(1.0, 2.0, 10.0);
    let mut walls = Vec::new();
    for cut in [false, true] {
        let m = hull(slot(cut), 0.0, disk(0.0, 0.0, 3.0), 10.0).unwrap();
        assert_valid(&m.body);
        assert_near(measure(&m.body).volume, to_round, 1e-9, "to a round");
        assert_eq!(planes(&m.body, &m), 2, "{cut}");
        let p = to_point(slot(cut), apex).unwrap();
        assert_valid(&p.body);
        assert_near(measure(&p.body).volume, area * 10.0 / 3.0, 1e-9, "a point");
        walls.push(p.faces.walls.len());
    }
    assert_eq!(walls, [4, 4]);
}

/// To a point, with one side bent by about the limit, and by the limit itself double by double: one
/// wall for it or two, and none left out, from whichever side the drawing starts.
#[test]
fn a_side_bent_by_about_the_limit_is_whole_to_a_point() {
    let eps = limit(200f64.sqrt());
    let about = [0.5, 0.9, 1.1, 1.9, 3.0].map(|m| (m * eps, Some(if m < 1.0 { 4 } else { 5 })));
    let at = (-20..=20).map(|j| (eps + f64::from(j) * 2e-17, None));
    for (bend, want) in about.into_iter().chain(at) {
        for along in [0.0, 0.638, 1.0, 1.58, 2.5] {
            for first in [0, 4] {
                let what = format!("{along} from {first}, bent by {bend:e}");
                let mut p = turned(&bent(bend), along);
                p.rotate_left(first);
                let m = to_point(polygon(&p), Point3::new(0.0, 0.0, 10.0));
                let m = m.unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_valid(&m.body);
                assert_volume(&m.body, 10.0 * mixed(&p, &p) / 3.0, &what);
                let walls = m.faces.walls.len();
                assert!(want.is_none_or(|w| w == walls), "{what}: {walls}");
            }
        }
    }
}

/// The same with a half turn for one end, turned by a little: its two joints turn by that much, one
/// to the left and one to the right. They cancel where the walls start at the drawing's own start,
/// and the walls start after that end.
#[test]
fn a_slot_with_an_end_turned_a_little_is_whole_from_the_middle_of_a_side() {
    let at = Point2::new;
    for off in [1.2e-6f64, 1.5e-6, -1.5e-6] {
        let (s, c) = off.sin_cos();
        let right = at(3.0 - 2.0 * s, 2.0 * c - 2.0);
        let high = at(right.x - 2.0 * s, right.y + 2.0 * c);
        let left = at(-3.0, high.y / 2.0 - 1.0);
        let slot = vec![
            Segment::line(at(0.0, -2.0), at(3.0, -2.0)),
            Segment::arc(right, at(3.0, -2.0), high, Sense::Forward),
            Segment::line(high, at(-3.0, high.y)),
            Segment::arc(left, at(-3.0, high.y), at(-3.0, -2.0), Sense::Forward),
            Segment::line(at(-3.0, -2.0), at(0.0, -2.0)),
        ];
        let m = to_point(slot, Point3::new(0.0, 0.0, 6.0));
        let m = m.unwrap_or_else(|e| panic!("{off:e}: {e}"));
        assert_valid(&m.body);
        assert_eq!(m.faces.walls.len(), 4, "{off:e}");
        // The area is the plain slot's, but for less than 1e-6 of it.
        let want = (24.0 + 4.0 * PI) * 6.0 / 3.0;
        assert_near(measure(&m.body).volume, want, 1e-6, "volume");
    }
}

/// An arc that starts a little off the side before it, by less than the limit, is taken as smooth
/// at any joint. Drawn from some of its pieces, this slot was refused as not convex where the turn
/// is more than 1e-6, and drawn from another one it was built.
#[test]
fn a_slot_with_an_arc_a_little_off_its_side_is_convex() {
    let at = Point2::new;
    // The limit is 2e-6 here; at 2.5e-6 the joint is a corner.
    for off in [-1.5e-6f64, 5e-7, 1.1e-6, 1.5e-6, 1.9e-6, 2.5e-6] {
        let (s, c) = off.sin_cos();
        let right = at(3.0 - 2.0 * s, 2.0 * c - 2.0);
        let top = right.y + 2.0;
        let left = at(-3.0, top / 2.0 - 1.0);
        let slot = [
            Segment::line(at(-3.0, -2.0), at(3.0, -2.0)),
            Segment::arc(right, at(3.0, -2.0), at(right.x, top), Sense::Forward),
            Segment::line(at(right.x, top), at(-3.0, top)),
            Segment::arc(left, at(-3.0, top), at(-3.0, -2.0), Sense::Forward),
        ];
        for first in 0..slot.len() {
            let mut slot = slot.to_vec();
            slot.rotate_left(first);
            let m = to_point(slot, Point3::new(0.0, 0.0, 6.0));
            let m = m.unwrap_or_else(|e| panic!("{off:e} from {first}: {e}"));
            assert_valid(&m.body);
            assert_eq!(m.faces.walls.len(), 4, "{off:e} from {first}");
            // The area is the plain slot's, but for less than 1e-6 of it.
            let want = (24.0 + 4.0 * PI) * 6.0 / 3.0;
            assert_near(measure(&m.body).volume, want, 1e-6, "volume");
        }
    }
}

/// The walls of `m`, each by its corners, in no order.
fn wall_corners(m: &Made<HullFaces>) -> Vec<Vec<[u64; 3]>> {
    let mut walls: Vec<Vec<[u64; 3]>> = m
        .faces
        .walls
        .iter()
        .map(|&f| {
            let loops = m.body.face(f).unwrap().loops();
            let uses = loops.flat_map(scx_brep::Loop::uses);
            let mut of: Vec<[u64; 3]> = uses
                .map(|u| u.start().point())
                .map(|p| [p.x, p.y, p.z].map(f64::to_bits))
                .collect();
            of.sort_unstable();
            of.dedup();
            of
        })
        .collect();
    walls.sort_unstable();
    walls
}

/// A side under one bent in its middle by the same turn to both sides: each half of the bent one can
/// share a wall with it, and the walls are the same wherever the drawings start. They hung on it,
/// as the normals were put together from the first side drawn.
#[test]
fn a_hull_does_not_depend_on_where_its_sections_start() {
    let eps = limit(200f64.sqrt());
    for half in [0.3, 0.8, 1.05, 2.0] {
        let dip = 10.0 * (half * eps).tan();
        let bent = [
            [-10.0, -10.0],
            [0.0, -10.0 - dip],
            [10.0, -10.0],
            [10.0, 10.0],
            [-10.0, 10.0],
        ];
        let square = corners(10.0);
        let made = |i: usize, j: usize, back: bool| {
            let (mut p, mut q) = (square.clone(), bent.to_vec());
            p.rotate_left(i);
            q.rotate_left(j);
            if back {
                p.reverse();
                q.reverse();
            }
            let what = format!("{half} of the limit, from {i} and {j}, {back}");
            let m = hull(polygon(&p), 0.0, polygon(&q), 10.0);
            let m = m.unwrap_or_else(|e| panic!("{what}: {e}"));
            assert_clean(&m.body, &what);
            assert_volume(&m.body, exact(&square, &bent, 0.0, 10.0), &what);
            (wall_corners(&m), what)
        };
        let (want, _) = made(0, 0, false);
        for i in 0..square.len() {
            for j in 0..bent.len() {
                for back in [false, true] {
                    let (got, what) = made(i, j, back);
                    assert_eq!(got, want, "{what}");
                }
            }
        }
    }
}

/// A slot drawn from every joint and from the middle of every side, both ways round, for three sizes:
/// to a circle over it, in planes that lean and lie off the origin, and to a point. Four walls to the
/// point and two flat ones to the circle, the volumes worked out by hand, and a clean full check.
#[test]
fn a_slot_is_the_same_wherever_its_drawing_starts() {
    let at = Point2::new;
    for size in [0.1, 1.0, 100.0] {
        let (x, r, h) = (8.0 * size, 4.0 * size, 10.0 * size);
        // Every joint and the middle of every side, and whether an arc follows.
        let round = [
            ([0.0, -r], false),
            ([x, -r], true),
            ([x, r], false),
            ([0.0, r], false),
            ([-x, r], true),
            ([-x, -r], false),
        ];
        let base = Frame::new(
            Point3::new(70.0, -40.0, 25.0),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(0.7, 0.2, 0.1),
        )
        .unwrap();
        let over = base.origin() + base.z().as_vec() * h;
        let over = Frame::new(over, base.z().as_vec(), base.x().as_vec()).unwrap();
        for first in 0..round.len() {
            for back in [false, true] {
                let what = format!("size {size}, from {first}, {back}");
                let mut slot: Vec<Segment> = (0..round.len())
                    .map(|k| {
                        let (p, arc) = round[(first + k) % round.len()];
                        let (q, _) = round[(first + k + 1) % round.len()];
                        let (p, q, c) = (at(p[0], p[1]), at(q[0], q[1]), at(p[0], 0.0));
                        match (arc, back) {
                            (false, false) => Segment::line(p, q),
                            (false, true) => Segment::line(q, p),
                            (true, false) => Segment::arc(c, p, q, Sense::Forward),
                            (true, true) => Segment::arc(c, q, p, Sense::Reversed),
                        }
                    })
                    .collect();
                if back {
                    slot.reverse();
                }
                let tip = Point3::new(size, 2.0 * size, h);
                let p = to_point(slot.clone(), tip).unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_clean(&p.body, &what);
                assert_eq!(p.faces.walls.len(), 4, "{what}");
                let cone = measure(&p.body).volume / size.powi(3);
                assert_near(cone, (128.0 + 16.0 * PI) * 10.0 / 3.0, 1e-9, &what);
                let top = disk(0.0, 0.0, 3.0 * size);
                let m = loft_hull(
                    &[Section::new(base, slot), Section::new(over, top)],
                    &mut PlainCx::new().cx(&Document::default()),
                );
                let m = m.unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_clean(&m.body, &what);
                assert_eq!(planes(&m.body, &m), 2, "{what}");
                let area = 128.0 + 16.0 * PI;
                let want = 10.0 * (area + 9.0 * PI + 1.5 * (32.0 + 8.0 * PI)) / 3.0;
                let got = measure(&m.body).volume / size.powi(3);
                assert_near(got, want, 1e-9, &what);
            }
        }
    }
}

/// The work of a hull is charged on every way out, also where a wall can't be paid: less than it
/// takes ends as exhausted, and what was spent is on the caller's account.
#[test]
fn a_hull_that_runs_out_of_budget_says_what_it_spent() {
    let base = corners(10.0);
    let over = turned(&base, 5e-7);
    let doc = Document::default();
    let within = |grant: u64| {
        let mut plain = PlainCx::with_budget(grant);
        let sections = [
            Section::new(level(0.0), polygon(&base)),
            Section::new(level(10.0), polygon(&over)),
        ];
        let made = loft_hull(&sections, &mut plain.cx(&doc));
        (made, plain.charged())
    };
    let (made, all) = within(1 << 40);
    made.unwrap();
    assert!(within(all).0.is_ok(), "{all}");
    for grant in (0..all)
        .step_by((all / 40).max(1) as usize)
        .chain([all - 1])
    {
        let (made, used) = within(grant);
        let e = made.unwrap_err();
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted, "{e}");
        assert!(used > grant, "{used} of {grant}");
    }
    let stop = Stop::new();
    stop.set();
    let sections = [
        Section::new(level(0.0), polygon(&base)),
        Section::new(level(10.0), polygon(&over)),
    ];
    let e = loft_hull(&sections, &mut PlainCx::new().cx_stopping(&doc, &stop)).unwrap_err();
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Cancelled, "{e}");
}
