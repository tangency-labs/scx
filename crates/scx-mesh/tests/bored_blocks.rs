// Written for solidcorex. Apache-2.0.
//! The pin's bored blocks from explicit triangles (tangency-labs/solidcore#3405, the pin's
//! `mesh_reconstruction::tests::bored_block` and the two tests on it), reconstructed through
//! [`reconstruct`]: a block bored through on two axes is the intersection of its extrusions
//! ([`Form::Crossed`]), each bore one cylinder and each side one plane, its volume the closed
//! form's.
//!
//! The mesh is the pin's: each patch the constrained triangulation of its outline and holes
//! with no point added (scx-algo's `cdt::triangulate` for the pin's spade fill), each node
//! placed in space; the X bore's wall cut along X at 192 equal steps of angle and at the four
//! angles where an opening comes to a point. scx-mesh's own crossed tests
//! (`tests/crossed.rs`) start from a tessellated Boolean instead.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_algo::cdt::triangulate;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, volume};
use scx_mesh::{Fit, Form, Reconstructed, TriMesh, Weld, reconstruct, weld};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, cos, sin};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

const FIT: f64 = 0.05;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn rectangle(x: f64, y: f64, width: f64, depth: f64) -> Vec<Point2> {
    vec![
        p2(x, y),
        p2(x + width, y),
        p2(x + width, y + depth),
        p2(x, y + depth),
    ]
}

/// The triangle `t` turned, if need be, to face along `outward` (the pin's weld orients the
/// welded shell outward, `parts::orient`; scx's weld takes a consistently wound soup).
fn facing(t: [Point3; 3], outward: Vec3) -> [Point3; 3] {
    let [a, b, c] = t;
    if (b - a).cross(c - a).dot(outward) < 0.0 {
        [a, c, b]
    } else {
        t
    }
}

/// The triangles of the surface patch bounded by `outlines` (an outline and its holes, in the
/// patch's own 2D coordinates): their constrained triangulation, no point added, each node
/// placed in space by `place`, each triangle facing along `outward` at its first corner.
fn patch(
    soup: &mut Vec<[Point3; 3]>,
    outlines: &[Vec<Point2>],
    place: impl Fn(Point2) -> Point3,
    outward: impl Fn(Point3) -> Vec3,
) {
    let mut points = Vec::new();
    let mut segments = Vec::new();
    for outline in outlines {
        let start = points.len() as u32;
        let n = outline.len() as u32;
        points.extend_from_slice(outline);
        segments.extend((0..n).map(|i| [start + i, start + (i + 1) % n]));
    }
    let triangles = triangulate(&points, &segments, &mut Budget::unlimited()).unwrap();
    soup.extend(triangles.iter().map(|t| {
        let t = t.map(|i| place(points[i as usize]));
        facing(t, outward(t[0]))
    }));
}

/// The pin's `bored_block`: a block 60 long in X, `depth` in Y and `height` in Z, bored through
/// along X (diameter 10, axis at half the depth) and along Y (diameter 8, axis at x = 30), as a
/// soup of explicit triangles. Crossing, both axes are at half the height: the Y bore cuts two
/// openings into the X bore's wall, and each half of the Y bore runs from a face of the block
/// to one of them. Apart, the X bore is at z = 8 and the Y bore at z = 22.
fn bored_block(crossing: bool, depth: f64, height: f64) -> Vec<[Point3; 3]> {
    let (big, small) = (5.0, 4.0);
    let (x_axis_z, y_axis_z) = if crossing {
        (height / 2.0, height / 2.0)
    } else {
        (8.0, 22.0)
    };
    // A point of the X bore's wall from its length round the bore and its x.
    let on_x_bore = |p: Point2| {
        let angle = p.x / big;
        Point3::new(
            p.y,
            depth / 2.0 + big * cos(angle),
            x_axis_z + big * sin(angle),
        )
    };
    // Each angle round the X bore, with the half length along X of the opening there, if any.
    let mut angles: Vec<(f64, Option<f64>)> = (0..=192)
        .map(|i| {
            let angle = f64::from(i) * TAU / 192.0;
            let across = big * sin(angle);
            let opening = (crossing && across.abs() < small)
                .then(|| (small * small - across * across).sqrt());
            (angle, opening)
        })
        .collect();
    if crossing {
        let tip = asin(small / big);
        angles.extend([tip, PI - tip, PI + tip, TAU - tip].map(|angle| (angle, Some(0.0))));
        angles.sort_by(|a, b| a.0.total_cmp(&b.0));
    }
    let into_x_bore = |p: Point3| Vec3::new(0.0, depth / 2.0 - p.y, x_axis_z - p.z);
    let into_y_bore = |p: Point3| Vec3::new(30.0 - p.x, 0.0, y_axis_z - p.z);
    let mut soup = Vec::new();
    for (&(a, at_a), &(b, at_b)) in angles.iter().zip(angles.iter().skip(1)) {
        let (a, b) = (a * big, b * big);
        if let (Some(wa), Some(wb)) = (at_a, at_b) {
            let low = [(a, 0.0), (b, 0.0), (b, 30.0 - wb), (a, 30.0 - wa)];
            let high = [(a, 30.0 + wa), (b, 30.0 + wb), (b, 60.0), (a, 60.0)];
            for piece in [low, high] {
                let outline = piece.map(|(s, x)| p2(s, x)).to_vec();
                patch(&mut soup, &[outline], on_x_bore, into_x_bore);
            }
        } else {
            // One side of the strip may end at the point of an opening.
            let point = |s: f64, opening: Option<f64>| opening.map(|_| p2(s, 30.0));
            let mut outline = vec![p2(a, 0.0), p2(b, 0.0)];
            outline.extend(point(b, at_b));
            outline.extend([p2(b, 60.0), p2(a, 60.0)]);
            outline.extend(point(a, at_a));
            patch(&mut soup, &[outline], on_x_bore, into_x_bore);
        }
    }
    let ring: Vec<f64> = angles
        .iter()
        .skip(1)
        .map(|&(angle, _)| angle * big)
        .collect();
    for x in [0.0, 60.0] {
        let hole = ring
            .iter()
            .map(|&s| {
                let p = on_x_bore(p2(s, x));
                p2(p.y, p.z)
            })
            .collect();
        patch(
            &mut soup,
            &[rectangle(0.0, 0.0, depth, height), hole],
            |p| Point3::new(x, p.x, p.y),
            |_| Vec3::new(x - 30.0, 0.0, 0.0),
        );
    }
    // The Y bore's walls, each from a rim to its end on the face y = 0 or y = depth.
    let mut walls: Vec<(Vec<Point3>, f64, Option<f64>)> = Vec::new();
    if crossing {
        for (near, end) in [(0.0, depth), (PI, 0.0)] {
            let mut opening: Vec<(f64, f64, f64)> = angles
                .iter()
                .skip(1)
                .filter_map(|&(angle, w)| {
                    let turn = (angle - near + PI).rem_euclid(TAU) - PI;
                    w.filter(|_| turn.abs() < FRAC_PI_2)
                        .map(|w| (turn, angle, w))
                })
                .collect();
            opening.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut rim: Vec<Point3> = opening
                .iter()
                .map(|&(_, angle, w)| on_x_bore(p2(angle * big, 30.0 - w)))
                .collect();
            rim.extend(
                opening
                    .iter()
                    .rev()
                    .filter(|&&(_, _, w)| w > 0.0)
                    .map(|&(_, angle, w)| on_x_bore(p2(angle * big, 30.0 + w))),
            );
            walls.push((rim, end, None));
        }
    } else {
        // the pin's `circular_points(centre, small, 96, 0.)`
        let rim = (0..96)
            .map(|i| {
                let angle = f64::from(i) * TAU / 96.0;
                Point3::new(
                    30.0 + small * cos(angle),
                    0.0,
                    y_axis_z + small * sin(angle),
                )
            })
            .collect();
        walls.push((rim, depth, Some(0.0)));
    }
    for (rim, end, start) in walls {
        let far: Vec<Point3> = rim.iter().map(|p| Point3::new(p.x, end, p.z)).collect();
        let n = rim.len();
        for i in 0..n {
            let j = (i + 1) % n;
            soup.push(facing([rim[i], rim[j], far[j]], into_y_bore(rim[i])));
            soup.push(facing([rim[i], far[j], far[i]], into_y_bore(rim[i])));
        }
        for y in std::iter::once(end).chain(start) {
            let hole = far.iter().map(|p| p2(p.x, p.z)).collect();
            patch(
                &mut soup,
                &[rectangle(0.0, 0.0, 60.0, height), hole],
                |p| Point3::new(p.x, y, p.y),
                |_| Vec3::new(0.0, y - depth / 2.0, 0.0),
            );
        }
    }
    for z in [0.0, height] {
        patch(
            &mut soup,
            &[rectangle(0.0, 0.0, 60.0, depth)],
            |p| Point3::new(p.x, p.y, z),
            |_| Vec3::new(0.0, 0.0, z - height / 2.0),
        );
    }
    soup
}

/// Every coordinate rounded to `f32`, as STL stores it.
fn to_f32(soup: &mut [[Point3; 3]]) {
    let r = |v: f64| f64::from(v as f32);
    for t in soup.iter_mut() {
        for p in t.iter_mut() {
            *p = Point3::new(r(p.x), r(p.y), r(p.z));
        }
    }
}

/// The pin's bound for `f32` input: `f32` moves each vertex by at most `sqrt 3 * 60 * 2^-24`,
/// a circle fitted through three of them by at most three times that, and that over the
/// solid's area (less than its six sides' and the two bores' walls) bounds the volume.
fn f32_circle_bound() -> f64 {
    3.0 * 3f64.sqrt() * 60.0 * f64::from(f32::EPSILON) / 2.0
}

fn f32_volume_bound() -> f64 {
    let area = 2.0 * (60.0 * 40.0 + 60.0 * 30.0 + 40.0 * 30.0) + PI * (10.0 * 60.0 + 8.0 * 40.0);
    f32_circle_bound() * area
}

/// The material two perpendicular cylinders of radii `big` and `small` share when their axes
/// meet: 8 times the integral over `0..small` of `sqrt(small^2 - t^2) sqrt(big^2 - t^2)`, with
/// `t = small sin(u)` by Simpson's rule on 2000 steps (the pin's).
fn crossing_cylinders_volume(big: f64, small: f64) -> f64 {
    let steps = 2000;
    let h = FRAC_PI_2 / f64::from(steps);
    let f = |u: f64| {
        let (c, s) = (cos(u), small * sin(u));
        small * small * c * c * (big * big - s * s).sqrt()
    };
    let sum: f64 = (0..=steps)
        .map(|i| {
            let weight = if i == 0 || i == steps {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            weight * f(f64::from(i) * h)
        })
        .sum();
    8.0 * sum * h / 3.0
}

/// The soup welded within the document's resolution (the pin welds within `6e-6` here, which
/// is below scx's resolution: the ends of the X bore's ring, at angles 0 and `TAU`, differ in
/// the last place) and reconstructed within [`FIT`].
fn run(soup: &[[Point3; 3]]) -> Reconstructed {
    let doc = doc();
    let mesh: TriMesh = weld(soup, Weld::Within(doc.resolution().zone()), &doc).unwrap();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    reconstruct(&mesh, Fit { deviation: mm(FIT) }, &mut cx).unwrap()
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The planes and cylinders of `body`; any other kind fails.
fn kinds(body: &Brep) -> (usize, usize) {
    let mut k = (0, 0);
    for f in body.faces() {
        match f.surface() {
            Surface::Plane(_) => k.0 += 1,
            Surface::Cylinder(_) => k.1 += 1,
            other => panic!("unexpected kind {other:?}"),
        }
    }
    k
}

/// Each cylinder of `body` lies on one of `bores` (a point of its axis, the axis direction and
/// the radius) within `bound`, and each bore has one.
fn assert_bores(body: &Brep, bores: &[(Point3, Vec3, f64)], bound: f64, what: &str) {
    let mut found = vec![false; bores.len()];
    for f in body.faces() {
        let Surface::Cylinder(c) = f.surface() else {
            continue;
        };
        let o = c.frame().origin();
        let z = c.frame().z().as_vec();
        let bore = bores.iter().position(|&(point, direction, r)| {
            (c.radius().mm() - r).abs() <= bound
                && z.cross(direction).length() <= bound / 60.0
                && (o - point).cross(direction).length() <= bound
        });
        let Some(bore) = bore else {
            panic!("{what}: a cylinder off every bore: {c:?}");
        };
        found[bore] = true;
    }
    assert!(found.iter().all(|&f| f), "{what}: {found:?}");
}

/// One bored block reconstructed: crossed, `cylinders` cylinders and six planes, its faces,
/// edges and vertices `topology` (the pin's counts), one boundary, the volume `truth` within
/// `bound`, the bores where they were cut within `circle`.
fn assert_crossed(
    soup: &[[Point3; 3]],
    (cylinders, topology): (usize, (usize, usize, usize)),
    truth: f64,
    (bound, circle): (f64, f64),
    bores: &[(Point3, Vec3, f64)],
    what: &str,
) {
    let r = run(soup);
    assert!(
        matches!(r.form, Form::Crossed { axes: 3, .. }),
        "{what}: {:?}",
        r.form
    );
    assert_eq!(kinds(&r.body), (6, cylinders), "{what}");
    let b = &r.body;
    assert_eq!(
        (b.faces().len(), b.edges().len(), b.vertices().len()),
        topology,
        "{what}"
    );
    // one boundary: the solid and the space round it, a shell on each side
    assert_eq!((b.regions().len(), b.shells().len()), (2, 2), "{what}");
    let v = volume_of(&r.body);
    assert!(
        (v - truth).abs() <= bound,
        "{what}: volume {v}, truth {truth}, bound {bound}"
    );
    assert_bores(&r.body, bores, circle, what);
}

/// The pin's `a_block_bored_on_two_axes_gets_exact_cylinders_and_planes`: the block bored along
/// X and Y, apart and crossing, and crossing through `f32`.
#[test]
fn a_block_bored_on_two_axes_is_crossed() {
    let block = 60.0 * 40.0 * 30.0;
    let bores = PI * 25.0 * 60.0 + PI * 16.0 * 40.0;
    for (crossing, f32_input) in [(false, false), (true, false), (true, true)] {
        let mut soup = bored_block(crossing, 40.0, 30.0);
        if f32_input {
            to_f32(&mut soup);
        }
        let what = format!("crossing={crossing} f32={f32_input}");
        // the pin's counts: apart, the block's 12 edges and 8 corners and each bore its two end
        // circles and one seam with their two vertices; crossing, the Y bore is two faces,
        // each with its end circle, its seam and the closed curve where it meets the X bore
        let (faces, truth) = if crossing {
            (
                (3, (9, 21, 14)),
                block - bores + crossing_cylinders_volume(5.0, 4.0),
            )
        } else {
            ((2, (8, 18, 12)), block - bores)
        };
        let (x_z, y_z) = if crossing { (15.0, 15.0) } else { (8.0, 22.0) };
        let axes = [
            (Point3::new(0.0, 20.0, x_z), Vec3::X, 5.0),
            (Point3::new(30.0, 0.0, y_z), Vec3::Y, 4.0),
        ];
        let bounds = if f32_input {
            (f32_volume_bound(), f32_circle_bound())
        } else {
            (1e-6, 1e-9)
        };
        assert_crossed(&soup, faces, truth, bounds, &axes, &what);
    }
}

/// The pin's `a_block_bored_along_x_and_z_gets_exact_cylinders_and_planes`: the crossing block
/// 30 deep and 40 high, turned so its Y bore runs along Z.
#[test]
fn a_block_bored_along_x_and_z_is_crossed() {
    let block = 60.0 * 40.0 * 30.0;
    let truth = block - (PI * 25.0 * 60.0 + PI * 16.0 * 30.0) + crossing_cylinders_volume(5.0, 4.0);
    for f32_input in [false, true] {
        let mut soup = bored_block(true, 30.0, 40.0);
        // swapping y and z mirrors the solid: each triangle turns back to face out
        for t in &mut soup {
            let [a, b, c] = t.map(|p| Point3::new(p.x, p.z, p.y));
            *t = [a, c, b];
        }
        if f32_input {
            to_f32(&mut soup);
        }
        let what = format!("f32={f32_input}");
        let axes = [
            (Point3::new(0.0, 20.0, 15.0), Vec3::X, 5.0),
            (Point3::new(30.0, 20.0, 0.0), Vec3::Z, 4.0),
        ];
        let bounds = if f32_input {
            (f32_volume_bound(), f32_circle_bound())
        } else {
            (1e-6, 1e-9)
        };
        // the pin's counts: the block's 12 edges and 8 corners, four end circles with their
        // seams' vertices, each bore's seam in two pieces, and the two curves where the bores
        // meet, the upper split by the seams' two vertices
        assert_crossed(&soup, (3, (9, 23, 15)), truth, bounds, &axes, &what);
    }
}
