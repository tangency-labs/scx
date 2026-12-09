// Written for solidcorex. Apache-2.0.
//! [`far_from`] judged against closed forms: a box's farthest distance from a plane is its
//! largest height, from a cylinder or sphere its radial range's larger gap to the radius.
//! The bound must hold (never below the truth) and stay tight (within rounding of it).
//! [`turned_box_far`] likewise for a cylinder or cone against a plane, by its angles.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Sphere, Surface};

use super::{Turned, far_from, piece_reach, strip_gap, turned_box_far};

fn corners(lo: [f64; 3], hi: [f64; 3]) -> [Point3; 8] {
    core::array::from_fn(|i| {
        let pick = |k: usize| if i >> k & 1 == 0 { lo[k] } else { hi[k] };
        Point3::new(pick(0), pick(1), pick(2))
    })
}

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn holds(got: Option<f64>, truth: f64) {
    let got = got.unwrap();
    assert!(
        got >= truth && got <= truth + 1e-12,
        "{got} against {truth}"
    );
}

#[test]
fn a_plane_bounds_the_largest_height() {
    let s = Surface::Plane(Plane::new(world()));
    // A strip grazing the plane, 3012's 1e-4 apart fillet run-out: within coincidence.
    holds(
        far_from(&s, &corners([38.0, 0.0, -1e-9], [38.00005, 30.0, 2e-9])),
        2e-9,
    );
    holds(
        far_from(&s, &corners([0.0, 0.0, -3.0], [1.0, 1.0, 2.0])),
        3.0,
    );
}

#[test]
fn a_cylinder_bounds_the_radial_gap() {
    let r = 5.0;
    let s = Surface::Cylinder(Cylinder::new(world(), Length::from_mm(r), Sense::Forward).unwrap());
    // Outside the radius only.
    holds(
        far_from(&s, &corners([5.1, 0.0, 0.0], [5.2, 0.0, 9.0])),
        0.2,
    );
    // Across it: inside by r - sqrt(18), outside by sqrt(32) - r; the larger.
    let (near, far) = (18.0_f64.sqrt(), 32.0_f64.sqrt());
    holds(
        far_from(&s, &corners([3.0, 3.0, -1.0], [4.0, 4.0, 1.0])),
        (r - near).max(far - r),
    );
    // Round the axis: the axis itself is r away.
    holds(
        far_from(&s, &corners([-1.0, -1.0, 0.0], [1.0, 1.0, 0.0])),
        r,
    );
}

#[test]
fn a_sphere_bounds_the_radial_gap() {
    let r = 2.0;
    let s = Surface::Sphere(Sphere::new(world(), Length::from_mm(r), Sense::Forward).unwrap());
    holds(
        far_from(&s, &corners([2.0, 0.0, 0.0], [2.0, 0.0, 1.0])),
        5.0_f64.sqrt() - r,
    );
    holds(
        far_from(&s, &corners([-0.5, -0.5, -0.5], [0.5, 0.5, 0.5])),
        r,
    );
}

/// The strips of a wall of radius 1.5 from where it crosses another surface to a seam beside
/// the crossing, 3 long, against a wall off it by `d` (straight or leaning) and a plane: the
/// bound covers every point sampled, and is the farthest one's but for the lean's part.
#[test]
fn a_strip_bounds_its_gap_from_a_crossing_wall_or_plane() {
    let wall = |at: [f64; 3], z: Vec3| {
        let f = Frame::new(
            Point3::new(at[0], at[1], at[2]),
            z,
            Vec3::new(1.0, 0.0, 0.0),
        );
        Cylinder::new(f.unwrap(), Length::from_mm(1.5), Sense::Forward).unwrap()
    };
    let up = Vec3::new(0.0, 0.0, 1.0);
    let c = wall([0.0; 3], up);
    let side = Frame::new(
        Point3::new(1.49, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let cases = [
        (Surface::Cylinder(wall([0.0, -3.92e-4, 0.0], up)), 0.0),
        (Surface::Cylinder(wall([0.0, 8.5e-3, 0.0], up)), 0.0),
        (
            Surface::Cylinder(wall([0.0, -3.92e-4, 0.0], Vec3::new(0.0, 1e-5, 1.0))),
            1e-5,
        ),
        (Surface::Plane(Plane::new(side.unwrap())), 0.0),
    ];
    for (i, (s, lean)) in cases.iter().enumerate() {
        for [lo, hi] in [[-3e-3, 0.0], [-1e-4, 1.3e-4], [0.1, 0.2], [-0.2, 0.1]] {
            let uv = Extent2d::from_bounds(lo, 0.0, hi, 3.0).unwrap();
            let (gap, with) = strip_gap(&c, &uv, s).unwrap();
            assert!(with, "{i}");
            let mut most: f64 = 0.0;
            for (u, v) in (0..=400).flat_map(|u| [0.0, 1.5, 3.0].map(|v| (u, v))) {
                let x = c.point(Point2::new(lo + (hi - lo) * f64::from(u) / 400.0, v));
                let off = match s {
                    Surface::Cylinder(k) => {
                        let d = x - k.frame().origin();
                        let z = k.frame().z().as_vec();
                        ((d - z * d.dot(z)).length() - 1.5).abs()
                    }
                    _ => (x.x - 1.49).abs(),
                };
                most = most.max(off);
            }
            assert!(gap >= most - 1e-14, "{i} {lo} {hi}: {gap} under {most}");
            let step = (hi - lo) / 400.0;
            // the grid misses the farthest point by at most half a step
            let slack = 2.0 * lean * 3.0 + 1.5 * step * step + 1e-14;
            assert!(gap <= most + slack, "{i} {lo} {hi}: {gap} over {most}");
        }
    }
    // `u` is a length: a strip round nearly a half turn is none
    let uv = Extent2d::from_bounds(0.0, 0.0, 4.5, 3.0).unwrap();
    assert!(strip_gap(&c, &uv, &cases[0].0).is_none());
}

/// A cylinder or cone about `axis` through `o` with `x` its angle zero, the point at angle
/// `t` and height `h`.
fn turned_at(c: &Turned, t: f64, h: f64) -> Point3 {
    let x = *c.frame.x();
    let y = c.axis.cross(x);
    let r = c.radius + c.slope * h;
    c.frame.origin() + c.axis * h + x * (r * fmath::cos(t)) + y * (r * fmath::sin(t))
}

/// A groove's sliver hugging a slanted plane: the cylinder of radius 1 tangent to it along a
/// line, the sliver within 0.003 of that line in angle (as `a_wedge_less_a_grooved_target`'s
/// wedges 0-2). Its farthest point is `1 - cos 0.003` off the plane, within the resolution;
/// the bound by angle finds that, the box of the same points (slanted) does not.
#[test]
fn a_groove_sliver_tangent_to_a_slanted_plane_is_bounded_by_its_angles() {
    let n = Vec3::new(
        0.672_498_511_963_957,
        0.218_508_012_224_410_5,
        0.707_106_781_186_547_5,
    );
    let a = Vec3::new(
        -0.672_498_511_963_957,
        -0.218_508_012_224_410_5,
        0.707_106_781_186_547_5,
    );
    let po = Point3::new(16.18, 0.0, 10.0);
    let plane = Plane::new(Frame::new(po, n, Vec3::new(-0.309_017, 0.951_056_5, 0.0)).unwrap());
    let o = po + n * 1.0;
    let c = Turned {
        frame: Frame::new(o, a, n * -1.0).unwrap(),
        axis: *Frame::new(o, a, n * -1.0).unwrap().z(),
        radius: 1.0,
        slope: 0.0,
    };
    let mut points = Vec::new();
    for i in 0..=6 {
        for j in 0..=4 {
            let t = -0.003 + 0.001 * f64::from(i);
            points.push(turned_at(&c, t, 12.58 + 0.0125 * f64::from(j)));
        }
    }
    let truth = 1.0 - fmath::cos(0.003);
    let got = turned_box_far(&c, &plane, &points, 0.0).unwrap();
    assert!(got >= truth && got <= truth + 1e-9, "{got} against {truth}");
    assert!(got < 1e-5);
    let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
    for q in &points {
        for (k, v) in [q.x, q.y, q.z].into_iter().enumerate() {
            (lo[k], hi[k]) = (lo[k].min(v), hi[k].max(v));
        }
    }
    let boxed = far_from(&Surface::Plane(plane), &corners(lo, hi)).unwrap();
    assert!(boxed > 1e-3, "{boxed}");
}

/// A cone's piece against a plane it crosses: the bound holds over a fine sampling of the
/// piece and stays within the sampling's step (3e-4 in angle, missing the crest by at most
/// `R (1.5e-4)^2 / 2`) of it.
#[test]
fn a_cone_piece_is_bounded_by_its_corners_and_crest() {
    let w = world();
    let plane = Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, 0.5),
            Vec3::new(0.3, 0.1, 1.0),
            Vec3::new(1.0, 0.0, -0.3),
        )
        .unwrap(),
    );
    let c = Turned {
        frame: w,
        axis: *w.z(),
        radius: 2.0,
        slope: 0.25,
    };
    let dist = |q: Point3| (q - plane.frame().origin()).dot(*plane.frame().z()).abs();
    let mut points = Vec::new();
    let mut truth = 0.0_f64;
    for i in 0..=4000 {
        for j in 0..=10 {
            let q = turned_at(&c, -0.6 + 0.0003 * f64::from(i), 0.1 * f64::from(j));
            truth = truth.max(dist(q));
            if i % 4000 == 0 || j % 10 == 0 {
                points.push(q);
            }
        }
    }
    let got = turned_box_far(&c, &plane, &points, 0.0).unwrap();
    assert!(got >= truth && got <= truth + 1e-7, "{got} against {truth}");
}

/// Points past a quarter turn from their mean direction: no bound (the hull's angles need
/// not lie between theirs).
#[test]
fn a_piece_round_more_than_a_half_turn_has_no_angle_bound() {
    let w = world();
    let plane = Plane::new(w);
    let c = Turned {
        frame: w,
        axis: *w.z(),
        radius: 1.0,
        slope: 0.0,
    };
    let points: Vec<Point3> = [-1.7, 0.0, 1.7]
        .iter()
        .map(|&t| turned_at(&c, t, 1.0))
        .collect();
    assert!(turned_box_far(&c, &plane, &points, 0.0).is_none());
}

/// Research 98 (PF2329 S3, `lies_on`): a lone piece is one place with the other's face within
/// each face's own accuracy, and within an edge's or vertex's record only near that entity.
/// Two unit blocks, B's top at z = 1 with its edge on y = 0 recorded 1e-3 and its far corner
/// (1, 1, 1) recorded 2e-3: a piece about the top's middle reads the resolution's reach
/// (the whole rim's record, 2e-3, made a piece 5e-4 off read as on the face); a piece at the
/// recorded edge reads the edge's record, and one at the corner the corner's.
#[test]
fn a_piece_reads_rim_records_only_where_they_are() {
    use std::sync::Arc;

    use scx_brep::{Brep, Document};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::extent3d::Extent3d;
    use scx_num::units::Accuracy;
    use scx_testkit::bodies::made::block;

    use crate::geom::Operands;

    let doc = Document::default();
    let unit = || block(&world(), [Length::from_mm(1.0); 3], &doc).unwrap();
    let a = unit();
    let made = unit();
    let top = made.faces.top;
    let record = |mm: f64| {
        Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: Basis::Measured,
        }))
    };
    let near = |p: Point3, x: f64, y: f64| (p.x - x).abs() < 1e-9 && (p.y - y).abs() < 1e-9;
    let face = made.body.face(top).unwrap();
    let edge = face
        .uses()
        .find(|u| {
            let e = u.edge();
            (e.start().point().y.abs() + e.end().point().y.abs()) < 1e-9
        })
        .unwrap()
        .edge()
        .id();
    let corner = face
        .uses()
        .map(|u| u.edge().start())
        .find(|v| near(v.point(), 1.0, 1.0))
        .unwrap()
        .id();
    let mut d = made.body.edit();
    d.edge_mut(edge).unwrap().accuracy = record(1e-3);
    d.vertex_mut(corner).unwrap().accuracy = record(2e-3);
    let b: Brep = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let ops = Operands { a: &a.body, b: &b };
    let (fa, gb) = (a.body.face(a.faces.top).unwrap(), b.face(top).unwrap());
    let piece = |lo: [f64; 3], hi: [f64; 3]| {
        Extent3d::from_corners(
            Point3::new(lo[0], lo[1], lo[2]),
            Point3::new(hi[0], hi[1], hi[2]),
        )
        .unwrap()
    };
    let none = ops.coincidence(None, None);
    // About the middle: the resolution's reach, 5e-4 is off the face.
    let middle = piece_reach(ops, fa, gb, &piece([0.3, 0.3, 1.0], [0.7, 0.7, 1.0005]));
    assert!(middle <= none && middle < 5e-4, "{middle} against {none}");
    // At the recorded edge: its record, not the corner's.
    let at_edge = piece_reach(ops, fa, gb, &piece([0.3, 0.0, 1.0], [0.7, 0.2, 1.0005]));
    assert!((1e-3..2e-3).contains(&at_edge), "{at_edge}");
    // At the recorded corner: the corner's.
    let at_corner = piece_reach(ops, fa, gb, &piece([0.8, 0.8, 1.0], [1.0, 1.0, 1.0005]));
    assert!(at_corner >= 2e-3, "{at_corner}");
}
