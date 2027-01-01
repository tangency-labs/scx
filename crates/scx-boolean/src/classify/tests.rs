// Written for solidcorex. Apache-2.0.
//! [`far_from`] judged against closed forms: a box's farthest distance from a plane is its
//! largest height, from a cylinder or sphere its radial range's larger gap to the radius.
//! The bound must hold (never below the truth) and stay tight (within rounding of it).
//! [`turned_box_far`] likewise for a cylinder or cone against a plane, by its angles.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface};

use super::{
    Turned, ball_gap, bent_gap, far_from, piece_reach, plane_far, radii, strip_gap, turned_box_far,
};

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

/// PF4035: the lens strip of a wall of radius 12.5 against an equal wall leaning `1e-6` and
/// overlapping it 5e-6 deep, 6 long: the bound covers every point sampled and stays within
/// rounding of the farthest, under the zone (the sine over the length, `1.55e-5`, was not).
#[test]
fn a_strip_against_a_wall_leaning_a_hair_is_read_at_its_ends() {
    let r = 12.5;
    let t: f64 = 1e-6;
    let frame = |o: Point3, z: Vec3| Frame::new(o, z, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let c = Cylinder::new(
        frame(Point3::ORIGIN, up),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let z = Vec3::new(fmath::sin(t), 0.0, fmath::cos(t));
    let k = Cylinder::new(
        frame(Point3::new(2.0 * r - 5e-6, 0.0, 5.0), z),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let s = Surface::Cylinder(k);
    for [lo, hi] in [[-0.004, 0.004], [-0.001, 0.003], [0.0, 0.002]] {
        // `u` is a length along the circle from `x`: here the y axis, a quarter turn from the
        // ruling the two come nearest at, `x` of the world at `u = -pi r / 2`.
        let at = -core::f64::consts::FRAC_PI_2 * r;
        let uv = Extent2d::from_bounds(at + lo, 2.0, at + hi, 8.0).unwrap();
        let (gap, _) = strip_gap(&c, &uv, &s).unwrap();
        let mut most: f64 = 0.0;
        for (u, v) in (0..=200).flat_map(|u| (0..=60).map(move |v| (u, v))) {
            let x = c.point(Point2::new(
                at + lo + (hi - lo) * f64::from(u) / 200.0,
                2.0 + 0.1 * f64::from(v),
            ));
            let d = x - k.frame().origin();
            most = most.max(((d - z * d.dot(z)).length() - r).abs());
        }
        assert!(gap >= most - 1e-14, "{lo} {hi}: {gap} under {most}");
        assert!(gap <= most + 1e-9, "{lo} {hi}: {gap} over {most}");
        assert!(gap < 1e-5, "{lo} {hi}: {gap}");
    }
}

/// PF4035 review: a wall leaning off the strip's axis across it (the axes skew) with its
/// frame's origin far along its own axis (8000 either way). The extreme direction is read from
/// the point of that axis nearest the strip, not from the origin, which stands off it by
/// `s sin t`: the bound covers every point sampled, and a real gap of 1.2e-5 (radii 50 and 3,
/// leaning 1e-6) reads past the zone, not under it.
#[test]
fn a_strip_against_a_skew_wall_far_along_its_axis_is_not_under_read() {
    let frame = |o: Point3, z: Vec3| Frame::new(o, z, Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    for (r, rk) in [(50.0, 3.0), (12.5, 12.5), (3.0, 50.0), (12.5, 5.0)] {
        let c = Cylinder::new(
            frame(Point3::ORIGIN, up),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap();
        for t in [1e-6_f64, 1e-5, 1e-4] {
            for s in [8000.0, -8000.0, 100.0] {
                for depth in [1.2e-5, -1.2e-5, 5e-6, 1e-3] {
                    let z = Vec3::new(0.0, fmath::sin(t), fmath::cos(t));
                    let mid = Point3::new(r + rk - depth, 0.0, 5.0);
                    let k =
                        Cylinder::new(frame(mid + z * s, z), Length::from_mm(rk), Sense::Forward)
                            .unwrap();
                    let sf = Surface::Cylinder(k);
                    let at = -core::f64::consts::FRAC_PI_2 * r;
                    for [lo, hi] in [[-0.004, 0.004], [-0.001, 0.003], [-0.05, 0.05]] {
                        for [v0, v1] in [[2.0, 8.0], [4.9, 5.1]] {
                            let uv = Extent2d::from_bounds(at + lo, v0, at + hi, v1).unwrap();
                            let Some((gap, _)) = strip_gap(&c, &uv, &sf) else {
                                continue;
                            };
                            let mut most: f64 = 0.0;
                            for (u, v) in (0..=80).flat_map(|u| (0..=20).map(move |v| (u, v))) {
                                let x = c.point(Point2::new(
                                    at + lo + (hi - lo) * f64::from(u) / 80.0,
                                    v0 + (v1 - v0) * f64::from(v) / 20.0,
                                ));
                                let d = x - k.frame().origin();
                                most = most.max(((d - z * d.dot(z)).length() - rk).abs());
                            }
                            let name = format!(
                                "r {r}/{rk} t {t:e} s {s} depth {depth:e} u [{lo}, {hi}] v [{v0}, {v1}]"
                            );
                            assert!(
                                gap >= most - 1e-12 * (1.0 + most),
                                "{name}: {gap:e} under {most:e}"
                            );
                            if most > 1e-5 {
                                assert!(
                                    gap > 1e-5,
                                    "{name}: {gap:e} reads {most:e} under the zone"
                                );
                            }
                        }
                    }
                }
            }
        }
    }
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

/// PF3434: a piece 2e-4 across turned 1e-5 off a plane, both turned in the world, is bounded
/// within the plane's coincidence by the mean value over its box, as it is in the plane's
/// own frame; its box in the world's axes is far from the plane.
#[test]
fn a_piece_on_a_turned_plane_is_near_it_in_any_frame() {
    let n = Vec3::new(0.48, -0.6, 0.64);
    let po = Point3::new(52.4, 2.1, -9.9);
    let g = Plane::new(Frame::new(po, n, Vec3::new(0.8, 0.6, 0.0)).unwrap());
    let tilt = Vec3::new(0.8, 0.6, 0.0) * 1e-5;
    let piece = Plane::new(Frame::new(po, n + tilt, Vec3::new(0.0, 0.8, 0.6)).unwrap());
    let w = 1e-4;
    let uv = Extent2d::from_bounds(-w, -w, w, w).unwrap();
    let got = plane_far(&Surface::Plane(piece), uv, &Surface::Plane(g)).unwrap();
    let up = *g.frame().z();
    let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
    let mut truth: f64 = 0.0;
    for (u, v) in [(-w, -w), (-w, w), (w, -w), (w, w)] {
        let q = piece.point(Point2::new(u, v));
        truth = truth.max((q - po).dot(up).abs());
        for (k, x) in [q.x, q.y, q.z].into_iter().enumerate() {
            (lo[k], hi[k]) = (lo[k].min(x), hi[k].max(x));
        }
    }
    assert!(
        got >= truth && got <= 2.0 * truth + 1e-12,
        "{got} against {truth}"
    );
    assert!(got < 1e-8, "{got}");
    let boxed = far_from(&Surface::Plane(g), &corners(lo, hi)).unwrap();
    assert!(boxed > 1e-5, "{boxed}");
}

/// PF6749: the strip of a parabolic wall that dips `d` under a plane, between its two crossings,
/// lies `d` off it at most, and the bound over cells says so to within the reach, where one box
/// over the strip says three times that.
#[test]
fn a_nets_strip_between_its_crossings_is_as_far_from_the_plane_as_it_dips() {
    let plane = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
    for d in [1e-7, 5e-6, 9.9e-6] {
        let h = f64::sqrt(d);
        let row = |y: f64| vec![[-h, y, 0.0], [0.0, y, -2.0 * d], [h, y, 0.0]];
        let net = scx_nurbs_surface::NurbsSurface::new(
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 10.0, 10.0]).unwrap(),
            scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            scx_nurbs_surface::Net::new(2, 3, [row(0.0), row(10.0)].concat()).unwrap(),
            None,
        )
        .unwrap();
        let s = Surface::Nurbs(std::sync::Arc::new(net));
        let uv = Extent2d::from_bounds(0.0, 0.0, 10.0, 1.0).unwrap();
        let whole = plane_far(&s, uv, &Surface::Plane(plane)).unwrap();
        assert!(whole > 2.9 * d, "{d}: {whole}");
        let (gap, _) = bent_gap(&s, uv, &plane, 1e-5).unwrap();
        assert!(gap >= d && gap <= 1e-5, "{d}: {gap}");
        assert!(bent_gap(&s, uv, &plane, 0.9 * d).is_none(), "{d}");
    }
}

/// A disc that folds over within the reach of a plane is not read as the plane's strip: over the
/// square `|u|, |v| <= 1`, `S = (u - 0.6 F, v, 1e-7 F)` with `F = (1 - u)^2 (1 + u)^4 (1 - v^2)` is
/// bounded by the plane's square, once round, and under 2e-7 high, but at its middle its projection
/// runs backwards (`1 - 0.6 * 2 = -0.2`), as nowhere on its boundary (t2's control, PF6749). The same
/// disc folded less, `0.2 F`, faces one way all over and is read.
#[test]
fn a_disc_folded_over_within_the_reach_is_no_strip() {
    let plane = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
    let ends = |n: usize| [vec![0.0; n + 1], vec![1.0; n + 1]].concat();
    for flip in [1.0, -1.0] {
        for (fold, want) in [(0.6, None), (0.2, Some(flip > 0.0))] {
            let mut points = Vec::new();
            for i in 0..=6_u32 {
                for j in 0..=2_u32 {
                    // F's only control height, of degree 6 by 2: 64 / 15 * 2
                    let f = if (i, j) == (4, 1) { 128.0 / 15.0 } else { 0.0 };
                    let (u, v) = (f64::from(i) / 3.0 - 1.0, f64::from(j) - 1.0);
                    points.push([u - fold * f, flip * v, 1e-7 * f]);
                }
            }
            let net = scx_nurbs_surface::NurbsSurface::new(
                scx_nurbs::KnotVector::new(6, ends(6)).unwrap(),
                scx_nurbs::KnotVector::new(2, ends(2)).unwrap(),
                scx_nurbs_surface::Net::new(7, 3, points).unwrap(),
                None,
            )
            .unwrap();
            let s = Surface::Nurbs(std::sync::Arc::new(net));
            let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            assert!(plane_far(&s, uv, &Surface::Plane(plane)).unwrap() < 1e-5);
            let got = bent_gap(&s, uv, &plane, 1e-5);
            assert_eq!(got.map(|(_, with)| with), want, "{fold} {flip}: {got:?}");
        }
    }
}

/// A cone's strip along the plane it touches (PF6749, PF7411): as far off it as the strip's corners
/// at its wide end, the way its own normal says whichever way that points. A strip five times as
/// wide, past the reach, is not read, nor one that runs up to the apex, where the cone faces no way.
#[test]
fn a_cones_strip_beside_its_tangent_plane_is_read_the_way_it_faces() {
    // `u` is a turn over [0, 1]: a strip 1.1e-3 radians each side of the line
    let (angle, h) = (0.5_f64, 2e-4);
    let apex = -1.0 / fmath::tan(angle);
    for sense in [Sense::Forward, Sense::Reversed] {
        let cone = Cone::new(world(), Length::from_mm(1.0), angle, sense).unwrap();
        let s = Surface::Cone(cone);
        let mid = Point2::new(0.0, 0.5);
        let n = s.normal(mid, [scx_nurbs::Approach::Above; 2]).unwrap();
        for turn in [1.0, -1.0] {
            let along = Vec3::new(0.0, 1.0, 0.0);
            let plane = Plane::new(Frame::new(s.point(mid), n.as_vec() * turn, along).unwrap());
            let uv = |h: f64, from: f64| Extent2d::from_bounds(-h, from, h, 1.0).unwrap();
            let (gap, with) = bent_gap(&s, uv(h, 0.0), &plane, 1e-5).unwrap();
            let corner = s.point(Point2::new(h, 1.0)) - s.point(mid);
            let most = corner.dot(n.as_vec()).abs();
            assert!(most > 8e-7 && gap >= most && gap <= 1e-5, "{gap} {most}");
            assert_eq!(with, turn > 0.0, "{sense:?}");
            assert!(bent_gap(&s, uv(5.0 * h, 0.0), &plane, 1e-5).is_none());
            assert!(bent_gap(&s, uv(h, apex), &plane, 1e-5).is_none());
        }
    }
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

#[test]
fn joins_keep_the_lowest_member_across_gaps() {
    use scx_brep::FaceId;

    let [a, b, c, d, outside] = [3, 5, 800, u32::MAX, 4].map(FaceId::from_raw);
    let mut set = super::Joins::new([d, b, a, b, c].into_iter());
    set.join(d, c);
    set.join(c, b);
    set.join(outside, b);
    set.join(a, outside);
    assert_eq!(set.root(d), b);
    assert_eq!(set.root(outside), outside);
    assert_eq!(set.root(a), a);
    assert_eq!(set.groups(), [vec![a], vec![b, c, d]]);
    set.join(d, a);
    for f in [d, a, c, b] {
        assert_eq!(set.root(f), a);
    }
    assert_eq!(set.groups(), [[a, b, c, d]]);
}

#[test]
fn merged_vertices_match_the_point_list_in_any_order() {
    use scx_brep::VertexId;
    let ascending: Vec<_> = (0..64).map(|i| i / 2).collect();
    let descending: Vec<_> = ascending.iter().rev().copied().collect();
    for ids in [
        &ascending[..],
        &descending[..],
        &[][..],
        &[8, 8, 20, 33],
        &[33, 1, 8, 8, 20, 0],
        &[u32::MAX - 1, 8, 0, 8],
    ] {
        let points: Vec<_> = ids.iter().copied().map(VertexId::from_raw).collect();
        let met = super::Met::new(&points);
        for id in (0..35).chain([u32::MAX - 2, u32::MAX - 1]) {
            assert_eq!(met.merged(VertexId::from_raw(id)), ids.contains(&id));
        }
    }
}

/// PF7302: a ball of radius 2 cut by the plane `1e-3` under its top, or over its bottom. The flat and the cap over it are at
/// most that far apart, over the ball's centre; the flat and the rest of the ball have the same edge
/// and are no strip, however thin the cap.
#[test]
fn a_flat_and_a_ball_s_piece_are_as_far_apart_as_the_cap_is_deep_on_its_own_side_only() {
    use crate::{BooleanOp, boolean};
    let (r, depth) = (2.0, 1e-3);
    let doc = scx_brep::Document::default();
    let mm = Length::from_mm;
    let ball = scx_testkit::bodies::made::sphere(&world(), mm(r), &doc).unwrap();
    // the block over the cut's plane, and under it
    let blocks = [(r - depth, 1.0), (depth - r - 6.0, -1.0)].map(|(z, side)| {
        let at = Frame::new(Point3::new(-3.0, -3.0, z), Vec3::Z, Vec3::X).unwrap();
        let block = scx_testkit::bodies::made::block(&at, [mm(6.0); 3], &doc);
        (block.unwrap(), side)
    });
    let ops = [(BooleanOp::Intersect, true), (BooleanOp::Subtract, false)];
    for ((over, side), (op, strip)) in blocks.iter().flat_map(|b| ops.map(|o| (b, o))) {
        let (set, stop) = (scx_brep::op::Settings::new(), scx_num::budget::Stop::new());
        let mut scratch = scx_brep::op::Scratch::new();
        let mut cx = scx_brep::op::Cx::new(&doc, &set, &mut scratch, &stop, &scx_brep::op::NoTrace);
        let cut = boolean(&ball.body, &over.body, op, &mut cx).unwrap().body;
        let draft = cut.edit();
        let of = |flat: bool| {
            cut.faces()
                .find(|f| matches!(f.surface(), Surface::Plane(_)) == flat)
                .unwrap()
        };
        let (flat, cap) = (of(true), of(false));
        let (Surface::Plane(p), Surface::Sphere(k)) = (flat.surface(), cap.surface()) else {
            panic!("a plane and a ball");
        };
        let got = ball_gap(&draft, [flat.id(), cap.id()], p, k);
        assert_eq!(got.is_some(), strip, "{got:?}");
        if let Some((gap, with)) = got {
            assert!((gap - depth).abs() < 1e-12, "{gap}");
            assert_eq!(with, side * p.frame().z().as_vec().z > 0.0);
        }
    }
}

/// A line whose parameter starts `2^40` from its edge is read where its stored numbers put it
/// (review of PF7302): the line `(2^40 - t, (2^40 - t) / 3)` about `t = 2^40`, the third as stored,
/// passes the origin exactly, but `t / 3` rounded in space puts its points up to `3e-5` beside it.
/// The nearest and the farthest distances from a point beside it are the closed form's.
#[test]
fn a_line_is_read_beside_a_point_however_far_its_parameter_starts() {
    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    let (far, s) = (fmath::powi(2.0, 40), 1.0 / 3.0);
    // `s * far` is a double: no rounding.
    let origin = Point3::new(far, s * far, 0.0);
    let line: Curve = Line::new(origin, Vec3::new(-1.0, -s, 0.0)).unwrap().into();
    // `t = far + a` is the point `-a (1, s, 0)`
    let at = |a: f64| Point3::new(-a, -a * s, 0.0);
    let beside = |a: f64| line.point(far + a).distance(at(a));
    let worst = (0..64)
        .map(|i| beside(f64::from(i) / 64.0))
        .fold(0.0, f64::max);
    assert!(worst > 1e-6, "a rounded point is off the line: {worst}");
    for p in [[0.25, 0.75], [-0.5, 0.125], [3.0, 0.5], [-2.0, -4.0]] {
        let p = Point3::new(p[0], p[1], 0.0);
        for (a, b) in [(-1.0, 1.0), (0.015625, 0.734375), (-0.984375, -0.328125)] {
            let over = Extent1d::new(far + a, far + b).unwrap();
            let [near, long] = radii(&line, &over, p).unwrap();
            let foot = (-(p.x + s * p.y) / (1.0 + s * s)).clamp(a, b);
            let (least, most) = (
                p.distance(at(foot)),
                p.distance(at(a)).max(p.distance(at(b))),
            );
            let say = format!("{p:?} over {a} to {b}: {near} {long}, truth {least} {most}");
            assert!((near - least).abs() < 1e-14, "{say}");
            assert!((long - most).abs() < 1e-14, "{say}");
        }
    }
}
