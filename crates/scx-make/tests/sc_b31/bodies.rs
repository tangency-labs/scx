// Written for solidcorex. Apache-2.0.
//! SolidCraft's B31 tests that read a made body where it stands:
//!
//! - `point_lies_on_face_answers_through_solidcore` and
//!   `translated_and_scaled_nested_voids_keep_material_membership`
//!   (`crates/kernel-solidcore/src/body_lump_tests.rs`);
//! - `along_a_line_edge` and `box_edge_is_a_line_and_cylinder_rim_a_circle`
//!   (`crates/kernel-solidcore/src/datum_tests.rs`);
//! - `a_swept_lips_foot_is_a_plane` (`crates/kernel-solidcore/src/outline_tests.rs`);
//! - `extrude_sides_follow_profile_segments_in_any_order`
//!   (`crates/kernel-solidcore/src/record_tests.rs`);
//! - `side_basis_and_attached_coordinates_stay_continuous_through_vertical`
//!   (`crates/kernel-solidcore/src/face_source_tests.rs`).

use core::f64::consts::{FRAC_PI_2, PI};

use scx_algo::geom::datum::{DatumError, Tolerances};
use scx_bodyq::{PointClass, classify_point, point_within_face_outline};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_curve::datum::{circle_of, line_of, point_at_fraction};
use scx_make::{Turn, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;

use super::{
    cuboid, face_area, frame, mm, moved, near, p2, p3, polygon, post, prism, region, res, with_cx,
};

fn tol() -> Tolerances {
    Tolerances::of_model(res(), mm(100.0))
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx))
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body
}

/// The cube from `-half` to `half` on every axis (SolidCraft's `cube`).
fn cube(half: f64) -> Brep {
    cuboid([-half; 3], [half; 3])
}

/// `body_lump_tests.rs::point_lies_on_face_answers_through_solidcore`: on the cube of half
/// side 10, the point (10, 3, -4) lies on exactly one face, the +x one, within 1e-6. (A face
/// index past the body's is SolidCraft's wrapper; an scx face id is checked by its type.)
#[test]
fn point_lies_on_face_answers_through_solidcore() {
    let body = cube(10.0);
    let p = p3(10.0, 3.0, -4.0);
    let on: Vec<FaceId> = body
        .faces()
        .filter(|f| {
            point_within_face_outline(
                &body,
                f.id(),
                p,
                mm(1e-6),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .is_some()
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(on.len(), 1, "{on:?}");
    let Surface::Plane(plane) = body.face(on[0]).unwrap().surface() else {
        panic!("the +x face is a plane")
    };
    assert!(Vec3::from(plane.frame().z()).cross(Vec3::X).length() < 1e-12);
}

/// `body_lump_tests.rs::translated_and_scaled_nested_voids_keep_material_membership`: the
/// shell between the cubes of half side 50 and 40, with an island (the cube of 20 less the
/// cube of 10) in its void, scaled by 0.01, 0.25 and 2 and moved to (1234, -987, 765). It
/// stays two lumps, and along +x from the centre the points at 0 and 30 (the island's hole,
/// the void) are in neither, those at 15 and 45 (the island, the shell) in exactly one.
#[test]
fn translated_and_scaled_nested_voids_keep_material_membership() {
    let hollow = run(&cube(50.0), &cube(40.0), BooleanOp::Subtract);
    // This order puts the containing outer shell ahead of the island, as SolidCraft's does.
    let joined = run(&cube(20.0), &hollow, BooleanOp::Union);
    let body = run(&joined, &cube(10.0), BooleanOp::Subtract);
    let origin = p3(1234.0, -987.0, 765.0);
    for scale in [0.01, 0.25, 2.0] {
        let map = Affine::from_axes(Vec3::X * scale, Vec3::Y * scale, Vec3::Z * scale, origin);
        let (placed, _) = moved(&body, &map);
        let lumps: Vec<_> = placed.lumps().collect();
        assert_eq!(lumps.len(), 2, "scale {scale}");
        for (x, want) in [(0.0, 0), (15.0, 1), (30.0, 0), (45.0, 1)] {
            let q = origin + Vec3::X * (x * scale);
            let class = classify_point(&placed, q, &mut Budget::unlimited(), &Stop::new()).unwrap();
            let PointClass::In(r) = class else {
                panic!("scale {scale}, x {x}: on the boundary: {class:?}")
            };
            let got = lumps.iter().filter(|l| **l == r).count();
            assert_eq!(got, want, "scale {scale}, x {x}: {class:?}");
        }
    }
}

/// `datum_tests.rs::along_a_line_edge`: on the box (0, 0, 0)-(10, 20, 30), the point a
/// quarter of the way along its edge on the x axis is 2.5 from its start vertex; a fraction
/// of 1.5 is past the end.
#[test]
fn along_a_line_edge() {
    let b = cuboid([0.0; 3], [10.0, 20.0, 30.0]);
    let on_x = |p: Point3| p.y == 0.0 && p.z == 0.0;
    let e = b
        .edges()
        .find(|e| {
            let (s, t) = (e.start().point(), e.end().point());
            on_x(s) && on_x(t) && (s.x - t.x).abs() == 10.0
        })
        .unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("a box edge has a curve")
    };
    let (s, t) = (e.start().point(), e.end().point());
    let a = point_at_fraction(curve, *interval, 0.25, &tol()).unwrap();
    assert!(a.point.distance(s + (t - s) * 0.25) <= 1e-12, "{a:?}");
    assert_eq!(
        point_at_fraction(curve, *interval, 1.5, &tol()).err(),
        Some(DatumError::PastEnd { fraction: 1.5 })
    );
}

/// `datum_tests.rs::box_edge_is_a_line_and_cylinder_rim_a_circle`: a box edge is a line
/// along an axis; a cylinder's rim is the circle of its radius about its axis, and no line.
#[test]
fn box_edge_is_a_line_and_cylinder_rim_a_circle() {
    let b = cuboid([0.0; 3], [10.0, 20.0, 30.0]);
    let lines: Vec<_> = b
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => line_of(curve, *interval, &tol()).ok(),
            EdgeShape::Collapsed => None,
        })
        .collect();
    assert_eq!(lines.len(), 12);
    for l in &lines {
        let d = *l.direction;
        assert!(
            (d.x.abs() + d.y.abs() + d.z.abs() - 1.0).abs() <= 1e-12,
            "{d:?}"
        );
    }
    let c = post([0.0; 3], 5.0, 10.0);
    let mut rims = 0;
    for e in c.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if !matches!(curve, Curve::Circle(_)) {
            continue;
        }
        rims += 1;
        let circle = circle_of(curve).unwrap();
        assert!(circle.centre.x.abs() <= 1e-12 && circle.centre.y.abs() <= 1e-12);
        assert!((Vec3::from(circle.axis).z.abs() - 1.0).abs() <= 1e-12);
        assert!((circle.radius - 5.0).abs() <= 1e-12, "{}", circle.radius);
        assert_eq!(
            line_of(curve, *interval, &tol()).err(),
            Some(DatumError::NotStraight)
        );
    }
    assert_eq!(rims, 2);
}

/// SolidCraft's `lip` (`outline_tests.rs`), as `sc_b9_make.rs` restates it: the 1 x 1 square
/// from (9 - inset, 10) to (10 - inset, 11) in the xz plane turned a quarter about z.
fn lip(inset: f64) -> Brep {
    let (x0, x1) = (9.0 - inset, 10.0 - inset);
    let square = vec![
        Segment::line(p2(x0, 10.0), p2(x1, 10.0)),
        Segment::line(p2(x1, 10.0), p2(x1, 11.0)),
        Segment::line(p2(x1, 11.0), p2(x0, 11.0)),
        Segment::line(p2(x0, 11.0), p2(x0, 10.0)),
    ];
    let r = region(square, vec![]);
    // x along world x, y along world z: the frame's z is -y.
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| {
        revolve(
            &r,
            &f,
            Turn::Partial {
                from: 0.0,
                to: FRAC_PI_2,
            },
            cx,
        )
    })
    .unwrap()
    .body
}

/// `outline_tests.rs::a_swept_lips_foot_is_a_plane`: the lip's foot over its quarter turn is a
/// plane, the one face lying in z = 10, and its area is the quarter annulus
/// `pi (10^2 - 9^2) / 4`.
#[test]
fn a_swept_lips_foot_is_a_plane() {
    let l = lip(0.0);
    let foot: Vec<_> = l
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let n = Vec3::from(p.frame().z());
                n.cross(Vec3::Z).length() < 1e-9 && (p.frame().origin().z - 10.0).abs() < 1e-9
            }
            _ => false,
        })
        .collect();
    assert_eq!(foot.len(), 1);
    near(
        "the foot",
        face_area(foot[0]),
        PI * (100.0 - 81.0) / 4.0,
        1e-9,
    );
}

/// The distance of `p` from the plane face `f` of `b`.
fn off_plane(b: &Brep, f: FaceId, p: Point3) -> f64 {
    let Surface::Plane(plane) = b.face(f).unwrap().surface() else {
        panic!("{f:?} is not a plane")
    };
    let fr = plane.frame();
    (p - fr.origin()).dot(Vec3::from(fr.z())).abs()
}

/// `record_tests.rs::extrude_sides_follow_profile_segments_in_any_order`: the 40 x 30
/// rectangle with a 10 x 10 hole, its loops given either way round and from any corner, each
/// extruded 10: the wall named for segment `k` of a loop is the plane through that segment's
/// ends at both heights, every wall a face of its own, two caps besides. The +x wall is the
/// wall of whichever segment of the given loop runs along x = 40.
#[test]
fn extrude_sides_follow_profile_segments_in_any_order() {
    let rect =
        |x0: f64, y0: f64, x1: f64, y1: f64| polygon(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]]);
    let reversed =
        |l: &[Segment]| -> Vec<Segment> { l.iter().rev().map(Segment::reversed).collect() };
    let rotated = |l: &[Segment], k: usize| -> Vec<Segment> {
        l.iter().cycle().skip(k).take(l.len()).copied().collect()
    };
    let outer = rect(0.0, 0.0, 40.0, 30.0);
    let hole = reversed(&rect(10.0, 10.0, 20.0, 20.0));
    let variants = [
        (outer.clone(), hole.clone()),
        (reversed(&outer), hole.clone()),
        (rotated(&outer, 2), rotated(&reversed(&hole), 1)),
        (rotated(&reversed(&outer), 3), rotated(&hole, 3)),
    ];
    for (n, (o, h)) in variants.iter().enumerate() {
        let r = region(o.clone(), vec![h.clone()]);
        let m = prism(&r, 10.0);
        let f = &m.faces;
        assert_eq!(f.walls.len(), 2, "variant {n}");
        let mut ids = vec![f.start, f.end];
        for (walls, segs) in f.walls.iter().zip([o, h]) {
            assert_eq!(walls.len(), 4, "variant {n}");
            for (w, s) in walls.iter().zip(segs) {
                for q in [s.start(), s.end()] {
                    for z in [0.0, 10.0] {
                        let d = off_plane(&m.body, *w, p3(q.x, q.y, z));
                        assert!(d <= 1e-12, "variant {n}: {s:?} off its wall by {d}");
                    }
                }
                ids.push(*w);
            }
        }
        ids.sort_unstable();
        ids.dedup();
        assert_eq!(ids.len(), 10, "variant {n}: eight walls and two caps");
        assert_eq!(m.body.faces().len(), 10, "variant {n}");
    }
    let (o, _) = &variants[2];
    let k = o
        .iter()
        .position(|s| s.start().x == 40.0 && s.end().x == 40.0)
        .unwrap();
    let r = region(o.clone(), vec![variants[2].1.clone()]);
    let m = prism(&r, 10.0);
    let side = m
        .body
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                Vec3::from(p.frame().z()).cross(Vec3::X).length() < 1e-9
                    && (p.frame().origin().x - 40.0).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap();
    assert_eq!(side.id(), m.faces.walls[0][k]);
}

/// `face_source_tests.rs::side_basis_and_attached_coordinates_stay_continuous_through_vertical`:
/// the wall of the segment from (0, 0) to (epsilon, 10), its top end a hair either side of
/// the vertical, extruded 5. Its plane holds the segment at both heights and its frame does
/// not jump as the segment passes the vertical: the point at (3, 2) in the frame moves by
/// under 1e-6 between the two. (SolidCraft's own basis, x along the segment and y along the
/// extrusion, is its sketch-on-face convention; here the plane's own frame is held to
/// continuity.)
#[test]
fn side_basis_and_attached_coordinates_stay_continuous_through_vertical() {
    let mut previous: Option<(Frame, Point3)> = None;
    for epsilon in [1e-6, -1e-6] {
        let r = region(
            polygon(&[[0.0, 0.0], [epsilon, 10.0], [-5.0, 10.0], [-5.0, 0.0]]),
            vec![],
        );
        let m = prism(&r, 5.0);
        let w = m.faces.walls[0][0];
        for (x, y) in [(0.0, 0.0), (epsilon, 10.0)] {
            for z in [0.0, 5.0] {
                let d = off_plane(&m.body, w, p3(x, y, z));
                assert!(d <= 1e-12, "epsilon {epsilon}: off the wall by {d}");
            }
        }
        let Surface::Plane(plane) = m.body.face(w).unwrap().surface() else {
            panic!("the wall is a plane")
        };
        let fr = *plane.frame();
        let attached = fr.origin() + Vec3::from(fr.x()) * 3.0 + Vec3::from(fr.y()) * 2.0;
        if let Some((old, at)) = previous {
            assert!(attached.distance(at) < 1e-6, "{attached:?} vs {at:?}");
            assert!((Vec3::from(fr.x()) - Vec3::from(old.x())).length() < 1e-6);
            assert!((Vec3::from(fr.y()) - Vec3::from(old.y())).length() < 1e-6);
        }
        previous = Some((fr, attached));
    }
}
