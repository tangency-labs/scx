// Written for solidcorex. Apache-2.0.
//! SolidCraft's B31 tests of a body moved by an affine map, restated over
//! `Draft::transform`: what the map is held to is its closed-form image (a point mapped by
//! the matrix, a volume times its determinant), the ids the move keeps and the Full check.
//!
//! - `a_mirrored_cylinder_keeps_its_circles` (`crates/kernel-solidcore/src/placement_tests.rs`,
//!   WR-21139);
//! - `a_disc_scaled_and_sheared_is_a_plane_bounded_by_an_ellipse` and
//!   `a_plane_through_points_stays_importable_after_successive_rigid_turns`
//!   (`crates/kernel-solidcore/src/record_eval_tests.rs`);
//! - `construction_planes_follow_reflected_and_sheared_affine_images` and
//!   `constructed_side_identity_survives_affine_placement_without_recognition`
//!   (`crates/kernel-solidcore/src/face_source_tests.rs`): SolidCraft's face sources are its
//!   app's certificates; here a maker's face roles are its ids, which the move keeps;
//! - `a_transform_keeps_every_face_and_edge_in_place`
//!   (`crates/kernel-solidcore/src/history_tests.rs`): its history is the move's `Changes`.

use core::f64::consts::PI;

use scx_brep::{Brep, Changes, EdgeShape, FaceId, Touch};
use scx_check::Class;
use scx_curve::Curve;
use scx_make::sheet;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;

use super::{
    at, clean, cuboid, mm, moved, near, p2, p3, post, prism, region, rows, sound, volume, with_cx,
};

/// `placement_tests.rs::a_mirrored_cylinder_keeps_its_circles`: the cylinder of radius 10 and
/// height 100 on (50, 0, 0) mirrored in x = 0 keeps its two end circles as circles of radius
/// 10 centred on the mirrored axis (no other curved edge), its volume is `pi 10^2 100`, and it
/// is Full-clean.
#[test]
fn a_mirrored_cylinder_keeps_its_circles() {
    let mirror = rows([
        [-1., 0., 0., 0.],
        [0., 1., 0., 0.],
        [0., 0., 1., 0.],
        [0., 0., 0., 1.],
    ]);
    let (mirrored, _) = moved(&post([50.0, 0.0, 0.0], 10.0, 100.0), &mirror);
    let mut circles = 0;
    for e in mirrored.edges() {
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            panic!("a collapsed edge")
        };
        match curve {
            Curve::Line(_) => {}
            Curve::Circle(c) => {
                circles += 1;
                assert!((c.radius().mm() - 10.0).abs() < 1e-12, "{c:?}");
                let o = c.frame().origin();
                assert!((o.x + 50.0).abs() < 1e-12 && o.y.abs() < 1e-12, "{o:?}");
            }
            other => panic!("a curved edge of the mirrored cylinder is not a circle: {other:?}"),
        }
    }
    assert_eq!(circles, 2);
    near("volume", volume(&mirrored), PI * 100.0 * 100.0, 1e-9);
    sound("mirrored cylinder", &mirrored);
}

/// The disc of radius 2 about (1, 2, 3) in the plane z = 3: SolidCraft's `one_face` of a
/// circle through (3, 2, 3).
fn disc() -> Brep {
    let r = region(
        vec![Segment::circle(
            p2(0.0, 0.0),
            2.0,
            scx_num::frame::Sense::Forward,
        )],
        vec![],
    );
    let made = with_cx(|cx| sheet(&[r], &at([1.0, 2.0, 3.0]), cx)).unwrap();
    assert_eq!(clean("disc", &made.body), Class::Sheet);
    made.body
}

/// `record_eval_tests.rs::a_disc_scaled_and_sheared_is_a_plane_bounded_by_an_ellipse`: the
/// disc mapped by a scaling and a shear stays a plane bounded by an ellipse, Full-clean, and
/// every point of the ellipse maps back by the inverse map onto the disc's circle. A
/// reflection keeps it a circle (SolidCraft's record placement leaves that to its kernel;
/// scx's transform takes it).
#[test]
fn a_disc_scaled_and_sheared_is_a_plane_bounded_by_an_ellipse() {
    let d = disc();
    let m = rows([
        [2., 0., 0., 0.],
        [0.7, 3., 0., 0.],
        [0.3, 0., 0.5, 0.],
        [4., -1., 2., 1.],
    ]);
    let (mapped, _) = moved(&d, &m);
    assert_eq!(clean("sheared disc", &mapped), Class::Sheet);
    assert_eq!(mapped.faces().len(), 1);
    assert!(matches!(
        mapped.faces().next().unwrap().surface(),
        Surface::Plane(_)
    ));
    assert_eq!(mapped.edges().len(), 1);
    let e = mapped.edges().next().unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("the rim has a curve")
    };
    assert!(matches!(curve, Curve::Ellipse(_)), "{curve:?}");
    let back = m.inverse().unwrap();
    let centre = p3(1.0, 2.0, 3.0);
    for k in 0..12 {
        let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 12.0;
        let q = back.apply(curve.point(t));
        assert!(
            (q.distance(centre) - 2.0).abs() < 1e-9 && (q.z - 3.0).abs() < 1e-9,
            "{t}: {q:?}"
        );
    }
    let mirror = rows([
        [-1., 0., 0., 0.],
        [0., 1., 0., 0.],
        [0., 0., 1., 0.],
        [0., 0., 0., 1.],
    ]);
    let (reflected, _) = moved(&d, &mirror);
    assert_eq!(clean("mirrored disc", &reflected), Class::Sheet);
    let e = reflected.edges().next().unwrap();
    let EdgeShape::Curve { curve, .. } = e.shape() else {
        panic!("the rim has a curve")
    };
    let Curve::Circle(c) = curve else {
        panic!("{curve:?}")
    };
    assert!((c.radius().mm() - 2.0).abs() < 1e-12);
    assert!(c.frame().origin().distance(p3(-1.0, 2.0, 3.0)) < 1e-12);
}

/// `record_eval_tests.rs::a_plane_through_points_stays_importable_after_successive_rigid_turns`:
/// the disc tilted 1.5e-6 about x, then turned a degree at a time about z, 80 times: after
/// every turn it is Full-clean and its face keeps the uv extent it had. (SolidCraft's plane
/// "through points" is a record form of its own; scx's plane is one kind.)
#[test]
fn a_plane_through_points_stays_importable_after_successive_rigid_turns() {
    let uv = |b: &Brep| b.faces().next().unwrap().uv_extent().unwrap();
    let first = uv(&disc());
    let tilt = Affine::rotation(Point3::ORIGIN, Vec3::X, 1.5e-6).unwrap();
    let (mut d, _) = moved(&disc(), &tilt);
    let step = Affine::rotation(Point3::ORIGIN, Vec3::Z, 1_f64.to_radians()).unwrap();
    for deg in 1..=80 {
        d = moved(&d, &step).0;
        assert_eq!(clean(&format!("{deg} degrees"), &d), Class::Sheet);
        let now = uv(&d);
        assert!(
            now.mid().distance(first.mid()) < 1e-9 && (now.size() - first.size()).length() < 1e-9,
            "{deg} degrees: {now:?} vs {first:?}"
        );
    }
}

/// The corners of face `f` of `b`.
fn corners(b: &Brep, f: FaceId) -> Vec<Point3> {
    b.face(f)
        .unwrap()
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(|u| u.start().point())
        .collect()
}

/// The distance of `p` from the plane of face `f` of `b`.
fn off_plane(b: &Brep, f: FaceId, p: Point3) -> f64 {
    let Surface::Plane(plane) = b.face(f).unwrap().surface() else {
        panic!("{f:?} is not a plane")
    };
    let fr = plane.frame();
    (p - fr.origin()).dot(Vec3::from(fr.z())).abs()
}

/// Every face, edge and vertex of the move's input kept its id, none made or lost.
fn kept_whole(c: &Changes, b: &Brep) {
    assert!(
        c.faces.created.is_empty() && c.faces.removed.is_empty(),
        "{c:?}"
    );
    assert!(
        c.edges.created.is_empty() && c.edges.removed.is_empty(),
        "{c:?}"
    );
    assert!(
        c.faces.split.is_empty() && c.faces.merged.is_empty(),
        "{c:?}"
    );
    for f in b.faces() {
        assert_eq!(c.faces.touch(f.id()), Some(Touch::Geometry), "{:?}", f.id());
    }
}

/// `face_source_tests.rs::construction_planes_follow_reflected_and_sheared_affine_images`: the
/// box (2, 3, 4)-(12, 23, 34) under a turn with a reflection and scaling, and under a shear
/// with a reflection: each of the block's six role faces keeps its id and stays a plane
/// through the mapped corners of the face it was; the volume is `|det| 6000`; Full-clean.
#[test]
fn construction_planes_follow_reflected_and_sheared_affine_images() {
    let made =
        with_cx(|cx| scx_make::block(&at([2.0, 3.0, 4.0]), [mm(10.0), mm(20.0), mm(30.0)], cx))
            .unwrap();
    let f = made.faces;
    let roles = [
        f.bottom, f.top, f.sides[0], f.sides[1], f.sides[2], f.sides[3],
    ];
    for (m, det) in [
        (
            [
                [0., 2., 0., 0.],
                [-1., 0., 0., 0.],
                [0., 0., 3., 0.],
                [25., 30., 40., 1.],
            ],
            6.0,
        ),
        (
            [
                [-1., 0., 0., 0.],
                [0.4, 2., 0., 0.],
                [0., 0.3, 1., 0.],
                [8., 9., 10., 1.],
            ],
            2.0,
        ),
    ] {
        let a = rows(m);
        let (placed, changes) = moved(&made.body, &a);
        kept_whole(&changes, &made.body);
        for id in roles {
            for q in corners(&made.body, id) {
                let d = off_plane(&placed, id, a.apply(q));
                assert!(d < 1e-10, "{id:?}: {d}");
            }
        }
        sound("placed box", &placed);
        near("placed box", volume(&placed), det * 6000.0, 1e-9);
    }
}

/// `face_source_tests.rs::constructed_side_identity_survives_affine_placement_without_recognition`:
/// the disc of radius 10 extruded 7, turned a quarter about z and moved to (25, 30, 40): its
/// wall and two caps keep their ids, the wall a cylinder of radius 10 about the vertical
/// through (25, 30), the caps planes at z = 40 and 47; the volume is `700 pi`.
#[test]
fn constructed_side_identity_survives_affine_placement_without_recognition() {
    let r = region(
        vec![Segment::circle(
            p2(0.0, 0.0),
            10.0,
            scx_num::frame::Sense::Forward,
        )],
        vec![],
    );
    let made = prism(&r, 7.0);
    let a = rows([
        [0., 1., 0., 0.],
        [-1., 0., 0., 0.],
        [0., 0., 1., 0.],
        [25., 30., 40., 1.],
    ]);
    let (placed, changes) = moved(&made.body, &a);
    kept_whole(&changes, &made.body);
    let f = &made.faces;
    assert_eq!(f.walls.len(), 1);
    let wall = f.walls[0][0];
    let Surface::Cylinder(c) = placed.face(wall).unwrap().surface() else {
        panic!("the wall is not a cylinder")
    };
    assert!((c.radius().mm() - 10.0).abs() < 1e-12);
    let axis: &Frame = c.frame();
    let o = axis.origin();
    assert!(
        (o.x - 25.0).abs() < 1e-12 && (o.y - 30.0).abs() < 1e-12,
        "{o:?}"
    );
    assert!(Vec3::from(axis.z()).cross(Vec3::Z).length() < 1e-12);
    for (cap, z) in [(f.start, 40.0), (f.end, 47.0)] {
        let Surface::Plane(p) = placed.face(cap).unwrap().surface() else {
            panic!("a cap is not a plane")
        };
        assert!((p.frame().origin().z - z).abs() < 1e-12);
        assert!(Vec3::from(p.frame().z()).cross(Vec3::Z).length() < 1e-12);
    }
    near("placed post", volume(&placed), 700.0 * PI, 1e-9);
    sound("placed post", &placed);
}

/// The mean of the corners of each face of `b`, by id.
fn centres(b: &Brep) -> Vec<(FaceId, Point3)> {
    b.faces()
        .map(|f| {
            let c = corners(b, f.id());
            let n = c.len() as f64;
            let s = c.iter().fold(Vec3::ZERO, |s, p| s + (*p - Point3::ORIGIN));
            (f.id(), Point3::ORIGIN + s * (1.0 / n))
        })
        .collect()
}

/// The faces each edge of `b` separates, by edge id.
fn edge_faces(b: &Brep) -> Vec<(scx_brep::EdgeId, Vec<FaceId>)> {
    b.edges()
        .map(|e| {
            let mut fs: Vec<FaceId> = e.uses().map(|u| u.face().id()).collect();
            fs.sort_unstable();
            (e.id(), fs)
        })
        .collect()
}

/// `history_tests.rs::a_transform_keeps_every_face_and_edge_in_place`: the box (0, 0, 0)-(40,
/// 30, 10) turned 0.7 about z and moved by (5, -3, 2). Every face and edge keeps its id (the
/// move's `Changes` replace each face's geometry and make or lose nothing); face `f` of the
/// result is face `f` of the input moved, and each edge separates the same two faces.
#[test]
fn a_transform_keeps_every_face_and_edge_in_place() {
    let a = cuboid([0.0; 3], [40.0, 30.0, 10.0]);
    let t = Vec3::new(5.0, -3.0, 2.0);
    let (s, c) = (scx_num::fmath::sin(0.7), scx_num::fmath::cos(0.7));
    let map = Affine::from_axes(
        Vec3::new(c, s, 0.0),
        Vec3::new(-s, c, 0.0),
        Vec3::Z,
        Point3::ORIGIN + t,
    );
    let (b, changes) = moved(&a, &map);
    kept_whole(&changes, &a);
    let rot = |p: Point3| p3(p.x * c - p.y * s, p.x * s + p.y * c, p.z) + t;
    let (before, after) = (centres(&a), centres(&b));
    assert_eq!(before.len(), after.len());
    for ((fa, pa), (fb, pb)) in before.into_iter().zip(after) {
        assert_eq!(fa, fb);
        assert!(rot(pa).distance(pb) < 1e-9, "{pa:?} -> {pb:?}");
    }
    let (ea, eb) = (edge_faces(&a), edge_faces(&b));
    assert_eq!(ea, eb);
    assert!(eb.iter().all(|(_, fs)| fs.len() == 2));
    sound("moved box", &b);
    near("moved box", volume(&b), 12000.0, 1e-9);
}
