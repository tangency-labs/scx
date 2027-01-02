// Written for solidcorex. Apache-2.0.
//! A face's surface for callers (research 74 §34, BW11): its kind, its point and normal at a
//! uv, the nearest point of it, and the quadric a NURBS face is. The pin's
//! `face_surface_eval` tests ran blends and balls that do not exist here; these are the
//! closed forms of a block, a cylinder and a flat NURBS patch.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::along_common;

use along_common::{doc, nurbs_meets_plane};
use scx_bodyq::{BodyqError, BodyqRefusal, face_surface};
use scx_brep::FaceId;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Surface, SurfaceKind};
use scx_testkit::bodies::made::{block, cylinder};
use scx_testkit::bodies::{ROUNDED_LATE, ROUNDED_SHORT, quarter_arcs, round_net, round_sheet};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

#[test]
fn a_blocks_top_is_a_plane_with_its_normal_and_nearest_point() {
    let m = block(&Frame::WORLD, [mm(10.0), mm(6.0), mm(4.0)], &doc()).unwrap();
    let f = face_surface(&m.body, m.faces.top).unwrap();
    assert_eq!(f.kind(), SurfaceKind::Plane);
    assert!(matches!(f.surface(), Surface::Plane(_)));
    let d = f.domain();
    assert!(
        d.x_max() - d.x_min() >= 10.0 - 1e-9 && d.y_max() - d.y_min() >= 6.0 - 1e-9,
        "{d:?}"
    );
    let uv = d.mid();
    let p = f.point(uv).unwrap();
    assert!((p.z - 4.0).abs() < 1e-12, "{p:?}");
    let n = f.normal(uv).unwrap().unwrap();
    assert!((n.z.abs() - 1.0).abs() < 1e-15, "{n:?}");
    let c = f
        .closest_point(
            Point3::new(3.0, 2.0, 9.0),
            None,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert!(
        (c.distance.mm() - 5.0).abs() < 1e-12 && (c.point.z - 4.0).abs() < 1e-12,
        "{c:?}"
    );
    // A plane is its own recognition, deviation 0.
    let r = f
        .recognized(Accuracy::ZERO, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert_eq!(r.deviation.mm(), 0.0);
    // Not finite and no such face.
    assert_eq!(
        f.point(Point2::new(f64::NAN, 0.0)),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
    assert!(face_surface(&m.body, FaceId::from_raw(99)).is_err());
}

#[test]
fn a_cylinders_wall_has_its_radius_normal_and_nearest_point() {
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &doc()).unwrap();
    let f = face_surface(&m.body, m.faces.wall).unwrap();
    assert_eq!(f.kind(), SurfaceKind::Cylinder);
    let c = f
        .closest_point(
            Point3::new(20.0, 0.0, 5.0),
            None,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert!((c.distance.mm() - 17.0).abs() < 1e-12, "{c:?}");
    assert!(
        (c.point - Point3::new(3.0, 0.0, 5.0)).length() < 1e-12,
        "{c:?}"
    );
    // The point at the uv of the foot is the foot, and the normal there is radial.
    let p = f.point(c.uv).unwrap();
    assert!((p - c.point).length() < 1e-12);
    let n = f.normal(c.uv).unwrap().unwrap();
    assert!(
        (n.dot(Vec3::new(1.0, 0.0, 0.0)).abs() - 1.0).abs() < 1e-12,
        "{n:?}"
    );
}

#[test]
fn a_nurbs_patch_is_recognised_as_the_plane_it_is() {
    let (sheet, _, patch) = nurbs_meets_plane();
    let f = face_surface(&sheet, patch).unwrap();
    assert_eq!(f.kind(), SurfaceKind::Nurbs);
    let r = f
        .recognized(
            mm(1e-6).into_accuracy(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    // The patch is flat: the certificate finds the plane within the accuracy.
    let r = r.expect("a plane");
    assert!(matches!(r.surface, Surface::Plane(_)), "{r:?}");
    assert!(r.deviation.mm() <= 1e-6);
    let c = f
        .closest_point(
            Point3::new(2.0, -1.0, 4.0),
            None,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    // The patch is the plane y + z = 0 over x in 0..4 and y in -2..0: the foot of (2, -1, 4)
    // on the plane is (2, -2.5, 2.5), past the patch's edge at y = -2: the nearest point of the
    // face is on that edge, (2, -2, 2).
    assert!(
        (c.point - Point3::new(2.0, -2.0, 2.0)).length() < 1e-9,
        "{c:?}"
    );
}

trait IntoAccuracy {
    fn into_accuracy(self) -> Accuracy;
}

impl IntoAccuracy for Length {
    fn into_accuracy(self) -> Accuracy {
        Accuracy::new(self).unwrap()
    }
}

/// #30631 (`a_point_on_a_cylinders_seam_is_its_own_nearest_from_the_middle`): a cylinder of
/// radius 10 on Z, its seam on x = 10, y = 0. The nearest point of a point level with the seam
/// (on it, outside, inside, or a hair round from it), searched from the middle of the face's
/// parameter box (the far side of the circle), is the circle's point at the query's angle, at
/// the radius's difference; within the pin's seam snap (1e-5 / 100) where the foot is that
/// close to the seam.
#[test]
fn a_point_on_a_cylinders_seam_is_its_own_nearest_from_the_middle() {
    let m = cylinder(&Frame::WORLD, mm(10.0), mm(20.0), &doc()).unwrap();
    let f = face_surface(&m.body, m.faces.wall).unwrap();
    let d = f.domain();
    let middle = Point2::new(0.5 * (d.x_min() + d.x_max()), 0.5 * (d.y_min() + d.y_max()));
    let snap = 1e-5 / 100.0;
    for (rho, angle, bound) in [
        (10.0, 0.0, 1e-9),
        (12.0, 0.0, 1e-9),
        (5.0, 0.0, 1e-9),
        (10.0, 1e-10, snap + 1e-9),
        (10.0, -1e-10, snap + 1e-9),
        (10.0, 1e-8, snap + 1e-9),
        (10.0, -1e-8, snap + 1e-9),
        (10.0, 0.5 * core::f64::consts::PI, 1e-9),
    ] {
        let (s, c) = scx_num::fmath::sin_cos(angle);
        let q = Point3::new(rho * c, rho * s, 10.0);
        let foot = Point3::new(10.0 * c, 10.0 * s, 10.0);
        let near = f
            .closest_point(q, Some(middle), &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        assert!((near.point - foot).length() <= bound, "{q:?}: {near:?}");
        assert!(
            (near.distance.mm() - (rho - 10.0_f64).abs()).abs() <= bound,
            "{q:?}: {near:?}"
        );
    }
}

/// A wall's surface is read over all of the wall, from the first knot of its closed net and up to the
/// last, also where the first and the period, or the last less the period, round to a place a quarter of
/// the turn inside; and a wall that ends or starts at that place is read up to there.
#[test]
fn a_wall_on_a_closed_net_is_read_from_end_to_end() {
    let rows = [0.0, 10.0].map(|z| quarter_arcs(12.0, 0).map(|[x, y]| [x, y, z]));
    for axis in [ParamAxis::U, ParamAxis::V] {
        for (corners, [from, to]) in [
            (ROUNDED_SHORT, [2, 4]),
            (ROUNDED_SHORT, [3, 4]),
            (ROUNDED_SHORT, [2, 3]),
            (ROUNDED_SHORT, [0, 2]),
            (ROUNDED_LATE, [0, 2]),
            (ROUNDED_LATE, [0, 1]),
            (ROUNDED_LATE, [1, 2]),
            (ROUNDED_LATE, [2, 4]),
        ] {
            let net = round_net(axis, corners, &rows).unwrap();
            let over = [corners[from], corners[to]];
            let (body, face) = round_sheet(&net, axis, over, &doc()).unwrap();
            let read = face_surface(&body, face).unwrap().box_read().unwrap();
            let read = match axis {
                ParamAxis::U => read.x_interval(),
                ParamAxis::V => read.y_interval(),
            };
            let what = format!("{axis:?} {corners:?}: {over:?} is read over {read:?}");
            for (got, want) in [(read.min(), over[0]), (read.max(), over[1])] {
                let near = 1e-15 * want.abs() + 1e-18;
                assert!((got - want).abs() <= near, "{what}");
            }
        }
    }
}
