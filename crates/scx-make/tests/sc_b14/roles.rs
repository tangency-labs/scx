// Written for solidcorex. Apache-2.0.
//! SolidCraft's face-role tests of a box and a revolve (`face_source_tests.rs`,
//! `history_tests.rs`), restated on the roles `block` and `revolve` name in their records: a
//! box's six faces each on its own plane at its own bound, and a revolve's joined arcs naming
//! its one wall, with caps only on a partial turn.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::FaceId;
use scx_make::{Turn, Wall, block, revolve};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use super::{arc, clean, close, doc, plane, pt, run, v3, volume};

/// `face_source_tests.rs::box_certificates_are_six_construction_roles_with_dimension_stable_axes`:
/// the box between two corners, given either way round, a side far thinner than the body
/// (0.3 mm of a metre) and one under the body's flatness (1e-4 of 10): six faces, six roles,
/// each face on the plane at its role's bound, its normal its role's axis outward. (SolidCraft's
/// certificate producer id is its app's bookkeeping and is not restated.)
#[test]
fn box_certificates_are_six_construction_roles_with_dimension_stable_axes() {
    for (a, b) in [
        (v3(2.0, 3.0, 4.0), v3(12.0, 23.0, 34.0)),
        (v3(12.0, 23.0, 34.0), v3(2.0, 3.0, 4.0)),
        (v3(2.0, -8.0, 4.0), v3(22.0, 43.0, 54.0)),
        (v3(500.0, -0.3, 1400.0), v3(1500.0, 0.0, 1800.0)),
        (Vec3::ZERO, v3(10.0, 10.0, 1e-4)),
    ] {
        let (lo, hi) = (
            v3(a.x.min(b.x), a.y.min(b.y), a.z.min(b.z)),
            v3(a.x.max(b.x), a.y.max(b.y), a.z.max(b.z)),
        );
        let size = hi - lo;
        let frame = Frame::new(Point3::ORIGIN + lo, Vec3::Z, Vec3::X).unwrap();
        let m = run(|cx| {
            block(
                &frame,
                [
                    Length::from_mm(size.x),
                    Length::from_mm(size.y),
                    Length::from_mm(size.z),
                ],
                cx,
            )
        })
        .unwrap();
        clean(&m.body);
        assert_eq!(m.body.faces().len(), 6);
        let f = m.faces;
        let roles: [(FaceId, usize, bool); 6] = [
            (f.bottom, 2, false),
            (f.top, 2, true),
            (f.sides[0], 1, false),
            (f.sides[1], 0, true),
            (f.sides[2], 1, true),
            (f.sides[3], 0, false),
        ];
        let mut ids: Vec<FaceId> = roles.iter().map(|r| r.0).collect();
        ids.sort_unstable();
        ids.dedup();
        assert_eq!(ids.len(), 6, "six faces, six roles");
        for (id, axis, high) in roles {
            let unit = [Vec3::X, Vec3::Y, Vec3::Z][axis];
            let bound = if high { hi } else { lo }.dot(unit);
            let Surface::Plane(p) = m.body.face(id).unwrap().surface() else {
                panic!("{id:?} is not a plane")
            };
            let n = Vec3::from(p.frame().z());
            let want = if high { unit } else { -unit };
            assert!(
                (n - want).length() < 1e-12,
                "{a:?} {b:?} {axis} {high}: {n:?}"
            );
            let at = (p.frame().origin() - Point3::ORIGIN).dot(unit);
            assert!(
                (at - bound).abs() <= 1e-12 * bound.abs().max(1.0),
                "{a:?} {b:?} {axis} {high}: {at} vs {bound}"
            );
        }
    }
}

/// `history_tests.rs::joined_revolve_arcs_keep_every_profile_origin_and_partial_turn_caps`: a
/// half disc (a line up the axis, then two quarter arcs of radius 5) revolved about the axis:
/// the line is on the axis and sweeps no face, both arcs name the one wall, and only the half
/// turn has its two caps: one face for the sphere, three for the hemisphere, the volumes
/// `500 pi / 3` and half that.
#[test]
fn joined_revolve_arcs_keep_every_profile_origin_and_partial_turn_caps() {
    let segs = vec![
        Segment::line(pt(0.0, 5.0), pt(0.0, -5.0)),
        arc((0.0, 0.0), 5.0, -FRAC_PI_2, FRAC_PI_2),
        arc((0.0, 0.0), 5.0, 0.0, FRAC_PI_2),
    ];
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let xz = plane(Point3::ORIGIN, Vec3::X, Vec3::Z);
    for (turn, part) in [
        (Turn::Full, 1.0),
        (Turn::Partial { from: 0.0, to: PI }, 0.5),
    ] {
        let m = run(|cx| revolve(&region, &xz, turn, cx)).unwrap();
        clean(&m.body);
        let r = &m.faces;
        assert_eq!(r.walls.len(), 1);
        let w = &r.walls[0];
        assert_eq!(w[0], Wall::OnAxis, "{w:?}");
        assert!(matches!(w[1], Wall::Face(_)), "{w:?}");
        assert_eq!(w[1], w[2], "both arcs name the joined wall: {w:?}");
        let partial = matches!(turn, Turn::Partial { .. });
        assert_eq!(r.start.is_some(), partial, "{r:?}");
        assert_eq!(r.end.is_some(), partial, "{r:?}");
        assert_ne!(
            r.start,
            Some(match w[1] {
                Wall::Face(f) => f,
                _ => unreachable!(),
            })
        );
        if partial {
            assert_ne!(r.start, r.end);
        }
        assert_eq!(m.body.faces().len(), if partial { 3 } else { 1 });
        let want = part * 500.0 * PI / 3.0;
        assert!(
            close(volume(&m.body), want, 1e-9),
            "{} vs {want}",
            volume(&m.body)
        );
    }
}
