// Written for solidcorex. Apache-2.0.
//! SolidCraft's `kernel-solidcore/src/surface_offset.rs` tests (batch B12): faces copied out at
//! a signed distance along their normals (`offset_sheets`), stitched where their offsets meet.

use core::f64::consts::{PI, TAU};

use scx_bodyq::closest_to_point;
use scx_brep::{Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::offset_sheets;

use super::{
    all_faces, area, block, cut, cylinder, face_at, mm, near, offset_copy_ids, reach_box, sphere,
    vol, with_cx,
};

/// `a_face_used_from_its_surfaces_back_moves_out_of_the_body`: a tube's bore (r 18) moved by +1
/// goes into the bore (radius 17), by -1 into the wall (19), area 2 pi r 20; a box's bottom
/// moved by +5 goes down to z = -5.
#[test]
fn a_face_used_from_its_surfaces_back_moves_out_of_the_body() {
    let tube = cut(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 20.0, 20.0),
        &cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 18.0, 22.0),
    );
    let d = 18.0 / 2f64.sqrt();
    let bore = [face_at(&tube, [d, d, 10.0])];
    for (dist, r) in [(1.0, 17.0), (-1.0, 19.0)] {
        let m = offset_copy_ids(&tube, &bore, dist);
        near(&format!("{dist}"), area(&m), TAU * r * 20.0, 1e-9);
        let (_, hi) = reach_box(&m);
        assert!((hi[0] - r).abs() < 1e-6, "{dist}: {hi:?} vs radius {r}");
    }
    let b = block([0.0; 3], [10.0, 10.0, 10.0]);
    let bottom = [face_at(&b, [5.0, 5.0, 0.0])];
    let (lo, hi) = reach_box(&offset_copy_ids(&b, &bottom, 5.0));
    assert!(
        (lo[2] + 5.0).abs() < 1e-9 && (hi[2] + 5.0).abs() < 1e-9,
        "{lo:?} {hi:?}"
    );
}

/// `a_sphere_is_fitted_and_refused_past_its_centre`: a ball of radius 10's faces moved out by 2:
/// area 4 pi 12^2, every edge still shared, closing into a solid of 4/3 pi 12^3; moved in to its
/// centre, refused.
#[test]
fn a_sphere_is_fitted_and_refused_past_its_centre() {
    let s = sphere([0.0; 3], 10.0);
    let all = all_faces(&s);
    let asks: Vec<(FaceId, Length)> = all.iter().map(|&f| (f, mm(2.0))).collect();
    let out = with_cx(|cx| offset_sheets(&s, &asks, 0.01, cx)).unwrap();
    let body = &out.done.body;
    near("area", area(body), 4.0 * PI * 144.0, 1e-9);
    assert_eq!(body.edges().len(), s.edges().len());
    assert!(out.closed, "the offset sphere closes into a solid");
    near("volume", vol(body), 4.0 / 3.0 * PI * 1728.0, 1e-9);
    let asks: Vec<(FaceId, Length)> = all.iter().map(|&f| (f, mm(-10.0))).collect();
    assert!(with_cx(|cx| offset_sheets(&s, &asks, 0.01, cx)).is_err());
}

/// `a_bspline_patch_is_offset_within_the_tolerance`: a doubly curved patch (a saddle, a B-spline
/// height field) moved by 1.5: every point of the offset lies 1.5 from the patch, within the
/// fit's aim (0.01). (SolidCraft's patch was a fill of a cylinder cut's rim; here a bicubic
/// saddle over [-14, 14]^2 stands for it.)
#[test]
fn a_bspline_patch_is_offset_within_the_tolerance() {
    let z = [
        [3.0, 1.0, -1.0, -3.0],
        [1.0, 0.4, -0.4, -1.0],
        [-1.0, -0.4, 0.4, 1.0],
        [-3.0, -1.0, 1.0, 3.0],
    ];
    let mut points = Vec::new();
    for (i, row) in z.iter().enumerate() {
        for (j, &h) in row.iter().enumerate() {
            let at = |k: usize| -14.0 + 28.0 * f64::from(u8::try_from(k).unwrap()) / 3.0;
            points.push([at(i), at(j), h]);
        }
    }
    let kv = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(kv(), kv(), Net::new(4, 4, points).unwrap(), None).unwrap();
    let cover = with_cx(|cx| scx_make::nurbs_sheet(s, None, cx).unwrap().body);
    let out = offset_copy_ids(&cover, &all_faces(&cover), 1.5);
    let faces = all_faces(&cover);
    let mut worst: f64 = 0.0;
    for f in out.faces() {
        let b = f.uv_box().unwrap();
        for i in 0..=12 {
            for j in 0..=12 {
                let (u, v) = (f64::from(i) / 12.0, f64::from(j) / 12.0);
                let uv = Point2::new(
                    b.min().x + u * (b.max().x - b.min().x),
                    b.min().y + v * (b.max().y - b.min().y),
                );
                let p: Point3 = f.surface().point(uv);
                let near = closest_to_point(
                    &cover,
                    &faces,
                    &[],
                    p,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .unwrap();
                assert!(matches!(near.member, Entity::Face(_)), "{p:?}");
                worst = worst.max((near.distance.mm() - 1.5).abs());
            }
        }
    }
    assert!(worst < 0.01, "{worst}");
}
