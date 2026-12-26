// Written for solidcorex. Apache-2.0.
//! SolidCraft's `kernel-solidcore/src/surface_offset.rs` tests (batch B12): faces copied out at
//! a signed distance along their normals (`offset_sheets`), stitched where their offsets meet.

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_bodyq::closest_to_point;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Entity, FaceId};
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis, SideOrigin};
use scx_offset::{Thicken, offset_sheets};
use scx_planar::{Polycurve, Segment};
use scx_surface::{Offset, Procedural, ProceduralError, Surface};

use super::{
    all_faces, area, at, block, counts, cut, cylinder, face_at, mm, near, near_to_edges,
    offset_copy_ids, p2, reach_box, sphere, vol, with_cx,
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

/// The dome: one bicubic B-spline sheet over [0, 30]^2 (control point (i, j) at (10 i, 10 j, z),
/// z 6 for i, j in {1, 2}, else 0), so z = 54 u (1 - u) v (1 - v), normal up.
fn dome() -> scx_brep::Brep {
    let mut points = Vec::new();
    for i in 0..4u8 {
        for j in 0..4u8 {
            let z = if (1..=2).contains(&i) && (1..=2).contains(&j) {
                6.0
            } else {
                0.0
            };
            points.push([10.0 * f64::from(i), 10.0 * f64::from(j), z]);
        }
    }
    let kv = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(kv(), kv(), Net::new(4, 4, points).unwrap(), None).unwrap();
    with_cx(|cx| scx_make::nurbs_sheet(s, None, cx).unwrap().body)
}

/// The worst |distance to `base` - `d`| over a 13 x 13 grid of each face of `out`.
fn worst_off(out: &scx_brep::Brep, base: &scx_brep::Brep, d: f64) -> f64 {
    let faces = all_faces(base);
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
                let near =
                    closest_to_point(base, &faces, &[], p, &mut Budget::unlimited(), &Stop::new())
                        .unwrap()
                        .unwrap();
                worst = worst.max((near.distance.mm() - d).abs());
            }
        }
    }
    worst
}

/// `an_offset_of_an_offset_is_its_first_base_offset_by_the_total` (SolidCraft #33275, PF5426):
/// the dome offset by 2 (aim 0.01), then that sheet offset by 3, lies 5 from the dome
/// everywhere and has the area of the dome offset by 5, under both rigors, with no warning.
/// The pin refused the second offset under Certify ("a gap in its offset's loops cannot be
/// bridged", 15.15 mm at a corner): its trim along v = 1, extended past the face, strayed
/// 1.5e-10 outside the domain and kept half its length (fixed upstream in
/// `find_uv_curve_ivl_in_domain`, #33293). scx re-meets the moved edges by section and has no
/// such step. Truth: the dome is z = 54 u (1 - u) v (1 - v) over [0, 30]^2; its offset by d
/// up has area the integral of (1 - 2 d H + d^2 K) dA: 931.641041275 at 0, 1001.345207032
/// at 2, 1105.901455669 at 5 (Simpson over 300^2 and 600^2 steps, agreeing within 2e-11
/// relative). The offsets are exact (the base and a distance, a nested offset folded into
/// one distance), so the area and the distance hold to the measure's accuracy, not the aim.
/// SolidCraft asserts 1105.9016 within its mesh measure.
#[test]
fn an_offset_of_an_offset_is_its_first_base_offset_by_the_total() {
    let base = dome();
    near("dome", area(&base), 931.641_041_275, 1e-10);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let off = |b: &scx_brep::Brep, d: f64| {
            let asks: Vec<(FaceId, Length)> = all_faces(b).iter().map(|&f| (f, mm(d))).collect();
            let doc = scx_brep::Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = offset_sheets(b, &asks, 0.01, &mut cx)
                .unwrap_or_else(|e| panic!("{proofs:?} by {d}: {e:?}"));
            assert!(
                out.done.report.warnings.is_empty(),
                "{proofs:?} by {d}: {:?}",
                out.done.report.warnings
            );
            assert!(!out.closed);
            out.done.body
        };
        let first = off(&base, 2.0);
        let second = off(&first, 3.0);
        let at_once = off(&base, 5.0);
        let case = |what: &str| format!("{proofs:?} {what}");
        near_to_edges(&case("first"), &first, 1_001.345_207_032, 1e-10);
        near_to_edges(&case("second"), &second, 1_105.901_455_669, 1e-10);
        near_to_edges(&case("at once"), &at_once, 1_105.901_455_669, 1e-10);
        assert_eq!(second.faces().count(), 1, "{proofs:?}");
        assert_eq!(second.edges().len(), 4, "{proofs:?}");
        let worst = worst_off(&second, &base, 5.0);
        assert!(worst < 1e-9, "{proofs:?}: {worst}");
    }
}

/// `a_sheet_kinked_a_hair_offsets_face_by_face` (SolidCraft c18, PF5869): two planes 40 high
/// meeting at 5e-4 rad (-50..0 along x, then 50 on at that angle), offset by 2 at tolerance
/// 0.01, sew their two offsets along the kink again: 2 faces, 7 edges, as the sheet. The
/// offsets' kink edges are 2 (2 sin(psi / 2)) = 1e-3 apart, within the tolerance, so they are
/// one edge, as the pin's stitch at the caller's tolerance makes them
/// (`kernel-solidcore surfaces::offset_faces`, `stitched_offsets(.., tolerance)`). Each face
/// is its plane moved by 2 exactly, the join's gap is 1e-3, every point of the offset lies 2
/// from the sheet within sqrt(4 + gap^2) - 2, and the full check finds nothing (SolidCraft
/// checks the kept offset).
#[test]
fn a_sheet_kinked_a_hair_offsets_face_by_face() {
    let psi: f64 = 5e-4;
    let pts = [
        (-50.0, 0.0),
        (0.0, 0.0),
        (50.0 * fmath::cos(psi), 50.0 * fmath::sin(psi)),
    ];
    let near_sheet = with_cx(|cx| {
        let segs = pts
            .windows(2)
            .map(|w| Segment::line(p2(w[0].0, w[0].1), p2(w[1].0, w[1].1)))
            .collect();
        let p = Polycurve::new(segs, cx.doc.resolution()).unwrap();
        scx_make::extrude_sheet(&p, &at([0.0; 3]), Span::new(mm(0.0), mm(40.0)), cx)
            .unwrap()
            .body
    });
    assert_eq!(counts(&near_sheet)[..2], [2, 7]);
    let faces = all_faces(&near_sheet);
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, mm(2.0))).collect();
    let out = with_cx(|cx| offset_sheets(&near_sheet, &asks, 0.01, cx)).unwrap();
    let body = &out.done.body;
    assert_eq!(counts(body)[..2], [2, 7], "{:?}", out.joined);
    let shared: Vec<_> = body.edges().filter(|e| e.fins().len() == 2).collect();
    assert_eq!(shared.len(), 1);
    // The join bridges the offsets' kink edges, 2 (2 sin(psi / 2)) = 1e-3 apart.
    let [joined] = out.joined.joined.as_slice() else {
        panic!("{:?}", out.joined)
    };
    let gap = 4.0 * fmath::sin(psi / 2.0);
    assert_eq!(joined.edge, shared[0].id());
    assert!(
        (joined.gap.mm() - gap).abs() <= 1e-9 && joined.gap.mm() <= 0.01,
        "{:?} vs {gap}",
        joined.gap
    );
    // Each face is its plane moved by 2 exactly; a point of one face carried past its own edge
    // to the kept edge (by at most the gap) is nearest the kink line, sqrt(2^2 + gap^2) away
    // at most: 2.5e-7 past 2.
    let worst = worst_off(body, &near_sheet, 2.0);
    let bound = fmath::hypot(gap, 2.0) - 2.0;
    assert!(worst <= bound + 1e-12, "{worst} vs {bound}");
    let report = with_cx(|cx| scx_check::check(body, cx, scx_check::Scope::Full).unwrap());
    assert!(report.is_clean(), "{report:?}");
}
/// The Bezier of degree 5 through `first`, (-10, 4), (-5, 6), (5, 6), (10, 4), (10, 2) turned
/// about the x axis by `angle`: `revolve_open`'s y axis is the turn's, so the profile is put
/// there with its height across it.
fn turned_spline(first: (f64, f64), angle: f64) -> scx_brep::Brep {
    let pts = [
        first,
        (-10.0, 4.0),
        (-5.0, 6.0),
        (5.0, 6.0),
        (10.0, 4.0),
        (10.0, 2.0),
    ];
    let controls: Vec<Point2> = pts.iter().map(|&(x, y)| p2(y, x)).collect();
    let turn = if angle >= TAU {
        scx_make::Turn::Full
    } else {
        scx_make::Turn::Partial {
            from: 0.0,
            to: angle,
        }
    };
    with_cx(|cx| {
        let seg = Segment::bezier(&controls).unwrap();
        let c = Polycurve::new(vec![seg], cx.doc.resolution()).unwrap();
        scx_make::revolve_open(&c, &[], &at([0.0; 3]), turn, cx)
            .unwrap_or_else(|e| panic!("turned {angle}: {e}"))
            .body
    })
}

/// `offset_a_spline_revolved_from_a_smooth_pole` and `offset_a_spline_revolved_past_a_quarter_turn`
/// (#28776, #28775). The profile leaves its first end and reaches its last square to the axis, a
/// half turn between, so it is held in halves: they still turn into one face. Its offsets by
/// `d` and `-d`:
///
/// - the ends' normals run along the axis, so the face's ends move by `d` along it, away from
///   each other or together, and a pole stays a point of the axis;
/// - the widest point moves by `d` across the axis;
/// - the areas are `A + 2 M d + K d^2` and `A - 2 M d + K d^2`, `K` the face's total curvature,
///   the area its normals cover: a whole sphere's part, `2 angle`. So they add to `2 A + 4 angle
///   d^2` whatever the profile.
#[test]
fn a_turned_spline_leaving_and_ending_square_to_its_axis_is_offset() {
    let d = 0.5;
    for (y0, angles) in [(0.0, [PI / 2.0, PI, TAU]), (2.0, [2.0 * PI / 3.0, PI, TAU])] {
        for angle in angles {
            let case = format!("from {y0} turned {angle}");
            let b = turned_spline((-10.0, y0), angle);
            assert_eq!(b.faces().len(), 1, "{case}");
            // the reach across the axis, over a quarter turn at least, and along it
            let reach = |b: &scx_brep::Brep| {
                let (lo, hi) = reach_box(b);
                let across = lo[0].abs().max(hi[0]).max(lo[2].abs()).max(hi[2]);
                (across, [lo[1], hi[1]])
            };
            let (wide, along) = reach(&b);
            for (got, want) in along.into_iter().zip([-10.0, 10.0]) {
                assert!((got - want).abs() < 1e-6, "{case}: {along:?}");
            }
            let mut areas = 0.0;
            let mut moves = Vec::new();
            for s in [d, -d] {
                let out = offset_copy_ids(&b, &all_faces(&b), s);
                assert_eq!(counts(&out), counts(&b), "{case} moved {s}");
                let (w, [lo, hi]) = reach(&out);
                let m = w - wide;
                moves.push(m);
                assert!(
                    (m.abs() - d).abs() < 1e-4,
                    "{case} moved {s}: widest by {m}"
                );
                assert!(
                    (lo + 10.0 + m).abs() < 1e-4 && (hi - 10.0 - m).abs() < 1e-4,
                    "{case} moved {s}: {lo} to {hi}"
                );
                if y0 == 0.0 {
                    let pole = |v: scx_brep::Vertex<'_>| {
                        let p = v.point();
                        fmath::hypot(p.x, p.z) < 1e-6 && (p.y - lo).abs() < 1e-4
                    };
                    assert!(out.vertices().any(pole), "{case} moved {s}: no pole");
                }
                areas += area(&out);
                let report =
                    with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full).unwrap());
                assert!(report.is_clean(), "{case} moved {s}: {report:?}");
            }
            assert!(moves[0] * moves[1] < 0.0, "{case}: {moves:?}");
            near(&case, areas, 2.0 * area(&b) + 4.0 * angle * d * d, 1e-5);
        }
    }
}

/// The shells of `b` that hold faces, its edges with one face, and its edges with more than two.
fn sewn(b: &scx_brep::Brep) -> [usize; 3] {
    [
        b.shells().filter(|s| s.faces().next().is_some()).count(),
        b.edges().filter(|e| e.fins().len() == 1).count(),
        b.edges().filter(|e| e.fins().len() > 2).count(),
    ]
}

/// `faces_meeting_sharply_are_not_sewn_where_their_free_edges_coincide` (#33587): the top and
/// the front of a 10 x 1 x 1 block moved in by 1. The edge they share goes to (x, 0, 0) on the
/// top and to (x, 1, 1) on the front; the top's far edge and the front's lower one both land on
/// (x, 1, 0), but come from two edges, so the faces stay apart.
#[test]
fn moved_faces_are_not_sewn_where_edges_of_two_sources_meet() {
    let b = block([0.0; 3], [10.0, 1.0, 1.0]);
    let faces = [face_at(&b, [5.0, 0.5, 1.0]), face_at(&b, [5.0, 0.0, 0.5])];
    let out = offset_copy_ids(&b, &faces, -1.0);
    near("two faces of 10", area(&out), 20.0, 1e-12);
    assert_eq!((counts(&out), sewn(&out)), ([2, 8, 8], [2, 8, 0]));
}

/// `a_blocks_faces_moved_onto_each_other_come_apart` (#33025): all six faces of a 100 x 60 x 20
/// block moved in by half its height, its height and half its depth. No two moved edges are
/// images of one edge, whatever they land on: six rectangles, 2 (6000 + 1200 + 2000).
#[test]
fn a_blocks_faces_moved_onto_each_other_stay_apart() {
    let b = block([0.0; 3], [100.0, 60.0, 20.0]);
    let faces = all_faces(&b);
    for d in [-10.0, -20.0, -30.0] {
        let out = offset_copy_ids(&b, &faces, d);
        near("six faces", area(&out), 18400.0, 1e-12);
        assert_eq!(
            (counts(&out), sewn(&out)),
            ([6, 24, 24], [6, 24, 0]),
            "moved {d}"
        );
    }
}

/// The app's spiral (`a_smooth_sheet_whose_offset_meets_itself_is_not_welded`), 10 high: lines
/// and arcs of radius 5, each tangent to the next. Moved in by 1 the last line's end lands on
/// the first line's face, (1, 1): that is no edge of it, so the last face is not sewn to it. The
/// four seams are each the image of one edge from both sides, to rounding, and stay sewn, as
/// they do moved out by 1: one sheet of 5 faces, 20 sides less 2 to a seam free, 12.
/// The area is 10 (39 + 2 pi 1.5/2 r) with r the arcs' radius, 4 or 6.
#[test]
fn a_smooth_sheet_moved_onto_itself_keeps_its_seams_alone() {
    let p = |x: f64, y: f64| p2(x, y);
    let ccw = scx_num::frame::Sense::Forward;
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::arc(p(20.0, 5.0), p(20.0, 0.0), p(20.0, 10.0), ccw),
        Segment::line(p(20.0, 10.0), p(5.0, 10.0)),
        Segment::arc(p(5.0, 5.0), p(5.0, 10.0), p(0.0, 5.0), ccw),
        Segment::line(p(0.0, 5.0), p(0.0, 1.0)),
    ];
    let spiral = with_cx(|cx| {
        let c = Polycurve::new(segs, cx.doc.resolution()).unwrap();
        scx_make::extrude_sheet(&c, &at([0.0; 3]), Span::new(mm(0.0), mm(10.0)), cx)
            .unwrap()
            .body
    });
    let faces = all_faces(&spiral);
    assert_eq!(faces.len(), 5);
    let mut radii = Vec::new();
    for d in [-1.0, 1.0] {
        let out = offset_copy_ids(&spiral, &faces, d);
        let r = (area(&out) / 10.0 - 39.0) / (1.5 * PI);
        radii.push(r.round());
        assert!(
            (r - r.round()).abs() < 1e-9,
            "moved {d}: arcs of radius {r}"
        );
        assert_eq!(
            (counts(&out)[..2].to_vec(), sewn(&out)),
            (vec![5, 16], [1, 12, 0]),
            "moved {d}"
        );
    }
    radii.sort_by(f64::total_cmp);
    assert_eq!(radii, [4.0, 6.0]);
}

/// The sheet of the chain of lines through `pts` in the xy plane, extruded 40 along z.
fn folded(pts: &[(f64, f64)]) -> scx_brep::Brep {
    let segs = pts
        .windows(2)
        .map(|w| Segment::line(p2(w[0].0, w[0].1), p2(w[1].0, w[1].1)))
        .collect();
    with_cx(|cx| {
        let c = Polycurve::new(segs, cx.doc.resolution()).unwrap();
        scx_make::extrude_sheet(&c, &at([0.0; 3]), Span::new(mm(0.0), mm(40.0)), cx)
            .unwrap()
            .body
    })
}

/// `apart_faces_are_never_sewn_where_one_lands_on_another`: an L of legs 50 (at 45 degrees)
/// and 80, moved into its wedge. The short leg's free end edge meets the long leg's moved plane
/// where the move is 50 tan 22.5 deg = 20.7107; within 0.01 of that its corners lie on the long
/// leg's edges. No edge of both faces is there: two sheets of 4 free edges, none cut.
#[test]
fn a_moved_face_landing_inside_another_cuts_no_edge_of_it() {
    let c = 50.0 / 2.0_f64.sqrt();
    let l = folded(&[(c, c), (0.0, 0.0), (80.0, 0.0)]);
    for d in [20.7, 20.705, 20.7107, 20.716, 21.0] {
        for s in [d, -d] {
            let out = offset_copy_ids(&l, &all_faces(&l), s);
            near("both legs", area(&out), 40.0 * (50.0 + 80.0), 1e-12);
            assert_eq!(
                (counts(&out), sewn(&out)),
                ([2, 8, 8], [2, 8, 0]),
                "moved {s}"
            );
        }
    }
}

/// Two panels of one plane either side of a notch 0.005 wide, less than the 0.01 they are sewn
/// within: they share no edge in the sheet, so they stay two sheets, moved or not (the pin's
/// `Sewing`).
#[test]
fn panels_either_side_of_a_notch_thinner_than_the_tolerance_stay_apart() {
    let b = folded(&[
        (-50.0, 0.0),
        (0.0, 0.0),
        (0.0025, 0.1),
        (0.005, 0.0),
        (50.0, 0.0),
    ]);
    let panels = [
        face_at(&b, [-25.0, 0.0, 20.0]),
        face_at(&b, [25.0, 0.0, 20.0]),
    ];
    for d in [0.0, 2.0, -2.0] {
        let out = offset_copy_ids(&b, &panels, d);
        assert_eq!(
            (counts(&out), sewn(&out)),
            ([2, 8, 8], [2, 8, 0]),
            "moved {d}"
        );
    }
}

/// The block from `x0` to `x1`, 28 along y and 20 high, less the cylinder of radius 40 along y
/// through (0, 0, 50), its cut face left out and the rim's four edges patched ([`scx_repair::patch_loop`]): the body and
/// the patch. The rim is two arcs of radius 40 and two lines along y, so the patch is that
/// cylinder's own piece, on a net.
fn saddle_patch(x0: f64, x1: f64) -> (scx_brep::Brep, FaceId) {
    let b = block([x0, -14.0, 0.0], [x1 - x0, 28.0, 20.0]);
    let tool = cylinder([0.0, -60.0, 50.0], [0.0, 1.0, 0.0], 40.0, 120.0);
    let cup = cut(&b, &tool);
    let low = 50.0 - 40.0;
    let floor = face_at(&cup, [0.0, 0.0, low]);
    let rest: Vec<FaceId> = all_faces(&cup)
        .into_iter()
        .filter(|&f| f != floor)
        .collect();
    let open = offset_copy_ids(&cup, &rest, 0.0);
    let high = |x: f64| 50.0 - (40.0 * 40.0 - x * x).sqrt();
    // the four free edges, in order round the hole (a pick by `edge_at` leaves free edges out)
    let rim = [
        [x1, 0.0, high(x1)],
        [0.0, 14.0, low],
        [x0, 0.0, high(x0)],
        [0.0, -14.0, low],
    ]
    .map(|p| {
        let (reach, e) = open
            .edges()
            .filter(|e| e.fins().len() == 1)
            .map(|e| (super::edge_reach(&e, Point3::new(p[0], p[1], p[2])), e.id()))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap();
        assert!(reach < 1e-3, "no free edge at {p:?} (nearest {reach})");
        e
    });
    let filled =
        with_cx(|cx| scx_repair::patch_loop(&open, &rim, scx_repair::Continuity::G0, &[], 0.0, cx))
            .unwrap();
    let patch = filled.holes[0].faces[0];
    (filled.done.body, patch)
}

/// The app's `a_bspline_patch_is_offset_within_the_tolerance`: the patch over a saddle rim,
/// bounded by the rim's own arcs and lines, moved by 1.5 either way. Each point of the offset
/// lies on the cylinder of radius 40 -+ 1.5 about the same axis, and its four edges come with it.
#[test]
fn a_patch_over_a_saddle_rim_is_offset() {
    offset_saddle(-14.0, 14.0);
}

/// The same over a rim the cylinder stands off the middle of: its arcs' joint is at no half.
#[test]
fn a_patch_over_a_lopsided_saddle_rim_is_offset() {
    offset_saddle(-11.0, 19.0);
}

fn offset_saddle(x0: f64, x1: f64) {
    let (body, patch) = saddle_patch(x0, x1);
    // the two arcs' joints are one knot of the net, not two an ulp or so apart
    let Surface::Nurbs(net) = body.face(patch).unwrap().surface() else {
        panic!("the patch is a net");
    };
    for axis in [ParamAxis::U, ParamAxis::V] {
        for w in net.knots(axis).windows(2) {
            assert!(w[0] == w[1] || w[1] - w[0] > 1e-9, "a span {w:?}");
        }
    }
    for d in [1.5, -1.5] {
        let out = with_cx(|cx| offset_sheets(&body, &[(patch, mm(d))], 0.01, cx))
            .unwrap_or_else(|e| panic!("moved {d}: {e:?}"));
        let sheet = &out.done.body;
        assert_eq!(counts(sheet), [1, 4, 4], "moved {d}");
        let mut radii = (f64::MAX, f64::MIN);
        let mut seen = |p: Point3| {
            let r = fmath::hypot(p.x, p.z - 50.0);
            radii = (radii.0.min(r), radii.1.max(r));
        };
        let f = sheet.faces().next().unwrap();
        let b = f.uv_box().unwrap();
        for i in 0..=12 {
            for j in 0..=12 {
                let (u, v) = (f64::from(i) / 12.0, f64::from(j) / 12.0);
                seen(f.surface().point(Point2::new(
                    b.min().x + u * (b.max().x - b.min().x),
                    b.min().y + v * (b.max().y - b.min().y),
                )));
            }
        }
        for v in sheet.vertices() {
            seen(v.point());
        }
        let r = if radii.0 < 40.0 { 38.5 } else { 41.5 };
        assert!(
            (radii.0 - r).abs() < 1e-4 && (radii.1 - r).abs() < 1e-4,
            "moved {d}: {radii:?}"
        );
        // the same angle at the axis, the same 28 along it
        let want = 28.0 * r * (fmath::asin(x1 / 40.0) - fmath::asin(x0 / 40.0));
        near("the offset patch", area(sheet), want, 1e-6);
        let report = with_cx(|cx| scx_check::check(sheet, cx, scx_check::Scope::Full).unwrap());
        assert!(report.is_clean(), "moved {d}: {report:?}");
    }
}

/// The app's `thicken_a_bspline_patch_by_its_sampled_offsets`: the same patch as a sheet,
/// thickened by 1.5 either way, is the cylinder's shell between radii 40 and 40 -+ 1.5 over the
/// patch's angle, 28 long.
#[test]
fn a_patch_over_a_saddle_rim_is_thickened() {
    let (body, patch) = saddle_patch(-14.0, 14.0);
    let sheet = offset_copy_ids(&body, &[patch], 0.0);
    let half = fmath::asin(14.0 / 40.0);
    let shell = |r: f64| 28.0 * half * (r * r - 40.0 * 40.0).abs();
    let mut got = [Thicken::Out(mm(1.5)), Thicken::In(mm(1.5))]
        .map(|how| vol(&super::thick(&sheet, how).unwrap_or_else(|e| panic!("{how:?}: {e:?}"))));
    got.sort_by(f64::total_cmp);
    near("towards the axis", got[0], shell(38.5), 1e-6);
    near("away from it", got[1], shell(41.5), 1e-6);
}

/// Row PF7472: a piece of the hyperboloid `x^2 + y^2 = 100 + z^2` from z = 0 to 10 between two of
/// its straight rulings, a quarter turn apart, whose normals turn along them. The surface is the
/// revolution of its hyperbola about z, the axis stored at the origin or 1.7e7 below it.
fn hyperboloid(z: f64) -> (scx_brep::Brep, FaceId) {
    use scx_brep::{EdgeGeom, EdgeShape};
    use scx_curve::{Circle, Curve, Hyperbola, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::vector3d::Vec3;
    use scx_surface::{Procedural, Revolution, Surface};
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let quarter = Extent1d::new(0.0, PI / 2.0).unwrap();
    // 10 (cosh t, 0, sinh t), from a little under z = 0 to a little over z = 10
    let f = super::frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let h = Hyperbola::new(f, mm(10.0), mm(10.0), Sense::Forward).unwrap();
    let span = Extent1d::new(-0.1, 1.0).unwrap();
    let meridian = Curve::Hyperbola(h).nurbs_over(span).unwrap();
    let r = Revolution::new(
        &Curve::Nurbs(Arc::new(meridian)),
        span,
        Point3::new(0.0, 0.0, z),
        Vec3::Z,
    )
    .unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(r).unwrap()));
    let line = |a: Point3, b: Point3| Curve::Line(Line::through(a, b).unwrap());
    let circle = |x: [f64; 3], z: f64, r: f64| {
        let f = super::frame([0.0, 0.0, z], [0.0, 0.0, 1.0], x);
        Curve::Circle(Circle::new(f, mm(r), Sense::Forward).unwrap())
    };
    let [a, b, c, d] = [
        [10.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [-10.0, 10.0, 10.0],
        [10.0, 10.0, 10.0],
    ]
    .map(Point3::from_array);
    let mut draft = scx_brep::Draft::new();
    let outside = scx_brep::ShellRecord::new(scx_brep::RegionId::OUTSIDE);
    let shell = draft.add_shell(outside).unwrap();
    let v = [a, b, c, d].map(|p| draft.add_vertex(scx_brep::VertexRecord::new(p)).unwrap());
    let (fw, rv) = (Sense::Forward, Sense::Reversed);
    let top = circle([1.0, 1.0, 0.0], 10.0, 200f64.sqrt());
    let ring = [
        (circle([1.0, 0.0, 0.0], 0.0, 10.0), quarter, [0, 1], fw),
        (line(b, c), unit, [1, 2], fw),
        (top, quarter, [3, 2], rv),
        (line(a, d), unit, [0, 3], rv),
    ]
    .map(|(curve, interval, [from, to], sense)| {
        let shape = EdgeShape::Curve { curve, interval };
        let e = draft.add_edge(EdgeGeom::new(shape, [v[from], v[to]]));
        (e.unwrap(), sense)
    })
    .to_vec();
    let doc = scx_brep::Document::default();
    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
    let (loops, _) = draft
        .fitted_loops(&s, &[ring], &[], &doc, Proofs::Prove, budget, &stop)
        .unwrap();
    let face = draft
        .add_face(scx_brep::FaceRecord::new(s, [shell, shell], loops))
        .unwrap();
    let done = draft.finish(&doc).map_err(|u| u.cause);
    (done.unwrap().0, face)
}

/// The area of [`hyperboloid`]: `pi / 2` times the integral of `sqrt(100 + 2 z^2)` to 10.
fn hyperboloid_area() -> f64 {
    let (h, k) = (10.0, 2f64.sqrt());
    let (e, x) = (300f64.sqrt(), h * k / 10.0);
    PI / 2.0 * (0.5 * h * e + 100.0 / (2.0 * k) * fmath::ln(x + (x * x + 1.0).sqrt()))
}

/// The integral of the Gauss curvature over [`hyperboloid`]: `-pi / 2` times the change of the
/// radius's slope along the meridian, `z / sqrt(100 + 2 z^2)`.
fn hyperboloid_curvature() -> f64 {
    -PI / 2.0 * 10.0 / 300f64.sqrt()
}

/// The skew sides of an offset hyperboloid are where its normals take them, wherever on its axis
/// the axis is stored: every point of each edge is 1.5 from the source, and the two offsets'
/// areas add up to `2 A + 2 d^2 K` (Steiner; the mean curvature's part cancels).
#[test]
fn a_hyperboloids_skew_sides_are_offset_wherever_its_axis_is_stored() {
    let d = 1.5;
    for z in [0.0, -16_777_216.0] {
        let (body, f) = hyperboloid(z);
        near("the sheet", area(&body), hyperboloid_area(), 1e-8);
        let mut sum = 0.0;
        for d in [d, -d] {
            let out = with_cx(|cx| offset_sheets(&body, &[(f, mm(d))], 0.001, cx))
                .unwrap_or_else(|e| panic!("axis at {z}, moved {d}: {e:?}"));
            let sheet = &out.done.body;
            assert_eq!(counts(sheet), [1, 4, 4], "axis at {z}, moved {d}");
            sum += area(sheet);
            // both ends and the middle of the four edges, against the source's normals there
            for e in sheet.edges() {
                let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                    panic!("an edge with no curve");
                };
                for s in [0.0, 0.3, 0.5, 1.0] {
                    let q = curve.point(interval.min() + s * (interval.max() - interval.min()));
                    let off = off_hyperboloid(q);
                    assert!(
                        (off - d.abs()).abs() < 2e-3,
                        "axis at {z}, moved {d}: {off} at {q:?}"
                    );
                }
            }
            let report = with_cx(|cx| scx_check::check(sheet, cx, scx_check::Scope::Full).unwrap());
            assert!(report.is_clean(), "axis at {z}, moved {d}: {report:?}");
        }
        let want = 2.0 * hyperboloid_area() + 2.0 * d * d * hyperboloid_curvature();
        near(&format!("axis at {z}"), sum, want, 1e-4);
    }
}

/// How far `q` is from the whole hyperboloid `x^2 + y^2 = 100 + z^2`: in the half-plane of `q`,
/// the least distance to `r = sqrt(100 + z^2)`, by ternary search.
fn off_hyperboloid(q: Point3) -> f64 {
    let r = fmath::hypot(q.x, q.y);
    let at = |z: f64| fmath::hypot(fmath::hypot(10.0, z) - r, z - q.z);
    let (mut lo, mut hi) = (q.z - 5.0, q.z + 5.0);
    for _ in 0..100 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if at(a) < at(b) { hi = b } else { lo = a }
    }
    at(0.5 * (lo + hi))
}

/// The same sheet thickened by 1 either way, wherever its axis is stored: the two solids together
/// are `2 h A + 2/3 h^3 K`. The full check finds nothing wrong; it leaves two pairs of walls and
/// faces undecided, whose intersection it cannot trace to the end, so this is no proof that the
/// solids do not cross themselves.
#[test]
fn a_hyperboloid_is_thickened_wherever_its_axis_is_stored() {
    for z in [0.0, -16_777_216.0] {
        let (sheet, _) = hyperboloid(z);
        let sum: f64 = [Thicken::Out(mm(1.0)), Thicken::In(mm(1.0))]
            .map(|how| {
                let b = super::thick(&sheet, how)
                    .unwrap_or_else(|e| panic!("axis at {z}, {how:?}: {e:?}"));
                let report =
                    with_cx(|cx| scx_check::check(&b, cx, scx_check::Scope::Full).unwrap());
                assert!(
                    report.list.is_empty() && report.class == scx_check::Class::Solid,
                    "axis at {z}, {how:?}: {report:?}"
                );
                vol(&b)
            })
            .iter()
            .sum();
        let want = 2.0 * hyperboloid_area() + 2.0 / 3.0 * hyperboloid_curvature();
        near(&format!("axis at {z}"), sum, want, 1e-5);
    }
}

/// No offset of `n` by `d` over `over` is made, as a side of it is one point only to rounding.
fn not_told(n: &Surface, d: f64, over: Extent2d) {
    let implicit = Offset::implicit(n.clone(), mm(d), over);
    let unstated = |e: &ProceduralError| matches!(e, ProceduralError::PoleUnstated { .. });
    assert!(implicit.as_ref().is_err_and(unstated), "{implicit:?}");
    let fitted = Offset::new(
        n.clone(),
        mm(d),
        over,
        1e-6,
        &mut Budget::new(1_000_000),
        &Stop::new(),
    );
    assert!(fitted.as_ref().is_err_and(unstated), "{fitted:?}");
}

/// Two flat or nearly flat nets with a side `v = 0` that is `2^-48` long, which is one point to rounding: no
/// offset is made that reaches it, implicit or fitted, as nothing says whether it is a point, and the limit
/// it would have as one is another normal than its own (row `PF7215`). Off the side each is moved along its
/// normal:
/// `(x + u f(v), v, 0)`, `f(v) = 2^-48 - 2^-23 v + 4 v^2 > 0`, lies in `z = 1` to its side; and
/// `(1 + u (a + v), v, 1 + a u)`, `a = 2^-48`, has the normal `(-a, a u, a + v)`, at the corner
/// `(-1, 0, 1) / sqrt 2`. Swapped and reversed nets alike.
#[test]
fn a_net_with_a_very_short_side_is_not_offset_there() {
    let (a, b) = (16.0 * f64::EPSILON, -f64::from(f32::EPSILON));
    let net = |q: usize, pts: Vec<[f64; 3]>| {
        let k = |d: usize| {
            let mut t = vec![0.0; d + 1];
            t.extend(vec![1.0; d + 1]);
            KnotVector::new(d, t).unwrap()
        };
        NurbsSurface::new(k(1), k(q), Net::new(2, q + 1, pts).unwrap(), None).unwrap()
    };
    let strip = |x: f64| {
        let f = [a, a + 0.5 * b, a + b + 4.0];
        let row = |u: f64| [0, 1, 2].map(|j| [x + u * f[j], [0.0, 0.5, 1.0][j], 0.0]);
        net(2, [row(0.0), row(1.0)].concat())
    };
    let leaning = net(
        1,
        vec![
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [1.0 + a, 0.0, 1.0 + a],
            [2.0 + a, 1.0, 1.0 + a],
        ],
    );
    let lean = |u: f64, v: f64| {
        let n = Vec3::new(-a, a * u, a + v);
        n * (1.0 / n.length())
    };
    for (what, s, leans) in [
        ("x = 1", strip(1.0), false),
        ("x = 4", strip(4.0), false),
        ("leaning", leaning, true),
    ] {
        for (swapped, back) in [(false, false), (false, true), (true, false), (true, true)] {
            let mut n = s.clone();
            if back {
                n = n.reversed(ParamAxis::V);
            }
            if swapped {
                n = n.swapped();
            }
            let n = Surface::Nurbs(Arc::new(n));
            // `v` reversed runs over its domain negated.
            let from = |v: f64| {
                let ends = if back { (-1.0, -v) } else { (v, 1.0) };
                if swapped {
                    Extent2d::from_bounds(ends.0, 0.0, ends.1, 1.0)
                } else {
                    Extent2d::from_bounds(0.0, ends.0, 1.0, ends.1)
                }
                .unwrap()
            };
            // Swapping and reversing each turn the normal over.
            let d = if swapped == back { 1.0 } else { -1.0 };
            not_told(&n, d, from(0.0));
            let off_it = Offset::implicit(n.clone(), mm(d), from(1e-3))
                .and_then(Procedural::new)
                .unwrap();
            for u in [0.0, 0.5, 1.0] {
                for v in [1e-3, 0.5, 1.0] {
                    let across = if back { -v } else { v };
                    let uv = if swapped {
                        Point2::new(across, u)
                    } else {
                        Point2::new(u, across)
                    };
                    let normal = if leans {
                        lean(u, v)
                    } else {
                        Vec3::new(0.0, 0.0, 1.0)
                    };
                    let want = n.point(uv) + normal;
                    let what = format!("{what}, swapped {swapped}, reversed {back}, {u} {v}");
                    let off = off_it.point(uv).distance(want);
                    assert!(off <= 1e-6, "{what}: {off}");
                }
            }
        }
    }
}

/// Two rational nets whose side `v = 0` is an edge down `z` shorter than two roundings and reads
/// as one point once its homogeneous points are divided out (row `PF7215`), `e = 2^-52`: one of two
/// spans, `(0, 0, 1.5 + 3 e)` of weight 1 and `(0, 0, 1.5 + 2 e)` of weight 1.5, where its first span
/// is cut out; and one given by its homogeneous points, `1.25 + e` of weight 1 and `1.875 + e` of
/// weight 1.5. At the low corner each leaves down `z` and along `y`, so its normal is `x` and not a
/// pole's `z`. Neither is offset there, the nets swapped and reversed too: nothing says which it is.
#[test]
fn a_side_that_rounds_onto_one_point_is_not_offset() {
    let e = f64::EPSILON;
    let k1 = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let a = 1.5 + 3.0 * e;
    let pts = vec![
        [0.0, 0.0, a],
        [0.0, 1.0, a],
        [0.0, 2.0, a],
        [0.0, 0.0, 1.5 + 2.0 * e],
        [1.0, 1.0, a],
        [1.0, 2.0, a],
    ];
    let spans = NurbsSurface::new(
        k1(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
        Net::new(2, 3, pts).unwrap(),
        Some(Net::new(2, 3, vec![1.0, 1.0, 1.0, 1.5, 1.0, 1.0]).unwrap()),
    )
    .unwrap();
    let b = 1.25 + e;
    let pts = vec![
        [0.0, 0.0, b],
        [0.0, 1.0, b],
        [0.0, 0.0, 1.875 + e],
        [1.0, 1.0, b],
    ];
    let weights = Net::new(2, 2, vec![1.0, 1.0, 1.5, 1.0]).unwrap();
    let divided =
        NurbsSurface::from_homogeneous(k1(), k1(), Net::new(2, 2, pts).unwrap(), weights).unwrap();
    for (s, end) in [(spans, 2.0), (divided, 1.0)] {
        for (swapped, back) in [(false, false), (false, true), (true, false), (true, true)] {
            let mut n = s.clone();
            if back {
                n = n.reversed(ParamAxis::V);
            }
            if swapped {
                n = n.swapped();
            }
            let ends = if back { (-end, 0.0) } else { (0.0, end) };
            let over = if swapped {
                Extent2d::from_bounds(ends.0, 0.0, ends.1, 1.0)
            } else {
                Extent2d::from_bounds(0.0, ends.0, 1.0, ends.1)
            }
            .unwrap();
            // Swapping and reversing each turn the normal over.
            let d = if swapped == back { 1.0 } else { -1.0 };
            not_told(&Surface::Nurbs(Arc::new(n)), d, over);
        }
    }
}

/// A net whose side `v = 0` is one point in its stored homogeneous points alone (row `PF7215`):
/// `(0, 0, X)` of weight 1.5, `X = 1.875 + e`, `e = 2^-52`, whose quotient times 1.5 is another
/// number, and the same again or doubled. The surface `(x, y, X / 1.5)` stands still along it, so
/// its normal there is the limit, `z`: moved by 1 it lies in the plane `z = 2.25`, implicit and
/// fitted, on the nets swapped and reversed too; and on both halves of it, with a knot given or a
/// degree raised, along the side and across it.
#[test]
fn a_side_of_one_homogeneous_point_is_offset_along_the_limit() {
    use ParamAxis::{U, V};
    let x = 1.875 + f64::EPSILON;
    let k1 = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = |m: f64| {
        let pts = vec![
            [0.0, 0.0, x],
            [0.0, 3.0, 2.0 * x],
            [0.0, 0.0, m * x],
            [3.0, 3.0, 2.0 * x],
        ];
        let weights = Net::new(2, 2, vec![1.5, 3.0, 1.5 * m, 3.0]).unwrap();
        NurbsSurface::from_homogeneous(k1(), k1(), Net::new(2, 2, pts).unwrap(), weights).unwrap()
    };
    let edits = |s: &NurbsSurface<3>| {
        let (low, high) = s.split(U, 0.5).unwrap();
        vec![
            s.clone(),
            low,
            high,
            s.insert_knot(U, 0.5, 1).unwrap(),
            s.elevate(U, 1).unwrap(),
            s.split(V, 0.4).unwrap().0,
            s.elevate(V, 1).unwrap(),
        ]
    };
    for (m, i, s) in [1.0, 2.0].into_iter().flat_map(|m| {
        edits(&net(m))
            .into_iter()
            .enumerate()
            .map(move |(i, s)| (m, i, s))
    }) {
        for (swapped, back) in [(false, false), (false, true), (true, false), (true, true)] {
            let mut n = s.clone();
            if back {
                n = n.reversed(V);
            }
            if swapped {
                n = n.swapped();
            }
            let over = n.domain();
            let n = Surface::Nurbs(Arc::new(n));
            // Swapping and reversing each turn the normal over.
            let d = if swapped == back { 1.0 } else { -1.0 };
            let implicit = Offset::implicit(n.clone(), mm(d), over)
                .and_then(Procedural::new)
                .unwrap();
            // The fit reads the net the same way up or down: an edited one is fitted once.
            let fit = i == 0 || (m > 1.0 && !swapped && !back);
            let fitted = fit.then(|| {
                scx_offset::offset_surface(
                    &n,
                    mm(d),
                    Some(over),
                    1e-6,
                    &mut Budget::new(1_000_000),
                    &Stop::new(),
                )
                .unwrap()
            });
            let of = s.domain();
            for a in [0.0, 0.5, 1.0] {
                for b in [0.0, 1e-9, 0.5, 1.0] {
                    let u = of.x_min() + a * (of.x_max() - of.x_min());
                    let v = b * of.y_max();
                    let across = if back { -v } else { v };
                    let uv = if swapped {
                        Point2::new(across, u)
                    } else {
                        Point2::new(u, across)
                    };
                    // the weights are 1.5 and 1.5 m on the side, 3 on the other
                    let w = 1.5 * (1.0 - v) * (1.0 + u * (m - 1.0)) + 3.0 * v;
                    let want = Point3::new(3.0 * u * v / w, 3.0 * v / w, 2.25);
                    let what =
                        format!("{m}, edit {i}, swapped {swapped}, reversed {back}, {u} {v}");
                    let off = implicit.point(uv).distance(want);
                    assert!(off <= 1e-12, "{what}: {off}");
                    if let Some(o) = &fitted {
                        let off = o.surface.point(o.map.apply(uv)).distance(want);
                        assert!(off <= 1e-6, "{what}, fitted: {off}");
                    }
                }
            }
        }
    }
}

/// A net with two sides of one point that share a corner: `u = 0`, whose limiting normal is `z`,
/// and `v = 0`. The surface is `(x, y, X / w)`, `(x, y)` along `(2 v (1 - v), v^2)`. Its stored
/// homogeneous points are proportional alone (`X = 1.875 + e`, `w = 1.5`, `e = 2^-52`), on both
/// sides; or equal points `1.25 + 4 e` of weight 7/16 on `u = 0` and proportional alone, three
/// times as heavy at its far end, on `v = 0`. Moved by 1 it lies in the plane `z = X / w + 1`, on
/// `u = 0` too, before and after an edit along either side, and swapped (row `PF7215`).
#[test]
fn a_side_that_shares_its_corner_with_an_edited_one_is_offset_along_the_limit() {
    use ParamAxis::{U, V};
    let e = f64::EPSILON;
    let k = |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap();
    // `p` of weight `w`, and the row `u = 1` `m` times as heavy
    let net = |x: f64, w: f64, m: f64| {
        let pts = vec![
            [0.0, 0.0, x],
            [0.0, 0.0, x],
            [0.0, 0.0, x],
            [0.0, 0.0, m * x],
            [m * w, 0.0, m * x],
            [0.0, m * w, m * x],
        ];
        let ws = Net::new(2, 3, [[w; 3], [m * w; 3]].concat()).unwrap();
        NurbsSurface::from_homogeneous(k(1), k(2), Net::new(2, 3, pts).unwrap(), ws).unwrap()
    };
    let edits = |s: &NurbsSurface<3>, u: ParamAxis, v: ParamAxis| {
        let low = s.split(u, 0.5).unwrap().0;
        vec![
            s.clone(),
            low.clone(),
            low.split(u, 0.3).unwrap().0,
            s.insert_knot(u, 0.5, 1).unwrap(),
            s.elevate(u, 1).unwrap(),
            s.split(v, 0.4).unwrap().0,
            s.split(v, 0.4).unwrap().1,
            s.insert_knot(v, 0.4, 1).unwrap(),
            s.elevate(v, 1).unwrap(),
            s.insert_knot(v, 0.4, 1)
                .unwrap()
                .insert_knot(u, 0.5, 1)
                .unwrap(),
        ]
    };
    let sevenths = (1.25 + 4.0 * e) * 0.4375;
    for (what, s, m) in [
        ("proportional", net(1.875 + e, 1.5, 1.0), 1.0),
        ("one side heavier", net(1.875 + e, 1.5, 2.0), 2.0),
        ("equal points beside", net(sevenths, 0.4375, 3.0), 3.0),
    ] {
        let both = [(false, edits(&s, U, V)), (true, edits(&s.swapped(), V, U))];
        for (swapped, i, t) in both
            .into_iter()
            .flat_map(|(w, ts)| ts.into_iter().enumerate().map(move |(i, t)| (w, i, t)))
        {
            let over = t.domain();
            // swapping turns the normal over
            let d = if swapped { -1.0 } else { 1.0 };
            let moved = Offset::implicit(Surface::Nurbs(Arc::new(t)), mm(d), over)
                .and_then(Procedural::new)
                .unwrap();
            for (a, b) in [(0.0, 0.5), (0.0, 0.25), (0.0, 1.0), (1e-9, 0.5), (0.5, 0.5)] {
                let at = |lo: f64, hi: f64, t: f64| lo + t * (hi - lo);
                let (x, y) = if swapped { (b, a) } else { (a, b) };
                let x = at(over.x_min(), over.x_max(), x);
                let uv = Point2::new(x, at(over.y_min(), over.y_max(), y));
                let (u, v) = if swapped { (uv.y, uv.x) } else { (uv.x, uv.y) };
                let r = m * u / (1.0 + u * (m - 1.0));
                let want = Point3::new(r * 2.0 * v * (1.0 - v), r * v * v, 2.25);
                let off = moved.point(uv).distance(want);
                assert!(
                    off <= 1e-12,
                    "{what}, swapped {swapped}, edit {i}, {u} {v}: {off}"
                );
            }
        }
    }
}

/// A flattened ball about `(31.7, -84.3, 12.9)`, half axes 7.3 and 5.84 (z), of one net closed round z that
/// states its two poles; and the same numbers as a record of format 35 or older gives them.
fn flattened_ball() -> (NurbsSurface<3>, NurbsSurface<3>) {
    turned_net(core::f64::consts::FRAC_1_SQRT_2)
}

/// [`flattened_ball`]'s net, `bend` the weight half-way up each quarter of its meridian: past 1 the
/// quarter is an arc of a hyperbola, nearer its corner. Second, the same numbers of an older format.
fn turned_net(bend: f64) -> (NurbsSurface<3>, NurbsSurface<3>) {
    let (c, r) = ([31.7, -84.3, 12.9], 7.3);
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let ring = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let half = [[0.0, -1.0], [1.0, -1.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let (mut p, mut w) = (Vec::new(), Vec::new());
    for (i, [x, y]) in ring.into_iter().enumerate() {
        for (j, [out, up]) in half.into_iter().enumerate() {
            p.push([c[0] + r * x * out, c[1] + r * y * out, c[2] + 0.8 * r * up]);
            let one = |odd: usize, mid: f64| if odd == 1 { mid } else { 1.0 };
            w.push(one(i % 2, h) * one(j % 2, bend));
        }
    }
    let quarters = |n: u8| -> KnotVector {
        let inner = (1..n).flat_map(|i| [f64::from(i) / f64::from(n); 2]);
        let knots = [0.0; 3].into_iter().chain(inner).chain([1.0; 3]);
        KnotVector::new(2, knots.collect()).unwrap()
    };
    let (p, w) = (Net::new(9, 5, p).unwrap(), Net::new(9, 5, w).unwrap());
    // a knot more along the poles: their homogeneous points are rounded, each on its own
    let stated = NurbsSurface::new(quarters(4), quarters(2), p, Some(w))
        .unwrap()
        .insert_knot(ParamAxis::U, 0.13, 1)
        .unwrap();
    let older = older_numbers(&stated);
    (stated, older)
}

/// `n` as a record of format 35 or older gives it.
fn older_numbers(n: &NurbsSurface<3>) -> NurbsSurface<3> {
    let old = NurbsSurface::from_homogeneous(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        n.weighted_points().unwrap().clone(),
        n.weights().unwrap().clone(),
    )
    .unwrap()
    .with_older_sides();
    assert!(old.side_origins().contains(&SideOrigin::Older));
    old
}

/// Row `PF7215`: a flattened ball about `(31.7, -84.3, 12.9)`, half axes 7.3 and 5.84 (z), of one net
/// closed round z whose two poles were saved before a net could state one (format 35 and older), is
/// moved, hollowed, cut and measured as the net that states them, under Prove: nothing
/// refuses it and every number agrees. What is made of its offsets keeps the debt
/// [`Owed::LegacyPole`], which the check lists where a face still is such an offset. The stated net owes
/// nothing of it. The check finds nothing, beside a pole whose stored points are a rounding apart no more
/// than elsewhere (row `PF9135`).
#[test]
fn a_pole_of_an_older_format_is_built_as_a_stated_one() {
    let (c, r, d) = ([31.7, -84.3, 12.9], 7.3, 0.25);
    let (stated, _) = flattened_ball();
    // an open piece of it with one pole
    let over = Extent2d::from_bounds(0.05, 0.6, 0.12, 1.0).unwrap();
    let piece = stated.restrict(&over).unwrap();
    let older = [older_numbers(&stated), older_numbers(&piece)];
    let stated = [stated, piece];
    let owes = |b: &scx_brep::Brep| {
        let of = |n: &Basis| matches!(n, Basis::Sampled { owed } if *owed == Owed::LegacyPole);
        b.noted().iter().any(of)
    };
    let doc = scx_brep::Document::default();
    let read = |[n, piece]: &[NurbsSurface<3>; 2], old: bool| {
        let settings = Settings::new().with_proofs(Proofs::Prove);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let what = format!("old {old}");
        let solid = scx_make::nurbs_solid(n.clone(), &mut cx).unwrap().body;
        assert!(!owes(&solid), "{what}: a net itself is no estimate");
        let asks: Vec<_> = all_faces(&solid).into_iter().map(|f| (f, mm(d))).collect();
        let moved = scx_offset::offset_faces(&solid, &asks, scx_offset::Join::Extend, &mut cx)
            .unwrap_or_else(|e| panic!("{what}, moved: {e:?}"))
            .body;
        let open = scx_make::nurbs_sheet(piece.clone(), None, &mut cx).unwrap();
        let open_asks: Vec<_> = (all_faces(&open.body).into_iter().map(|f| (f, mm(d)))).collect();
        let sheet = offset_sheets(&open.body, &open_asks, 1e-3, &mut cx)
            .unwrap_or_else(|e| panic!("{what}, sheet: {e:?}"))
            .done
            .body;
        let rests = |b: &scx_brep::Brep| b.faces().any(|f| f.surface().rests_on().is_some());
        assert_eq!(rests(&sheet), old, "{what}: the sheet is the offset itself");
        let mut join = |a: &scx_brep::Brep, b: &scx_brep::Brep, op, step: &str| {
            scx_boolean::boolean(a, b, op, &mut cx)
                .unwrap_or_else(|e| panic!("{what}, {step}: {e:?}"))
                .body
        };
        let wall = join(&moved, &solid, scx_boolean::BooleanOp::Subtract, "wall");
        let low = block([c[0] - 20.0, c[1] - 20.0, c[2] - 20.0], [40.0, 40.0, 23.0]);
        let part = join(&moved, &low, scx_boolean::BooleanOp::Intersect, "part");
        // the moved solid's face is a net of its own by now: only the body's note says what it was made on,
        // through a save, a cut after it, and both again
        let saved = |b: &scx_brep::Brep| {
            let bytes = scx_record::encode(b).unwrap();
            scx_record::decode(&bytes, &doc, scx_record::Limits::default()).unwrap()
        };
        let read = saved(&moved);
        let later = join(
            &read,
            &low,
            scx_boolean::BooleanOp::Subtract,
            "read and cut",
        );
        let later = saved(&later);
        let side = block([c[0], c[1] - 20.0, c[2] - 20.0], [40.0, 40.0, 40.0]);
        let again = join(&later, &side, scx_boolean::BooleanOp::Subtract, "cut again");
        for (step, b) in [
            ("read", &read),
            ("read and cut", &later),
            ("cut again", &saved(&again)),
        ] {
            assert!(!rests(b), "{what}, {step}: no face is the offset");
            assert_eq!(owes(b), old, "{what}, {step}");
        }
        let under = block([c[0] - 20.0, c[1] - 20.0, c[2] - 20.0], [40.0, 40.0, 24.0]);
        let trimmed = join(&sheet, &under, scx_boolean::BooleanOp::Intersect, "trimmed");
        for (step, b) in [
            ("sheet", &sheet),
            ("trimmed", &trimmed),
            ("moved", &moved),
            ("wall", &wall),
            ("part", &part),
        ] {
            assert_eq!(owes(b), old, "{what}, {step}");
            let found = scx_check::check(b, &mut cx, scx_check::Scope::Full).unwrap();
            assert_eq!(found.list, [], "{what}, {step}");
            let listed = found.unchecked.iter().any(|x| x.1 == Owed::LegacyPole);
            // the moved solid's face is a net fitted to the offset: its debt is the body's note
            assert_eq!(listed, rests(b), "{what}, {step}");
        }
        let budget = || Budget::new(50_000_000);
        let net = scx_mass::enclose_net_volume(&moved, 1.0, &mut budget(), &stop);
        let net = net.unwrap_or_else(|e| panic!("{what}, enclosed: {e:?}"));
        let v = vol(&moved);
        assert!(
            net.lo - 1e-2 <= v && v <= net.hi + 1e-2,
            "{what}: {v} {net:?}"
        );
        let limits = scx_bodyq::WallLimits {
            min_thickness: 0.5 * d,
            max_thickness: 2.0 * d,
            max_draft_degrees: 5.0,
            slack: 1e-6,
            tolerance: 0.01,
            tolerance_share: 0.02,
        };
        let faces = all_faces(&wall);
        let &[fa, fb] = faces.as_slice() else {
            panic!("{what}: {faces:?}")
        };
        let read = scx_bodyq::read_wall(&wall, fa, fb, &limits, &mut budget(), &stop);
        let read = read.unwrap().unwrap();
        let unproved = read.relation == scx_bodyq::Relation::Unproved;
        assert_eq!(
            read.rests_on.is_some(),
            old && !unproved,
            "{what}: {read:?}"
        );
        // the moved face is 6.09 from the centre at its nearest
        let far = sheet.faces().next().map(|f| {
            let c = Point3::from_array(c);
            [5.9, 6.2].map(|x| {
                let s = f.surface();
                s.all_farther_than(c, x, &mut budget(), &stop).unwrap()
            })
        });
        let read = (far, core::mem::discriminant(&read.relation));
        let sizes =
            [&trimmed, &moved, &wall, &part].map(|b| (b.faces().count(), b.edges().count()));
        (
            [area(&sheet), v, vol(&wall), vol(&part), area(&trimmed)],
            sizes,
            read,
        )
    };
    let (a, b) = (read(&stated, false), read(&older, true));
    assert_eq!((a.1, a.2), (b.1, b.2), "sizes and answers");
    for (x, y) in a.0.into_iter().zip(b.0) {
        near("old and stated", y, x, 1e-6);
    }
    let flat = 4.0 / 3.0 * PI * 0.8 * fmath::powi(r, 3);
    near("the wall", a.0[2], a.0[1] - flat, 1e-6);
}

/// Row `PF7215`: one face moved along its normals (`move_faces` of `scx_local` and of `scx_offset`) is
/// given as a net fitted to its offset, so the body's note alone says that the offset's pole was
/// an estimate. The body is [`turned_net`]'s with its meridian's weights at 1.8: a net is first run
/// on past its ends, where the round one's normal turns over beyond the pole and the move is refused
/// (`OffsetFit`); this one's weights fall to zero there, so it is offset as it stands. Truth: a convex
/// body's volume moved out by `d` less that moved in is `2 A d + 8/3 pi d^3`.
#[test]
fn a_moved_face_with_a_pole_of_an_older_format_keeps_the_debt() {
    let owes = |b: &scx_brep::Brep| {
        let of = |n: &Basis| matches!(n, Basis::Sampled { owed } if *owed == Owed::LegacyPole);
        b.noted().iter().any(of)
    };
    let d = 0.05;
    let (stated, older) = turned_net(1.8);
    let [stated, older] =
        [stated, older].map(|n| with_cx(|cx| scx_make::nurbs_solid(n, cx)).unwrap().body);
    let moved = |b: &scx_brep::Brep, d: f64, direct: bool| {
        let is_net = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
        let face = [b.faces().find(is_net).unwrap().id()];
        let by = scx_local::Motion::Offset(mm(d));
        let got = if direct {
            with_cx(|cx| scx_offset::direct::move_faces(b, &face, by, cx))
                .unwrap()
                .body
        } else {
            with_cx(|cx| scx_local::move_faces(b, &face, by, cx))
                .unwrap()
                .body
        };
        assert_eq!(got.faces().count(), b.faces().count(), "by {d}");
        got
    };
    assert!(!owes(&older), "a net itself is no estimate");
    let (out, inward) = (moved(&older, d, false), moved(&older, -d, false));
    assert!(owes(&out) && owes(&inward), "local");
    let want = 2.0 * area(&older) * d + 8.0 / 3.0 * PI * d * d * d;
    near("out less in", vol(&out) - vol(&inward), want, 1e-5);
    // cut flat below the middle, by the other way in
    let low = block([0.0, -120.0, -20.0], [80.0, 80.0, 34.0]);
    let [stated, older] = [stated, older].map(|b| moved(&cut(&b, &low), d, true));
    assert!(owes(&older) && !owes(&stated), "direct");
    near("old and stated", vol(&older), vol(&stated), 1e-6);
    let found = with_cx(|cx| scx_check::check(&older, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
}
